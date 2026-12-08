# Conventional arithmetic reference

Standard arithmetic is the default for top-level calls, including calls to the `hnf_rob*` numerical helpers. For example, `hnf_robrms(X,2,'omitnan')` computes a direct RMS along dimension 2, excluding NaNs. Within an NF call, the helper inherits the enclosing arithmetic mode. Append `'arithmetic','standard'` or `'arithmetic','robust'` after the positional inputs to override it for that call.

The switch controls the numerical implementation. Explicit choices of estimator, units, dimensions, normalization, missing-data treatment, domain policy, regularization, and rank cutoff still apply. A native intermediate can overflow, underflow, or cancel even when the final quantity is representable. For example, conventional log-sum-exp of [1000,1000] is Inf, and robust log-sum-exp is approximately 1000.693147.

| Helper suffix after `hnf_rob` | Conventional calculation |
|---|---|
| `abs2`, `power` | Square the magnitude, `abs(x).^2`, then take the requested logarithm or dB conversion. |
| `div` | `a./b`, including IEEE zero division on the two-input interface. Explicit denominator and input policies run when supplied. |
| `exp`, `log`, `sqrt` | Call the interpreter's `exp`, `log`, or `sqrt`. Real negative inputs to ordinary log/sqrt use the native complex result unless the caller selects a domain policy. |
| `clip` | Clamp to the requested interval with min/max. Both modes perform the same operation. |
| `lerp` | `left + weight.*(right-left)`. |
| `fisher` | Native `atanh`, with any explicitly requested boundary clipping. |
| `sum` | Native `sum` on the specified axis after applying the selected NaN/input policy. |
| `norm`, `rms`, `unit` | Form `abs(x).^2` in original units. Sum, or average for RMS, then take the square root. Unit vectors divide by the resulting Euclidean norm. |
| `mean` | Direct mean of the selected observations. Median, trimmed, winsorized, and Huber options retain their respective estimators. |
| `std`, `var` | Native standard deviation or variance using the requested denominator. MAD and winsorized options retain the specified alternative scale estimator. |
| `mad` | `median(abs(x-median(x)))` times the requested consistency factor. |
| `quantile` | Sort, select the adjacent order statistics using the established type-7 index, and interpolate in original units. |
| `zscore` | Subtract the requested location and divide by its scale. Constant slices obey the specified policy. |
| `moments` | Compute batch means and centered sums of squares in original units and combine batches with the count-weighted mean and second-moment merge. Finite states can be continued in either mode. |
| `cov`, `corr` | Center columns and form the Gram matrix divided by the selected denominator. Correlation divides by the outer product of standard deviations. The existing complete-row and constant-column policies apply. |
| `prob`, `entropy` | Normalize weights plus any pseudocount by their direct sum. Entropy sums `-p.*log(p)` over positive probabilities, in the requested log base. Without normalization entropy already uses the direct Shannon formula. |
| `logsumexp`, `softmax` | `log(sum(exp(x),dim))` and `exp(x./t)./sum(exp(x./t),dim)`. No maximum subtraction. |
| `normtail` | Normal tail probability from `erfc`. The second output takes `log(P)` directly and can be −Inf when the probability underflows. |
| `rank` | Singular values of the unscaled matrix compared with the requested absolute/relative thresholds. |
| `pinv` | Native pseudoinverse in original units, using the interpreter's default cutoff when the positional tolerance is omitted. Ridge uses the unscaled SVD and the original relative-penalty convention. |
| `ols`, `solve` | Backslash for full-column-rank least squares, or ordinary pseudoinverse at the selected singular-value cutoff for minimum-norm fits. Weights, ridge, and Huber/bisquare fitting still select their specified objectives. A positive-definite solve can use direct Cholesky. |
| `chol` | The positional API calls native lower Cholesky on the supplied matrix plus any requested diagonal shift, using the lower triangle. The positional interface reads the lower triangle as the host does. Automatic singular-covariance repair is disabled. An explicit bounded shift-repair policy still applies. |
| `eig`, `whiten` | Decompose the Hermitian matrix in original units. Whitening uses the ordinary inverse square roots of the retained eigenvalues, with the specified PCA/ZCA, floor, and rank choices. |
| `logdet` | Form the native determinant, then take its log absolute value and sign/phase. The specified structure, pivot threshold, and ridge still apply. |

The all-primitive comparison against independent formulas is in [test_nf_arithmetic_primitives_modes.m](../../tests/test_nf_arithmetic_primitives_modes.m). [test_nf_statistic_arithmetic_modes.m](../../tests/test_nf_statistic_arithmetic_modes.m) checks estimator and missing-data behavior.

[Helper timings](evidence/helper-mode-times.tsv) cover all 35 helpers in GNU Octave 9.4 and 11.3. Each value is the median of seven warm calls with alternating mode order and one BLAS thread. Elementwise operations and reductions use 1,024 samples by 16 channels, matrix decompositions use the resulting 16-by-16 covariance, and ordinary least squares uses eight outcomes. The pseudoinverse and rank tests use the full 1,024-by-16 matrix. These timings use interpreted helpers and exclude fixture construction. The reported maximum absolute difference compares the numeric result, reconstructed matrix for eigendecomposition, or mean and SD for running moments. [Benchmark source](../../tests/benchmarks/bench_nf_arithmetic_primitives.m)
