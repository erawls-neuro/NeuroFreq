# Snapshot counts

Scanned **311 source files** and recorded **82,594 source sites**. Among them, **6,349** are explicit arithmetic operators. Other sites include numerical calls, transposes, masks, indexing, assignments, and dispatch. Counts measure source occurrences; a loop body contributes once.

| Language | Files | Source sites |
| --- | ---: | ---: |
| C | 24 | 4,207 |
| C++ | 1 | 154 |
| MATLAB | 284 | 76,353 |
| MATLAB app | 1 | 1,783 |
| R | 1 | 97 |

## Explicit arithmetic operators

Counts include tests and index calculations. In MATLAB, `*` and `/` may have scalar or matrix inputs. A dot marks elementwise arithmetic.

| Operator | Sites |
| --- | ---: |
| `-` | 2,028 |
| `*` | 1,269 |
| `+` | 1,175 |
| `/` | 667 |
| `.*` | 415 |
| `./` | 332 |
| `++` | 158 |
| `.^` | 148 |
| `+=` | 66 |
| `^` | 41 |
| `\` | 15 |
| `-=` | 12 |
| `%` | 12 |
| `/=` | 10 |
| `*=` | 1 |

## Calls to robust arithmetic from outside the arithmetic module and tests

| Helper or handle | Sites |
| --- | ---: |
| `hnf_robrms` (call) | 8 |
| `hnf_robmean` (call) | 6 |
| `hnf_robpinv` (call) | 3 |
| `hnf_robstd` (call) | 2 |
| `hnf_robnorm` (call) | 2 |
| `hnf_roblerp` (call) | 2 |
| `hnf_robcorr` (call) | 1 |

Source tree SHA-256 `1bf2214ae1e94739350423858cb16a671035d4b1203cf1f1ae7dc0912860defb`. Individual input digests are in `coverage.csv`.
