# Snapshot counts

Scanned **332 source files** and recorded **88,261 source sites**. Among them, **6,992** are explicit arithmetic operators. Other sites include numerical calls, transposes, masks, indexing, assignments, and dispatch. Counts measure source occurrences; a loop body contributes once.

| Language | Files | Source sites |
| --- | ---: | ---: |
| C | 25 | 4,275 |
| C++ | 1 | 154 |
| MATLAB | 304 | 81,960 |
| MATLAB app | 1 | 1,775 |
| R | 1 | 97 |

## Explicit arithmetic operators

Counts include tests and index calculations. In MATLAB, `*` and `/` may have scalar or matrix inputs. A dot marks elementwise arithmetic.

| Operator | Sites |
| --- | ---: |
| `-` | 2,237 |
| `*` | 1,404 |
| `+` | 1,249 |
| `/` | 754 |
| `.*` | 452 |
| `./` | 375 |
| `.^` | 190 |
| `++` | 158 |
| `+=` | 66 |
| `^` | 49 |
| `\` | 23 |
| `-=` | 12 |
| `%` | 12 |
| `/=` | 10 |
| `*=` | 1 |

## Calls to robust arithmetic from outside the arithmetic module and tests

| Helper or handle | Sites |
| --- | ---: |
| `hnf_robmean` (call) | 20 |
| `hnf_robrms` (call) | 7 |
| `hnf_robstd` (call) | 6 |
| `hnf_roblerp` (call) | 4 |
| `hnf_robpinv` (call) | 3 |
| `hnf_robzscore` (call) | 3 |
| `hnf_robnorm` (call) | 3 |
| `hnf_robcorr` (call) | 1 |

Source tree SHA-256 `10676e927332a6c1fdd8e96a3e909c3eeb50ec4b4b1d1425a577e88c353dafde`. Individual input digests are in `coverage.csv`.
