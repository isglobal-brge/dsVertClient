# Phase 5 engine measurements and workload gate

Milestones 3b, 4, 5 and 6 remain incomplete. No phase-5 real-data endpoint is registered.
The cold n=100,000, p=20 target is 3,600 seconds, 100 GB decimal DSI traffic and
2 GB decimal process-tree RSS on one CPU. Statuses apply to this implementation
and public workload; no catalogue family is removed. Unknown work is not zero.

The n=100,000 gate has no complete current fitted-model price, so none is go.
Piece C is implemented in tests for both owner rosters: GEE converts cluster
scores to lane shares, then uses local terms and ordinary pair cross sums.
Cox's score uses zero engine aggregation products; final means use E*p.
Piece B provides checked field-to-integer exits. Piece A is unimplemented.
Small two-/three-owner Cox and nonlinear independence GEE fits have numerical certificates
and R parity; production admission/entry, general fit coverage and full-scale prices
remain unknown. The range-sized MASCOT floor uses tau=4, a minimum 128-bit
field and checked OT. Both base64 relay legs are counted:
owners*(owners-1)*(4*128*128+9*128^2)/8*8/3 bytes/product.
Actual complete-graph field sizes and all remaining work stay unpriced.

| Family / public workload | Two owners | Three owners | Traffic floor GB (2 / 3) |
| --- | --- | --- | --- |
| cox-breslow-E100 | undecided | undecided | 0.284 / 0.852 |
| cox-breslow-E1000 | undecided | undecided | 2.840 / 8.520 |
| cox-breslow-E10000 | undecided | undecided | 28.399 / 85.197 |
| cox-efron-D30000 | undecided | undecided | unknown / unknown |
| cox-exact | undecided | undecided | unknown / unknown |
| gee-independence-size5 | undecided | undecided | unknown / unknown |
| gee-exchangeable-size5 | undecided | undecided | unknown / unknown |
| gee-ar1-size5 | undecided | undecided | unknown / unknown |
| gee-unstructured-size5 | undecided | undecided | unknown / unknown |
| glmer-size5 | undecided | undecided | unknown / unknown |
| glmmPQL-size5 | undecided | undecided | unknown / unknown |
| gee-independence-size100 | undecided | undecided | unknown / unknown |
| gee-exchangeable-size100 | undecided | undecided | unknown / unknown |
| gee-ar1-size100 | undecided | undecided | unknown / unknown |
| gee-unstructured-size100 | undecided | undecided | unknown / unknown |
| glmer-size100 | undecided | undecided | unknown / unknown |
| glmmPQL-size100 | undecided | undecided | unknown / unknown |
| multinom-3 | undecided | undecided | unknown / unknown |
| multinom-4 | undecided | undecided | unknown / unknown |
| gaussian | undecided | undecided | unknown / unknown |
| poisson | undecided | undecided | unknown / unknown |
| binomial | undecided | undecided | unknown / unknown |
| negative-binomial | undecided | undecided | unknown / unknown |
| ordinal | undecided | undecided | unknown / unknown |
| ipw | undecided | undecided | unknown / unknown |
| gaussian-lasso | undecided | undecided | unknown / unknown |
| binomial-lasso | undecided | undecided | unknown / unknown |
| poisson-lasso | undecided | undecided | unknown / unknown |
| lasso-cv | undecided | undecided | unknown / unknown |
| discrete-time-survival | undecided | undecided | unknown / unknown |
| lmer | undecided | undecided | unknown / unknown |
| gaussian-gee-independence | undecided | undecided | unknown / unknown |
| gaussian-gee-exchangeable | undecided | undecided | unknown / unknown |
| chisq | undecided | undecided | unknown / unknown |
| fisher | undecided | undecided | unknown / unknown |
| mantel-haenszel | undecided | undecided | unknown / unknown |
| epi2x2 | undecided | undecided | unknown / unknown |
| standardisation | undecided | undecided | unknown / unknown |
| inference | undecided | undecided | unknown / unknown |
| predict | undecided | undecided | unknown / unknown |

The JSON ledger retains the four row sizes and both owner rosters. Pass counts
are declared budgets, not universal convergence bounds. Draft-2 family reductions
are recorded; complete implemented operation graphs and production entry are absent.

Historical engine-only sandwich and E*p*(p+1)/2 floors no longer apply to
the piece-C candidate. Their removal is not a measured full-fit saving.
Piece A is deferred; the C/B composition remains tests-only pending outside review.

## Independent owner workers through strict DSLite

All numbers below are inclusive synthetic primitive measurements, not fitted-model
prices. CPU covers the process tree; DSI bytes cover serialized requests and replies
on both relay legs. Primitive wall time excludes service/federation/dealer setup;
resource CPU/RSS includes harness startup. Medians use only completed trials with
the same compiled-fixture hash and relay profile. Trial counts below three are provisional observations.
Each owner has one Go thread; CPUs=2 permits owner processes to overlap. New runs
use nice=10 and an immutable R harness. Whole-process CPU allocations stay within
half the container allowance; the per-owner runtime worker cap is unchanged.

| Primitive | Backend | Owners | Batch | CPUs | Working MiB/owner | Change | Field bits / bit backend | Trials | CPU s/unit | DSI MB/unit | Batch wall s | Rounds/batch | Peak MB | Binary hash / relay |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| cold | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 265.22917 | 1065.17955 | 273.663 | 1222 | 551.6 | 4c9c191eba / original |
| cold | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 1 | 231.47853 | 1105.12933 | 246.699 | 907 | 870.7 | feddbfc43e / original |
| cold | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 362.93409 | 1065.68625 | 406.470 | 1222 | 526.4 | 4c9c191eba / payload-last |
| cold | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 245.15297 | 1065.22024 | 262.465 | 1222 | 546.1 | 4c9c191eba / single-literal |
| cold | MASCOT | 2 | 1 | 1 | 256 | 0 | 224 / arithmetic | 1 | 287.42301 | 843.00865 | 323.767 | 1047 | 530.3 | b3ad9dfe5b / single-literal |
| cold | MASCOT | 3 | 1 | 1 | 256 | 0 | 224 / arithmetic | 1 | 688.32499 | 2528.09817 | 763.609 | 1607 | 812.5 | b3ad9dfe5b / single-literal |
| cold | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 1.94759 | 0.09155 | 0.708 | 21 | 162.0 | b995d35efd / original |
| cold | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 1 | 2.09473 | 0.09155 | 0.817 | 21 | 161.9 | feddbfc43e / original |
| cold | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 3.81399 | 0.10340 | 1.621 | 21 | 158.1 | 4c9c191eba / single-literal |
| cold | dealer | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 2.39243 | 0.21896 | 1.046 | 21 | 173.6 | b995d35efd / original |
| cold | dealer | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 3.23800 | 0.24100 | 1.307 | 21 | 175.4 | 4c9c191eba / single-literal |
| compare | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 55.72889 | 121.20599 | 75.428 | 345 | 465.3 | 4c9c191eba / original |
| compare | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 1 | 143.72484 | 136.08691 | 538.749 | 3005 | 488.0 | ce99acce1a / original |
| compare | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 49.41261 | 121.14826 | 50.854 | 345 | 481.0 | 4c9c191eba / payload-last |
| compare | MASCOT | 2 | 1 | 1 | 256 | 0 | 128 / arithmetic | 3 | 27.44201 | 38.42801 | 29.040 | 310 | 291.5 | 724f0f54f8 / single-literal |
| compare | MASCOT | 2 | 1 | 1 | 256 | 0 | 128 / arithmetic | 1 | 17.26420 | 38.40212 | 16.962 | 310 | 290.8 | b3ad9dfe5b / single-literal |
| compare | MASCOT | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 91.60898 | 362.81202 | 93.267 | 444 | 713.8 | 4c9c191eba / original |
| compare | MASCOT | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 110.14122 | 362.85621 | 114.912 | 444 | 709.6 | 4c9c191eba / payload-last |
| compare | MASCOT | 3 | 1 | 1 | 256 | 0 | 128 / arithmetic | 3 | 49.84538 | 114.94473 | 52.684 | 398 | 428.5 | 724f0f54f8 / single-literal |
| compare | MASCOT | 3 | 1 | 1 | 256 | 0 | 128 / arithmetic | 1 | 33.08517 | 114.89401 | 33.774 | 398 | 422.9 | b3ad9dfe5b / single-literal |
| compare | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 1.89835 | 0.12035 | 0.611 | 14 | 158.1 | b995d35efd / original |
| compare | dealer | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 2.02632 | 0.32369 | 0.760 | 14 | 171.5 | b995d35efd / original |
| product | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 1 | 3.60868 | 1.25087 | 2.373 | 82 | 171.0 | d9552afd68 / original |
| product | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 4.85780 | 1.29418 | 3.313 | 82 | 162.5 | 4c9c191eba / single-literal |
| product | MASCOT | 2 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.24231 | 0.61054 | 14.788 | 82 | 358.8 | 4c9c191eba / original |
| product | MASCOT | 2 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.22857 | 0.60946 | 13.106 | 82 | 348.7 | b1a1160188 / original |
| product | MASCOT | 2 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.17339 | 0.60923 | 10.093 | 82 | 350.0 | d9552afd68 / original |
| product | MASCOT | 2 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.19589 | 0.61049 | 11.755 | 82 | 357.7 | 4c9c191eba / payload-last |
| product | MASCOT | 2 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.19873 | 0.61041 | 11.788 | 82 | 361.8 | 4c9c191eba / single-literal |
| product | MASCOT | 2 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.18419 | 0.61164 | 11.293 | 82 | 363.0 | b3ad9dfe5b / single-literal |
| product | MASCOT | 2 | 64 | 1 | 256 | 0 | 128 / arithmetic | 3 | 0.09515 | 0.19523 | 5.120 | 82 | 264.2 | b3ad9dfe5b / single-literal |
| product | MASCOT | 2 | 64 | 2 | 256 | 0 | 256 / arithmetic | 3 | 0.28954 | 0.60980 | 15.218 | 82 | 341.3 | b1a1160188 / original |
| product | MASCOT | 2 | 64 | 2 | 256 | 0 | 256 / arithmetic | 3 | 0.24090 | 0.61048 | 12.267 | 82 | 372.6 | 4c9c191eba / payload-last |
| product | MASCOT | 2 | 64 | 4 | 256 | 0 | 256 / arithmetic | 3 | 0.27005 | 0.61107 | 14.442 | 82 | 369.0 | 4c9c191eba / payload-last |
| product | MASCOT | 2 | 1024 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.19846 | 0.60221 | 208.458 | 432 | 519.2 | a5fa1aa735 / original |
| product | MASCOT | 2 | 1024 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.15240 | 0.60256 | 168.628 | 432 | 540.5 | 4c9c191eba / single-literal |
| product | MASCOT | 2 | 1024 | 1 | 256 | 0 | 128 / arithmetic | 1 | 0.05329 | 0.18715 | 58.346 | 257 | 414.4 | b3ad9dfe5b / single-literal |
| product | MASCOT | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 1 | 6.49601 | 3.53822 | 4.785 | 93 | 213.6 | d9552afd68 / original |
| product | MASCOT | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 6.01524 | 3.62606 | 4.596 | 93 | 202.6 | 4c9c191eba / single-literal |
| product | MASCOT | 3 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.61045 | 1.82535 | 41.017 | 93 | 570.2 | 4c9c191eba / original |
| product | MASCOT | 3 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.68858 | 1.82409 | 42.821 | 93 | 539.5 | b1a1160188 / original |
| product | MASCOT | 3 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.41521 | 1.82248 | 25.765 | 93 | 543.9 | d9552afd68 / original |
| product | MASCOT | 3 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.52257 | 1.82512 | 34.092 | 93 | 550.6 | 4c9c191eba / payload-last |
| product | MASCOT | 3 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.37974 | 1.82548 | 24.199 | 93 | 573.9 | 4c9c191eba / single-literal |
| product | MASCOT | 3 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.36649 | 1.82814 | 23.583 | 93 | 573.3 | b3ad9dfe5b / single-literal |
| product | MASCOT | 3 | 64 | 1 | 256 | 0 | 128 / arithmetic | 3 | 0.18045 | 0.58162 | 10.849 | 93 | 340.3 | b3ad9dfe5b / single-literal |
| product | MASCOT | 3 | 64 | 2 | 256 | 0 | 256 / arithmetic | 3 | 0.70875 | 1.82384 | 39.993 | 93 | 547.1 | b1a1160188 / original |
| product | MASCOT | 3 | 64 | 2 | 256 | 0 | 256 / arithmetic | 3 | 0.55419 | 1.82533 | 29.397 | 93 | 551.4 | 4c9c191eba / payload-last |
| product | MASCOT | 3 | 64 | 4 | 256 | 0 | 256 / arithmetic | 3 | 0.60927 | 1.82609 | 32.247 | 93 | 552.4 | 4c9c191eba / payload-last |
| product | MASCOT | 3 | 1024 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.39313 | 1.80404 | 412.857 | 599 | 793.9 | a5fa1aa735 / original |
| product | MASCOT | 3 | 1024 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.36960 | 1.80566 | 409.837 | 599 | 813.5 | 4c9c191eba / single-literal |
| product | MASCOT | 3 | 1024 | 1 | 256 | 0 | 128 / arithmetic | 1 | 0.21587 | 0.56089 | 251.603 | 323 | 635.7 | b3ad9dfe5b / single-literal |
| product | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 1 | 2.61829 | 0.03697 | 0.719 | 9 | 153.8 | d9552afd68 / original |
| product | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 2.05202 | 0.04275 | 0.581 | 9 | 147.1 | 4c9c191eba / single-literal |
| product | dealer | 2 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.03734 | 0.00157 | 0.690 | 9 | 149.7 | 4c9c191eba / single-literal |
| product | dealer | 2 | 1024 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.00219 | 0.00096 | 0.822 | 9 | 175.7 | 4c9c191eba / single-literal |
| product | dealer | 2 | 16384 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.00054 | 0.00092 | 6.642 | 9 | 462.1 | 4c9c191eba / single-literal |
| product | dealer | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 1 | 2.17808 | 0.08514 | 0.582 | 9 | 162.3 | d9552afd68 / original |
| product | dealer | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 2.26221 | 0.09466 | 0.648 | 9 | 165.1 | 4c9c191eba / single-literal |
| product | dealer | 3 | 64 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.03880 | 0.00403 | 0.771 | 9 | 169.5 | 4c9c191eba / single-literal |
| product | dealer | 3 | 1024 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.00247 | 0.00266 | 1.102 | 9 | 224.4 | 4c9c191eba / single-literal |
| product | dealer | 3 | 16384 | 1 | 256 | 0 | 256 / arithmetic | 3 | 0.00082 | 0.00258 | 11.178 | 9 | 641.4 | 4c9c191eba / single-literal |
| truncpr | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 1 | 25.81721 | 96.35651 | 25.127 | 94 | 526.9 | b995d35efd / original |
| truncpr | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 25.22225 | 96.61284 | 24.766 | 129 | 458.6 | ce99acce1a / original |
| truncpr | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 30.28151 | 96.72585 | 31.337 | 129 | 491.4 | 4c9c191eba / payload-last |
| truncpr | MASCOT | 2 | 1 | 1 | 256 | 0 | 152 / arithmetic | 3 | 21.37195 | 39.54082 | 30.174 | 94 | 368.2 | 724f0f54f8 / single-literal |
| truncpr | MASCOT | 2 | 1 | 1 | 256 | 0 | 152 / arithmetic | 1 | 11.33990 | 39.53253 | 10.791 | 94 | 364.7 | b3ad9dfe5b / single-literal |
| truncpr | MASCOT | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 75.88564 | 289.59875 | 131.850 | 162 | 691.7 | ce99acce1a / original |
| truncpr | MASCOT | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 89.57777 | 289.79544 | 95.021 | 162 | 686.9 | 4c9c191eba / payload-last |
| truncpr | MASCOT | 3 | 1 | 1 | 256 | 0 | 152 / arithmetic | 3 | 49.21089 | 118.43182 | 57.786 | 116 | 581.3 | 724f0f54f8 / single-literal |
| truncpr | MASCOT | 3 | 1 | 1 | 256 | 0 | 152 / arithmetic | 1 | 30.35891 | 118.31509 | 30.549 | 116 | 574.3 | b3ad9dfe5b / single-literal |
| truncpr | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 1.74687 | 0.03246 | 0.464 | 8 | 155.1 | b995d35efd / original |
| truncpr | dealer | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 1.83410 | 0.07550 | 0.561 | 8 | 163.9 | b995d35efd / original |
| warm | MASCOT | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 399.21319 | 1260.29265 | 458.220 | 1496 | 547.0 | 4c9c191eba / single-literal |
| warm | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 2.29521 | 0.10893 | 0.915 | 25 | 163.7 | b995d35efd / original |
| warm | dealer | 2 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 2.84795 | 0.12283 | 1.395 | 25 | 159.8 | 4c9c191eba / single-literal |
| warm | dealer | 2 | 1 | 1 | 256 | 1 | 521 / arithmetic | 3 | 5.74361 | 0.34622 | 3.390 | 67 | 206.0 | 4c9c191eba / single-literal |
| warm | dealer | 2 | 1 | 1 | 256 | 4 | 521 / arithmetic | 3 | 7.15337 | 0.51160 | 4.466 | 99 | 215.2 | 4c9c191eba / single-literal |
| warm | dealer | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 2.88724 | 0.26082 | 1.235 | 25 | 175.9 | b995d35efd / original |
| warm | dealer | 3 | 1 | 1 | 256 | 0 | 256 / arithmetic | 3 | 3.17035 | 0.28678 | 1.378 | 25 | 178.0 | 4c9c191eba / single-literal |
| warm | dealer | 3 | 1 | 1 | 256 | 1 | 521 / arithmetic | 3 | 6.77301 | 0.82761 | 4.013 | 67 | 231.9 | 4c9c191eba / single-literal |
| warm | dealer | 3 | 1 | 1 | 256 | 4 | 521 / arithmetic | 3 | 5.96600 | 1.22719 | 3.865 | 99 | 258.0 | 4c9c191eba / single-literal |

Current step-C native binary measurements are separate from DSI prices:

| Owners | AND batch | Native peer MB | Rounds | Whole-process CPU s | Wall s | Peak MB |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 1024 | 4.592 | 59 | 0.628 | 0.736 | 32.2 |
| 3 | 1024 | 13.776 | 59 | 2.342 | 2.566 | 53.0 |

Each row includes fresh binary authentication/triple preprocessing and checked ANDs.
CPU covers native arithmetic-session setup too; peer bytes exclude that setup and all
federation/R/DSI encoding. These single observations cannot price a fitted model.

The real two-owner 1,024-item, 3-bit edaBit generation fixture passes natively.
The cold two-owner truncation with real edaBits exceeded the DSLite time limit:
its partial traffic is a censor, not a completed or amortized truncation price.

## Steps D/E: actual 1,024-item requests

Each request pays for real MASCOT, Tinier and checked daBits at both mask widths.
A censored batch has no per-unit price; its partial bytes are not divided by 1,024.
The matched step-C arithmetic baseline at two owners is 39.541 MB/truncation
(152 bits, median 30.17 s, 94 rounds) and 38.428 MB/comparison (128 bits,
median 29.04 s, 310 rounds). Those are completed single-request prices.

| DSI batch | Status | Wall s/unit if complete | MB/unit if complete | Rounds/batch if complete |
| --- | --- | --- | --- | --- |
| compare, 2 owners, N=1024 | censored-time | unknown | unknown | unknown |
| truncpr, 2 owners, N=1024 | censored-time | unknown | unknown | unknown |
| compare, 2 owners, N=1024 | failed | unknown | unknown | unknown |
| compare, 2 owners, N=1024 | censored-time | unknown | unknown | unknown |
| compare, 2 owners, N=1024 | censored-time | unknown | unknown | unknown |

Native batches omit federation and DSI encoding; they cannot establish a DSI saving.

| Native batch | Status | CPUs | Field bits | Wall s/unit if complete | Peer MB/unit if complete | Rounds/batch if complete |
| --- | --- | --- | --- | --- | --- | --- |
| compare, 2 owners, N=1024 | censored-time | 1 | unknown | unknown | unknown | unknown |
| truncpr, 2 owners, N=1024 | censored-time | 1 | unknown | unknown | unknown | unknown |
| compare, 2 owners, N=1024 | completed | 1 | 128 | 0.6081 | 3.7533 | 42587 |
| compare, 2 owners, N=1024 | completed | 1 | 128 | 0.2928 | 3.7533 | 42587 |
| compare, 3 owners, N=1024 | censored-time | 1 | unknown | unknown | unknown | unknown |
| compare, 3 owners, N=1024 | censored-time | 1 | unknown | unknown | unknown | unknown |
| truncpr, 2 owners, N=1024 | censored-time | 1 | unknown | unknown | unknown | unknown |
| truncpr, 2 owners, N=1024 | completed | 1 | 152 | 0.4869 | 4.5406 | 17132 |
| truncpr, 3 owners, N=1024 | censored-time | 1 | unknown | unknown | unknown | unknown |
| compare, 3 owners, N=1024 | censored-time | 1 | unknown | unknown | unknown | unknown |
| compare, 3 owners, N=1024 | censored-time | 2 | unknown | unknown | unknown | unknown |
| compare, 3 owners, N=1024 | completed | 4 | 128 | 0.7056 | 21.8246 | 63610 |
| truncpr, 3 owners, N=1024 | completed | 4 | 152 | 0.8394 | 27.6852 | 42313 |

CPU, peak RSS, hashes, affinities and host contention remain in the JSON observations.
Native and DSI trials used recorded CPU allocations on a shared host. Their wall times
are not a controlled comparison with the earlier baseline. Measured two-owner f=40 profiles with at least 1,024 requests now select edaBits; other profiles retain arithmetic bits.

## Step F: native numerical-fit observations

These are complete numerical-stage prices only when the watchdog and the R
reference/certificate checks both finish. Real MASCOT rows include every engine
preprocessing operation except the expressly retained step-11 test dealer.
Dealer rows remain distinct. GEE independence polynomials need no engine product.
Production admission and entry remain absent. Completed GEE rows distinguish real
MASCOT guards from dealer guards; neither makes a production or n=100,000 price.
Native serialized chain plus peer bytes omit federation/DSI encoding.

| Trial | Status | CPUs | Native MB if complete | Native rounds if complete | Wall s | CPU s | Peak MB |
| --- | --- | --- | --- | --- | --- | --- | --- |
| native-f-cox-bounded-dealer-3-1 | completed | 1 | 12434.959 | 1979 | 278.00 | 261.14 | 1070.7 |
| native-f-cox-efron-dealer-2-1 | completed | 1 | 1065.973 | 8849 | 72.27 | 68.78 | 886.6 |
| native-f-cox-efron-dealer-2-2 | completed | 1 | 998.949 | 7153 | 98.16 | 88.36 | 490.8 |
| native-f-cox-efron-dealer-2-public-step | completed | 1 | 998.779 | 6193 | 83.75 | 78.94 | 525.0 |
| native-f-cox-efron-pairs-dealer-2-1 | completed | 1 | 1066.725 | 1797 | 60.49 | 57.49 | 458.3 |
| native-f-cox-efron-pairs-mascot-2-w2-1 | completed | 2 | 12636.934 | 75233 | 515.60 | 692.85 | 497.6 |
| native-f-cox-efron-small-dealer-2-1 | completed | 1 | 998.187 | 3209 | 59.48 | 57.38 | 482.4 |
| native-f-cox-efron-small-mascot-2-w2-1 | censored-time | 2 | unknown | unknown | 871.17 | 1204.40 | 483.3 |
| native-f-cox-exact-dealer-2-1 | failed | 1 | unknown | unknown | 170.37 | 162.81 | 558.4 |
| native-f-cox-exact-dealer-2-2 | completed | 1 | 1194.642 | 11749 | 199.36 | 165.75 | 605.1 |
| native-f-cox-exact-dealer-2-metric | completed | 1 | 864.372 | 3389 | 72.30 | 68.31 | 510.1 |
| native-f-cox-exact-dealer-2-public-step | completed | 1 | 864.384 | 3437 | 89.36 | 83.99 | 517.3 |
| native-f-cox-exact-dealer-2-wide | completed | 1 | 886.977 | 4861 | 85.09 | 80.54 | 539.8 |
| native-f-cox-exact-mascot-2-w2-1 | censored-time | 2 | unknown | unknown | 871.42 | 1196.68 | 475.7 |
| native-f-cox-exact-pairs-dealer-2-1 | completed | 1 | 1121.986 | 2007 | 110.18 | 98.68 | 460.9 |
| native-f-cox-exact-pairs-dealer-2-metric | completed | 1 | 927.291 | 1678 | 62.20 | 58.68 | 450.2 |
| native-f-cox-exact-pairs-mascot-2-w2-1 | completed | 2 | 30363.703 | 86894 | 695.76 | 980.95 | 494.7 |
| native-f-cox-exact-small-dealer-2-1 | completed | 1 | 733.518 | 2611 | 73.05 | 70.04 | 485.2 |
| native-f-cox-exact-small-mascot-2-w2-1 | censored-time | 2 | unknown | unknown | 871.11 | 1211.37 | 459.5 |
| native-f-cox-sized-dealer-2-1 | failed | 1 | unknown | unknown | 85.15 | 77.41 | 764.8 |
| native-f-cox-sized-dealer-2-2 | completed | 1 | 898.321 | 2022 | 85.41 | 78.55 | 436.5 |
| native-f-cox-sized-mascot-2-1 | censored-time | 1 | unknown | unknown | 871.82 | 809.28 | 443.0 |
| native-f-cox-startstop-dealer-2-1 | completed | 1 | 1178.066 | 3287 | 91.90 | 85.73 | 924.6 |
| native-f-cox-startstop-dealer-2-2 | completed | 1 | 967.220 | 2429 | 51.93 | 50.28 | 443.7 |
| native-f-cox-startstop-dealer-2-public-step | completed | 1 | 967.153 | 2049 | 85.59 | 80.31 | 427.4 |
| native-f-cox-startstop-mascot-2-w2-1 | completed | 2 | 20343.939 | 115303 | 762.92 | 1060.21 | 494.3 |
| native-f-cox-stratified-dealer-2-public-step | completed | 1 | 898.384 | 2288 | 64.42 | 60.81 | 443.1 |
| native-f-cox-stratified-mascot-2-1 | censored-time | 1 | unknown | unknown | 871.44 | 817.42 | 416.2 |
| native-f-cox-stratified-mascot-2-public-step-w1 | completed | 1 | 16042.196 | 101892 | 790.76 | 761.78 | 524.1 |
| native-f-cox-stratified-mascot-2-w2-1 | completed | 2 | 22312.448 | 129840 | 759.50 | 1091.50 | 519.6 |
| native-f-cox-tied-dealer-2-1 | failed | 1 | unknown | unknown | 0.65 | 0.24 | 48.6 |
| native-f-cox-tied-dealer-2-2 | failed | 1 | unknown | unknown | 42.14 | 19.18 | 409.0 |
| native-f-cox-tied-dealer-2-3 | completed | 1 | 958.214 | 2318 | 102.19 | 47.89 | 795.1 |
| native-f-cox-tied-dealer-2-public-step | completed | 1 | 898.259 | 1670 | 47.60 | 46.02 | 425.7 |
| native-f-cox-tied-dealer-3-1 | censored-memory | 1 | unknown | unknown | 186.83 | 1.66 | 2000.5 |
| native-f-cox-tied-dealer-3-public-step | completed | 1 | 12434.840 | 1755 | 282.83 | 269.45 | 1097.2 |
| native-f-cox-tied-mascot-2-1 | censored-time | 1 | unknown | unknown | 871.45 | 822.12 | 805.8 |
| native-f-cox-tied-mascot-2-public-step-w1 | completed | 1 | 11736.725 | 71314 | 596.48 | 571.94 | 473.5 |
| native-f-cox-tied-mascot-2-w2-1 | completed | 2 | 15174.313 | 86658 | 603.28 | 831.98 | 476.7 |
| native-f-cox-tied-pairs-dealer-3-w2-1 | completed | 2 | 14359.476 | 1131 | 293.24 | 297.43 | 1090.5 |
| native-f-cox-tied-pairs-mascot-3-w4-1 | completed | 4 | 31710.316 | 49671 | 564.84 | 1037.06 | 1131.1 |
| native-f-gee-binomial-2-1 | failed | 1 | unknown | unknown | 0.32 | 0.27 | 46.9 |
| native-f-gee-binomial-2-2 | completed | 1 | 1288.160 | 118 | 74.71 | 70.88 | 920.0 |
| native-f-gee-binomial-2-3 | failed | 1 | unknown | unknown | 12.70 | 11.70 | 276.0 |
| native-f-gee-binomial-2-4 | completed | 1 | 890.545 | 104 | 38.20 | 36.16 | 389.4 |
| native-f-gee-binomial-3-1 | cancelled-superseded | 1 | unknown | unknown | 213.73 | 196.66 | 1871.2 |
| native-f-gee-binomial-3-2 | failed | 1 | unknown | unknown | 88.24 | 82.49 | 683.4 |
| native-f-gee-binomial-3-3 | completed | 1 | 11103.025 | 117 | 284.67 | 265.45 | 1132.2 |
| native-f-gee-binomial-guard-2-1 | failed | 1 | unknown | unknown | 27.95 | 20.51 | 692.6 |
| native-f-gee-binomial-guard-2-2 | failed | 1 | unknown | unknown | 83.70 | 60.07 | 907.4 |
| native-f-gee-binomial-guard-2-3 | completed | 1 | 1026.133 | 7403 | 65.71 | 63.08 | 1033.3 |
| native-f-gee-binomial-guard-3-1 | cancelled-superseded | 1 | unknown | unknown | 37.93 | 36.49 | 1232.3 |
| native-f-gee-binomial-guard-3-2 | completed | 1 | 11640.880 | 7418 | 279.95 | 267.21 | 1825.6 |
| native-f-gee-binomial-mascot-2-1 | completed | 1 | 5908.239 | 13869 | 259.82 | 247.44 | 412.3 |
| native-f-gee-binomial-mascot-3-w2-1 | completed | 2 | 26291.303 | 19940 | 610.73 | 918.29 | 1205.0 |
| native-f-gee-poisson-2-1 | completed | 1 | 768.965 | 90 | 43.59 | 39.88 | 386.8 |
| native-f-gee-poisson-3-1 | completed | 1 | 9636.929 | 101 | 278.42 | 255.54 | 1120.3 |
| native-f-gee-poisson-guard-2-1 | completed | 1 | 879.229 | 7383 | 79.57 | 74.00 | 1070.0 |
| native-f-gee-poisson-guard-3-1 | completed | 1 | 10090.560 | 7398 | 209.72 | 202.75 | 1893.2 |
| native-f-gee-poisson-mascot-2-1 | completed | 1 | 5761.335 | 13849 | 247.82 | 231.21 | 416.1 |
| native-f-gee-poisson-mascot-3-w2-1 | completed | 2 | 24740.982 | 19920 | 477.50 | 746.68 | 1215.8 |

The ledger retains binary/harness/watchdog hashes, affinity, host contention,
certificate bounds and R discrepancies. Censored work never earns a unit price.
All 320 gate rows remain undecided. GEE now checks start-band coverage and
current weights before final output. The guard contracts fourth moments and tests
the largest k-1 leverages in its standalone fallback. The GEE public schedules
require the stronger aggregate predicate and omit unused fallback work. M stays
inside and only one bit exits per guard. Exact-tie trial status is retained above.

Instrumented reciprocal stages (nested within the inclusive results above):

| Backend | Owners | Fixture | Stage | Working MiB/owner | Change | Trials | DSI MB | Owner CPU s | Max owner-observed wall s | Binary hash / relay |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| MASCOT | 2 | cold | cold | 256 | 0 | 3 | 1064.8150 | 64.7007 | 272.5586 | 4c9c191eba / original |
| MASCOT | 2 | cold | cold | 256 | 0 | 3 | 1065.3225 | 88.3762 | 405.3479 | 4c9c191eba / payload-last |
| MASCOT | 2 | cold | cold | 256 | 0 | 3 | 1064.8574 | 65.6891 | 261.3028 | 4c9c191eba / single-literal |
| MASCOT | 2 | cold | cold | 256 | 0 | 1 | 842.6355 | 83.0737 | 321.8947 | b3ad9dfe5b / single-literal |
| MASCOT | 2 | warm | cold | 256 | 0 | 3 | 1065.3651 | 91.0898 | 379.8688 | 4c9c191eba / single-literal |
| MASCOT | 2 | warm | warm | 256 | 0 | 3 | 194.5294 | 18.5983 | 76.9815 | 4c9c191eba / single-literal |
| MASCOT | 3 | cold | cold | 256 | 0 | 1 | 2527.1255 | 216.4614 | 761.5135 | b3ad9dfe5b / single-literal |
| dealer | 2 | cold | cold | 256 | 0 | 3 | 0.0644 | 0.0459 | 0.6860 | 4c9c191eba / single-literal |
| dealer | 2 | warm | cold | 256 | 0 | 3 | 0.0641 | 0.0313 | 0.5004 | 4c9c191eba / single-literal |
| dealer | 2 | warm | cold | 256 | 1 | 3 | 0.0699 | 0.0714 | 0.6072 | 4c9c191eba / single-literal |
| dealer | 2 | warm | cold | 256 | 4 | 3 | 0.0699 | 0.0730 | 0.5657 | 4c9c191eba / single-literal |
| dealer | 2 | warm | warm | 256 | 0 | 3 | 0.0182 | 0.0116 | 0.1543 | 4c9c191eba / single-literal |
| dealer | 2 | warm | warm | 256 | 1 | 3 | 0.2186 | 0.1768 | 1.8728 | 4c9c191eba / single-literal |
| dealer | 2 | warm | warm | 256 | 4 | 3 | 0.3744 | 0.2578 | 3.0003 | 4c9c191eba / single-literal |
| dealer | 3 | cold | cold | 256 | 0 | 3 | 0.1505 | 0.0546 | 0.5499 | 4c9c191eba / single-literal |
| dealer | 3 | warm | cold | 256 | 0 | 3 | 0.1499 | 0.0585 | 0.5433 | 4c9c191eba / single-literal |
| dealer | 3 | warm | cold | 256 | 1 | 3 | 0.1658 | 0.1029 | 0.7036 | 4c9c191eba / single-literal |
| dealer | 3 | warm | cold | 256 | 4 | 3 | 0.1658 | 0.0794 | 0.5023 | 4c9c191eba / single-literal |
| dealer | 3 | warm | warm | 256 | 0 | 3 | 0.0424 | 0.0112 | 0.1404 | 4c9c191eba / single-literal |
| dealer | 3 | warm | warm | 256 | 1 | 3 | 0.5188 | 0.2739 | 2.3032 | 4c9c191eba / single-literal |
| dealer | 3 | warm | warm | 256 | 4 | 3 | 0.8887 | 0.3429 | 2.6762 | 4c9c191eba / single-literal |

Common input setup and the final echo/MAC/release remain separately recorded in
reciprocal_stage_records. Owner CPU omits client work. These nested stages must not
be added to their primitive totals or underlying preprocessing prices.

Products use x=-13,y=7; cold reciprocals use d=13/8 and four Goldschmidt steps.
Warm fixtures include that cold seed and the scheduled Newton steps. Change is the
log2 ratio of new/old denominators. Zero uses one step at f=40/field=256; nonzero
bands 1/4 use 11/19 steps at f=64/field=521. Signed truncation/comparison and
both reciprocal schedules are checked against exact functional references before pricing.
The historical baseline uses arithmetic PRandBit/PRandM. The measured two-owner batch profiles now default to edaBits.

The payload-last relay profile follows the merged model-call encoder: the opaque
literal ends the named-argument list, reducing strict parsing work. The original
profile and its prices remain separate. The single-literal profile mirrors the
later model envelope: an eight-digit header length, routing header and opaque
payload in one literal. Protocol messages and checks are identical in all profiles.

Component observations in engine_components retain usable-triple and input-mask
DSI bytes, owner CPU and idle-to-ready intervals where instrumented. Component CPU
does not include every R encoding operation, so no complete flattened CPU price is
inferred. Inclusive arithmetic-bit/reciprocal work is never billed again as triples.

Failures/censors are retained separately. Checkpoint bytes are partial observations,
not final totals or completed unit prices:

| Trial | Status | Wall s | Peak MB | Last checkpoint DSI MB |
| --- | --- | --- | --- | --- |
| bench-c-product-literal-2-64-1 | harness-failure | 14.60 | 390.0 | 39.130 |
| bench-c-truncpr-edabits-2-1-1 | censored-time | 854.79 | 537.4 | 2951.702 |
| bench-c2-compare-edabits-2-1-1 | censored-time | 852.86 | 484.9 | 1765.445 |
| bench-c2-compare-edabits-3-1-1 | censored-time | 853.59 | 663.8 | 1965.124 |
| bench-c2-truncpr-edabits-3-1-1 | censored-time | 852.75 | 667.3 | 1772.249 |
| bench-d-compare-edabits-2-1024-1 | censored-time | 852.22 | 470.6 | 1947.588 |
| bench-d-truncpr-edabits-2-1024-1 | censored-time | 853.06 | 491.2 | 3188.106 |
| bench-e-compare-edabits-2-1024-1 | failed | 0.34 | 45.0 | unavailable |
| bench-e-compare-edabits-2-1024-2 | censored-time | 855.82 | 492.0 | 1659.657 |
| bench-e-compare-edabits-2-1024-3 | censored-time | 855.16 | 491.1 | 4010.178 |
| bench-mascot-2-1024-1 | censored-memory | 43.65 | 2009.4 | unavailable |
| bench-mascot-2-64-1 | harness-failure | 32.37 | 241.9 | unavailable |
| bench-truncpr-dealer-2-1 | failed | 3.60 | 154.7 | unavailable |
| bench-truncpr-dealer-2-2 | failed | 3.09 | 154.3 | unavailable |
| bench-truncpr-dealer-2-3 | failed | 3.49 | 154.4 | unavailable |
| bench-truncpr-dealer-3-1 | failed | 3.50 | 162.8 | unavailable |
| bench-truncpr-dealer-3-2 | failed | 3.60 | 162.3 | unavailable |
| bench-v11-cold-mascot-3-1-w1-c0-rpayload-last-1 | censored-time | 855.32 | 850.4 | 2711.929 |
| bench-v11-cold-mascot-3-1-w1-c0-rsingle-literal-1 | censored-time | 851.91 | 821.3 | 3152.343 |
| bench-v11-product-dealer-2-1024-w1-c0-rsingle-literal-1 | harness-failure | 0.97 | 80.1 | unavailable |
| bench-v11-product-dealer-2-16384-w1-c0-rsingle-literal-1 | harness-failure | 0.87 | 79.9 | unavailable |
| bench-v11-product-dealer-3-1024-w1-c0-rsingle-literal-1 | harness-failure | 0.87 | 79.7 | unavailable |
| bench-v11-product-dealer-3-16384-w1-c0-rsingle-literal-1 | harness-failure | 0.86 | 79.9 | unavailable |
| bench-v11-product-mascot-2-16384-w1-c0-rsingle-literal-1 | censored-time | 853.99 | 766.8 | 4139.472 |
| bench-v11-product-mascot-3-16384-w1-c0-rsingle-literal-1 | censored-time | 854.60 | 1054.3 | 4084.028 |
| bench-v11-warm-mascot-2-1-w1-c1-rsingle-literal-1 | censored-time | 852.85 | 891.7 | 3243.037 |
| bench-v11-warm-mascot-3-1-w1-c0-rsingle-literal-1 | censored-time | 853.00 | 832.7 | 2040.287 |
| bench-v11-warm-mascot-3-1-w1-c1-rsingle-literal-1 | censored-time | 854.87 | 1269.0 | 3329.088 |
| bench-v12-cold-mascot-3-1-w1-c0-rsingle-literal-m512-1 | censored-time | 854.07 | 1399.0 | 2848.971 |
| bench-v5-cold-mascot-3-1 | harness-failure-after-completed-engine | 691.69 | 1617.8 | unavailable |

The first 1,024-item MASCOT batch exceeded the memory watchdog. Later binaries
tile generation before filling a one-use queue; the working reservation is not a
whole-runtime memory proof. The 256/512 MiB per-owner profiles use the same 2 GB
process-tree watchdog. The first three-owner cold reciprocal saved a validated
result before an R script-tail editing error; it is excluded from completed medians.
Four large dealer fixtures failed before online execution because their socket
paths exceeded the platform limit. Fresh fixtures use short process-local sockets.

## Native checked-OT measurements

These step-B medians predate the 192-row padding repair. They cannot price the current extension or a usable MPC primitive.

| Owners | Labels/pair | CPUs | Core us/label | Extension ms | Base OT ms | Raw bytes/label |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 1 | 1 | 580.500 | 1.160 | 54.425 | 160.0000 |
| 2 | 1 | 2 | 488.500 | 0.562 | 19.480 | 160.0000 |
| 2 | 64 | 1 | 8.117 | 1.039 | 34.585 | 16.5000 |
| 2 | 64 | 2 | 9.367 | 0.611 | 18.274 | 16.5000 |
| 2 | 1024 | 1 | 1.920 | 3.933 | 34.896 | 16.0312 |
| 2 | 1024 | 2 | 2.082 | 2.224 | 18.340 | 16.0312 |
| 2 | 16384 | 1 | 1.645 | 53.891 | 34.649 | 16.0020 |
| 2 | 16384 | 2 | 1.865 | 33.499 | 25.087 | 16.0020 |
| 3 | 1 | 1 | 608.667 | 3.650 | 183.637 | 160.0000 |
| 3 | 1 | 2 | 390.833 | 1.259 | 57.891 | 160.0000 |
| 3 | 64 | 1 | 6.891 | 2.645 | 137.048 | 16.5000 |
| 3 | 64 | 2 | 8.742 | 1.920 | 68.201 | 16.5000 |
| 3 | 1024 | 1 | 1.911 | 11.744 | 103.164 | 16.0312 |
| 3 | 1024 | 2 | 2.500 | 8.516 | 70.471 | 16.0312 |
| 3 | 16384 | 1 | 1.650 | 162.216 | 102.295 | 16.0020 |
| 3 | 16384 | 2 | 2.057 | 105.342 | 69.663 | 16.0020 |

All ordered pairs execute. Native bytes cover U/check only, excluding base-OT
framing, field correlations, federation envelopes and DSI requests/replies.

| Speed lever | Evidence / status |
| --- | --- |
| Batch 1/64/1,024/16,384 | Full native grid; DSI completed/censored points above, without extrapolating censored trials |
| Range-sized field | Complete public intermediate and mask bounds select the prime; measured product fixtures use 128 bits, truncation 152, comparison 128. No complete fit is assumed to fit 128 bits |
| Tinier / edaBits | Literal batch 1,024 at each width, with full checks. Completed native batches yield native amortized prices only. Strict DSI censors remain unpriced; edaBits are default only for completed two-owner native profiles |
| Working memory | Per-owner generation allowances remain separate from sampled whole-process RSS. The larger-budget experiment retains the same decimal 2 GB watchdog |
| Numerical product levels | Independent carry-tree/reciprocal products share a preprocessing batch, with sacrifice unchanged. The two-owner comparison baseline used 3,005 rounds; batched fixtures use 345. Binary hashes keep their prices separate |
| Opaque payload last | Relay profiles distinguish the merged strict-parser improvement from the original argument order; counts and checks are unchanged |
| Single-literal relay envelope | Separate profile for the later merged operation envelope; measured independently, without changing native messages |
| Process-tree CPUs 1/2/4 | DSI product observations above; each owner has one thread, so four CPUs permit client plus three owners to overlap. Native per-owner kernels remain capped at two |
| Base-seed reuse | First/reused native timings and MASCOT same-session COPE/ROT setup; never reused across sessions |
| Preprocess ahead | In-session triple prefill measured as idle-to-ready; later fetch consumes each item once; total bytes remain charged |
| Warm reciprocal / damping | Exact two/three-owner functional bounds; DSI rows distinguish zero change from bands 1/4 and identify dealer versus MASCOT preprocessing |
| Recorded time grouping | E=100/1,000/10,000 reductions and gate floors; complete protected-fit timing awaits entry |
| Free Cox first pass | The synthetic two-owner protected fit starts at beta zero with owner-supplied risk-count reciprocals; zero cold engine reciprocals. Test-dealer timings are not MASCOT fit prices |
| Silent OT/VOLE | No specified approved backend; unmeasured |
| CRT LowGear | Unpublished variant awaits reviewer specification; unimplemented |
| Dropped-bit truncation | Reviewer-specified variant unavailable; baseline authenticates the full mask |

## Remaining completion dependencies

Tinier, checked daBits and Escudero edaBits are implemented. Completed native
batches and all strict-DSLite observations are listed separately above.
Piece C passes synthetic GEE sandwich and Cox moment comparisons for two
and three owners; piece B exits satisfy the declared range condition.
The two-owner Breslow Cox fixtures compose MASCOT reciprocals, protected
means/logs and chain releases with whole-fit numerical certificates. Entry
retains the test dealer. GEE includes protected start and final guards.
Its scope is small unit-weight, zero-offset synthetic fixtures with ties and
strata. Production entry, general family and guard
composition, packed-scale cost and outside review remain completion dependencies.
No phase-5 real-data endpoint is registered. M stays inside the engine.

The installed cost helper is silent by default and retains the estimate attribute,
including cached fits. options(dsvert.cost.show=TRUE) displays a short summary;
options(dsvert.cost.only=TRUE) displays it and stops before model uploads. Full cold/reused estimates,
owner memory preflight and full-fit actual-versus-estimated accounting remain unknown.

## Step G scale calibration and family kernels

All n=100,000 gate decisions remain undecided. These observations cannot be extrapolated to that gate.
Conditional likelihood kernels are separate from fitted models. Incomplete runs have no price.
Native bytes exclude production admission/entry and DSI encoding. Dealer rows also exclude real engine preprocessing.
Only the GEE scale fit includes the protected influence guard. No new production family is admitted.

| Trial | Status | Scope / preprocessing | CPUs | Native GB | Wall s | CPU s | Peak MB |
| --- | --- | --- | --- | --- | --- | --- | --- |
| native-g-compare-three-onecore | censored-time | native-only / unpriced | 1 | unknown | 870.23 | 447.37 | 230.7 |
| native-g-cox-E100-2 | cancelled-superseded | native-only / unpriced | 1 | unknown | 293.19 | 131.00 | 308.9 |
| native-g-cox-E100-2-v2 | censored-time | native-only / unpriced | 1 | unknown | 877.14 | 461.62 | 1164.1 |
| native-g-edabit-profile | censored-time | native-only / unpriced | 1 | unknown | 871.14 | 274.46 | 172.9 |
| native-g-gee-binomial-200-2 | failed | native-only / unpriced | 1 | unknown | 24.07 | 3.43 | 183.5 |
| native-g-gee-binomial-200-2-v2 | failed | native-only / unpriced | 1 | unknown | 11.07 | 3.43 | 188.6 |
| native-g-gee-binomial-200-2-v3 | failed | native-only / unpriced | 1 | unknown | 11.64 | 3.24 | 189.2 |
| native-g-gee-binomial-200-2-v4 | cancelled-superseded | native-only / unpriced | 1 | unknown | 515.66 | 259.78 | 283.1 |
| native-g-gee-binomial-200-2-v5 | completed | native-numerical-fit / MASCOT | 1 | 8.479 | 650.69 | 506.46 | 488.0 |
| native-g-glmm-binomial-2 | cancelled-superseded | native-only / unpriced | 1 | unknown | 217.68 | 69.29 | 310.4 |
| native-g-glmm-binomial-2-final | completed | conditional-laplace-kernel / dealer | 1 | 0.014 | 37.37 | 34.72 | 408.8 |
| native-g-glmm-binomial-2-v2 | completed | conditional-laplace-kernel / dealer | 1 | 0.014 | 84.01 | 38.09 | 412.8 |
| native-g-glmm-binomial-3 | completed | conditional-laplace-kernel / dealer | 1 | 0.070 | 112.60 | 54.92 | 528.0 |
| native-g-glmm-binomial-3-final | completed | conditional-laplace-kernel / dealer | 1 | 0.070 | 52.93 | 49.44 | 535.4 |
| native-g-glmm-poisson-2 | completed | conditional-laplace-kernel / dealer | 1 | 0.013 | 62.70 | 29.85 | 383.8 |
| native-g-glmm-poisson-2-final | completed | conditional-laplace-kernel / dealer | 1 | 0.013 | 31.78 | 29.39 | 390.2 |
| native-g-glmm-poisson-3 | completed | conditional-laplace-kernel / dealer | 1 | 0.067 | 62.40 | 43.37 | 506.5 |
| native-g-glmm-poisson-3-final | completed | conditional-laplace-kernel / dealer | 1 | 0.067 | 45.92 | 42.72 | 512.6 |
| native-g-multinom3-2 | cancelled-superseded | native-only / unpriced | 1 | unknown | 419.72 | 112.03 | 806.0 |
| native-g-multinom3-2-direct | completed | native-numerical-fit / chain-only | 1 | 0.455 | 65.03 | 45.49 | 186.2 |
| native-g-multinom3-2-score | completed | native-numerical-fit / chain-only | 1 | 2.861 | 421.81 | 267.25 | 688.9 |
| native-g-multinom3-2-v2 | failed | native-only / unpriced | 1 | unknown | 651.09 | 331.99 | 687.9 |
| native-g-multinom3-3-direct | completed | native-numerical-fit / chain-only | 1 | 2.286 | 135.16 | 107.90 | 376.2 |
| native-g-multinom3-3-score | cancelled-superseded | native-only / unpriced | 1 | unknown | 326.90 | 254.87 | 902.8 |
| native-g-multinom4-2 | failed | native-only / unpriced | 1 | unknown | 38.54 | 31.01 | 165.4 |
| native-g-multinom4-2-tight | completed | native-numerical-fit / dealer | 1 | 0.120 | 61.40 | 32.52 | 168.2 |
| native-g-multinom4-3 | failed | native-only / unpriced | 1 | unknown | 114.82 | 70.74 | 365.4 |
| native-g-multinom4-3-tight | completed | native-numerical-fit / dealer | 1 | 1.106 | 77.23 | 64.21 | 364.0 |

## Step H full preprocessing and fitted-model evidence

All n=100,000 gate decisions remain undecided; no extrapolated price is substituted.
Only completed, checked trials receive a price. Native numerical fits exclude production admission/entry and DSI encoding.
Dealer and missing-guard exclusions remain explicit in the ledger. Entry retains the test dealer; piece A remains deferred.

| Trial | Status | Scope | Nice | Native GB | Wall s | CPU s | Peak MB |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| native-h-compare-softspoken-3-1024 | censored-time | diagnostic-only | 10 | unknown | 870.17 | 740.62 | 520.3 |
| native-h-cox-E100-softspoken-2 | censored-time | diagnostic-only | 10 | unknown | 871.70 | 788.54 | 1258.7 |
| native-h-cox-E100-softspoken-eda-2 | censored-time | diagnostic-only | 10 | unknown | 873.52 | 607.16 | 1589.6 |
| native-h-dabit-iknp-3-256 | completed | native-checked-preprocessing | 10 | 0.712 | 95.77 | 73.65 | 111.8 |
| native-h-dabit-softspoken-3-1024-b1024 | completed | native-checked-preprocessing | 10 | 0.895 | 85.34 | 69.49 | 172.5 |
| native-h-dabit-softspoken-3-1024-b256 | completed | native-checked-preprocessing | 10 | 2.229 | 232.10 | 173.73 | 167.3 |
| native-h-dabit-softspoken-3-256 | completed | native-checked-preprocessing | 10 | 0.558 | 47.40 | 42.01 | 156.8 |
| native-h-dabit-softspoken-batch-3-256 | completed | native-checked-preprocessing | 10 | 0.566 | 83.93 | 44.20 | 161.2 |
| native-h-glmm-binomial-2 | cancelled-superseded | diagnostic-only | 10 | unknown | 179.69 | 124.09 | 504.7 |
| native-h-glmm-fit192-binomial-2 | failed | diagnostic-only | 10 | unknown | 4.20 | 3.35 | 269.7 |
| native-h-glmm-fit9-binomial-2 | cancelled-superseded | diagnostic-only | 10 | unknown | 249.66 | 205.08 | 432.2 |
| native-h-glmm-scheduled-binomial-2 | failed | diagnostic-only | 10 | unknown | 498.04 | 323.35 | 496.4 |
| native-h-glmm-scheduled-poisson-2 | failed | diagnostic-only | 10 | unknown | 519.57 | 328.76 | 481.9 |
| native-h-glmm-series-binomial-2 | cancelled-superseded | diagnostic-only | 10 | unknown | 91.06 | 84.60 | 395.4 |
| native-h-glmm-wide-binomial-2 | failed | diagnostic-only | 10 | unknown | 106.00 | 100.61 | 391.4 |
| native-h-glmm-wide-poisson-2 | cancelled-superseded | diagnostic-only | 10 | unknown | 47.94 | 45.06 | 356.1 |
| native-h-laplace-binomial-2 | completed | native-numerical-fit | 10 | 0.027 | 334.83 | 297.51 | 522.9 |
| native-h-laplace-binomial-3 | completed | native-numerical-fit | 10 | 0.093 | 539.81 | 454.65 | 538.6 |
| native-h-laplace-poisson-2 | cancelled-superseded | diagnostic-only | 10 | unknown | 590.55 | 207.58 | 433.0 |
| native-h-laplace-poisson-2-nice0 | completed | native-numerical-fit | 0 | 0.024 | 379.14 | 299.02 | 457.2 |
| native-h-laplace-poisson-3 | completed | native-numerical-fit | 10 | 0.083 | 399.62 | 349.22 | 520.6 |
| native-h-multicov-2 | completed | native-numerical-fit | 10 | 0.960 | 150.68 | 90.98 | 204.1 |
| native-h-multicov-3 | cancelled-superseded | diagnostic-only | 10 | unknown | 518.44 | 87.13 | 445.8 |
| native-h-multicov-3-nice0 | completed | native-numerical-fit | 0 | 4.571 | 300.25 | 232.73 | 442.4 |
| native-h-multicov-local-3 | completed | native-numerical-fit | 10 | 2.286 | 456.74 | 117.53 | 371.1 |
| native-h-pql-2 | completed | native-numerical-fit | 10 | 0.004 | 9.65 | 9.22 | 124.1 |
| native-h-pql-3 | completed | native-numerical-fit | 10 | 0.023 | 13.36 | 12.87 | 175.0 |
| native-h-triple-iknp-2-256 | completed | native-checked-preprocessing | 10 | 0.015 | 2.68 | 1.74 | 50.3 |
| native-h-triple-softspoken-2-256 | completed | native-checked-preprocessing | 10 | 0.012 | 1.21 | 1.03 | 55.5 |

## Step I pure-Go batching and remaining-family evidence

All n=100,000 gate decisions remain undecided. No scale extrapolation is used.
Resident continuation prices require the final R comparison and complete certificate; partial segments have no fit price.
Active segment wall/CPU are summed, peak RSS is the maximum, and cumulative native bytes/rounds are charged once.
Entry remains a test dealer where stated; piece A remains deferred. No endpoint is registered.

Family evidence is limited to paired signed-covariate unequal-group PQL, balanced complete Gaussian crossings,
intercept-only private-cohort multinomial, and signed binomial random slopes. It does not complete their general designs.
The first, second and fourth use independently refined R references; raw package discrepancies are retained.

The n=1,000 Cox fixture uses 72 fractional bits selected from its public moment-row bound.
The failed 64-bit fit remains unpriced. Dealer prices exclude real preprocessing; every price retains its other exclusions in the ledger.

The first 72-bit MASCOT trial stopped at its final-log edaBit memory reservation and remains unpriced.
The compiler now sizes that reservation from the public circuit; the process-tree limit remains 2 GB.

| Trial | Status | Scope | Backend | Native GB | Active wall s | CPU s | Peak MB |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| native-i-cox-eventscale-check-3 | completed | native-numerical-fit | dealer/arithmetic/iknp | 11.533 | 220.85 | 211.36 | 1054.4 |
| native-i-cox-local-check-3 | completed | native-numerical-fit | dealer/arithmetic/iknp | 11.533 | 313.25 | 296.58 | 1063.1 |
| native-i-crossed-144-2 | completed | native-numerical-fit | chain-only | 0.032 | 12.27 | 5.47 | 277.6 |
| native-i-crossed-144-3 | completed | native-numerical-fit | chain-only | 0.166 | 12.00 | 11.29 | 340.1 |
| native-i-crossed-2 | failed | diagnostic-only | — | unknown | 4.54 | 2.74 | 272.2 |
| native-i-crossed-2-v2 | cancelled-superseded | diagnostic-only | — | unknown | 5.80 | 3.23 | 273.4 |
| native-i-crossed-3 | cancelled-superseded | diagnostic-only | — | unknown | 15.94 | 7.40 | 340.8 |
| native-i-dabit-direct-3-1024 | completed | native-checked-preprocessing | iknp | 2.848 | 184.78 | 171.55 | 121.8 |
| native-i-dabit-pool-2-1024 | completed | native-checked-preprocessing | iknp | 0.319 | 78.20 | 21.67 | 63.4 |
| native-i-dabit-pool-3-1024 | failed | diagnostic-only | — | unknown | 0.01 | 0.00 | 0.0 |
| native-i-dabit-pool-3-1024-v2 | completed | native-checked-preprocessing | iknp | 1.148 | 104.23 | 97.77 | 125.7 |
| native-i-multinom-private-2 | completed | native-numerical-fit | dealer | 0.004 | 14.08 | 6.18 | 127.4 |
| native-i-multinom-private-3 | completed | native-numerical-fit | dealer | 0.021 | 10.18 | 9.16 | 165.6 |
| native-i-pql-general-2 | failed | diagnostic-only | — | unknown | 8.86 | 8.12 | 161.2 |
| native-i-pql-general-2-v2 | failed | diagnostic-only | — | unknown | 8.75 | 7.63 | 166.1 |
| native-i-pql-general-2-v3 | failed | diagnostic-only | — | unknown | 9.09 | 7.64 | 171.5 |
| native-i-pql-general-2-v4 | failed | diagnostic-only | — | unknown | 122.72 | 116.65 | 205.4 |
| native-i-pql-refined-2 | completed | native-numerical-fit | dealer | 0.024 | 112.48 | 106.33 | 200.5 |
| native-i-pql-refined-3 | completed | native-numerical-fit | dealer | 0.253 | 184.25 | 172.91 | 272.1 |
| native-i-slope-2 | failed | diagnostic-only | — | unknown | 179.79 | 169.62 | 447.7 |
| native-i-slope-2-v2 | completed | native-numerical-fit | dealer | 0.052 | 733.78 | 619.38 | 625.9 |
| native-i-slope-box-2 | cancelled-superseded | diagnostic-only | — | unknown | 110.42 | 90.39 | 383.3 |
| native-i-slope-box-2-v2 | completed | native-numerical-fit | dealer | 0.037 | 531.73 | 463.72 | 549.1 |
| native-i-slope-box-3 | completed | native-numerical-fit | dealer | 0.122 | 612.28 | 579.67 | 644.0 |
| native-i-cox-E100-2 | cancelled-superseded | diagnostic-only | — | unknown | 2724.06 | 2620.95 | 1711.2 |
| native-i-cox-E100-72-dealer-2 | completed | native-numerical-fit | dealer/arithmetic/iknp | 2.757 | 529.38 | 512.82 | 1180.4 |
| native-i-cox-E100-72-eda-2 | failed | diagnostic-only | — | unknown | 1733.88 | 1695.33 | 1475.2 |
| native-i-cox-E100-72-local-dealer-2 | completed | native-numerical-fit | dealer/arithmetic/iknp | 2.757 | 176.83 | 170.93 | 1173.5 |
| native-i-cox-E100-72-memory-eda-2 | completed | native-numerical-fit | MASCOT/edabits/softspoken-k2-libote | 103.799 | 3957.13 | 3679.92 | 1520.8 |
| native-i-cox-E100-dealer-2 | failed | diagnostic-only | — | unknown | 1320.49 | 1062.83 | 1157.7 |
| native-i-cox-E100-eda-2 | cancelled-superseded | diagnostic-only | — | unknown | 2734.66 | 2549.78 | 1966.3 |
| native-i-cox-E100-events-eda-2 | cancelled-superseded | diagnostic-only | — | unknown | 476.25 | 355.84 | 1374.7 |
| native-i-cox-segment-smoke | completed | native-numerical-fit | dealer/arithmetic/softspoken-k2-libote | 1.036 | 59.19 | 46.33 | 407.2 |
| native-i-cox-stream-smoke | completed | native-numerical-fit | dealer/arithmetic/softspoken-k2-libote | 1.036 | 65.03 | 53.83 | 398.5 |

## Step J general-design state

Step J remains partial. No endpoint is registered and no production accepted case changes.
Entry keeps the test dealer; piece A remains deferred. All 320 workload decisions remain undecided.
These small numerical checks do not price or extrapolate an n=100,000 fit.

| Family | Two and three owners |
| --- | --- |
| GLMM | partial: general Gaussian fixed designs, correlated slopes, unbalanced and incomplete crossings; nonlinear generalisation pending |
| PQL | restricted step-I paired signed design only; arbitrary designs pending |
| Multinomial | private intercept fixture and separate covariate fixtures; combined private guard/covariates for three/four classes pending |
| Cox | restricted two-column certified fixtures; arbitrary covariates and integrated guard pending |
| Nonlinear GEE | independence fixture only; exchangeable, public-structure AR1 and unstructured fits pending |

Gaussian references independently refine lmer's own REML deviance. Raw discrepancies remain in the ledger.
Certificates enclose interior stationary fits; variance boundaries, small-cell protected fitting and the integrated guard remain pending.

| Trial | Status | Native MB | Rounds | Wall s | CPU s | Peak MB |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| j-crossed-2 | completed | 128.630 | 274 | 116.63 | 113.82 | 265.8 |
| j-crossed-3 | completed | 678.895 | 365 | 362.15 | 120.72 | 302.7 |
| j-refuse-2 | completed | — | — | 4.06 | 1.21 | 230.7 |
| j-refuse-3 | completed | — | — | 3.95 | 1.19 | 241.4 |
| j-slope-2 | cancelled-superseded | — | — | 43.29 | 42.14 | 263.3 |
| j-slope-2-final | completed | 148.366 | 316 | 294.26 | 157.54 | 270.0 |
| j-slope-2-v2 | cancelled-superseded | — | — | 78.89 | 76.88 | 263.4 |
| j-slope-2-v3 | cancelled-superseded | — | — | 209.48 | 203.82 | 274.2 |
| j-slope-2-v4 | completed | 148.366 | 316 | 166.07 | 161.79 | 278.0 |
| j-slope-3 | completed | 783.125 | 421 | 213.31 | 167.00 | 306.7 |
| j-unbalanced-2 | completed | 128.631 | 274 | 356.85 | 115.32 | 264.7 |
| j-unbalanced-3 | completed | 678.895 | 365 | 258.20 | 122.53 | 472.2 |

## Step K nonlinear general-design state

This is the step-K snapshot; the current outer-fit state is recorded in step L below.

Step K remains partial. Everything remains unregistered and tests-only; entry retains the test dealer and piece A remains deferred.
No production accepted case changes. All 320 workload decisions remain undecided.
Conditional kernels have no fit price and cannot establish a full GLMM, PQL or correlated GEE fit.
Small-case coverage: conditional working 12/12; conditional gee 12/12; guarded multinomial 4/4; guarded cox 2/2.

| Family | State |
| --- | --- |
| GLMM | all 12 conditional binomial/Poisson working-design cases complete; outer Laplace fitting and conditional-mode certificates pending |
| PQL | all 12 conditional binomial/Poisson working-design cases complete; estimated covariance, finite PQL sequence and whole-fit certificate pending |
| Multinomial | small private-cohort covariate fits with per-iterate person guard, three/four classes and both rosters complete |
| Cox | small general-covariate fits with the specified per-iterate weighted-row guard complete for both rosters; production admission and further tie/entry cases pending |
| Nonlinear GEE | all 12 public-structure conditional GEE cases complete; fitted correlation and whole-fit certificate pending |

| Trial | Evidence | Status | Native MB | Rounds | Wall s | CPU s | Peak MB |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| k-cox-2 | diagnostic-only | failed | — | — | 6.19 | 5.88 | 325.7 |
| k-cox-2-v2 | native-numerical-fit | completed | 85.170 | 2316 | 428.96 | 408.42 | 340.7 |
| k-cox-3 | native-numerical-fit | completed | 685.542 | 2322 | 69.15 | 65.60 | 776.5 |
| k-cox-guard-2 | native-numerical-fit | completed | 288.092 | 43302 | 144.04 | 138.31 | 1286.4 |
| k-cox-guard-3 | native-numerical-fit | completed | 1420.856 | 43314 | 240.11 | 229.65 | 1677.3 |
| k-gee-binomial-ar1-2 | native-conditional-kernel | completed | 25.971 | 15387 | 125.67 | 121.11 | 566.0 |
| k-gee-binomial-ar1-3 | native-conditional-kernel | completed | 157.745 | 15388 | 230.13 | 206.78 | 882.5 |
| k-gee-binomial-exchangeable-2 | native-conditional-kernel | completed | 25.971 | 15387 | 126.98 | 122.27 | 568.6 |
| k-gee-binomial-exchangeable-3 | native-conditional-kernel | completed | 157.745 | 15388 | 240.59 | 211.21 | 881.5 |
| k-gee-binomial-unstructured-2 | native-conditional-kernel | completed | 25.971 | 15387 | 124.44 | 120.15 | 567.4 |
| k-gee-binomial-unstructured-3 | native-conditional-kernel | completed | 157.745 | 15388 | 194.43 | 183.33 | 885.2 |
| k-gee-poisson-ar1-2 | native-conditional-kernel | completed | 23.686 | 12505 | 97.78 | 94.47 | 451.1 |
| k-gee-poisson-ar1-3 | native-conditional-kernel | completed | 150.891 | 12506 | 139.95 | 134.71 | 794.3 |
| k-gee-poisson-exchangeable-2 | native-conditional-kernel | completed | 23.686 | 12505 | 133.11 | 124.79 | 453.8 |
| k-gee-poisson-exchangeable-3 | native-conditional-kernel | completed | 150.891 | 12506 | 143.24 | 132.85 | 766.1 |
| k-gee-poisson-unstructured-2 | native-conditional-kernel | completed | 23.686 | 12505 | 135.90 | 130.47 | 440.7 |
| k-gee-poisson-unstructured-3 | native-conditional-kernel | completed | 150.891 | 12506 | 145.39 | 139.73 | 789.0 |
| k-multi-3-2 | diagnostic-only | cancelled-superseded | — | — | 39.63 | 38.75 | 854.0 |
| k-multi-3-2-v2 | diagnostic-only | cancelled-superseded | — | — | 578.68 | 560.64 | 1485.1 |
| k-multi-3-2-v3 | diagnostic-only | failed | — | — | 870.44 | 840.58 | 1513.3 |
| k-multi-3-2-v4 | native-numerical-fit | completed | 156.146 | 63881 | 241.12 | 231.47 | 1213.7 |
| k-multi-3-3-v4 | native-numerical-fit | completed | 639.831 | 63886 | 356.62 | 341.19 | 1546.4 |
| k-multi-4-2 | diagnostic-only | cancelled-superseded | — | — | 211.45 | 201.83 | 638.2 |
| k-multi-4-2-v2 | diagnostic-only | failed | — | — | 870.52 | 830.94 | 1292.2 |
| k-multi-4-2-v4 | native-numerical-fit | completed | 209.998 | 120582 | 653.50 | 621.25 | 1529.0 |
| k-multi-4-3-v4 | diagnostic-only | cancelled-superseded | — | — | 215.08 | 207.62 | 1100.4 |
| k-multi-4-3-v5 | native-numerical-fit | completed | 699.056 | 101617 | 559.05 | 538.22 | 1544.1 |
| k-multi-rare-2 | functional-refusal | completed | — | — | 38.32 | 36.75 | 537.5 |
| k-multi-rare-3 | functional-refusal | completed | — | — | 51.02 | 49.38 | 752.3 |
| k-working-binomial-crossed-2 | native-conditional-kernel | completed | 24.890 | 37805 | 189.87 | 182.61 | 1040.1 |
| k-working-binomial-crossed-3 | native-conditional-kernel | completed | 79.907 | 37806 | 276.50 | 265.13 | 1348.6 |
| k-working-binomial-incomplete-2 | native-conditional-kernel | completed | 22.932 | 34637 | 248.20 | 235.56 | 977.9 |
| k-working-binomial-incomplete-3 | native-conditional-kernel | completed | 74.032 | 34638 | 261.48 | 250.88 | 1215.3 |
| k-working-binomial-slope-2 | diagnostic-only | failed | — | — | 0.31 | 0.21 | 141.7 |
| k-working-binomial-slope-2-v2 | diagnostic-only | failed | — | — | 4.33 | 4.17 | 273.9 |
| k-working-binomial-slope-2-v3 | diagnostic-only | failed | — | — | 381.19 | 372.06 | 982.1 |
| k-working-binomial-slope-2-v4 | native-conditional-kernel | completed | 60.715 | 34022 | 747.79 | 722.73 | 1504.8 |
| k-working-binomial-slope-3-v5 | native-conditional-kernel | completed | 97.599 | 47195 | 366.13 | 350.54 | 1523.2 |
| k-working-poisson-crossed-2 | native-conditional-kernel | completed | 16.785 | 35032 | 149.30 | 143.87 | 870.6 |
| k-working-poisson-crossed-3 | native-conditional-kernel | completed | 55.590 | 35033 | 229.83 | 218.96 | 1087.3 |
| k-working-poisson-incomplete-2 | native-conditional-kernel | completed | 15.583 | 32278 | 214.60 | 200.07 | 819.7 |
| k-working-poisson-incomplete-3 | native-conditional-kernel | completed | 51.986 | 32279 | 249.58 | 230.10 | 1021.0 |
| k-working-poisson-slope-2 | native-conditional-kernel | completed | 20.941 | 44421 | 184.09 | 177.77 | 1103.5 |
| k-working-poisson-slope-3 | diagnostic-only | cancelled-superseded | — | — | 107.18 | 102.90 | 669.5 |
| k-working-poisson-slope-3-v2 | native-conditional-kernel | completed | 118.675 | 24958 | 632.06 | 610.96 | 1302.9 |

## Step L outer nonlinear fit state

All additions remain unregistered and tests-only. Entry keeps the test dealer; piece A remains deferred.
No production accepted case changes. All 320 workload decisions remain undecided.
Conditional convergence work has no full-fit price. Only a passing complete certificate and independent R comparison count.
GLMM uses refined glmer deviance; PQL uses the independently refined glmmPQL/nlme ML sequence. Unrefined discrepancies remain in the ledger.

| Family | State |
| --- | --- |
| GLMM | 8/8 small certified R comparisons complete; both rosters complete in the recorded numerical scope |
| PQL | 8/8 small certified R comparisons complete; both rosters complete in the recorded numerical scope |
| Nonlinear GEE | 12/12 small certified R comparisons complete; both rosters complete in the recorded numerical scope |

| Trial | Evidence | Status | Native MB | Rounds | Wall s | CPU s | Peak MB |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| l-gee-binomial-ar1-2-v9 | native-numerical-fit | completed | 142.914 | 77280 | 760.97 | 729.13 | 944.8 |
| l-gee-binomial-ar1-3-v16 | diagnostic-only | failed | — | — | 870.77 | 843.71 | 1393.6 |
| l-gee-binomial-ar1-3-v25 | diagnostic-only | failed | — | — | 871.13 | 842.61 | 1394.6 |
| l-gee-binomial-ar1-3-v32 | native-numerical-fit | completed | 889.660 | 69804 | 868.64 | 836.06 | 1390.5 |
| l-gee-binomial-ar1-3-v9 | diagnostic-only | failed | — | — | 870.89 | 840.62 | 1390.9 |
| l-gee-binomial-exchangeable-2-v1 | diagnostic-only | failed | — | — | 100.99 | 98.09 | 518.2 |
| l-gee-binomial-exchangeable-2-v3 | native-numerical-fit | completed | 159.071 | 97272 | 683.13 | 666.56 | 1147.4 |
| l-gee-binomial-exchangeable-3-v5 | native-numerical-fit | completed | 907.799 | 77310 | 809.54 | 789.14 | 1395.0 |
| l-gee-binomial-unstructured-2-v14 | native-numerical-fit | completed | 144.695 | 79462 | 638.09 | 618.32 | 981.9 |
| l-gee-binomial-unstructured-3-v35 | diagnostic-only | failed | — | — | 870.85 | 842.08 | 1393.7 |
| l-gee-binomial-unstructured-3-v39 | native-numerical-fit | completed | 886.370 | 55864 | 675.11 | 654.32 | 1393.6 |
| l-gee-poisson-ar1-2-v46 | native-numerical-fit | completed | 112.290 | 28934 | 307.79 | 288.86 | 584.4 |
| l-gee-poisson-ar1-3-v48 | native-numerical-fit | completed | 815.869 | 28940 | 358.43 | 345.87 | 1367.6 |
| l-gee-poisson-exchangeable-2-v44 | native-numerical-fit | completed | 112.255 | 28914 | 238.55 | 231.20 | 592.6 |
| l-gee-poisson-exchangeable-3-v45 | native-numerical-fit | completed | 815.764 | 28920 | 379.21 | 365.49 | 1340.7 |
| l-gee-poisson-unstructured-2-v50 | native-numerical-fit | completed | 115.648 | 30760 | 251.99 | 244.44 | 626.5 |
| l-gee-poisson-unstructured-3-v50 | native-numerical-fit | completed | 825.943 | 30766 | 404.44 | 391.33 | 1355.9 |
| l-glmm-binomial-crossed-2-v45 | native-numerical-fit | completed | 122.550 | 67323 | 583.13 | 553.82 | 847.2 |
| l-glmm-binomial-crossed-3-v50 | native-numerical-fit | completed | 358.187 | 59843 | 694.69 | 674.27 | 854.8 |
| l-glmm-binomial-slope-2-v23 | diagnostic-only | cancelled-superseded | — | — | 545.13 | 518.01 | 608.1 |
| l-glmm-binomial-slope-2-v27 | diagnostic-only | cancelled-superseded | — | — | 677.17 | 575.58 | 681.5 |
| l-glmm-binomial-slope-2-v32 | diagnostic-only | failed | — | — | 870.41 | 823.77 | 963.3 |
| l-glmm-binomial-slope-2-v35 | native-numerical-fit | completed | 140.605 | 87797 | 747.26 | 721.42 | 920.7 |
| l-glmm-binomial-slope-3-v39 | diagnostic-only | failed | — | — | 870.32 | 842.11 | 951.9 |
| l-glmm-binomial-slope-3-v47 | native-numerical-fit | completed | 356.668 | 60372 | 725.72 | 701.19 | 986.5 |
| l-glmm-poisson-crossed-2-v51 | native-numerical-fit | completed | 126.004 | 55933 | 439.51 | 422.95 | 741.9 |
| l-glmm-poisson-crossed-3-v51 | native-numerical-fit | completed | 383.247 | 55934 | 593.54 | 576.02 | 855.4 |
| l-glmm-poisson-slope-2-v50 | native-numerical-fit | completed | 110.566 | 48578 | 476.69 | 455.28 | 724.3 |
| l-glmm-poisson-slope-3-v51 | native-numerical-fit | completed | 336.933 | 48579 | 558.35 | 541.70 | 822.5 |
| l-modes-binomial-slope-2-v11 | diagnostic-only | cancelled-superseded | — | — | 155.46 | 147.07 | 334.4 |
| l-modes-binomial-slope-2-v12 | native-conditional-mode | completed | — | — | 217.04 | 203.13 | 333.7 |
| l-modes-binomial-slope-2-v4 | diagnostic-only | failed | — | — | 12.59 | 12.25 | 179.2 |
| l-modes-binomial-slope-2-v7 | diagnostic-only | cancelled-superseded | — | — | 271.77 | 77.24 | 277.0 |
| l-modes-binomial-slope-2-v9 | diagnostic-only | failed | — | — | 18.59 | 18.00 | 211.2 |
| l-pql-binomial-crossed-2-v50 | native-numerical-fit | completed | 51.132 | 24067 | 370.48 | 356.67 | 296.5 |
| l-pql-binomial-crossed-3-v51 | native-numerical-fit | completed | 158.642 | 24076 | 477.82 | 464.00 | 341.0 |
| l-pql-binomial-slope-2-v22 | diagnostic-only | failed | — | — | 361.78 | 349.50 | 288.8 |
| l-pql-binomial-slope-2-v25 | diagnostic-only | failed | — | — | 3.25 | 3.01 | 149.6 |
| l-pql-binomial-slope-2-v27 | diagnostic-only | failed | — | — | 502.99 | 484.53 | 332.7 |
| l-pql-binomial-slope-2-v32 | diagnostic-only | failed | — | — | 870.36 | 837.16 | 412.9 |
| l-pql-binomial-slope-2-v35 | native-numerical-fit | completed | 83.721 | 31775 | 664.21 | 641.08 | 385.4 |
| l-pql-binomial-slope-3-v39 | diagnostic-only | failed | — | — | 870.33 | 844.23 | 446.7 |
| l-pql-binomial-slope-3-v48 | native-numerical-fit | completed | 203.697 | 22805 | 508.12 | 491.32 | 395.1 |
| l-pql-poisson-crossed-2-v53 | diagnostic-only | failed | — | — | 478.59 | 464.21 | 342.2 |
| l-pql-poisson-crossed-2-v54 | native-numerical-fit | completed | 90.329 | 33297 | 544.93 | 528.20 | 361.1 |
| l-pql-poisson-crossed-3-v53 | diagnostic-only | failed | — | — | 667.57 | 648.33 | 405.1 |
| l-pql-poisson-crossed-3-v54 | native-numerical-fit | completed | 276.224 | 33298 | 764.65 | 743.17 | 433.9 |
| l-pql-poisson-slope-2-v44 | diagnostic-only | failed | — | — | 880.35 | 841.14 | 425.4 |
| l-pql-poisson-slope-2-v50 | native-numerical-fit | completed | 106.036 | 31230 | 563.86 | 545.84 | 412.0 |
| l-pql-poisson-slope-3-v50 | native-numerical-fit | completed | 323.361 | 31243 | 832.49 | 801.07 | 476.6 |

## Step O protected influence guard (historical)

Superseded by Step P below; this paragraph and its table preserve the Step O snapshot.

Two-owner draft-3 H3-H6 runs in a tests-only native fixture. The three-owner
truncation component is separate; three-owner layer two is refused, and folding
into the two-party circuit is removed. No production endpoint or accepted case
changes. Outside review is still required. The requested 12,600-design protected
suite is incomplete (21/12,600 designs, 42 decisions, no disagreements in that
sample); the server's `p5-o-results.json` records completed coverage
and never substitutes Step N's numerical study for encrypted execution.

| Shape (two owners, ten whitened columns each) | Native payload GB | Both relay legs GB | Scheduled rounds | Component seconds | Peak RSS GB |
| --- | ---: | ---: | ---: | ---: | ---: |
| n=10,000, p=20 | 1.4881 | 2.9762 | 173 | 79.59 | 1.579 |
| n=11,361, p=20 | 1.4993 | 2.9986 | 173 | 82.11 | 1.723 |

These include keys, actual ciphertext serialization, 40 shared Newton steps,
reused uploads, masks, flooding, the entrywise certificate and half-gates/checked
OT. They exclude transport envelopes and platform calls; local preparation is
separately measured. The maximum is this materialized circuit's allocation
preflight, not a physical or protocol maximum. The n=100,000 count model is
5.968 GB native / 11.936 GB relayed, not an executed price. It does not confirm
the design's 2-3 GB estimate. G8's uncondensed masked row-product returns remain a cost
limitation. Current implementation details and conservative readings are in
server `p5-o.md`; complete workload decisions remain pending.


## Step P protected joint guard

Draft-3 arithmetic now composes with draft-4 GMW for three owners in the test
executable. All three shares remain; there is no fold, and each evaluated band
opens only its root bit. Two-owner half-gates stream in chunks. Masked Gram
replies are condensed, ciphertext polynomials use the existing exact compact
codec, and constant H4 factors use Lattigo scalar multiplication. Nothing is
registered or released; outside review and the existing production gates remain.
All 320 fitted-workload decisions remain undecided: these are guard prices.

Complete native runs at n=100,000, p=20, rho=1 use final column splits 10+10 and
7+7+6. GB are decimal; time and RSS cover the application process tree on one core.

| Owners | Native GB | Both relay legs GB | Scheduled rounds | Wall s | CPU s | Peak RSS GB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 2.880767 | 5.761534 | 173 | 130.86 | 126.55 | 1.620718 |
| 3 | 6.699246 | 13.398493 | 1772 | 369.40 | 359.63 | 1.611010 |

Payload includes keys, encrypted arithmetic, share messages, masks/floods,
certificate, circuits and checked OTs, including initial labels and nonce
recipients. Both relay legs exclude transport envelopes. R input preparation is
separately recorded. Rounds describe the public dependency schedule; this is
not a deployed network-latency result. Shared-host contention is retained in
the resource evidence. Both commands meet 2 GB and 15 minutes. Separately run
R preparation, including local QR and the numerical observer, adds 7.20 s and
3.62 s respectively; stage sums are 138.06 s and 373.01 s without queue delays.

The fixed stratified sample is complete: all seven Step M families at every
n=300/1,000/10,000 and raw p=5/10/20 cell, original replicate 1, both rosters
and rho=1/4. All 252 decisions across 126 designs equal Step N. Every design
executes encrypted arithmetic; 200 circuit root bits are opened. There are
186 passes, 52 layer-one refusals and 14 layer-two refusals. All nine named
fixtures per roster also match at both bands. No full-grid refusal rate is
inferred from this sample.

The final sample, fixtures, sample preparation and watchdogs use 2.82 CPU hours.
Including superseded attempts, the total is 3.23 CPU hours (13.5 minutes above the
nominal three-hour target). The server's `p5-p-results.json` records complete
coverage, source/binary/input fingerprints, compiler metadata, resource limits
and superseded attempts. Earlier completed strata retain their source snapshots;
the final prices include buffered OS reads for the unchanged flood sampler.

The full native guard regression suite, signed cross-arithmetic checks, tagged
vet, ordinary build and production isolation checks pass. Two complete native
guards with opposite expected decisions overlap on one core for each roster;
that validation uses 150.74 seconds and 201 MB peak RSS. `p5-p.md` describes the
implementation and conservative J8/K1 allowance. Outside review remains required.


## Step Q share-layer foundation — incomplete

No fitted-workload decision changes. S1-S6 arithmetic is available only in the
opt-in native fixture, reusing the guard's masks, flooding, exact codec and
S3/J3 cuts. Public field budgets and exact-rational error charges accompany
slot products, owner-local factors and condensed total exits. GEE and any-K
multinomial **supplied-parameter total kernels** are implemented; fitted
optimizers, complete certificates, final guard integration and full-scale fit
prices are unfinished. Nothing is registered or released.

Eighteen small pooled-equation comparisons pass for two and three owners,
including a factor design without intercept, private omitted visits,
exchangeable unequal clusters, supplied AR1/unstructured correlation and
multinomial K=2,4,5. Maximum observed discrepancy is 8.53e-14. These are not
geeglm/nnet fit comparisons and do not meet that outstanding acceptance gate.
The native domain/refusal tests and unchanged guard regression pass. Private
cluster/pattern routes stay in the engine. Fitted AR1 correlation also stays
there: A3's lag-one total is not substituted for the all-lag geeglm equation.
The current guard's H8 covers weights through the public band's rho and
excludes exact per-person weighted leverage; Q does not invent a replacement.

Measured **single-product components**, including keys/input entry and total
opening (decimal native MB / native elapsed seconds):

| Slots | Two owners: MB / s | Three owners: MB / s |
| --- | ---: | ---: |
| 1,000 | 8.964 / 0.331 | 32.410 / 0.529 |
| 10,000 | 15.281 / 0.590 | 53.434 / 1.352 |
| 100,000 | 84.681 / 3.583 | 283.349 / 9.655 |

The six-price process completes in 16.143 wall / 15.701 CPU seconds with
0.380 GB peak RSS, one core. Product/cut-only traffic at 100k is 76.735/260.763
MB; both relay legs would double native bytes, without envelopes. There is
no completed n=100k,p=20 fitted-model price, so the design's 2-8 GB GEE and 10-15 GB
multinomial forecasts remain unverified. These components cannot open a fit gate.

Server `p5-q.md` and `p5-q-results.json` describe scope, source/binary/input
fingerprints, corrected and superseded observations, resource evidence and
remaining work. Section 1.7's five outside-review items remain pending: lone
server behavior, flooding at scale, Newton boxes, correlation-total releases,
and public correlation/scale iterates. No accepted case is widened; Cox awaits
the requested later part.


## Step Q2 whole share-layer fits — tests only

No production route or fitted-workload decision changes. The opt-in fixture
now fits multinomial and Gaussian, binomial and Poisson GEE using score-only
optimization, final information once, whole-model precision planning and
whole-fit numerical certificates. Immutable ciphertext uploads are reused
within a session; bounded continuations create fresh cryptographic sessions
and count their restart work. Public solver state and exact R source snapshots
are bound to the case and executable fingerprints.

Fitted AR1 uses one total per lag, summed over all clusters, and solves
geeglm's all-lag equation. The six small AR1 fits (three families, both rosters)
pass geeglm coefficient, robust-SE, scale and correlation comparisons at 1e-8.
This supersedes Q's lag-one restriction for this tests-only route. Private
cluster and visit-pattern requests retain their engine route.

Protected class/cohort admission opens one conjunction bit and no counts.
Both rosters pass nine named admission fixtures, including class counts four
and five and eligibility removed by another owner, plus all nine existing H8
designs. Numerical fixtures cover iteration caps, continuation mismatch,
predictor bands, singular information and failed root contraction. Two
concurrent numerical fits per roster reach their distinct analytic roots.

The exact H8 guard runs on the same complete public frame before fit totals.
G6 reuses its bit only after every iterate and the final coefficient enclosure
are checked against the declared band and rho coverage. No replacement for
exact per-person weighted leverage is implemented. G15's fixed-effects-design
scope remains explicit; the guarded whole-fit fixture does not admit private
eligibility through a guard prepared on a different cohort.

Server `p5-q2.md` and `p5-q2-results.json` distinguish completed whole fits and
complete prices from failed, partial and superseded observations. New
multinomial comparisons use VGAM; earlier successful snapshots retain nnet.
All five Part 1 section 1.7 outside-review items remain pending. These functional
and numerical checks supply no security assessment and widen no accepted case.

<!-- Q2 measured prices -->

42 whole fits are complete with their numerical certificates and direct
R comparisons. The largest observed coefficient/SE/moment difference is
2.67e-09.
All completed fits evaluate information once and have zero slot openings.
The small GEE grid covers all three families and all four correlations for
both rosters. An additional n=300 unstructured Gaussian fixture retains the
unchanged conservative spectral-enclosure refusal.

The completed p=20 price grid has 9/12 entries. GEE prices use Gaussian
exchangeable clusters of size five; multinomial uses four categories without
an intercept. These are representative price workloads, not prices for every
GEE family/correlation. Decimal native GB exclude transport envelopes; complete
GB and rounds include protected admission and H8. Both relay legs double GB.
Wall time sums bounded commands, including reference R and restart work;
pauses between continuations are excluded. CPU time is actual process-tree
CPU, and RSS is the sampled process-tree peak. Each command uses one CPU,
low priority and a 2 GB watchdog on a shared host.

| Model | n | Owners | Model GB | Complete GB | Wall / CPU s | Peak GB | Rounds |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GEE | 1,000 | 2 | 16.567 | 17.369 | 835 / 793 | 0.662 | 5,043 |
| GEE | 1,000 | 3 | 45.493 | 47.815 | 1567 / 1504 | 0.327 | 11,289 |
| GEE | 10,000 | 2 | 17.609 | 18.591 | 998 / 958 | 0.835 | 4,608 |
| GEE | 10,000 | 3 | 47.904 | 50.604 | 2389 / 2183 | 0.772 | 10,529 |
| GEE | 100,000 | 2 | 128.998 | 131.883 | 11927 / 11157 | 1.666 | 7,799 |
| Multinomial | 1,000 | 2 | 14.040 | 14.850 | 894 / 861 | 0.772 | 5,781 |
| Multinomial | 1,000 | 3 | 39.256 | 41.599 | 2411 / 1857 | 0.365 | 12,897 |
| Multinomial | 10,000 | 2 | 23.203 | 24.201 | 2096 / 1713 | 0.846 | 4,724 |
| Multinomial | 10,000 | 3 | 64.121 | 66.865 | 6820 / 5073 | 0.652 | 11,012 |

Frozen source and executable revisions are retained for each observation.
The n=1,000 Gaussian runs precede the faster public optimizer; the earlier
two-owner multinomial price precedes terminating-score reuse. Large later
fits use exact integer codec/Taylor arithmetic and bounded Gaussian matrix
or multinomial coefficient blocks. Interrupted
and superseded observations are retained separately, with unavailable failed
payloads identified. They are never substituted for complete prices.

The remaining complete price points are running.

`batch-gaussian-2-100000-20-4-exchangeable` uses 128.998 model GB, 16.12 times the design's forecast upper bound; 28 score passes versus the forecast's 6, with 40 final matrix chunks. Repeated session setup and recomputation are included.

Cox share route remains tests-only and incomplete; see [server p5-cox.md](../../../dsVert/inst/docs/p5-cox.md) for scenarios, prices, and pending S3 review.

## Unit A live continuation

The tests-only runner in `tests/p5-unit-run.py` advances one bounded R
command while `tests/p5-unit-native.py` retains the native fit in memory.
Resume validates input, executable, controller and process identity. Lost
sessions refuse without replaying completed work. Lifecycle checks are in
`tests/test-p5-unit-native.py`; completed-fit evidence is collected by
`tests/p5-unit-evidence.py`. No endpoint is registered by this work.
For large Cox fixtures the runner gives Go a 900 MiB heap budget and runs
native checkpoints between R preparation and final comparison phases. R
exits before native work begins; the same native process resumes from its
checkpoint using the verified input archive. Both the 2 GB process-tree
limit and 1.8 GB native limit remain. The controller records the heap budget.

All eight Unit A p=20 prices are now complete, superseding the earlier
partial-price status for those requested points. Each passes the 1e-8
whole-fit certificate and R comparison, with one information evaluation and
observed native exit. Large two-owner GEE uses 10.043 native GB versus
131.883 GB in Q2. Large Cox Breslow uses 58.225 GB, 26,495 rounds and
8,457 CPU seconds; its old step-B checkpoint is not a complete baseline.
The full table and measurement scope are in
[server p5-unit-a.md](../../../dsVert/inst/docs/p5-unit-a.md). The small
54-case validation grid is still in progress; this remains tests-only,
unregistered, and subject to the recorded outside review.
