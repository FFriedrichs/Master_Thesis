# Phase 5.2 · Structured forward model pilot

**Master's Thesis B2 · 10 December 2026**

**Recommendation: no-go for replacing Ridge or the established Random Forest baselines with this neural architecture.** The network passed the prespecified checks and modestly improved the average forward sensor fit. At eight clean S4 points it increased both health errors relative to J2, and the Flow MAE increased for all six held-out engines. Its offset-aware variants did not deliver a consistent health advantage over the existing methods under drift.

## 1. Model and experimental controls

The conditional network takes the four DS05 operating inputs altitude, Mach, TRA and T2. Two shared 16-unit tanh layers feed a 14-output residual baseline and a 28-output head reshaped to a 14×2 health-response matrix. The model predicts $a_\phi(W)+B_\phi(W)z$ in standardized sensor units, where $z$ is the two-dimensional health vector centered and scaled on the training fold. The baseline head is the residual estimate at the training health mean. This anchor need not represent the physically undegraded state. The model contains 1,066 trainable parameters. It uses float64 NumPy, fixed Adam settings, 60 epochs, batches of 16 full flights, fixed seed 52 and kernel L2 regularization of $10^{-4}$. There is one architecture, one training setting and no held-engine model selection. Standardizing residuals assigns equal average loss weight to each normalized channel. Each training flight has 64 rows.

The six original outer LOEO folds use the same 390 Development flights, 65 per engine. Eight-point evaluation uses the exact archived S4 measurement indices. The 64-point budget includes the same full candidate sets. The Healthy Reference uses the archived cross-fit and early-training KNN procedure. Each of the 30 inner validations omits the outer engine and one additional engine. There are 15 unique inner training populations and six outer ones. Health coordinates are **DS05 simulator modifiers**. Prior pyCycle map factors are on a distinct scale.

The exact observation mean applies the gain to absolute core speed outside the neural network. If $b$ is the flight-persistent relative gain and $s^{ref}$ is the fixed healthy reference, the added residual term is $b e_c e_c^T[s^{ref}+f(W,\theta)]$. The same Phase 5.1 box bounds, exact gain profiler, search interval and fold-local offset penalty are used for Ridge and neural sensitivity comparisons. The outer inverse uses the same archived shrunk Ridge error covariance for both forward architectures. This controls a change in the inverse weighting. The gate uses separate inner-training scale and covariance for each of the 30 inner comparisons. Every estimated normalization, reference, response, health bound and operating-regime threshold is determined from its intended training population.

Stressed observations repeat the existing six paired scenarios at 0.05%, 0.10%, 0.25% and 0.50% relative Nc offset SD, plus one clean scenario. The additive change in raw speed is simulated once for all methods. Inverse fitting and fallback see only the disturbed residuals, operating inputs, trained objects and historical predictions. The true added offset enters the scoring stage after predictions and switch decisions are recorded. The held health labels are used in forward scoring to isolate forward-model error and later for health evaluation. The official DS05 test engines were left untouched.

## 2. Prespecified gate and forward accuracy

The network had to pass every outer training population at eight and 64 points. The inner-engine procedure requires absolute numerical check error ≤ $10^{-7}$, rank two of the projected health design in at least 99% of flights, at least 80% stable unprojected health directions, and inner standardized sensor-RMSE no more than 105% of Ridge. A flight is stable if both derivative columns have cosine ≥ 0.70 and relative norm difference ≤ 0.75 after removing the inner engine. The refitted child predicts the held engine, with W, health and residual scales and the diagnostic Ridge covariance fitted only on its four training engines. The derivative comparison evaluates both parent and child at the same operating conditions. Inner point selection recomputes the Healthy Reference coverage from the smaller training group. The outer S4 archive is used for the outer test only. The thresholds were frozen before training and retained when the gate implementation was tightened to use inner-fold scoring scales.

**12 of 12 checks passed.** The smallest stable fraction was 80.6% for the outer fold omitting Engine 5 at 64 points. The inner sensor-RMSE ratio to Ridge ranged from 0.901 to 0.993. The smallest projected full-rank fraction was 100%. The largest numerical check error was $2.24\times10^{-8}$. The projection still changed the response stability substantially. At eight points, the network's pooled inner stable fraction was 93.5% before projecting out the gain and 81.4% afterward. At 64 points these were 90.4% and 72.9%. For Ridge they were 97.8% and 91.9% at eight, and 97.0% and 86.8% at 64. Projected stability is reported diagnostically. The gate used projected rank and unprojected stability as separate criteria.

| Clean forward score, outer engine macro | Ridge · 8 | Neural · 8 | Ridge · 64 | Neural · 64 |
|---|---:|---:|---:|---:|
| Channel-standardized sensor RMSE | 0.460 | 0.451 | 0.774 | 0.756 |
| Covariance-whitened sensor RMSE | 0.257 | 0.286 | 0.432 | 0.458 |
| Standardized Nc RMSE | 0.372 | 0.383 | 0.674 | 0.660 |

At eight points, the channel-standardized forward fit improved for Engines 3, 4 and 6 and deteriorated for Engines 1, 2 and 5. The severe-flow group improved from 1.222 to 0.892 in pooled standardized forward RMSE. The low-altitude, low-TRA regime improved from 0.390 to 0.363. High altitude with low TRA contains one clean flight and the observed forward RMSE rose from 0.554 to 0.597 there. The regime thresholds are medians of flight medians from each training population. This rare cell provides no basis for a regime-wide claim.

Across all clean and stressed scenarios, the average outer standardized forward RMSE was smaller for the network at both budgets. Its average whitened RMSE was higher in every one of those comparisons. The stressed forward diagnostic compares the fixed zero-gain response, conditioned on the true health of the held flight, to the disturbed observation. It is not a health or offset forecast. The weighted and unweighted scores measure different errors because the inverse emphasizes specific sensor directions.

## 3. Inverse health prediction

Values are engine-macro MAE in percentage points on the DS05 modifier scale. Each stressed value aggregates six paired seed results per held engine, then averages engines equally. The full tables retain all six engines, both budgets, MAE, RMSE, signed bias, boundary rates and operating-point groups.

| Offset SD · eight measurements | J2 Eff / Flow | Neural zero gain Eff / Flow | Neural free gain Eff / Flow | Neural regularized gain Eff / Flow | R Eff / Flow | R without Nc Eff / Flow |
|---:|---:|---:|---:|---:|---:|---:|
| 0% | 0.028 / 0.062 | 0.034 / 0.077 | 0.090 / 0.499 | 0.037 / 0.105 | 0.047 / 0.135 | 0.077 / 0.373 |
| 0.05% | 0.044 / 0.163 | 0.048 / 0.165 | 0.090 / 0.499 | 0.047 / 0.181 | 0.050 / 0.148 | 0.077 / 0.373 |
| 0.10% | 0.070 / 0.278 | 0.072 / 0.275 | 0.090 / 0.499 | 0.065 / 0.278 | 0.055 / 0.181 | 0.077 / 0.373 |
| 0.25% | 0.146 / 0.597 | 0.148 / 0.589 | 0.090 / 0.499 | 0.116 / 0.549 | 0.072 / 0.286 | 0.077 / 0.373 |
| 0.50% | 0.261 / 1.084 | 0.264 / 1.068 | 0.090 / 0.499 | 0.190 / 0.955 | 0.089 / 0.418 | 0.077 / 0.373 |

At 64 points without added gain, J2 reaches 0.028/0.061 pp and the neural zero-gain estimate 0.033/0.082 pp. At 64 points and 0.5%, neural regularization improves on the analogous Ridge inverse (0.143/0.808 pp versus 0.151/0.883 pp). Both have higher Flow MAE than either direct forest. At eight clean points, the neural zero-gain Flow RMSE and bias are 0.138 and +0.015 pp compared with 0.111 and +0.023 pp for J2. The smaller mean bias thus coexists with a larger absolute error. At eight points and 0.5%, the free neural gain inverse has Flow RMSE 0.819 pp and bias −0.020 pp, versus 0.821 and +0.064 pp for the analogous Ridge gain inverse. The best Flow MAE still belongs to R without Nc.

| Engine · eight clean S4 points | Efficiency MAE · J2 → neural zero | Flow MAE · J2 → neural zero |
|---:|---:|---:|
| 1 | 0.0208 → 0.0243 | 0.0423 → 0.0572 |
| 2 | 0.0285 → 0.0305 | 0.0589 → 0.0600 |
| 3 | 0.0250 → 0.0305 | 0.0506 → 0.0605 |
| 4 | 0.0241 → 0.0275 | 0.0373 → 0.0529 |
| 5 | 0.0294 → 0.0567 | 0.0762 → 0.1017 |
| 6 | 0.0426 → 0.0340 | 0.1096 → 0.1296 |

On the ten clean severe Flow cases (true Flow ≤ −0.04), J2 has pooled Flow-MAE 0.447 pp and neural zero gain 0.591 pp, despite the improved forward fit in that group. The free-gain neural estimate reaches 3.869 pp. In the clean low-altitude, high-TRA group (160 flights), Flow-MAE rises from 0.044 to 0.075 pp. The 93 high-altitude, high-TRA flights form a limited positive regime, with Flow-MAE 0.107 → 0.099 pp. At eight clean points, 11.0% of the neural zero-gain solutions are at a health bound, compared with 10.0% for J2. Free neural gain reduces saturation to 34.1% versus free Ridge gain at 62.1%, while aggregate Flow error remains close to 0.50 pp for both. Boundary rates therefore do not establish improved separation.

At eight clean points, the per-flight change in sensor fit has Spearman correlation −0.087 with the paired change in Flow absolute error, and −0.047 for Efficiency. Both errors improve together on 24.4% and 27.2% of flights, respectively. These are descriptive associations on the matched flights. The better forward fit does not translate into better health recovery in this pilot.

### Distinguishing the two health modifiers

Among 689 archived W-supported Flow contrasts evaluated with clean eight-point flight estimates, J2 recovers 689 directions, neural zero gain 686 and neural free gain 407. The corresponding Flow contrast MAEs are 0.142, 0.187 and 1.555 pp. The Efficiency anchor error also increases from 0.052 pp with J2 to 0.071 pp with the zero-gain network. Among 355 Efficiency contrasts, both J2 and the zero-gain network recover all directions. The Flow anchor error increases from 0.110 to 0.176 pp. In the 26 difficult Flow pairs, both zero-gain methods recover all directions. The neural Flow contrast error there is 0.101 pp versus 0.121 pp for J2, a limited positive result. The free-gain network recovers five of those directions. Some archived pairs share flights, so these counts do not represent independent replication. Historical measurement-row contrasts for the unchanged baselines remain in a separate table.

### Gain estimation and inference-time fallback

At 0.5% offset SD and eight points, the free neural fit has gain MAE 0.107 percentage points and correlation 0.931 with the added gain. Free Ridge obtains 0.108 pp and 0.932. Regularized neural gain obtains 0.292 pp and 0.863. At 0.1%, free neural gain's correlation is 0.443. With clean inputs its median absolute gain estimate is 0.055%, revealing sensitivity to reference and model discrepancies even under zero added gain. Good recovery of the larger injected gain does not imply good health recovery.

The fixed, exploratory fallback sends the flight to R without Nc when the free **Ridge** gain estimate exceeds 0.2% in magnitude or is nonfinite. It uses the same inference-time signal for both zero-gain primaries and never reads the injected gain. At eight points it switches 15.4% of clean flights and 69.7% at the strongest disturbance. For the neural primary it reduces the Flow-MAE at 0.5% from 1.068 to 0.426 pp, while increasing clean MAE from 0.077 to 0.254 pp. The J2 fallback behaves similarly. It also switches all ten clean severe Flow cases to the no-Nc forest, raising their Flow-MAE to 3.949 pp. Always using R without Nc is more accurate in the strongest disturbance by overall Flow MAE. The fixed screen is therefore not recommended as a general decision rule.

## 4. Decision and reproducibility

**No-go for further development of this specific structured model as a replacement estimator.** A compact W-dependent response can improve average sensor fit, and the network preserved the difficult clean-direction result. Those gains were outweighed by higher clean inverse error, a poorer covariance-whitened forward fit, weaker sensitivity stability after deleting an engine and continued Flow losses with uncalibrated Nc. Keep J2 as the clean calibrated reference and both forests as robustness controls. Independent core-speed calibration or genuinely informative measurements would address the weak direction more directly than increasing network size. The results describe local model behaviour and out-of-engine errors on six simulated engines. They do not prove global or structural identifiability.

The checks matched 780 measurement selections and audited 30 inner splits. They reproduced 2,400 archived metric entries and verified all 39,000 fallback decisions. The alternative bounded optimizer agreed with 48 exact neural profiles in 24 checks to within $3.76\times10^{-11}$ in objective value. All 195,000 estimates were finite. The scripts, version pins, configurations and figures are described in [AUSFUEHRUNG.md](AUSFUEHRUNG.md).
