# Mathematical framework for separating HPC efficiency and flow degradation

## Scope and observation model

We estimate a common efficiency–flow modifier pair from the sensor residuals of one flight. The analysis uses the nine archived pyCycle operating points and the fixed DS05 sample of 390 Development flights. The thermodynamic response comes from controlled map-factor changes. The DS05 response comes from fold-local Ridge regression on observational trajectories. The studies use different health coordinates and provide no calibration between them.

At measurement point $i$, let $W_i=(\mathrm{alt},\mathrm{Mach},\mathrm{TRA},T2)$ for DS05 and let $\theta=(\theta_\eta,\theta_f)^T$. The two DS05 values are dimensionless Simulator Health Modifiers. A change of 0.01 is one percentage point on this modifier scale. For pyCycle, $W_i$ denotes the archived altitude, Mach, temperature deviation and commanded T4 context. The analogous health coordinates are absolute HPC map multipliers around $(1,1)$. Native temperature, pressure, core speed and fuel flow use °R, psia, rpm and lbm/s where applicable. DS05 altitude is in ft, Mach is dimensionless, and TRA is the throttle resolver angle in degrees. The healthy reference is a fixed, training-only KNN estimate for DS05 and the simulated undegraded state at the same operating point for pyCycle.

Write $f_i(\theta)$ for the residual mean in native sensor units and $s_i^{\mathrm{ref}}$ for the reference. If $e_c$ selects Nc and $b$ is a dimensionless multiplicative gain error constant through the flight, the **exact** residual equation is

$$
r_i^{\mathrm{obs}}
= f_i(\theta)+b\,e_c e_c^T[s_i^{\mathrm{ref}}+f_i(\theta)] + \epsilon_i .
$$

An unknown $b=0.001$ adds 0.1% of the absolute core speed to that measurement. In the numerical stress experiment, the perturbation engine multiplies archived raw speed by $1+b$. The inference routine receives only the disturbed residual and the reference reconstructed independently from training. The added gain is persistent across points in one flight and varies across flights within the simulated scenario. The working covariance is fixed. If a gain also multiplies a real sensor's pre-gain stochastic error, the conditional covariance can change with $b$.

Set $z=D_\theta^{-1}(\theta-\theta_0)$ and $\beta=b/0.001$. Subtract the model mean at $\theta_0$. The DS05 anchor and scale are the training mean and component standard deviations. The pyCycle anchor is nominal, the health scale is 0.01 per factor and each sensor change is divided by its nominal value. The local health columns $H_i$ are the derivatives multiplied by $D_\theta$. The offset column is $g_i=0.001e_c e_c^T[s_i^{\mathrm{ref}}+f_i(\theta_0)]$. For affine $f_i$ the omitted first-order interaction is exactly $\beta D_i z$, with $D_i=0.001e_c e_c^T H_i$. The exact DS05 inverse uses this term explicitly.

## Information and diagnostic combinations

Stack the points and use Cholesky whitening for a positive-definite working covariance $\Sigma$. Denote the whitened health matrix by $A$, offset column by $u$, and centered observation by $x$. With known offset, local linear separation requires rank two for $A$. With a nonzero unknown nuisance column, it requires rank three for $[A,u]$. This is equivalent to rank two for $PA$, where $P=I-u(u^Tu)^{-1}u^T$. Without Nc, $u=0$ and $P=I$. The gain is then unobservable in that sensor subset.

| Quantity | Working-model expression | Interpretation |
|---|---|---|
| Known-offset health information | $A^TA$ | Contribution of the chosen observations before offset ambiguity |
| Free-offset health information | $A^TPA$ | Schur complement after profiling the offset |
| Information loss | $A^T(I-P)A$ | Positive semidefinite, rank at most one |
| Directional fraction lost along $v$ | $\cos^2(\angle(Av,u))$ | Loss depends on alignment with the offset |
| Unconstrained local uncertainty | $D_\theta(A^TPA)^{-1}D_\theta$ | Sampling covariance under the fixed linear Gaussian error model |
| Minimum-variance free-offset indicators | $C=(A^TPA)^{-1}A^TP$ | Estimate $Cx$ with intended response 1, cross-target response 0 and offset response 0 |
| Approximate offset rejection | $Q_\lambda=I-uu^T/(u^Tu+\lambda)$ | Shrink the offset toward zero, retaining part of its ambiguous information |
| Conditional sampling covariance with shrinkage | $D_\theta C_\lambda C_\lambda^TD_\theta$ | The separate deterministic bias is $D_\theta C_\lambda u\beta$ |

For a Gaussian mean model with parameter-independent covariance, the extended information is Fisher information. With a working covariance or misspecified conditional mean it is a weighted local geometry. Sensor and reference errors within a flight may be correlated. The uncertainty quantities here describe assumed local errors and should not be used as confidence intervals for real-engine predictions.

The two diagnostic weights also follow directly by minimizing $c^T\Sigma c$ subject to unit response in the target direction and zero response in the other health and offset directions. The solution is the health part of generalized least squares. The equivalence requires the same whitening and a fixed affine model with an unconstrained health solution. The DS05 box-projected estimate is piecewise affine in the observations. The exact mean depends bilinearly on $z$ and $\beta$, so its estimator generally differs from a fixed linear indicator.

Local rank characterizes infinitesimal separation. Practical separation also requires adequate weak-direction signal, sufficient operating-point coverage, model stability and realistic covariance. Global identifiability requires injectivity over a declared operating and parameter domain. Parameter boxes, shrinkage and target-angle penalties can change the estimate without adding any measurement information.

## Literature and possible contribution

Residual-based health estimation and sensor selection are established in gas-path analysis. Urban develops condition monitoring based on sensor-to-health relationships. Simon and Rinehart evaluate sensor selection for aircraft-engine performance estimation and fault diagnostics. Projecting out a nuisance is also the weighted form of partitioned regression. [Urban, 1973](https://doi.org/10.2514/3.60240) · [Simon and Rinehart, 2016](https://doi.org/10.1115/1.4032339) · [Frisch and Waugh, 1933](https://doi.org/10.2307/1907330)

The empirical contribution to investigate is a paired, fold-local demonstration of how much independent health information remains after allowing an unknown relative Nc offset, and when multiple operating points recover some of it. Equal measurement budgets, archived nonlinear cases and explicit comparisons of rank, weak-direction information, estimation error and reference transfer help separate mechanism from apparent prediction gains. A broader literature review and independent validation are needed before asserting novelty.

## Proposal for Phase 5.2

Retain the Ridge forward model and both R baselines as comparators. A bounded candidate network has two small shared layers on normalized $W$ and two heads for the residual reference $a_\phi(W)$ and the $14\times2$ conditional response $B_\phi(W)$:

$$
\hat r_i=a_\phi(W_i)+B_\phi(W_i)\theta .
$$

Use training-fold normalization and constrain the inverse step so it sees one $\theta$ per flight. Add the exact multiplicative Nc term outside the network. The network predicts how sensitivities change with operating condition. Its health derivative is analytically $B_\phi(W)$, which can be compared with Ridge and the archived evidence. A narrow pilot could use two 16-unit hidden layers and avoid architecture search until the basic comparison is established.

Use a training-fold weighted forward loss, grouping by engine and weighting flights equally. Candidate regularizers include a weak, training-calibrated penalty on sharp changes of $B_\phi$ over locally covered $W$, and weak shrinkage toward the Ridge derivative in sparse regions. Both are empirical stabilizers and should be studied by ablation. The fixed shared-offset structure and within-flight health constancy follow the measurement model and verified simulator sample. pyCycle sign or monotonicity patterns are hypotheses for DS05 and should remain diagnostics unless independently supported. Strong decorrelation or orthogonality penalties would rotate or distort a response without creating sensor information.

Evaluate forward errors, inner-engine stability, health recovery and forecast reliability separately. A supervised inverse loss may be added after the forward response is checked and should keep the same outer LOEO boundary. Absolute Nc side information, calibration records or explicit uncertainty bounds would be preferable to inferring its offset from weak health contrasts alone. If these aids are absent, compare a predeclared confidence-based fallback to the no-Nc Random Forest using only inference-time quantities. The simulated offset level serves as an evaluation label. A more complex hybrid architecture is justified only if it improves the locked baselines across both clean and stressed regimes on independent validation.

The complete derivation, including the conditional information of an added sensor block and the exact profiled objective, is available in [MATHEMATICAL_DERIVATIONS.tex](MATHEMATICAL_DERIVATIONS.tex).
