# Master Thesis B2 · HPC Degradation Estimation

This repository records the experiments behind a master's thesis on estimating high-pressure compressor efficiency and flow-capacity degradation under varying flight conditions. The data-driven experiments use the N-CMAPSS DS05 development split. The pyCycle studies use a separate thermodynamic reference model. The official DS05 test engines remain reserved.

- [Research context and verified findings](PROJECT_CONTEXT.md)
- [Mathematical formula catalog and sources](MATHEMATICAL_FORMULA_CATALOG.md)
- [Project workflow and validation rules](AGENTS.md)
- [Original exploratory Colab notebook, with outputs cleared](notebooks/DS05.ipynb)

## Experiments

| Study | Code, reports and results |
| --- | --- |
| Early/late operating-point matching | [Matching audit](work/audit_ds05.py) and [sensor screening](work/screen) |
| Baselines and physics features | [Baseline evaluation](work/b2_evaluation), [physics features](work/b2_physics) and [feature ablation](work/b2_grid) |
| Healthy Reference | [Evaluation](work/b2_healthy), [method audit](work/b2_healthy_audit/METHODEN_AUDIT_DS05.md) and [robustness report](work/b2_healthy_robustness/ERGEBNISBERICHT_DS05_ROBUSTHEIT.md) |
| Empirical identifiability | [Cross-target analysis](work/b2_identifiability/IDENTIFIZIERBARKEIT_CROSSTARGET_BERICHT.md) |
| Thermodynamic feasibility and inverse estimation | [pyCycle setup](work/b2_physics_feasibility/FEASIBILITY_REPORT.md), [operating points](work/b2_operating_identifiability/OPERATING_IDENTIFIABILITY_REPORT.md), [noise](work/b2_noise_identifiability/NOISE_IDENTIFIABILITY_REPORT.md) and [nonlinear inversion](work/b2_nonlinear_inverse/NONLINEAR_INVERSE_REPORT.md) |
| DS05 transfer and joint inverse pilot | [Phase 4](work/b2_ds05_multipoint_transfer/DS05_MULTIPOINT_TRANSFER_REPORT.md), [Phase 4.1](work/b2_failure_mechanisms/FAILURE_MECHANISMS_REPORT.md) and [Phase 4.2](work/b2_joint_inverse_pilot/JOINT_INVERSE_PILOT_REPORT.md) |
| Mathematical identifiability and persistent sensor gain | [Phase 5.1 framework](work/b2_mathematical_framework/MATHEMATICAL_FRAMEWORK.md), [sensor decoupling](work/b2_mathematical_framework/SENSOR_DECOUPLING_REPORT.md) and [offset-aware inverse results](work/b2_mathematical_framework/OFFSET_AWARE_INVERSE_REPORT.md) |
| Structured forward-model pilot | [Phase 5.2 report](work/b2_structured_forward_pilot/STRUCTURED_FORWARD_PILOT_REPORT.md), [reproduction guide](work/b2_structured_forward_pilot/AUSFUEHRUNG.md) and [per-engine metrics](work/b2_structured_forward_pilot/metrics_by_engine.csv) |
| Thermodynamic states and structured sensitivities | [Phase 5.2a framework](work/b2_thermodynamic_framework/THERMODYNAMIC_FRAMEWORK.md), [virtual-sensor results](work/b2_thermodynamic_framework/VIRTUAL_SENSOR_INFORMATION_REPORT.md), [reproduction guide](work/b2_thermodynamic_framework/AUSFUEHRUNG.md) and [Phase 5.2b design](work/b2_thermodynamic_framework/AI_ARCHITECTURE_DECISION.md) |
| Physical-state reconstruction | [Phase 5.2b report](work/b2_state_reconstruction_pilot/PHASE52B_REPORT.md), [reproduction guide](work/b2_state_reconstruction_pilot/AUSFUEHRUNG.md) and [per-engine metrics](work/b2_state_reconstruction_pilot/health_by_engine.csv) |
| Physical sensitivities and coupled equilibrium | [Phase 5.3a verification](work/b2_physical_sensitivity_model/SENSITIVITY_VERIFICATION_REPORT.md), [mathematical derivation](work/b2_physical_sensitivity_model/PHYSICAL_MODEL_DERIVATION.pdf), and [Phase 5.3b protocol](work/b2_physical_sensitivity_model/PHASE53B_PROTOCOL.md) |
| Bias-robust measurement selection | [Phase 5.3b report](work/b2_bias_robust_selection/PHASE53B_REPORT.md), [reproduction guide](work/b2_bias_robust_selection/AUSFUEHRUNG.md) and [per-engine metrics](work/b2_bias_robust_selection/health_by_engine.csv) |
| Model discrepancy and diagnostic uncertainty | [Phase 5.4a framework](work/b2_model_discrepancy/MODEL_DISCREPANCY_FRAMEWORK.md), [error projection](work/b2_model_discrepancy/DIAGNOSTIC_ERROR_PROJECTION_REPORT.md), [conditional covariance](work/b2_model_discrepancy/CONDITIONAL_UNCERTAINTY_REPORT.md) and [Phase 5.4b decision](work/b2_model_discrepancy/PHASE54B_DECISION.md) |
| Independent Nc calibration | [Phase 5.5a framework](work/b2_calibration_aware_diagnosis/CALIBRATION_INFORMATION_FRAMEWORK.md), [accuracy report](work/b2_calibration_aware_diagnosis/CALIBRATION_ACCURACY_REPORT.md), and [Phase 5.5b decision](work/b2_calibration_aware_diagnosis/PHASE55B_DECISION.md) |
| Diagnostic-weighted forward learning | [Phase 5.5b report](work/b2_diagnostic_weighted_learning/PHASE55B_REPORT.md), [loss derivation](work/b2_diagnostic_weighted_learning/DIAGNOSTIC_LOSS_DERIVATION.pdf), and [reproduction guide](work/b2_diagnostic_weighted_learning/AUSFUEHRUNG.md) |

## Running the DS05 baseline

Use Python 3.12 and the listed dependencies. Obtain `N-CMAPSS_DS05.h5` separately from the [NASA N-CMAPSS dataset archive](https://phm-datasets.s3.amazonaws.com/NASA/17.+Turbofan+Engine+Degradation+Simulation+Data+Set+2.zip). Run from the repository root and supply your own HDF5 path.

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install -r work/b2_ds05_multipoint_transfer/requirements.txt
.venv/bin/python work/train_b2_ds05.py --h5 /path/to/N-CMAPSS_DS05.h5 --out work/run_phase_baseline
```

On Windows, the virtual environment's interpreter is `.venv\Scripts\python.exe`. Later experiments document their dependencies in `AUSFUEHRUNG.md` or their reports. In those instructions, the project workspace that contains the experiment folders corresponds to `work/` in this checkout. Some historical Colab and replay scripts reference their original execution paths.

The Git snapshot contains reports, figures and selected CSV tables, including the per-engine metrics for Phases 4.2, 5.1 and 5.2. Phase 5.2a includes compact replay inputs and compressed flight-level outputs. Phase 5.3b includes its compressed flight-level predictions and archived measurement selections. Some historical prediction tables, fold binaries and replay bundles stay in the original experiment archives. Restore the required inputs at the paths specified in each run guide before replaying a later phase.
