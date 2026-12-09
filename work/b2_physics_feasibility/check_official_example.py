"""Run an official example unchanged and print the final cycle residuals."""
from pathlib import Path
import runpy
import sys

example = Path(sys.argv[1]).resolve()
namespace = runpy.run_path(str(example), run_name="__main__")
problem = namespace["prob"]
problem.model.run_apply_nonlinear()
with problem.model._scaled_context_all():
    for point in ("DESIGN", *problem.model.od_pts):
        solver = getattr(problem.model, point).nonlinear_solver
        norm = solver._iter_get_norm()
        relative = norm / solver._norm0 if solver._norm0 else 0.
        atol, rtol = (solver.options[key] for key in ("atol", "rtol"))
        converged = norm <= atol or relative <= rtol
        print(f"FINAL_RESIDUAL {point} abs={norm:.12e} rel={relative:.12e} "
              f"atol={atol:.3e} rtol={rtol:.3e} converged={converged}")
        if not converged:
            raise RuntimeError(f"Final residual exceeds the original solver criteria for {point}.")
problem.cleanup()
