"""Instrument the pinned HBTF cycle with independently prescribed outer equilibrium states."""
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
import openmdao.api as om

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK / "b2_operating_identifiability"))
import run_operating_identifiability as operating

P = operating.POINT
REF = operating.ref
OUTER_STATES = ("FAR", "W", "BPR", "lp_Nmech", "hp_Nmech")
MAP_STATES = tuple((turbine, name) for turbine in ("hpt", "lpt") for name in ("NpMap", "PRmap"))
STATES = OUTER_STATES + tuple(f"{turbine}_{name}" for turbine, name in MAP_STATES)
HP_INDEX = OUTER_STATES.index("hp_Nmech")
FACTORS = ("hpc_factors.factor_eff", "hpc_factors.factor_flow")
BALANCES = ([(f"{P}.balance", name) for name in OUTER_STATES] +
            [(f"{P}.{turbine}.map.map_bal", name) for turbine, name in MAP_STATES])
STATE_PATHS = [f"{path}.{name}" for path, name in BALANCES]
HOLD_PATHS = [f"{path}.hold:{name}" for path, name in BALANCES]
R_PATHS = [f"{path}.closure:{name}" for path, name in BALANCES]
RESIDUAL_UNITS = ("degR", "inch**2", "inch**2", "hp", "hp", "rpm", "lbm/s", "rpm", "lbm/s")
STATE_UNITS = ("1", "lbm/s", "1", "rpm", "rpm", "rpm", "1", "rpm", "1")
EXTRA = (
    ("HPC_shaft_power_hp", "hpc.power", "hp", -1.),
    ("HPT_power_hp", "hpt.power", "hp", 1.),
    ("HPC_torque_ft_lbf", "hpc.trq", "ft*lbf", -1.),
    ("HPT_torque_ft_lbf", "hpt.trq", "ft*lbf", 1.),
    ("HP_shaft_power_balance_hp", "hp_shaft.pwr_net", "hp", 1.),
    ("LP_shaft_power_balance_hp", "lp_shaft.pwr_net", "hp", 1.),
    ("HPC_corrected_speed_rpm", "hpc.Nc", "rpm", 1.),
    ("hpc_NcMap", "hpc.map.NcMap", "rpm", 1.),
    ("hpc_RlineMap", "hpc.map.RlineMap", None, 1.),
    ("HPT_PR", "hpt.PR", None, 1.),
    ("HPT_eff", "hpt.eff", None, 1.),
    ("HPC_h_in_Btu_lbm", "duct6.Fl_O:tot:h", "Btu/lbm", 1.),
    ("HPC_h_out_Btu_lbm", "hpc.Fl_O:tot:h", "Btu/lbm", 1.),
)
OUTPUTS = tuple((name, path, units, 1.) for name, path, units in REF.OBSERVED + REF.MODEL_OUTPUTS) + EXTRA
KEYS = [s[0] for s in OUTPUTS]
Y_PATHS = [f"{P}.{s[1]}" for s in OUTPUTS]
SIGNS = np.array([s[3] for s in OUTPUTS])
SENSORS = [s[0] for s in REF.OBSERVED]


class PrescribedBalances(om.ExplicitComponent):
    """Retain the five original closure ports but expose states as independent inputs."""

    def __init__(self):
        super().__init__()
        self.entries = {}

    def add_balance(self, name, eq_units=None, units=None, val=1., use_mult=False, mult_val=1., **kwargs):
        # The pinned HBTF uses the defaults for all balance ports and bounds only.
        if set(kwargs) - {"lower", "upper"}:
            raise ValueError(f"Unrecognized HBTF balance settings: {kwargs}")
        self.entries[name] = use_mult, mult_val
        self.add_input(f"hold:{name}", val=val, units=units)
        self.add_output(name, val=val, units=units)
        self.add_input(f"lhs:{name}", units=eq_units)
        self.add_input(f"rhs:{name}", units=eq_units)
        self.add_output(f"closure:{name}", units=eq_units)
        if use_mult:
            self.add_input(f"mult:{name}", val=mult_val)

    def setup_partials(self):
        for name, (use_mult, multiplier) in self.entries.items():
            self.declare_partials(name, f"hold:{name}", val=1.)
            self.declare_partials(f"closure:{name}", f"lhs:{name}", val=None if use_mult else 1.)
            self.declare_partials(f"closure:{name}", f"rhs:{name}", val=-1.)
            if use_mult:
                self.declare_partials(f"closure:{name}", f"mult:{name}")

    def compute(self, inputs, outputs):
        for name, (use_mult, _) in self.entries.items():
            outputs[name] = inputs[f"hold:{name}"]
            mult = inputs[f"mult:{name}"] if use_mult else 1.
            outputs[f"closure:{name}"] = mult*inputs[f"lhs:{name}"] - inputs[f"rhs:{name}"]

    def compute_partials(self, inputs, partials):
        for name, (use_mult, _) in self.entries.items():
            if use_mult:
                partials[f"closure:{name}", f"lhs:{name}"] = inputs[f"mult:{name}"]
                partials[f"closure:{name}", f"mult:{name}"] = inputs[f"lhs:{name}"]


def prescribed_problem(repo):
    original = REF.hbtf_source(repo)
    module = sys.modules[original.__module__]

    class PrescribedPoint(module.HBTF):
        def setup(self):
            if not self.options["design"] and self.options["throttle_mode"] == "T4":
                with patch.object(om, "BalanceComp", PrescribedBalances):
                    super().setup()
            else:
                super().setup()

    from pycycle.elements import turbine
    original_map = turbine.TurbineMap

    class PrescribedTurbineMap(original_map):
        def setup(self):
            if self.pathname in (f"{P}.hpt.map", f"{P}.lpt.map"):
                with patch.object(om, "BalanceComp", PrescribedBalances):
                    super().setup()
            else:
                super().setup()

    REF.BOUNDARY = operating.BASE.boundary()
    with patch.object(module, "HBTF", PrescribedPoint), patch.object(turbine, "TurbineMap", PrescribedTurbineMap):
        problem = REF.setup(REF.with_multipliers(original)())
    point = getattr(problem.model, P)
    assert tuple(point.balance.entries) == OUTER_STATES
    for component in (point.hpt, point.lpt):
        assert tuple(component.map.map_bal.entries) == ("NpMap", "PRmap")
    return problem


def read_vector(problem, paths):
    return np.array([REF.value(problem, path) for path in paths])


def output_vector(problem):
    return read_vector(problem, Y_PATHS)*SIGNS


def point_conditions(problem, point, z, theta):
    operating.set_boundary(problem, point)
    for path, value in zip([*HOLD_PATHS, *FACTORS], [*z, *theta]):
        problem.set_val(path, value)


def synchronize(closed, prescribed, point, theta):
    """Copy the matching absolute outputs so the same physical branch initializes both runs."""
    sources = dict(closed.model.list_outputs(out_stream=None))
    destinations = dict(prescribed.model.list_outputs(out_stream=None))
    for name in sources.keys() & destinations.keys():
        if not name.startswith("_auto_ivc."):
            prescribed.set_val(name, sources[name]["val"])
    z = read_vector(closed, STATE_PATHS)
    point_conditions(prescribed, point, z, theta)
    prescribed.run_model()
    r = read_vector(prescribed, R_PATHS)
    y = output_vector(prescribed)
    np.testing.assert_allclose(y, output_vector(closed), rtol=2e-8, atol=1e-4)
    assert np.max(np.abs(r)) < 1e-4
    return z, r, y


def closure_scale(problem):
    rhs = [REF.value(problem, f"{path}.rhs:{name}") for path, name in BALANCES]
    return np.maximum(np.abs(rhs), 1.)


def derivatives(closed, prescribed, z, nominal_y):
    """One local analytic derivative of the selected interpolation cells."""
    prescribed.model.run_apply_nonlinear()
    closed.model.run_apply_nonlinear()
    partials = prescribed.compute_totals(of=[*R_PATHS, *Y_PATHS], wrt=[*HOLD_PATHS, *FACTORS],
                                         return_format="array")
    h = partials[len(STATES):]*SIGNS[:, None]
    r = partials[:len(STATES)]
    row_scale = closure_scale(prescribed)
    rz = r[:, :len(STATES)]*z[None, :]/row_scale[:, None]
    rt = r[:, len(STATES):]/row_scale[:, None]
    dz = -z[:, None]*np.linalg.solve(rz, rt)
    hz, direct = h[:, :len(STATES)], h[:, len(STATES):]
    mediated = hz @ dz
    return dict(r_z=r[:, :len(STATES)], r_theta=r[:, len(STATES):], h_z=hz, direct=direct,
                mediated=mediated, sum=direct+mediated, dz=dz,
                r_z_scaled=rz, condition=float(np.linalg.cond(rz)), row_scale=row_scale,
                native_nominal=nominal_y)


def closed_derivatives(closed):
    closed.model.run_apply_nonlinear()
    check_paths = [*STATE_PATHS, *Y_PATHS]
    unique = list(dict.fromkeys(check_paths))
    closed_raw = closed.compute_totals(of=unique, wrt=list(FACTORS), return_format="array")
    check = closed_raw[[unique.index(path) for path in check_paths]]
    return dict(closed_y=check[len(STATES):]*SIGNS[:, None], closed_z=check[:len(STATES)])
