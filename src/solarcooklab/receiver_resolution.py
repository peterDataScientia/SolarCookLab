"""Frozen-parameter phase residuals, contact scenarios and numerical resolution audit."""
from dataclasses import asdict, replace
from itertools import product
import numpy as np
from .finned_receiver import experiment
from .receiver_assessment import inputs
from .receiver_sensitivity import BASE

FIELDS = ("lower_pcm_C", "upper_pcm_C")
PHASES = ("below_melt_interval", "within_melt_interval", "above_melt_interval")
# Independent axes: one variable changes at a time; no extrapolated continuum truth.
MESH_LEVELS = (10., 5., 2.5)
STEP_LEVELS = (30., 15., 7.5)
ABSORBER_FACTORS = (.5, 1., 2.)
FIN_LEVELS = (0., .003, .005)


def phase(T):
    """Classification by probe temperature, not measured phase fraction."""
    return PHASES[0] if T < 210 else PHASES[1] if T < 220 else PHASES[2]


def _stats(errors):
    a = np.asarray(errors, float)
    return {"count": int(a.size), "bias_C": float(a.mean()) if a.size else None,
            "rmse_C": float(np.sqrt(np.mean(a*a))) if a.size else None,
            "mae_C": float(np.mean(abs(a))) if a.size else None}


def phase_residuals(case):
    rows = []
    for r in case["matched"]:
        if r["field"] not in FIELDS:
            continue
        a, b = r["measured_C"], r["predicted_C"]
        rows.append({**r, "residual_C": b-a, "observed_temperature_regime": phase(a),
                     "predicted_temperature_regime": phase(b),
                     "regime_agreement": phase(a) == phase(b)})
    groups = []
    for field, p in product(FIELDS, PHASES):
        group = [r for r in rows if r["field"] == field and r["observed_temperature_regime"] == p]
        groups.append({"field": field, "observed_temperature_regime": p,
                       **_stats([r["residual_C"] for r in group]),
                       "regime_matches": sum(r["regime_agreement"] for r in group)})
    by_field = {f: {r["time_s"]: r for r in rows if r["field"] == f} for f in FIELDS}
    gradient = []
    for t in sorted(by_field[FIELDS[0]].keys() & by_field[FIELDS[1]].keys()):
        low, high = (by_field[f][t] for f in FIELDS)
        measured = low["measured_C"] - high["measured_C"]
        predicted = low["predicted_C"] - high["predicted_C"]
        gradient.append({"time_s": t, "observed_lower_minus_upper_C": measured,
                         "predicted_lower_minus_upper_C": predicted, "residual_C": predicted-measured})
    return rows, groups, gradient


def _support(case):
    return {(r["field"], r["time_s"]): r for r in case["matched"] if r["field"] in FIELDS}


def _check(case, reference=None):
    if case["summary"]["termination"] != "schedule_end":
        raise RuntimeError("Incomplete prescribed-boundary trajectory")
    actual = case["summary"]["probe_x_m"]
    if abs(actual - case["inputs"]["probe_x_mm"]/1000) > 1e-9:
        raise RuntimeError("Clamped probe; resolution comparison would change observation operator")
    expected = {(f, r["time_s"]) for r in case["observations"] if r["time_s"] > 0 for f in FIELDS}
    if not expected or set(_support(case)) != expected:
        raise RuntimeError("Incomplete PCM observations")
    if reference is not None:
        a, b = _support(case), _support(reference)
        if a.keys() != b.keys() or any(a[k]["measured_C"] != b[k]["measured_C"] for k in a):
            raise RuntimeError("Unequal observation support")


def _compare(case, reference, axis):
    _check(case, reference)
    a, b = _support(case), _support(reference)
    s, r = case["summary"], reference["summary"]
    row = {"axis": axis, "mesh_mm": case["inputs"]["mesh_mm"],
           "max_step_s": case["inputs"]["max_step_s"],
           "reference_mesh_mm": reference["inputs"]["mesh_mm"],
           "reference_max_step_s": reference["inputs"]["max_step_s"],
           "nodes": s["nodes"], "accepted_steps": s["accepted_solver_steps"],
           "pcm_stored_kJ": s["pcm_stored_kJ"],
           "stored_difference_kJ": s["pcm_stored_kJ"]-r["pcm_stored_kJ"],
           "energy_residual_J": s["max_abs_energy_residual_J"]}
    for f in FIELDS:
        keys = [k for k in a if k[0] == f]
        delta = np.array([a[k]["predicted_C"]-b[k]["predicted_C"] for k in keys])
        row.update({f+"_numerical_rmse_C": _stats(delta)["rmse_C"],
                    f+"_numerical_max_abs_C": float(np.max(abs(delta))),
                    f+"_experimental_rmse_C": _stats([a[k]["predicted_C"]-a[k]["measured_C"] for k in keys])["rmse_C"]})
    return row


def audit(names=("potatoes", "rice")):
    if not names or len(set(names)) != len(names):
        raise ValueError("Unique experiment names required")
    base = inputs(BASE)
    residual_rows, phase_rows, gradient_rows, resolution_rows, contact_rows, interactions = [], [], [], [], [], []
    cases = {}
    for name in names:
        cache = {}
        def run(u):
            if u not in cache:
                c = experiment(name, u, prescribed_absorber=True)
                _check(c)
                cache[u] = c
            return cache[u]
        baseline = run(base)
        for mm in MESH_LEVELS:
            run(replace(base, mesh_mm=mm, max_step_s=15.))
        for step in STEP_LEVELS:
            run(replace(base, max_step_s=step))
        mesh_ref = run(replace(base, mesh_mm=MESH_LEVELS[-1], max_step_s=15.))
        time_ref = run(replace(base, max_step_s=STEP_LEVELS[-1]))
        for axis, levels, ref in (("mesh", [replace(base, mesh_mm=mm, max_step_s=15.) for mm in MESH_LEVELS], mesh_ref),
                                  ("max_step", [replace(base, max_step_s=step) for step in STEP_LEVELS], time_ref)):
            for u in levels:
                c = run(u)
                resolution_rows.append({"experiment": name, **_compare(c, ref, axis)})
        # Observed regime grouping is fixed across both scenarios and resolution.
        for label, c in (("baseline", baseline), ("fine_mesh", mesh_ref), ("fine_time", time_ref)):
            cases[name+"__"+label] = c
            rr, pp, gg = phase_residuals(c)
            for dest, records in ((residual_rows, rr), (phase_rows, pp), (gradient_rows, gg)):
                dest.extend({"experiment": name, "scenario": label, **r} for r in records)
        contact_cases = {}
        for af, fr in product(ABSORBER_FACTORS, FIN_LEVELS):
            u = replace(base, absorber_contact_m2K_W=base.absorber_contact_m2K_W*af, fin_contact_m2K_W=fr)
            c = run(u)
            _check(c, baseline)
            contact_cases[af, fr] = c
            rr, pp, gg = phase_residuals(c)
            label = f"contact_A{af:g}_F{fr:g}"
            for dest, records in ((residual_rows, rr), (phase_rows, pp), (gradient_rows, gg)):
                dest.extend({"experiment": name, "scenario": label, **r} for r in records)
            contact_rows.append({"experiment": name, "scenario": label, "absorber_factor": af,
                                 "absorber_contact_m2K_W": u.absorber_contact_m2K_W, "fin_contact_m2K_W": fr,
                                 "pcm_rmse_C": _stats([r["residual_C"] for r in rr])["rmse_C"],
                                 "lower_rmse_C": c["metrics"][FIELDS[0]]["rmse_C"],
                                 "upper_rmse_C": c["metrics"][FIELDS[1]]["rmse_C"],
                                 "gradient_bias_C": _stats([r["residual_C"] for r in gg])["bias_C"],
                                 "gradient_rmse_C": _stats([r["residual_C"] for r in gg])["rmse_C"],
                                 "pcm_stored_kJ": c["summary"]["pcm_stored_kJ"],
                                 "energy_residual_J": c["summary"]["max_abs_energy_residual_J"]})
        # Difference-in-differences of predictions, not of RMSE: nonlinear contact interaction.
        for af, fr in product(ABSORBER_FACTORS, FIN_LEVELS):
            if af == 1 or fr == 0:
                continue
            a, b, c, d = (_support(contact_cases[k]) for k in ((af, fr), (af, 0.), (1., fr), (1., 0.)))
            for f in FIELDS:
                e = [a[k]["predicted_C"]-b[k]["predicted_C"]-c[k]["predicted_C"]+d[k]["predicted_C"] for k in a if k[0] == f]
                interactions.append({"experiment": name, "absorber_factor": af, "fin_contact_m2K_W": fr,
                                     "field": f, **_stats(e)})
    return {"validated": False, "parameters_fitted": False, "source_ci_run": 47401767142,
            "base_parameters": asdict(base), "phase_rows": phase_rows, "residual_rows": residual_rows,
            "gradient_rows": gradient_rows, "resolution_rows": resolution_rows, "contact_rows": contact_rows,
            "contact_interactions": interactions, "cases": cases,
            "limitations": "Prescribed measured absorber, no solar prediction. Temperature regimes <210, 210–<220, >=220 C are local probe proxies for the nominal melting interval, not measured solid/liquid fractions; the lower-temperature solid transition is included in below-melt. Exclude initialization; group by measured temperature, not predicted regime. Contact scenarios are deterministic assumptions, not probability intervals or fitted values. Mesh axis at 15 s; max-step axis at 5 mm; adaptive BDF tolerances unchanged. Compare matched noninitial probe samples against finest tested level, not exact solution; no formal order or continuum convergence claim. Both experiments previously inspected; no independent validation."}
