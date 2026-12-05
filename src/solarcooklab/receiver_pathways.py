"""Passive, conservative heat-path accounting for the existing reduced receiver."""
from dataclasses import replace, asdict
import numpy as np
from scipy.sparse import triu

GROUPS = ("absorber_boundary", "lower_pcm", "lower_fin", "upper_pcm", "upper_fin", "cooking_base", "ambient")


def _partition(m):
    """Use the nearest actual internal cell face to 40 mm; never split a cell."""
    z = m["ze"]
    cut = float(z[1:-1][np.argmin(abs(z[1:-1]-.04))])
    g = np.empty(m["n"], dtype=int)
    for j, height in enumerate(m["zc"]):
        g[m["pcm_idx"][j]] = 1 if height < cut else 3
        ids = m["fin_idx"][j]
        g[ids[ids >= 0]] = 2 if height < cut else 4
    g[m["bottom"]], g[m["top"]] = 0, 5
    return g, cut


def account(m, u, sol, decode, end, schedule, ambient, correction, vertical_extra, coarse_step):
    """Postprocess dense states; no added equations or altered integration tolerances.

    Every edge contributes once with a signed orientation. External losses are
    added explicitly. The integral of net group power is checked against actual
    dynamic group enthalpy gain; boundary heat is checked against solver ledger.
    """
    if not np.isfinite(coarse_step) or not 2 <= coarse_step <= 60:
        raise ValueError("Pathway quadrature coarse step must be 2–60 s")
    g, cut = _partition(m)
    ng = len(GROUPS)
    n = m["n"]
    edge = triu(m["L"], k=1).tocoo()
    a, b, k = edge.row, edge.col, edge.data
    # Fixed orientation by group ordering, never by instantaneous temperature.
    def route(a, b):
        ga, gb = g[a], g[b]
        return np.minimum(ga, gb)*ng + np.maximum(ga, gb), np.sign(gb-ga)
    route_id, sign = route(a,b)
    ca, cb = m["conductive"][:, :2].astype(int).T
    cr, cs = route(ca, cb)
    va, vb = m["vertical"][:, :2].astype(int).T
    vr, vs = route(va, vb)
    area = np.pi*.08**2
    # Nested quadrature grid, includes all observation knots and exact end.
    coarse = np.unique(np.r_[np.arange(0., end, coarse_step), schedule[schedule <= end], end])
    fine = np.sort(np.r_[coarse, (coarse[:-1]+coarse[1:])/2])
    power = np.zeros((len(fine), ng, ng))
    for i, sec in enumerate(fine):
        T = decode(sol.sol(sec)[:n], sec)
        p = np.bincount(route_id, weights=sign*k*(T[a]-T[b]), minlength=ng*ng)
        if u.liquid_conductivity_ratio != 1.:
            p += np.bincount(cr, weights=cs*correction(T)[0], minlength=ng*ng)
        if u.liquid_vertical_multiplier != 1.:
            p += np.bincount(vr, weights=vs*vertical_extra(T)[0], minlength=ng*ng)
        P = p.reshape(ng,ng)
        ta = np.interp(sec,schedule,ambient)
        losses = np.bincount(g, weights=u.side_U_W_m2K*m["side"]*(T-ta), minlength=ng)
        P[:, -1] += losses
        P[5, -1] += u.top_U_W_m2K*area*(T[m["top"]]-ta)
        power[i] = P
    from scipy.integrate import trapezoid
    integrated = trapezoid(power, x=fine, axis=0)
    coarse_integrated = trapezoid(power[::2], x=coarse, axis=0)
    net = integrated.sum(axis=0)-integrated.sum(axis=1)
    delta = sol.sol(end)[:n]-sol.sol(0.)[:n]
    stored = np.bincount(g, weights=delta, minlength=ng)
    boundary = float(sol.sol(end)[n+1]-sol.sol(0.)[n+1])
    rows, series = [], {}
    for i in range(ng):
        for j in range(i+1,ng):
            p = power[:, i, j]
            if not np.any(p):
                continue
            key = GROUPS[i]+"__"+GROUPS[j]
            rows.append({"source": GROUPS[i], "destination": GROUPS[j], "net_kJ": float(integrated[i,j]/1000),
                         "positive_net_direction_kJ": float(trapezoid(np.maximum(p,0), x=fine)/1000),
                         "reverse_net_direction_kJ": float(trapezoid(np.maximum(-p,0), x=fine)/1000),
                         "quadrature_difference_kJ": float((integrated[i,j]-coarse_integrated[i,j])/1000)})
            # Full fine series retained; reversal is allowed (not an absolute energy flow).
            series[key] = p.tolist()
    groups = [{"group": GROUPS[i], "net_incoming_kJ": float(net[i]/1000),
               "enthalpy_gain_kJ": float(stored[i]/1000),
               "closure_error_J": float(net[i]-stored[i])} for i in range(1,6)]
    return {"cut_z_m": cut, "coarse_step_s": float(coarse_step), "max_fine_step_s": float(np.max(np.diff(fine))),
            "paths": rows, "groups": groups, "power_W": series, "time_s": fine.tolist(),
            "boundary_energy_kJ": boundary/1000, "accounted_boundary_energy_kJ": float(-net[0]/1000),
            "boundary_closure_error_J": float(-net[0]-boundary),
            "max_abs_group_closure_error_J": max(abs(r["closure_error_J"]) for r in groups),
            "max_abs_path_quadrature_difference_J": float(np.max(abs(integrated-coarse_integrated)))}


def audit(names=("potatoes","rice")):
    """Compare baseline and previously inspected contact scenario on two meshes."""
    from .finned_receiver import experiment
    from .receiver_assessment import inputs
    from .receiver_sensitivity import BASE
    from .receiver_resolution import _check, phase_residuals, _stats
    if not names or len(set(names)) != len(names):
        raise ValueError("Unique experiment names required")
    base = inputs(BASE)
    cases, path_rows, group_rows, summary = {}, [], [], []
    for name in names:
        for mm in (5.,2.5):
            for label, ar, fr in (("baseline",1.,0.),("contact_scenario",.5,.005)):
                u = replace(base, mesh_mm=mm, max_step_s=15., absorber_contact_m2K_W=base.absorber_contact_m2K_W*ar,
                            fin_contact_m2K_W=fr)
                c = experiment(name,u,prescribed_absorber=True,pathway_step_s=10.)
                _check(c)
                p = c["pathways"]
                cases[f"{name}__{mm:g}mm__{label}"] = c
                prefix = {"experiment": name, "scenario": label, "mesh_mm": mm, "cut_z_mm":p["cut_z_m"]*1000}
                path_rows.extend({**prefix, **r} for r in p["paths"])
                group_rows.extend({**prefix, **r} for r in p["groups"])
                rr, _, gg = phase_residuals(c)
                summary.append({**prefix, "pcm_rmse_C":_stats([r["residual_C"] for r in rr])["rmse_C"],
                                "gradient_bias_C":_stats([r["residual_C"] for r in gg])["bias_C"],
                                "boundary_energy_kJ":p["boundary_energy_kJ"],
                                "pcm_stored_kJ":c["summary"]["pcm_stored_kJ"],
                                "boundary_closure_error_J":p["boundary_closure_error_J"],
                                "max_abs_group_closure_error_J":p["max_abs_group_closure_error_J"],
                                "max_abs_path_quadrature_difference_J":p["max_abs_path_quadrature_difference_J"]})
    return {"validated":False,"parameters_fitted":False,"source_ci_run":47495292611,"base_parameters":asdict(base),
            "rows":summary,"path_rows":path_rows,"group_rows":group_rows,"cases":cases,
            "limitations":"Passive signed net heat-flow accounting of the existing prescribed-absorber reduced x-z model, not measured fluxes or CFD. Groups split at nearest actual face to 40 mm; split can vary slightly with mesh. Fluxes aggregated over all edges between each group pair; positive and reverse energies represent direction of aggregate net power, not gross simultaneous counterflows. Dense-state trapezoidal quadrature compared at nominal 10/5 s; closure residuals are postprocessing errors, distinct from solver ledger. Contact scenario previously inspected, not recalibrated or independently validated."}
