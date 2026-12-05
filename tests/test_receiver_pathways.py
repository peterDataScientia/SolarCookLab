import numpy as np
import pytest
import json
from solarcooklab.finned_receiver import solve, ReceiverInputs
from solarcooklab.receiver_pathways import audit


def test_pathway_passive_and_conservative():
    u = ReceiverInputs(mesh_mm=5, liquid_conductivity_ratio=1.5, liquid_vertical_multiplier=2.)
    args = ([0,300,600,1200],[0]*4,[30]*4,[30,30,30],u)
    kw = dict(absorber_boundary_C=[30,180,250,280])
    plain = solve(*args,**kw)
    traced = solve(*args,**kw,pathway_step_s=10.)
    assert plain["series"] == traced["series"]
    p = traced["pathways"]
    assert abs(p["boundary_closure_error_J"]) < 50
    assert p["max_abs_group_closure_error_J"] < 50
    assert p["max_abs_path_quadrature_difference_J"] < 100
    assert np.isclose(sum(x["enthalpy_gain_kJ"] for x in p["groups"]),traced["series"]["domain_stored_J"][-1]/1000)
    assert all(abs(x["net_kJ"]-x["positive_net_direction_kJ"]+x["reverse_net_direction_kJ"]) < 1e-9 for x in p["paths"])
    with pytest.raises(ValueError,match="prescribed"):
        solve(*args,pathway_step_s=10.)


def test_pathway_quadrature_and_equilibrium():
    u = ReceiverInputs(mesh_mm=10)
    c=solve([0,60],[0,0],[30,30],[30,30,30],u,absorber_boundary_C=[30,30],pathway_step_s=10.)
    p=c["pathways"]
    assert abs(p["boundary_energy_kJ"]) < 1e-9
    assert p["max_abs_group_closure_error_J"] < 1e-6


def test_pathway_audit_smoke():
    r=audit(("potatoes",))
    json.dumps(r,allow_nan=False)
    assert len(r["rows"])==4 and len(r["group_rows"])==20
    assert not r["validated"] and not r["parameters_fitted"]
    assert max(abs(x["boundary_closure_error_J"]) for x in r["rows"]) < 100
    assert max(x["max_abs_group_closure_error_J"] for x in r["rows"]) < 100
    from solarcooklab.figures import receiver_pathway_plot
    assert receiver_pathway_plot(r,"potatoes").axes
