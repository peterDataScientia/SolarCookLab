import json
import pytest
from solarcooklab.receiver_discharge import evaluate,inputs,BASE,simulate,OIL,initial_from_probes
from solarcooklab.receiver_discharge_assessment import records,stats,paired,phase,audit

def test_phase_interval_and_empty_metrics():
    assert [phase(x) for x in (209,210,215,220,221)]==["below_interval","below_interval","within_interval","above_interval","above_interval"]
    assert stats([])==dict(n=0,rmse_C=None,bias_C=None,change_rmse_C=None)

def test_loss_scale_is_conservative_and_zero_removes_losses():
    u=inputs(BASE,mesh_mm=10.)
    t=initial_from_probes(u,240,225)
    r=simulate(u,t,OIL,30,180,receiver_loss_scale=0.)
    assert r["summary"]["receiver_loss_J"]==pytest.approx(0.,abs=1e-8)
    assert r["summary"]["max_abs_energy_residual_J"]<.01
    with pytest.raises(ValueError):simulate(u,t,OIL,30,180,receiver_loss_scale=-1.)

def test_options_and_protocol_flags():
    u=inputs(BASE,mesh_mm=10.)
    r=evaluate("rice",u,"probe_initialized",discharge_options={"receiver_loss_scale":.5,"ambient_C":25.})
    rr=records(r)
    assert r["discharge_options"]["ambient_C"]==25.
    assert r["events"][0]["after_C"]==pytest.approx(30.4)
    assert len([v for v in rr if v["field"]=="load" and v["comparable"]])==19
    assert not next(v for v in rr if v["field"]=="load" and v["time_min"]==20)["comparable"]
    assert next(v for v in rr if v["field"]=="lower" and v["time_min"]==20)["comparable"]
    json.dumps(r,allow_nan=False)
    with pytest.raises(ValueError):evaluate("rice",u,"probe_initialized",discharge_options={"random":1})

def test_common_observation_coverage():
    r=records(evaluate("potatoes",inputs(BASE,mesh_mm=10.),"probe_initialized"))
    a=paired(r,r,"load")
    assert a["same_coverage"] and a["n_common"]==11
    assert a["delta_rmse_C"]==pytest.approx(0)
    truncated=[v for v in r if v["time_min"]<=2]
    b=paired(r,truncated,"load")
    assert not b["same_coverage"] and b["n_common"]==2
    assert b["delta_rmse_C"]==pytest.approx(0)
    assert paired(r,[],"load")["delta_rmse_C"] is None

def test_small_audit_json_and_initialization():
    r=audit(names=("potatoes",),meshes=(5.,),scenarios=("nominal","conductance_low"))
    assert len(r["cases"])==4
    assert len(r["summary_rows"])==12
    assert len(r["initialization_rows"])==6
    assert len(r["sensitivity_rows"])==6
    assert r["mesh_rows"]==[]
    assert not r["validated"] and not r["parameters_fitted"]
    for c in r["cases"].values():assert c["summary"]["max_abs_energy_residual_J"]<.05
    assert all(x["same_coverage"] and x["full_schedule_pair"] for x in r["sensitivity_rows"])
    assert r["cases"]["potatoes__5.0__charge_restart__conductance_low"]["scenario"]=="conductance_low"
    json.dumps(r,allow_nan=False)
