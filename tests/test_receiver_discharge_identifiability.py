import json
import numpy as np
import pytest
from solarcooklab.receiver_discharge import evaluate,inputs,BASE
from solarcooklab.receiver_discharge_identifiability import (
    expected_keys,residual_vector,score,select_grid,characterize,NAMES)
from solarcooklab.receiver_identifiability import _summary

def test_expected_protocol_support():
    assert len(expected_keys("potatoes"))==33
    assert len(expected_keys("rice"))==59
    assert ("load",20.) not in expected_keys("rice")
    assert ("upper",20.) in expected_keys("rice")
    assert all(t<=11 for _,t in expected_keys("potatoes"))

def test_balanced_score_matches_channel_rmse_and_rejects_missing():
    r=evaluate("rice",inputs(BASE,mesh_mm=10.),"probe_initialized")
    expected=np.sqrt(np.mean([r["metrics"][f+"_rmse_C"]**2 for f in ("lower","upper","load")]))
    assert score(r,"rice")==pytest.approx(expected)
    assert len(residual_vector(r,"rice"))==59
    r["matched"].pop()
    assert score(r,"rice") is None

def test_grid_selection_and_joint_weight():
    rows=[dict(conductance_W_K=g,load_loss_W_K=.5,receiver_loss_scale=1.,potatoes=p,rice=r)
          for g,p,r in [(1.,2.,6.),(2.,4.,4.),(3.,None,1.)]]
    assert select_grid(rows,("potatoes",))["conductance_W_K"]==1.
    both=select_grid(rows,("potatoes","rice"))
    assert both["conductance_W_K"]==2.
    assert both["valid_grid_count"]==2
    assert both["objective_C"]==4.
    assert not both["grid_edge"]["conductance_W_K"]

def test_rank_and_weak_direction():
    s=_summary(np.diag([10.,1.,.01]),NAMES)
    assert s["effective_rank_at_1pct"]==2
    assert s["condition_number"]==pytest.approx(1000.)

def test_small_grid_transfer_is_not_refitted():
    r=characterize(grid_g=(1.5,3.),grid_u=(.5,),include_fine=False,include_identifiability=False)
    assert len(r["grid_rows"])==2
    assert len(r["transfer_rows"])==8
    assert len(r["cases"])==4
    for row in r["transfer_rows"]:
        selected=r["selections"][row["selection"]]
        assert all(row[n]==selected[n] for n in NAMES)
        assert row["full_coverage"]
    assert sum(x["role"]=="cross_experiment_transfer" for x in r["transfer_rows"])==2
    assert not r["validated"] and r["parameters_fitted"] and not r["default_parameters_changed"]
    json.dumps(r,allow_nan=False)

def test_invalid_grid():
    with pytest.raises(ValueError):characterize(grid_g=(1.5,),include_fine=False)
