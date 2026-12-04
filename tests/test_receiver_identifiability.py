import json
import numpy as np
from solarcooklab.finned_receiver import ReceiverInputs,mesh,solve
from solarcooklab.receiver_identifiability import _jacobian,_summary,characterize

def test_fin_contact_isolated():
    a=mesh(ReceiverInputs(mesh_mm=5))
    b=mesh(ReceiverInputs(mesh_mm=5,fin_contact_m2K_W=.003))
    delta=(b["L"]-a["L"]).tocoo()
    off=delta.row!=delta.col
    assert np.any(off)
    np_=a["pcm_idx"].size
    assert all((x<np_<=y<a["bottom"]) or (y<np_<=x<a["bottom"]) for x,y in zip(delta.row[off],delta.col[off]))
    assert np.max(abs(np.asarray(b["L"].sum(axis=0))))<1e-10

def test_probe_changes_observation_only():
    r=[]
    for x in (4.,16.):
        r.append(solve([0,300,600],[0,0,0],[30,30,30],[30,30,30],
          ReceiverInputs(mesh_mm=5,probe_x_mm=x),absorber_boundary_C=[30,180,250]))
    a,b=r
    assert np.allclose(a["series"]["domain_stored_J"],b["series"]["domain_stored_J"])
    assert np.isclose(a["summary"]["probe_x_m"],.004) and np.isclose(b["summary"]["probe_x_m"],.016)
    assert not np.allclose(a["series"]["lower_pcm_C"],b["series"]["lower_pcm_C"])

def test_scaled_jacobian_and_rank():
    A=np.array([[1.,2.],[2.,4.],[3.,6.]])
    J,schemes=_jacobian(lambda x:A@x,np.array([.5,0.]),np.zeros(2),np.array([2.,3.]),.05)
    assert np.allclose(J,A*np.array([2.,3.]))
    assert schemes==["central","forward_2nd_order"]
    assert _summary(J,("a","b"))["effective_rank_at_1pct"]==1

def test_characterization_smoke():
    r=characterize(names=("potatoes",),steps=(.05,.025),include_scenarios=False)
    json.dumps(r,allow_nan=False)
    assert r["joint"]["observation_count"]==22 and r["joint"]["parameter_count"]==4
    assert len(r["jacobian_rows"])==22 and not r["parameters_fitted"]
    assert r["joint"]["effective_rank_at_1pct"]<=4
