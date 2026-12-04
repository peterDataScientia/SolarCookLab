import numpy as np
import pytest
from solarcooklab.finned_receiver import ReceiverInputs,mesh,solve,experiment,_salt_T,HEIGHT,R
from solarcooklab.external_reference import salt_enthalpy_kJ_kg

def test_enthalpy_inverse():
    t=np.array([-20.,0.,109.,110.,115.,120.,180.,210.,215.,220.,310.,450.])
    assert np.allclose(_salt_T(salt_enthalpy_kJ_kg(t)),t)

def test_geometry_mass_and_edges():
    for mm in (10.,5.,2.5):
        m=mesh(ReceiverInputs(mesh_mm=mm))
        assert m["pcm_volume_m3"]+m["fin_volume_m3"]==pytest.approx(np.pi*R**2*HEIGHT)
        assert m["mass"][:m["pcm_idx"].size].sum()==pytest.approx(2.)
        assert m["fin_volume_m3"]==pytest.approx(.003*(.085+.115+.13+.115+.085)*.078)
        assert np.max(abs(np.asarray(m["L"].sum(axis=0))))<1e-10
        assert (m["L"]-m["L"].T).nnz==0
    assert mesh(ReceiverInputs(fins=False))["fin_mass_kg"]==0.

def test_equilibrium_and_conservation():
    r=solve([0,600],[0,0],[30,30],[30,30,30],ReceiverInputs(mesh_mm=10))
    assert r["summary"]["max_abs_energy_residual_J"]<.1
    assert np.max(abs(np.array(r["series"]["pcm_mean_C"])-30))<1e-6
    assert r["summary"]["termination"]=="schedule_end"

def test_experiment():
    r=experiment("potatoes",ReceiverInputs(mesh_mm=10))
    assert r["summary"]["max_abs_energy_residual_J"]<.1
    assert r["summary"]["fin_nodes"]>0
    assert r["summary"]["duration_s"]>600
    assert r["metrics"]["lower_pcm_C"]["matched"]>=1
    assert not r["validated"]


def test_strict_json_and_refined_mesh():
    import json
    r=experiment("potatoes",ReceiverInputs(mesh_mm=5))
    json.dumps(r,allow_nan=False)
    assert r["summary"]["max_abs_energy_residual_J"]<.1
    assert r["summary"]["nodes"]>0
    assert type(r["summary"]["nodes"]) is int
    assert type(r["summary"]["pcm_nodes"]) is int

def test_common_support_and_probe():
    from solarcooklab.finned_receiver import compare_resolution
    a=solve([0,600],[100,100],[30,30],[30,30,30],ReceiverInputs(mesh_mm=10))
    b=solve([0,300],[100,100],[30,30],[30,30,30],ReceiverInputs(mesh_mm=5))
    rows=compare_resolution([a,b])
    assert all(r["common_duration_s"]==300 for r in rows)
    assert rows[1]["upper_pcm_C_common_max_abs_difference"]==0.
    assert abs(rows[0]["probe_x_m"]-.01)<1e-10

def test_absorber_contact_only():
    a=mesh(ReceiverInputs(mesh_mm=10))
    b=mesh(ReceiverInputs(mesh_mm=10,absorber_contact_m2K_W=.005))
    diff=(b["L"]-a["L"]).tocoo()
    assert diff.nnz>0
    assert all(x==y or x==a["bottom"] or y==a["bottom"] for x,y in zip(diff.row,diff.col))

def test_fit_residual_penalty_and_bounds():
    from solarcooklab.receiver_assessment import residuals,inputs,START,LOW,HIGH
    r=experiment("potatoes",ReceiverInputs(mesh_mm=10))
    e=residuals(r,"potatoes")
    assert e.shape==(33,)
    assert np.count_nonzero(e>=150)>=3*(11-r["metrics"]["absorber_C"]["matched"])
    assert np.all(START>LOW) and np.all(START<HIGH)
    assert inputs(START).absorber_contact_m2K_W==START[2]

def test_inverse_assessment_smoke():
    import json
    from solarcooklab.receiver_assessment import assess
    a=assess(max_nfev=1,include_resolution=False)
    json.dumps(a,allow_nan=False)
    assert set(a["cases"])=={"potatoes_calibration","rice_retrospective_transfer"}
    assert a["cases"]["potatoes_calibration"]["inputs"]==a["cases"]["rice_retrospective_transfer"]["inputs"]
    assert not a["validated"]
