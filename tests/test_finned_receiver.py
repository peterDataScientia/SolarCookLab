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
