import json
import numpy as np
import pytest
from dataclasses import replace
from solarcooklab.finned_receiver import ReceiverInputs,mesh,R,HEIGHT,FIN_WIDTHS
from solarcooklab.receiver_geometry import audit,GEOMETRIES


def test_geometry_parameterization_conserves_volume_and_energy_operator():
    u=ReceiverInputs()
    for changes in GEOMETRIES.values():
        v=replace(u,**changes)
        m=mesh(v)
        expected=v.fin_thickness_mm/1000 * sum(FIN_WIDTHS)*(HEIGHT-v.fin_gap_mm/1000)
        assert m["fin_volume_m3"]==pytest.approx(expected)
        assert m["fin_volume_m3"]+m["pcm_volume_m3"]==pytest.approx(np.pi*R**2*HEIGHT)
        assert m["mass"][:m["pcm_idx"].size].sum()==pytest.approx(u.pcm_mass_kg)
        assert np.max(abs(np.asarray(m["L"].sum(axis=0))))<1e-10
        assert (m["L"]-m["L"].T).nnz==0
    assert mesh(replace(u,fin_spacing_mm=16))["fin_mass_kg"]==pytest.approx(mesh(u)["fin_mass_kg"])
    with pytest.raises(ValueError,match="central inter-fin"):
        ReceiverInputs(fin_spacing_mm=14,probe_x_mm=16)


def test_geometry_audit_smoke():
    r=audit(("potatoes",),("baseline","thickness_2"),refine=False)
    json.dumps(r,allow_nan=False)
    assert len(r["rows"])==4 and len(r["interactions"])==2 and not r["refinement"]
    assert not r["validated"] and not r["parameters_fitted"]
    assert all(x["probe_x_mm"]==pytest.approx(10.) for x in r["rows"])
    assert all(x["energy_residual_J"]<.01 for x in r["rows"])
    assert all(x["delta_rmse_from_same_contact_baseline_C"]==0 for x in r["rows"] if x["geometry"]=="baseline")
    from solarcooklab.figures import receiver_geometry_plot
    assert receiver_geometry_plot(r,"potatoes").axes
