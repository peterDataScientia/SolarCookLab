import json
import numpy as np
import pytest
from dataclasses import replace
from solarcooklab.receiver_discharge import (simulate, initial_from_probes, initial_from_charge, evaluate, inputs, BASE, Load, OIL, POTATO, RICE)
from solarcooklab.finned_receiver import experiment, mesh

def test_isothermal_and_energy_closure():
    u=inputs(BASE,mesh_mm=10.)
    t=initial_from_probes(u,30,30)
    r=simulate(u,t,OIL,30,120)
    assert r["summary"]["termination"]=="schedule_end"
    assert r["summary"]["load_C"]==pytest.approx(30)
    assert r["summary"]["pcm_released_J"]==pytest.approx(0,abs=.01)
    assert r["summary"]["max_abs_energy_residual_J"]<.01

def test_load_exchange_and_batch_ledgers():
    u=inputs(BASE,mesh_mm=10.)
    r=simulate(u,initial_from_probes(u,240,225),OIL,30,180,events=((60,"add",POTATO,30),(120,"replace",RICE,30)))
    assert r["summary"]["max_abs_energy_residual_J"]<.01
    assert r["events"][0]["added_J"]==pytest.approx(.18*3670*30)
    assert r["events"][1]["removed_J"]>0
    for time in (60,120):
        a,b=[v for v in r["rows"] if v["time_s"]==time]
        assert b["lower_pcm_C"]==pytest.approx(a["lower_pcm_C"])
        assert b["load_C"]<a["load_C"]

def test_boiling_inventory_and_cutoff():
    u=inputs(BASE,mesh_mm=10.)
    load=Load(100.,.001)
    r=simulate(u,initial_from_probes(u,240,225),load,99,120,conductance_W_K=10,load_loss_W_K=0)
    assert r["summary"]["termination"]=="water_inventory_exhausted"
    assert r["summary"]["load_C"]==pytest.approx(100)
    assert r["summary"]["load_latent_equivalent_kg"]==pytest.approx(.001)
    assert r["summary"]["max_abs_energy_residual_J"]<.01

def test_full_charge_restart_and_mesh_guard():
    u=inputs(BASE,mesh_mm=10.)
    c=experiment("rice",u);m=mesh(u);t=initial_from_charge(u,c)
    assert np.array_equal(t[:m["pcm_idx"].size],np.asarray(c["mesh"]["final_pcm_C"]).ravel())
    assert t[m["top"]]==c["series"]["pot_C"][-1]
    assert t[m["bottom"]]==c["series"]["absorber_C"][-1]
    with pytest.raises(ValueError):initial_from_charge(replace(u,mesh_mm=5.),c)
    r=evaluate("rice",u,"charge_restart",charge=c)
    json.dumps(r,allow_nan=False)
    assert len(r["matched"])==21
    assert r["summary"]["max_abs_energy_residual_J"]<.01
    assert next(v for v in r["matched"] if v["time_min"]==20)["load_predicted_C"]==pytest.approx(30.4)

def test_potato_protocol_comparison_cutoff():
    r=evaluate("potatoes",inputs(BASE,mesh_mm=10.),"probe_initialized")
    json.dumps(r,allow_nan=False)
    assert len(r["matched"])==18
    assert sum(v["protocol_comparable"] for v in r["matched"])==12
    assert r["events"][0]["time_s"]==660
    assert r["summary"]["max_abs_energy_residual_J"]<.01

def test_invalid_inputs():
    u=inputs(BASE,mesh_mm=10.)
    with pytest.raises(ValueError):simulate(u,initial_from_probes(u,240,225),RICE,110,60)
    with pytest.raises(ValueError):simulate(u,initial_from_probes(u,240,225),RICE,30,60,events=((60,"replace",RICE,30),))
