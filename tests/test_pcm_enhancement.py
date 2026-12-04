import pytest
from dataclasses import asdict
from solarcooklab.project import template
from solarcooklab.storage import StorageSpec
from solarcooklab.pcm_enhancement import search_pcm
S=StorageSpec("Synthetic PCM",900,2000,.2,20,"Synthetic","Test module",cells=4,solidus_C=59,liquidus_C=61,latent_heat_J_kg=150000,liquid_cp_J_kgK=2200,liquid_k_W_mK=.25)
def project():
    p=template();p["storage"]=asdict(S)
    p["stages"][1]["thermal_overrides"]={"water_kg":1}
    p["stages"][1]["initial_temperatures_C"]={"pot":25,"water":25}
    return p

def test_grid_reference_and_conservation():
    r=search_pcm(project(),[1,3],[60,70],[20,30])
    assert r["grid_size"]==8 and r["evaluated"]==8 and len(r["references"])==2
    assert not r["excluded"]
    for row in r["ranking"]:
        assert row["energy_residual_J"]<.1 and row["storage_residual_J"]<.1
        ref=min(r["references"],key=lambda x:abs(x["mass_kg"]-row["storage_mass_kg"]))
        assert ref["mass_kg"]==pytest.approx(row["storage_mass_kg"])
        spec=r["projects"][row["id"]]["storage"]
        assert spec["liquidus_C"]-spec["solidus_C"]==2
        assert spec["latent_heat_J_kg"]==S.latent_heat_J_kg
        assert spec["conductivity_W_mK"]==pytest.approx(S.conductivity_W_mK*row["conductivity_factor"])
        assert spec["liquid_k_W_mK"]==pytest.approx(S.liquid_k_W_mK*row["conductivity_factor"])

def test_limits_and_invalid_grid():
    r=search_pcm(project(),[1],[60],[20],max_storage_mass_kg=1)
    assert r["evaluated"]==0 and r["excluded"][0]["reason"]=="Storage mass limit"
    with pytest.raises(ValueError): search_pcm(project(),[0],[60],[20])
    with pytest.raises(ValueError): search_pcm(project(),range(1,51),[60],[20])
