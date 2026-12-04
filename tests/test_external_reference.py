import pytest
from solarcooklab.external_reference import epa_audit,salt_audit,salt_enthalpy_kJ_kg

def test_epa_published_regression():
    r=epa_audit()
    for name,n,p,r2 in (("panel",53,25.331841,.910254),("box",30,64.753901,.805472),("parabolic",31,197.584105,.902421)):
        c=r["cases"][name]
        assert c["observations"]==n
        assert c["power_at_50_W"]==pytest.approx(p,abs=1e-5)
        assert c["r2"]==pytest.approx(r2,abs=1e-6)
    assert not r["certified"]

def test_salt_apparent_cp():
    assert salt_enthalpy_kJ_kg(120)-salt_enthalpy_kJ_kg(110)==pytest.approx(41)
    assert salt_enthalpy_kJ_kg(220)-salt_enthalpy_kJ_kg(210)==pytest.approx(120)
    assert salt_enthalpy_kJ_kg(230)-salt_enthalpy_kJ_kg(220)==pytest.approx(16)

def test_salt_energy_and_duration():
    r=salt_audit()
    for name,stored,useful,incident,n in (("potatoes",730.125,291.2,5885.005101555546,18),("rice",720.145,280.32,4910.97321134098,21)):
        c=r["cases"][name]
        assert c["stored_kJ"]==pytest.approx(stored)
        assert c["above_210_kJ"]==pytest.approx(useful)
        assert c["incident_trapezoid_kJ"]==pytest.approx(incident)
        assert c["charging_observations"]==12 and c["cooking_observations"]==n
        assert c["charge_duration_min"]==110
    assert not r["validated"]
