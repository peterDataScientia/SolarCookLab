import pytest
from solarcooklab.performance import compare_curves,water_delivery,cooking_power
from solarcooklab.reference_data import reference_case

def test_comparison():
    r=compare_curves([0,1,2,3],[10,12,14,16],[0,2],[11,15],source="test",case_role="held_out")
    assert r["matched"]==3 and r["coverage_fraction"]==.75
    assert r["rmse_C"]==pytest.approx(1)
    assert r["bias_C"]==pytest.approx(1)
    assert r["outside_prediction_support"]==[3]
    assert not r["validated"]

def test_delivery():
    r=water_delivery([0,600,1200],[25,31,28],1)
    assert r["mean_signed_power_W"]==pytest.approx(4186*3/1200)
    assert r["intervals"][1]["signed_water_power_W"]<0

def samples(wind=.5):
    rows=[]
    for day in ("2026-01-01","2026-01-02","2026-01-03"):
        w=30.
        for j in range(13):
            rows.append(dict(date=day,solar_time_s=36000+j*600,water_C=w,ambient_C=25,insolation_W_m2=700,wind_m_s=wind))
            w+=600*(80-.8*(w-25))/(2*4186)
    return rows

def test_standard_math_and_flags():
    r=cooking_power(samples(),2,2/7,100,source="synthetic",insolation_plane_confirmed=True,data_kind="synthetic")
    assert r["screened_count"]==36 and r["screened_days"]==3
    assert r["fit"]["r2"]==pytest.approx(1)
    assert r["intervals"][0]["power_W"]==pytest.approx(76)
    assert r["fit"]["power_at_50_W"]>0
    assert not r["numerical_screen_pass"] and not r["certified"]
    r=cooking_power(samples(2.6),2,2/7,100,source="test",insolation_plane_confirmed=True)
    assert r["screened_count"]==0
    with pytest.raises(ValueError): cooking_power(samples(),2,2/7,100,source="test")

def test_literature_data():
    a=reference_case("2013-03-06");b=reference_case("2013-03-07")
    assert len(a["rows"])==len(b["rows"])==9
    assert a["rows"][7]["water_C"]==96 and b["rows"][6]["water_C"]==95
    assert a["rows"][0]["reported_insolation_W_m2"]==604.61
