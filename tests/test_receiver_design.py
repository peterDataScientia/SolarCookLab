import json
import pytest
from solarcooklab.receiver_design import pareto,screen,DESIGNS


def test_pareto_strict_dominance():
    a=dict(worst_stored_kJ=100.,worst_uniformity_sd_C=10.,worst_melt_proxy=.8,fin_mass_kg=.3)
    b={**a,"worst_stored_kJ":90.}
    c={**a,"fin_mass_kg":.2,"worst_uniformity_sd_C":12.}
    assert pareto([a,b,c,a])==[True,False,True,True]
    assert len(DESIGNS)==15


def test_design_screen_smoke():
    r=screen(("potatoes",),("baseline",))
    json.dumps(r,allow_nan=False)
    assert r["new_evaluations"]==2 and r["reused_evaluations"]==0
    c=r["candidate_rows"][0]
    assert c["pareto"] and c["storage_change_from_baseline_kJ"]==0
    assert c["worst_stored_kJ"]==min(x["stored_kJ"] for x in r["scenario_rows"])
    assert c["worst_uniformity_sd_C"]==max(x["uniformity_sd_C"] for x in r["scenario_rows"])
    assert c["worst_melt_proxy"]==min(x["melt_proxy"] for x in r["scenario_rows"])
    assert all(0<=x["melt_proxy"]<=1 and x["uniformity_sd_C"]>=0 for x in r["scenario_rows"])
    from solarcooklab.figures import receiver_design_plot
    assert receiver_design_plot(r).axes
