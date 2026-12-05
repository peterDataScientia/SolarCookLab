import json
from solarcooklab.receiver_forward import audit,SHORTLIST


def test_forward_verification_smoke():
    r=audit(names=("potatoes",),designs=("baseline",),contacts=("baseline_contact",))
    json.dumps(r,allow_nan=False)
    assert len(r["scenario_rows"])==4 and len(r["mesh_rows"])==2
    assert len(SHORTLIST)==4 and not r["validated"] and not r["parameters_fitted"]
    for row in r["scenario_rows"]:
        assert row["duration_s"]==6600 and row["termination"]=="schedule_end"
        assert row["stored_kJ_delta_baseline"]==0
        assert row["energy_residual_J"]<.01
        if row["mode"]=="solar_forward":
            assert row["absorbed_solar_energy_kJ"]>0
            assert row["boundary_energy_kJ"] is None
            assert 0<row["modeled_pcm_gain_per_incident"]<1
            assert row["absorber_rmse_C"] is not None
            assert abs(row["incident_ledger_error_J"])<row["incident_solar_kJ"]*.1
        else:
            assert row["boundary_energy_kJ"]>0
            assert row["absorbed_solar_energy_kJ"] is None
            assert row["absorber_rmse_C"] is None
    assert all(x["shortlist_pareto"] for x in r["summary_rows"])
    from solarcooklab.figures import receiver_forward_plot
    assert receiver_forward_plot(r).axes
