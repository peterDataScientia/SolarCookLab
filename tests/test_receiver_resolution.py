import json
import numpy as np
import pytest
from solarcooklab.receiver_resolution import audit, phase, phase_residuals, _check, PHASES
from solarcooklab.receiver_assessment import inputs
from solarcooklab.receiver_sensitivity import BASE
from solarcooklab.finned_receiver import experiment


def test_regime_boundary_and_signed_gradient():
    assert [phase(t) for t in (209.9, 210, 219.9, 220)] == [PHASES[0], PHASES[1], PHASES[1], PHASES[2]]
    c = {"matched": [
        {"field": "lower_pcm_C", "time_s": 60., "measured_C": 215., "predicted_C": 225.},
        {"field": "upper_pcm_C", "time_s": 60., "measured_C": 205., "predicted_C": 200.}]}
    rows, groups, gradients = phase_residuals(c)
    assert rows[0]["residual_C"] == 10.
    assert not rows[0]["regime_agreement"]
    assert groups[1]["bias_C"] == 10.
    assert groups[2]["count"] == 0 and groups[2]["rmse_C"] is None
    assert gradients[0]["residual_C"] == 15.


def test_audit_support_checker():
    c = experiment("potatoes", inputs(BASE), prescribed_absorber=True)
    _check(c)
    c["matched"].pop()
    with pytest.raises(RuntimeError, match="Incomplete PCM"):
        _check(c)


def test_audit_smoke():
    r = audit(("potatoes",))
    json.dumps(r, allow_nan=False)
    assert not r["validated"] and not r["parameters_fitted"]
    assert len(r["resolution_rows"]) == 6
    assert len(r["contact_rows"]) == 9
    assert len(r["contact_interactions"]) == 8
    assert len(r["phase_rows"]) == 72
    assert len(r["residual_rows"]) == 264
    assert len(r["gradient_rows"]) == 132
    for axis in ("mesh", "max_step"):
        rows = [x for x in r["resolution_rows"] if x["axis"] == axis]
        assert rows[-1]["lower_pcm_C_numerical_rmse_C"] == 0
        assert rows[-1]["stored_difference_kJ"] == 0
        assert all(np.isfinite(x["upper_pcm_C_numerical_rmse_C"]) for x in rows)
    assert max(x["energy_residual_J"] for x in r["contact_rows"]) < .01
    from solarcooklab.figures import receiver_phase_residual_plot
    fig = receiver_phase_residual_plot(r, "potatoes")
    assert len(fig.axes[0].lines) == 5
