"""Figure 2 is drawn from the aggregate release alone in both styles: QTc per 50 ms (the per-10-ms estimates and limits
raised to the fifth power) and an asterisk exactly where the model-based 95% CI excludes 1 (Wald P < 0.05)."""
from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from kcnh2_breakthrough.figures import display_figures as D
from kcnh2_breakthrough.figures.aggregates import Aggregates

RELEASE = Path(__file__).resolve().parents[1] / "aggregates"
MODELS = ("multivariable_without", "multivariable_with")


@pytest.fixture(scope="module")
def A():
    return Aggregates(RELEASE)


def by_gid(fig, prefix):
    return {a.get_gid().split(":", 1)[1]: a for a in fig.findobj() if (a.get_gid() or "").startswith(prefix)}


def test_asterisks_follow_the_p_values(A):
    fig = D.multivariable_figure(A, "author_review")
    marked = set(by_gid(fig, "asterisk:"))
    plt.close(fig)
    coefs = {m: A.values["models"][m]["coefficients"] for m in MODELS}
    expected = {f"{m}:{t}" for m in MODELS for t, r in coefs[m].items() if r["p"] < D.MARKER_P}
    assert marked == expected
    assert expected == {f"{m}:{t}" for m in MODELS for t, r in coefs[m].items() if r["lower"] > 1 or r["upper"] < 1}
    if not A.values["synthetic"]:                 # release 2.13: QTc in both models and peak tail current
        assert marked == {"multivariable_without:qtc_per_10ms", "multivariable_with:qtc_per_10ms",
                          "multivariable_with:peak_tail"}


def test_qtc_is_drawn_per_50_ms_and_the_other_terms_unchanged(A):
    fig = D.multivariable_figure(A, "author_review")
    lines, points = by_gid(fig, "ci:"), by_gid(fig, "hr:")
    plt.close(fig)
    for m in MODELS:
        for t, r in A.values["models"][m]["coefficients"].items():
            k = 5 if t == "qtc_per_10ms" else 1
            lo, hi = lines[f"{m}:{t}"].get_xdata()
            hr = points[f"{m}:{t}"].get_offsets()[0][0]
            assert math.isclose(hr, math.exp(k * r["coef"]), rel_tol=1e-9)
            assert math.isclose(lo, math.exp(k * (r["coef"] - D.Z95 * r["se"])), rel_tol=1e-9)
            assert math.isclose(hi, math.exp(k * (r["coef"] + D.Z95 * r["se"])), rel_tol=1e-9)
            assert (lo, hr, hi) == pytest.approx((r["lower"] ** k, r["hr"] ** k, r["upper"] ** k), rel=1e-12)


def test_numbers_style_is_the_earlier_design(A):
    fig = D.multivariable_figure(A, "numbers")
    texts = [t.get_text() for t in fig.findobj(matplotlib.text.Text)]
    assert not by_gid(fig, "asterisk:")
    plt.close(fig)
    assert "QTc (per 10 ms)" in texts and "QTc (per 50 ms)" not in texts
    for m in MODELS:
        assert D.hr_ci(A.values["models"][m]["coefficients"]["qtc_per_10ms"]) in texts


def test_legends_state_the_scale_and_the_rule(A):
    review = D.legends(A, "author_review")["Figure2"][1]
    assert "QTc (per 50 ms)" in review and "raised to the fifth power" in review
    assert "An asterisk denotes a 95% CI excluding 1 (Wald P < 0.05)." in review
    earlier = D.legends(A, "numbers")["Figure2"][1]
    assert "QTc (per 10 ms)" in earlier and "asterisk" not in earlier


def test_unknown_style_is_refused(A):
    with pytest.raises(ValueError, match="Figure 2 style"):
        D.multivariable_figure(A, "per_50_ms")
