import os
import warnings

import numpy as np
import pandas as pd
import pytest

import phytoclass as pc


def two_class():
    F = pd.DataFrame([[.35, 0, .2, 1], [0, .8, .1, 1]], index=["A", "B"],
                     columns=["p", "q", "r", "Tchla"])
    bounds = pd.DataFrame({"Class": ["A", "A", "B", "B", "A", "B"],
                           "Pig_Abbrev": ["p", "r", "q", "r", "Tchla", "Tchla"],
                           "min": [.1, .05, .2, .02, 1, 1], "max": [.9, .6, 1.1, .4, 1, 1]})
    rng = np.random.default_rng(11)
    C = rng.gamma(1, size=(40, 2))
    S = pd.DataFrame(C @ F.to_numpy() * np.exp(rng.normal(0, .03, (40, 4))), columns=F.columns)
    return F, bounds, C, S


def test_data_and_checks():
    S, F = pc.matrix_checks(pc.load_Sm(), pc.load_Fm())
    assert list(S.columns) == list(F.columns)
    assert "Lut" not in S.columns  # all-zero pigment removed
    lo, hi = pc.default_min_max(pc.load_min_max(), F)
    assert np.all(hi >= lo) and np.all(lo[F.to_numpy() == 0] == 0)


def test_fit_pigments_recovers_exact_data():
    F, bounds, C, _ = two_class()
    S = pd.DataFrame(C @ F.to_numpy(), columns=F.columns)
    fit = pc.fit_pigments(S, F, bounds, n_starts=2)
    assert fit["objective"] < 1e-12
    assert np.abs(fit["Class abundances"].to_numpy() - C).max() < 1e-5


def test_prior_fit_clusters_and_intervals():
    F, bounds, C, S = two_class()
    cl = np.repeat([1, 2], 20)
    fit = pc.fit_pigments_prior(S, F, bounds, clusters=cl, niter=15)
    assert isinstance(fit["F matrix"], dict) and len(fit["F matrix"]) == 2
    assert len(fit["trace"]) == 15
    for k in (1, 2):
        Fk, iv = fit["F matrix"][k], fit["F interval"][k]
        assert np.all(Fk.to_numpy() >= iv["lower"].to_numpy() - 1e-12)
        assert np.all(Fk.to_numpy() <= iv["upper"].to_numpy() + 1e-12)
    frac = fit["Class abundances"].to_numpy()
    assert np.abs(frac / frac.sum(1, keepdims=True) - C / C.sum(1, keepdims=True)).max() < .05
    single = pc.fit_pigments_prior(S, F, bounds, niter=15)
    assert single["trace"] is not None and isinstance(single["F matrix"], pd.DataFrame)
    assert np.all(single["prior"]["shift"] == 0)


def test_simulated_annealing_new_output():
    Sm = pc.load_Sm()
    res = pc.simulated_annealing_new(Sm, verbose=False, anneal=False, test_absent=False)
    for key in ("F matrix", "RMSE", "condition number", "Class abundances", "Figure", "MAE",
                "Error"):
        assert key in res
    assert np.abs(res["Class abundances"].sum(axis=1).to_numpy() - Sm["Tchla"].to_numpy()).max() < 1e-10
    # Reference values from the R implementation (phytoclass 2.3.1.9008, Tchla weight 1).
    assert abs(res["RMSE"] - 0.0268933) < 1e-6
    frac = res["Class abundances"].div(res["Class abundances"].sum(axis=1), axis=0).mean()
    assert abs(frac["Diatoms-2"] - 0.4112) < 2e-3 and abs(frac["Haptophytes"] - 0.2054) < 2e-3


def test_prochlorococcus_data():
    Sp = pc.load_Sp()
    res = pc.simulated_annealing_new(Sp, verbose=False, plot=False)
    assert "Pro" in res["Class abundances"].columns
    assert np.abs(res["Class abundances"].sum(axis=1).to_numpy() - Sp["Tchla"].to_numpy()).max() < 1e-10


def test_samplewise_and_enumerated_solves_agree():
    from phytoclass.engine import Problem
    F, _, C, S = two_class()
    w = np.array([2., 1., 3., 1.])
    import phytoclass.engine as eng
    la, ga, Ca = Problem(S.to_numpy(), w).evaluate(F.to_numpy(), collect=True)
    old = eng._SAMPLEWISE_LIMIT
    eng._SAMPLEWISE_LIMIT = 0  # force the enumerated (GPU-style) solve on the CPU
    try:
        lb, gb, Cb = Problem(S.to_numpy(), w).evaluate(F.to_numpy(), collect=True)
    finally:
        eng._SAMPLEWISE_LIMIT = old
    assert abs(la - lb) < 1e-10 and np.abs(ga - gb).max() < 1e-8 and np.abs(Ca - Cb).max() < 1e-8


@pytest.mark.skipif(os.environ.get("PHYTOCLASS_TEST_GPU") != "true", reason="GPU test disabled")
def test_gpu_matches_cpu():
    F, bounds, _, S = two_class()
    cpu = pc.fit_pigments_prior(S, F, bounds, anneal=False)
    gpu = pc.fit_pigments_prior(S, F, bounds, anneal=False, method="gpu")
    assert np.abs(cpu["F matrix"].to_numpy() - gpu["F matrix"].to_numpy()).max() < 1e-3


# ---- 2.3.1.9007 features -------------------------------------------------
def test_uncertainty_brackets_estimate_and_covers_truth():
    res = pc.simulated_annealing_new(pc.load_Sm(), verbose=False, uncertainty=True, ndraws=300,
                                     plot=False)
    C = res["Class abundances"].to_numpy()
    assert np.all(C >= res["Class abundances lower"].to_numpy() - 1e-9)
    assert np.all(C <= res["Class abundances upper"].to_numpy() + 1e-9)
    assert res["uncertainty"]["method"] == "laplace"
    rng = np.random.default_rng(3)
    F, bounds, _, _ = two_class()
    Ct = rng.exponential(1, (60, 2))
    S = pd.DataFrame(np.maximum(Ct @ F.to_numpy() + rng.normal(0, .01, (60, 4)), 0), columns=F.columns)
    fit = pc.fit_pigments_prior(S, F, bounds, weights=np.ones(4), uncertainty=True, ndraws=400, level=0.95)
    inside = (Ct >= fit["uncertainty"]["lower"].to_numpy()) & (Ct <= fit["uncertainty"]["upper"].to_numpy())
    assert inside.mean() > 0.8


def test_psis_runs_with_diagnostic():
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = pc.simulated_annealing_new(pc.load_Sm(), verbose=False, uncertainty=True,
                                         uncertainty_method="psis", ndraws=300, plot=False)
    assert np.isfinite(res["uncertainty"]["k"]).all() and (res["uncertainty"]["ess"] > 1).all()


def test_prochlorococcus_equals_dv_chla():
    Sp = pc.load_Sp()
    res = pc.simulated_annealing_new(Sp, verbose=False, plot=False)
    assert np.abs(res["Class abundances"]["Pro"].to_numpy() - Sp["Dvchla"].to_numpy()).max() < 1e-12
    assert np.abs(res["Class abundances"].sum(axis=1).to_numpy() - Sp["Tchla"].to_numpy()).max() < 1e-10


def test_estimated_weights_match_r():
    res = pc.simulated_annealing_new(pc.load_Sm(), verbose=False, weighting="estimate", plot=False)
    w = res["weights"]
    assert np.all(np.isfinite(w)) and np.all(w > 0)
    # Reference from the R implementation (2.3.1.9008).
    assert abs(w["Tchla"] - 0.5) < 0.05 and abs(w["Fuco"] - 6.3) < 0.1


def test_typical_column_sets_prior_centre():
    F, bounds, C, S = two_class()
    tab = bounds.copy()
    tab["typical"] = [.5, np.nan, .4, np.nan, 1, 1]
    fit = pc.fit_pigments_prior(S, F, tab, weights=np.ones(4))
    centre = fit["prior"]["centre"]
    assert abs(centre.loc["A", "p"] - .5) < 1e-12 and abs(centre.loc["B", "q"] - .4) < 1e-12
    assert abs(centre.loc["A", "r"] - np.sqrt(.05 * .6)) < 1e-12


def test_compare_models_keeps_present_class():
    rng = np.random.default_rng(4)
    F3 = pd.DataFrame([[.35, 0, 0, 1], [0, .8, 0, 1], [0, .3, .5, 1]], index=["A", "B", "D"],
                      columns=["p", "q", "s", "Tchla"])
    S3 = pd.DataFrame(rng.exponential(1, (50, 3)) @ F3.to_numpy() * np.exp(rng.normal(0, .03, (50, 4))),
                      columns=F3.columns)
    b3 = pd.DataFrame({"Class": ["A", "B", "D", "D", "A", "B", "D"],
                       "Pig_Abbrev": ["p", "q", "q", "s", "Tchla", "Tchla", "Tchla"],
                       "min": [.1, .2, .1, .2, 1, 1, 1], "max": [.9, 1.1, .6, .9, 1, 1, 1]})
    cm = pc.compare_models(S3, {"all": ["A", "B", "D"], "no_D": ["A", "B"]}, F3, b3,
                           do_matrix_checks=False)
    assert cm["model"][0] == "all" and abs(cm["probability"].sum() - 1) < 1e-12


def test_compare_models_sm_matches_r():
    Fm = pc.load_Fm()
    cm = pc.compare_models(pc.load_Sm(), {"full": list(Fm.index),
                                          "no_Syn": [c for c in Fm.index if c != "Syn"]},
                           anneal=False)
    assert cm["model"][0] == "full"
    assert abs(cm.loc[cm["model"] == "no_Syn", "delta"].iloc[0] + 9.132) < 0.01


# ---- 2.3.1.9009 features -------------------------------------------------
def test_bound_widening_reaches_ratio_outside_bounds():
    rng = np.random.default_rng(21)
    F = pd.DataFrame([[1.2, 0, 1], [0, .5, 1]], index=["A", "B"], columns=["p", "q", "Tchla"])
    b = pd.DataFrame({"Class": ["A", "B", "A", "B"], "Pig_Abbrev": ["p", "q", "Tchla", "Tchla"],
                      "min": [.1, .2, 1, 1], "max": [.4, .9, 1, 1]})
    C = rng.exponential(1, (40, 2))
    S = pd.DataFrame(C @ F.to_numpy() * np.exp(rng.normal(0, .02, (40, 3))), columns=F.columns)
    f0 = pc.fit_pigments_prior(S, F, b, weights=np.ones(3), widen_bounds=False, niter=10)
    f1 = pc.fit_pigments_prior(S, F, b, weights=np.ones(3), niter=10)
    row = f1["bounds"]["class"] == "A"
    assert f1["bounds"].loc[row, "widened"].iloc[0] >= 1
    assert f1["F matrix"].loc["A", "p"] > 0.4 and f1["RMSE"] < f0["RMSE"]


def test_prior_sampling_for_intervals():
    F, bounds, C, S = two_class()
    f = pc.fit_pigments_prior(S, F, bounds, weights=np.ones(4), niter=10, uncertainty=True,
                              ndraws=200, hyper_draws=40)
    assert 1 <= f["hyper_samples"] <= 13  # weighted grid over the prior width
    assert np.all(f["uncertainty"]["upper"].to_numpy() >= f["uncertainty"]["lower"].to_numpy())
    S2 = pd.concat([S, S * 1.1], ignore_index=True)
    f2 = pc.fit_pigments_prior(S2, F, bounds, clusters=np.repeat([1, 2], len(S)), weights=np.ones(4),
                               niter=10, uncertainty=True, ndraws=200, hyper_draws=40)
    assert f2["hyper_samples"] == 30


def test_weighted_rmse_reported():
    res = pc.simulated_annealing_new(pc.load_Sm(), verbose=False, anneal=False, plot=False)
    w = res["weights"][res["Error"].columns].to_numpy()
    expect = np.sqrt(np.mean((res["Error"].to_numpy() * w) ** 2))
    assert abs(res["Weighted RMSE"] - expect) < 1e-12 and res["Weighted RMSE"] > res["RMSE"]


def test_anneal_subsample_refits_all_samples():
    F, bounds, C, S = two_class()
    S2 = pd.concat([S] * 6, ignore_index=True) * np.exp(np.random.default_rng(3).normal(0, 0.02, (6 * len(S), S.shape[1])))
    f = pc.fit_pigments_prior(S2, F, bounds, weights=np.ones(4), niter=10, anneal_subsample=30)
    full = pc.fit_pigments_prior(S2, F, bounds, weights=np.ones(4), niter=10, anneal_subsample=np.inf)
    assert f["Class abundances"].shape[0] == len(S2)
    assert np.max(np.abs(f["F matrix"].to_numpy() - full["F matrix"].to_numpy())) < 0.05


def test_chemtax_runs_and_respects_limits():
    Sm = pc.load_Sm()
    r = pc.chemtax(Sm, n_runs=6, keep=2, maxit=200, plot=False)
    assert np.allclose(r["Class abundances"].sum(axis=1).to_numpy(), Sm["Tchla"].to_numpy())
    lim = r["limits"]
    assert np.all(lim["estimate"] >= lim["lower"] * (1 - 1e-9)) and np.all(lim["estimate"] <= lim["upper"] * (1 + 1e-9))
    assert r["runs"]["averaged"].sum() == 2


def test_chemtax_recovers_seeded_truth():
    F, bounds, C, S = two_class()
    exact = pd.DataFrame(C @ F.to_numpy(), columns=F.columns)
    r = pc.chemtax(exact, (F > 0).astype(float), seed_ratios=F, user_defined_min_max=bounds,
                   do_matrix_checks=False, n_runs=4, keep=1, optimizer="lbfgs", plot=False)
    assert np.max(np.abs(r["F matrix"].to_numpy() - F.to_numpy())) < 1e-3
    Sp = pc.load_Sp()
    rp = pc.chemtax(Sp, n_runs=4, keep=2, optimizer="lbfgs", plot=False)
    assert np.allclose(rp["Class abundances"]["Pro"].to_numpy(), Sp["Dvchla"].to_numpy())


def test_simulated_annealing_is_the_new_solver():
    Sm = pc.load_Sm()
    a = pc.simulated_annealing(Sm, verbose=False, anneal=False, plot=False)
    b = pc.simulated_annealing_new(Sm, verbose=False, anneal=False, plot=False)
    assert np.allclose(a["Class abundances"].to_numpy(), b["Class abundances"].to_numpy())


def test_sd_reporting_and_convergence_plot():
    Sm = pc.load_Sm()
    r = pc.simulated_annealing(Sm, verbose=False, uncertainty=True, ndraws=200, niter=10)
    assert r["uncertainty"]["level"] == 0.6827
    assert r["Class abundances sd"].shape == r["Class abundances"].shape
    assert "sd" in r["F interval"]
    assert set(r["F_mat_iter"].columns) == {"iter", "phyto", "pigment", "ratio"}
    assert r["F_mat_iter"]["iter"].max() == 10
    assert r["converge_plot"] is not None and r["prior_plot"] is not None


# 3.0.0.9001: curvature, precision, class groups, correlation, ratio-only,
# fixed-ratio uncertainty, analytic interval level, trade_limits.
def _two_class():
    rng = np.random.default_rng(11)
    F = pd.DataFrame([[.35, 0, .2, 1], [0, .8, .1, 1]], index=["A", "B"],
                     columns=["p", "q", "r", "Tchla"])
    b = pd.DataFrame({"k": ["A", "A", "B", "B", "A", "B"], "p": ["p", "r", "q", "r", "Tchla", "Tchla"],
                      "l": [.1, .05, .2, .02, 1, 1], "u": [.9, .6, 1.1, .4, 1, 1]})
    C = rng.gamma(1, size=(40, 2))
    S = pd.DataFrame(C @ F.to_numpy() * np.exp(rng.normal(0, .03, (40, 4))), columns=F.columns)
    return S, F, b


@pytest.mark.parametrize("cv", ["gauss_newton", "hessian"])
def test_curvature_groups_correlation(cv):
    S, F, b = _two_class()
    r = pc.fit_pigments_prior(S, F, b, niter=10, uncertainty=True, ndraws=200, curvature=cv,
                                      class_groups={"AB": ["A", "B"]})
    p = r["precision"]
    assert len(p) == 1 and p["curvature"].iloc[0] == cv and p["condition"].iloc[0] >= 1
    u = r["uncertainty"]
    corr = u["correlation"].to_numpy()
    assert np.allclose(corr, corr.T) and np.allclose(np.diag(corr), 1)
    assert u["groups"]["sd"].shape == (len(S), 1)
    assert u["ratio_only"]["sd"].shape == u["sd"].shape
    assert np.median(u["ratio_only"]["sd"]) <= np.median(u["sd"]) + 1e-12
    assert np.all(u["groups"]["sd"].to_numpy()[:, 0] <= u["sd"].to_numpy().sum(axis=1) + 1e-12)
    if cv == "gauss_newton":
        assert p["clipped"].iloc[0] == 0


def test_interval_level_and_fixed_ratios():
    S, F, b = _two_class()
    i68 = pc.fit_pigments_prior(S, F, b, anneal=False)
    i95 = pc.fit_pigments_prior(S, F, b, anneal=False, level=0.95)
    w = lambda r: np.log(r["F interval"]["upper"].loc["A", "p"] / r["F interval"]["lower"].loc["A", "p"])
    assert abs(w(i95) / w(i68) - 1.959964 / 0.999971) < 0.02
    bfix = b.copy()
    bfix["l"] = bfix["u"] = [.35, .2, .8, .1, 1, 1]
    fx = pc.fit_pigments_prior(S, F, bfix, uncertainty=True, ndraws=100)
    assert fx["uncertainty"]["method"] == "fixed ratios"
    assert np.median(fx["uncertainty"]["sd"].to_numpy()) > 0


def test_trade_limits_preserves_fit():
    with pytest.warns(UserWarning, match="cannot be separated"):
        r = pc.simulated_annealing(pc.load_Sp(), verbose=False, plot=False, niter=20,
                                   class_groups={"DH": ["Diatoms-2", "Haptophytes"]})
    tl = pc.trade_limits(r)
    pairs = tl["pairs"]
    assert len(pairs) and pairs.equals(r["identifiability"])
    assert (pairs["min_shift"] <= 0).all() and (pairs["max_shift"] >= 0).all()
    C = r["Class abundances"]
    assert np.allclose(r["Group abundances"]["DH"], C["Diatoms-2"] + C["Haptophytes"])
    top = pairs.iloc[0]
    assert top["min_shift"] < 0 and top["donor_low"] < top["donor_now"] < top["donor_high"]
    F = r["F matrix"]
    C = C[list(F.index)]
    base = C.to_numpy() @ F.to_numpy()
    bb = r["bounds"]

    def shifted(a):
        C2, F2 = C.copy(), F.copy()
        C2[top["receiver"]] = C[top["receiver"]] + a * C[top["donor"]]
        C2[top["donor"]] = (1 - a) * C[top["donor"]]
        F2.loc[top["donor"]] = (F.loc[top["donor"]] - a * F.loc[top["receiver"]]) / (1 - a)
        return C2, F2
    for a in (top["min_shift"] * (1 - 1e-9), top["max_shift"] * (1 - 1e-9)):
        C2, F2 = shifted(a)
        assert np.max(np.abs(C2.to_numpy() @ F2.to_numpy() - base)) < 1e-9 * base.max()
        vals = np.array([F2.loc[c, p] for c, p in zip(bb["class"], bb["pigment"])])
        assert np.all(vals >= bb["min_used"] * (1 - 1e-6)) and np.all(vals <= bb["max_used"] * (1 + 1e-6))
        assert (C2.to_numpy() >= -1e-9).all()
    # Same range, and the warning remains, from the low end of the range.
    C2, F2 = shifted(top["max_shift"] * (1 - 1e-9))
    moved = dict(r, **{"F matrix": F2, "Class abundances": C2})
    p2 = pc.trade_limits(moved)["pairs"]
    row = p2[(p2["receiver"] == top["receiver"]) & (p2["donor"] == top["donor"])].iloc[0]
    assert abs(row["median_points"] - top["median_points"]) < 1e-4 * top["median_points"]
    with pytest.warns(UserWarning, match="cannot be separated"):
        from phytoclass.identifiability import _identifiability_warning
        _identifiability_warning(p2, 10)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        pc.simulated_annealing(pc.load_Sp(), verbose=False, plot=False, niter=5,
                               identifiability_threshold=np.inf, test_absent="off")


def test_clusters_duplicates_correlation_prior_sd():
    Sp = pc.load_Sp()
    rc = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=10,
                                clusters=np.tile([1, 2], len(Sp))[:len(Sp)],
                                identifiability_threshold=np.inf)
    tc = pc.trade_limits(rc)
    assert isinstance(tc["range"], dict) and len(tc["range"]) == 2
    assert {"worst_cluster", "worst_cluster_points"} <= set(tc["pairs"].columns)
    assert len(tc["by_cluster"]) == 2 * len(tc["pairs"])
    with pytest.warns(UserWarning, match="repeated"):
        d = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=5, uncertainty=True, ndraws=50,
                                   correlation=False, identifiability_threshold=np.inf,
                                   class_groups={"D": ["Diatoms-2", "Diatoms-2"]})
    assert np.allclose(d["Group abundances"]["D"], d["Class abundances"]["Diatoms-2"])
    assert d["uncertainty"]["correlation"] is None
    mm = pc.load_min_max().copy()
    mm["sd_log"] = np.nan
    mm.loc[(mm.iloc[:, 0] == "Haptophytes") & (mm.iloc[:, 1] == "X19hex"), "sd_log"] = 0.2
    ps = pc.simulated_annealing(Sp, user_defined_min_max=mm, verbose=False, plot=False, anneal=False,
                                identifiability_threshold=np.inf)
    sd = ps["prior"]["sd_log"]
    assert abs(sd.loc["Haptophytes", "X19hex"] - 0.2) < 1e-12 and sd.loc["Haptophytes", "Fuco"] > 0.2


def test_sole_marker_not_widened():
    rng = np.random.default_rng(21)
    F = pd.DataFrame([[.4, 0, .3, 1], [0, .05, 0, 1]], index=["A", "B"], columns=["p", "q", "r", "Tchla"])
    b = pd.DataFrame({"k": ["A", "A", "B", "A", "B"], "p": ["p", "r", "q", "Tchla", "Tchla"],
                      "l": [.1, .1, .2, 1, 1], "u": [1, 1, 1, 1, 1]})
    S = pd.DataFrame(rng.gamma(1, size=(40, 2)) @ F.to_numpy() * np.exp(rng.normal(0, .03, (40, 4))),
                     columns=F.columns)
    pattern = (F > 0).astype(float)
    f0 = pc.fit_pigments_prior(S, pattern, b, niter=10)
    f1 = pc.fit_pigments_prior(S, pattern, b, niter=10, widen_sole_markers=True)
    r0 = f0["bounds"][f0["bounds"]["class"] == "B"].iloc[0]
    r1 = f1["bounds"][f1["bounds"]["class"] == "B"].iloc[0]
    assert r0["min_used"] == r0["min"] and r0["widened"] == 0
    assert r1["min_used"] < r1["min"] and r1["widened"] > 0



def test_absent_groups_modes():
    Sp = pc.load_Sp()
    with pytest.warns(UserWarning, match="do not support"):
        w = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=10, identifiability_threshold=np.inf)
    t = w["absent_test"]
    syn = t[t["class"] == "Syn"].iloc[0]
    assert syn["favours_removal"] and not t["removed"].any() and "Syn" in w["F matrix"].index
    tested = t.dropna(subset=["delta_log_evidence"])
    assert np.allclose(tested["delta_log_evidence"], tested["delta_fit"] + tested["delta_penalty"])
    r = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=10, identifiability_threshold=np.inf,
                               test_absent="remove", uncertainty=True, ndraws=50)
    removed = set(r["absent_test"].loc[r["absent_test"]["removed"], "class"])
    assert "Syn" in removed and "Dinoflagellates-1" not in removed
    assert (r["Class abundances"]["Syn"] == 0).all() and r["Class abundances sd"]["Syn"].isna().all()
    assert "Syn" not in r["F matrix"].index
    rt = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=5, identifiability_threshold=np.inf, test_absent=True)
    assert rt["absent_test"]["removed"].any()
    for off in ("off", False):
        o = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=5, identifiability_threshold=np.inf, test_absent=off)
        assert "absent_test" not in o and "Syn" in o["F matrix"].index
        assert list(o["Class abundances"].columns) == list(r["Class abundances"].columns)


def test_absent_regressions():
    rng = np.random.default_rng(4)
    Fr = pc.load_Fm().copy()
    Fr[Fr > 0] = 1
    Sr = pd.DataFrame(rng.uniform(0.5, 1, (30, len(Fr))) @ (Fr.to_numpy() * 0.3 + (Fr.columns == "Tchla") * 0.7 * Fr.to_numpy()),
                      columns=Fr.columns)
    r = pc.simulated_annealing(Sr, Fr, do_matrix_checks=False, verbose=False, plot=False, niter=5,
                               test_absent="remove", identifiability_threshold=np.inf)
    assert len(r["absent_test"]) == 0
    big = pd.concat([pc.load_Sm()] * 4, ignore_index=True)
    big["Per"] = 0.0
    big.loc[6, "Per"] = 0.01
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rb = pc.simulated_annealing(big, verbose=False, plot=False, niter=5, identifiability_threshold=np.inf)
    assert "Dinoflagellates-1" in rb["F matrix"].index and "Per" in rb["F matrix"].columns


def test_detected_unique_marker_keeps_group():
    Sm = pc.load_Sm()
    with pytest.warns(UserWarning, match="kept for the whole dataset"):
        t = pc.simulated_annealing(Sm, verbose=False, plot=False, niter=10, identifiability_threshold=np.inf)["absent_test"]
    row = t[t["class"] == "Dinoflagellates-1"].iloc[0]
    assert not row["removed"] and "Per detected in 1 of 29 samples (rare)" in row["note"]
    with pytest.warns(UserWarning, match="removed by the evidence test"):
        tr = pc.simulated_annealing(Sm, verbose=False, plot=False, niter=10, identifiability_threshold=np.inf,
                                    rare_marker="test", test_absent="remove")["absent_test"]
    assert tr.loc[tr["class"] == "Dinoflagellates-1", "removed"].iloc[0]
    t2 = pc.simulated_annealing(Sm, verbose=False, plot=False, niter=10, identifiability_threshold=np.inf,
                                detection_limit={"Per": 0.05}, test_absent="remove")["absent_test"]
    row2 = t2[t2["class"] == "Dinoflagellates-1"].iloc[0]
    assert row2["note"] == "tested" and row2["removed"]



def test_prior_sd_equivalence_and_pigment_sd():
    Sp = pc.load_Sp()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        F0 = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=5, test_absent="off")["F matrix"]
        psd = pd.DataFrame(np.nan, index=F0.index, columns=F0.columns)
        psd.loc["Syn", "Zea"] = 0.1
        mm = pc.load_min_max().copy()
        mm["sd_log"] = np.nan
        mm.loc[(mm.iloc[:, 0] == "Syn") & (mm.iloc[:, 1] == "Zea"), "sd_log"] = 0.1
        for wt in ("bounded", "estimate"):
            a = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=5, prior_sd=psd, weighting=wt)
            b = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=5, user_defined_min_max=mm, weighting=wt)
            assert a["absent_test"].equals(b["absent_test"])
            assert np.allclose(a["Class abundances"].to_numpy(), b["Class abundances"].to_numpy(), atol=1e-10)
        rng = np.random.default_rng(9)
        F = pd.DataFrame([[.4, 0, .3, 1], [0, .5, .2, 1]], index=["A", "B"], columns=["p", "q", "r", "Tchla"])
        b2 = pd.DataFrame({"k": ["A", "A", "B", "B", "A", "B"], "p": ["p", "r", "q", "r", "Tchla", "Tchla"],
                           "l": [.1, .1, .1, .05, 1, 1], "u": [1, 1, 1, 1, 1, 1]})
        rel = np.tile([0.02, 0.2], 20)
        X = rng.gamma(2, size=(40, 2)) @ F.to_numpy()
        S = pd.DataFrame(np.maximum(X * (1 + rng.standard_normal(X.shape) * rel[:, None]), 0), columns=F.columns)
        r = pc.simulated_annealing(S, (F > 0).astype(float), user_defined_min_max=b2, do_matrix_checks=False,
                                   verbose=False, plot=False, niter=5, uncertainty=True, ndraws=200,
                                   pigment_sd=S.to_numpy() * rel[:, None], test_absent="off")
        nz = r["uncertainty"]["noise"]
        assert nz["measurement_share"].iloc[0] > 0 and nz["model_error_var"].iloc[0] >= 0
        rs = r["Class abundances sd"].to_numpy() / r["Class abundances"].sum(axis=1).to_numpy()[:, None]
        assert np.median(rs[rel == 0.2]) > np.median(rs[rel == 0.02])


def test_dv_chla_uncertainty_reaches_prochlorococcus():
    Sp = pc.load_Sp()

    def pro_sd(ps):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = pc.simulated_annealing(Sp, verbose=False, plot=False, niter=5, uncertainty=True,
                                       ndraws=200, pigment_sd=ps, seed=1)
        C = r["Class abundances"]
        pro = [c for c in C.columns if c.startswith("Pro")][0]
        return np.nanmedian(r["Class abundances sd"][pro] / C[pro])

    assert abs(pro_sd({"Dvchla": 0.2}) - 0.2) < 0.04
    assert pro_sd({"Tchla": 0.2}) < 1e-8
    assert abs(pro_sd({"Dvchla": 0.2, "Tchla": 0.05}) - 0.2) < 0.04


def test_cluster_markers():
    z = pc.cluster_markers(pc.load_Sm(), verbose=False)
    assert z["k"] == 1 and (z["labels"] == 1).all()
    here = os.path.join(os.path.dirname(__file__), "data")
    S = pd.read_csv(os.path.join(here, "two_regimes.csv"))
    F = pd.read_csv(os.path.join(here, "Fm_unit.csv"), index_col=0)
    z = pc.cluster_markers(S, F, kmax=2, do_matrix_checks=False, verbose=False)
    t = z["test"]
    assert z["k"] == 2 and np.bincount(z["labels"])[1:].min() >= 25
    assert t["gain"].iloc[1] > 2 * t["gain_se"].iloc[1]


def test_cluster_markers_one_feature():
    S = pc.load_Sp()
    S = pd.concat([S[[c for c in S.columns if c in pc.load_Fm().columns]]] * 3, ignore_index=True)
    z = pc.cluster_markers(S, kmax=2, min_n=20, folds=3, verbose=False)
    assert z["features"].shape[1] == 1 and z["k"] in (1, 2)
