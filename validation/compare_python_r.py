import warnings, numpy as np, pandas as pd, phytoclass as pc
rows = []
for d in ["Sm", "Sp"]:
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r = pc.simulated_annealing(getattr(pc, "load_" + d)(), verbose=False, plot=False, uncertainty=True, ndraws=1000,
                                   class_groups={"DH": ["Diatoms-2", "Haptophytes"]})
    warned = any("separated" in str(w.message) for w in wl)
    rd = lambda n: pd.read_csv(f"out/R_{d}_{n}.csv", index_col=0)
    A, Ar = r["Class abundances"], rd("abund"); A.index = Ar.index
    tot = Ar.sum(axis=1)
    Fp, Fr = r["F matrix"], rd("F")
    idp, idr = r["identifiability"], pd.read_csv(f"out/R_{d}_ident.csv")
    m = idr.merge(idp, on=["receiver", "donor"], suffixes=("_r", "_p"))
    sdp, sdr = r["Class abundances sd"], rd("sd"); sdp.index = sdr.index
    G, Gr = r["Group abundances"], rd("group")
    corp, corr = r["uncertainty"]["correlation"], rd("cor")
    prp, prr = r["precision"], rd("prec")
    rows.append(dict(data=d,
        abund_max_diff_pts=float((A[Ar.columns] - Ar).abs().div(tot, axis=0).max().max() * 100),
        F_max_rel_diff=float(((Fp.loc[Fr.index, Fr.columns] - Fr).abs() / Fr.where(Fr > 0)).max().max()),
        ident_pairs_R=len(idr), ident_pairs_Py=len(idp), ident_points_max_diff=float((m.median_points_r - m.median_points_p).abs().max()),
        group_max_diff_pts=float((G["DH"].to_numpy() - Gr["DH"].to_numpy()).__abs__().max() / tot.min() * 100),
        sd_median_ratio_Py_over_R=float(np.nanmedian((sdp[sdr.columns] / sdr).to_numpy())),
        cor_max_diff=float((corp.loc[corr.index, corr.columns] - corr).abs().max().max()),
        condition_rel_diff=float(abs(prp["condition"].iloc[0] / prr["condition"].iloc[0] - 1)),
        warning_py=warned))
print(pd.DataFrame(rows).T.to_string())
