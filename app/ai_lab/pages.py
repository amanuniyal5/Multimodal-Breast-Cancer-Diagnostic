"""AI-lab pages of ReceptorCheck: what the models learn, how they compare, what improves them and when to trust them.

All inputs are committed out-of-fold predictions and result tables (fixed site-grouped splits); user choices are
recomputed live (AUC, paired bootstrap, ECE, conformal coverage, selective accuracy).
"""
import json
import os

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

from ai_lab import METHOD, TASK, all_predictions, auc, csv, ece, encoder_labels, reliability_table, site_of

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = os.path.join(HERE, "cases")
VERDICT_COLOR = alt.Scale(domain=["better", "no change", "worse"], range=["#2e9d4f", "#8a8f98", "#d1495b"])
FAMILY_COLOR = alt.Scale(domain=["encoder, mean pool", "encoder, mean + SD pool", "pooling", "MIL head"],
                         range=["#4c78a8", "#72b7b2", "#f2a541", "#b279a2"])
W = "stretch"


def tlabel(t):
    return TASK.get(t, t)


def verdict(lo, hi):
    return "better" if lo > 0 else "worse" if hi < 0 else "no change"


# ----------------------------------------------------------------------------------------------------------------
def overview():
    st.title("ReceptorCheck · AI lab")
    st.caption("What do H&E foundation models learn, which modelling choices matter, and when can a prediction be "
               "trusted? Every number is out-of-fold on TCGA-BRCA with site-grouped folds (the patient's hospital is "
               "never in the training data). Research demo; not a medical device.")

    sub = csv("bench", "x1_subset", "aucs.csv")
    er = sub[sub.task == "ER_IHC"].set_index("encoder").auc
    x2 = csv("bench", "x2", "aucs.csv").query("task == 'ER_IHC'").set_index("method")
    soft = csv("bench", "x4", "noisy_linear.csv").query("variant == 'soft' and scored_vs == 'ER_IHC'")
    sid = csv("bench", "x4", "site_std_hospital_id.csv").query("encoder == 'uni_v1'").set_index("features").accuracy
    tau = csv("week3", "h_tau.csv")
    cur = csv("bench", "x1", "curves.csv").astype({"n_train": str}).query("task == 'ER_IHC'").groupby(["encoder", "n_train"]).auc.mean()

    c = st.columns(4)
    c[0].metric("Pathology FM vs ImageNet (ER AUC, 436-patient subset)", f"{er['uni_v1']:.3f}", f"{er['uni_v1'] - er['resnet50']:+.3f} vs ResNet-50")
    c[1].metric("Mean + SD vs mean pooling (UNI)", f"{x2.loc['meanstd', 'auc']:.3f}",
                f"{x2.loc['meanstd', 'diff_vs_mean']:+.3f}, no training")
    c[2].metric("Soft latent-class labels (ER, scored vs IHC)", f"{soft.diff_vs_plain.min():+.3f} to {soft.diff_vs_plain.max():+.3f}",
                f"{len(soft)} encoders")
    c[3].metric("Label-efficient slide encoder", f"TITAN {cur['titan', '25']:.3f}", f"UNI {cur['uni_v1', '25']:.3f} with 25 labels", delta_color="off")
    c = st.columns(4)
    c[0].metric("Hospital identity after per-site standardisation", f"{sid['site_std']:.1%}",
                f"{(sid['site_std'] - sid['plain']) * 100:+.1f} pts (from {sid['plain']:.1%})",
                delta_color="inverse")
    c[1].metric("Leaderboard winner changes with the label", f"{tau.P_top1_differs.min():.0%}-{tau.P_top1_differs.max():.0%}",
                "of bootstraps", delta_color="off")
    by = csv("bench", "x6", "conformal_by_site.csv").query("task == 'ER_IHC' and kind == 'standard' and n >= 20")
    c[2].metric("Conformal coverage, target 90 %", "0.90 overall", f"{by.coverage.min():.2f}-{by.coverage.max():.2f} per hospital",
                delta_color="off")
    g = csv("week3", "g_transfer.csv").query("label == 'ER_IHC'").set_index(["train", "test"])
    c[3].metric("Calibration under FFPE → frozen shift (ECE)", f"{g.loc[('DX', 'TS'), 'ece']:.2f}",
                f"from {g.loc[('DX', 'DX'), 'ece']:.2f}", delta_color="inverse")

    st.subheader("Better / worse at a glance")
    st.markdown("""
| Modelling choice | Effect | Page |
|---|---|---|
| Pathology foundation model instead of ImageNet ResNet-50 | **better** by 0.11-0.18 AUC | Benchmark |
| Mean + SD pooling instead of mean pooling | **better** (+0.024, UNI and CONCH), equal to trained MIL heads | Training choices |
| Soft labels from a latent-class model of several tests | **better** (+0.015 to +0.028 ER, 3 encoders) | Training choices |
| Per-hospital feature standardisation | removes hospital identity **without losing AUC** | Training choices, Representations |
| Slide-level pretraining (TITAN) with 25 labels | **better** than patch encoders with 25 labels | Benchmark |
| Newer / larger encoders, complex MIL heads, encoder fusion, multi-magnification | **no gain** | Benchmark, Training choices |
| Domain-adversarial training (DANN), noise-robust losses | **no gain**; DANN keeps hospital identity | Training choices |
| MC-dropout / half-bag uncertainty | **no better** than \\|p − 0.5\\| | Reliability |
| Calibration transferred across domains | **worse**: ECE 0.09 → 0.23 | Reliability |
| Benchmarks with a single reference label | **unstable** winners | Benchmark |
""")
    st.info("Use the pages on the left: **Model inspector** (one patient, all models), **Benchmark**, **Training "
            "choices**, **Reliability lab**, **Representations**. The original clinical second-reader view is kept "
            "as the last page.")


# ----------------------------------------------------------------------------------------------------------------
def inspector():
    st.title("Model inspector")
    st.caption("One patient, every model: 18 encoder variants with a linear probe plus 10 pooling / MIL heads on UNI "
               "and CONCH. All probabilities are out-of-fold (the patient's hospital was held out).")
    P = all_predictions()
    tasks = [t for t in TASK if t in set(P.task) and t != "ER_IHC_shuffled"]
    c = st.columns([2, 2, 3])
    task = c[0].selectbox("Task", tasks, format_func=tlabel)
    D = P[P.task == task]
    wide = D.pivot_table(index="patient", columns="model", values="p")
    keep = wide.columns[wide.notna().mean() > 0.9]
    wide = wide[keep]
    y = D.groupby("patient").y.first()
    stats = pd.DataFrame({"y": y, "mean_p": wide.mean(1), "sd": wide.std(1),
                          "agree": ((wide >= 0.5).mean(1))}).dropna()
    stats["models_correct"] = np.where(stats.y == 1, stats.agree, 1 - stats.agree)
    idx = pd.read_csv(os.path.join(CASES, "index.csv")) if os.path.exists(os.path.join(CASES, "index.csv")) else None
    map_pat = set(idx[idx.maps].patient) if idx is not None else set()
    mode = c[1].selectbox("Show patients", ["most disputed by the models", "all models wrong", "all models right",
                                             "with explanation maps", "all"])
    if mode == "most disputed by the models":
        pool = stats.sort_values("sd", ascending=False).head(60)
    elif mode == "all models wrong":
        pool = stats[stats.models_correct <= 0.1]
    elif mode == "all models right":
        pool = stats[stats.models_correct >= 0.99].head(200)
    elif mode == "with explanation maps":
        pool = stats[stats.index.isin(map_pat)]
    else:
        pool = stats
    if pool.empty:
        st.warning("No patients in this group for this task.")
        return
    patient = c[2].selectbox(f"Patient ({len(pool)})", pool.index.tolist())
    s = stats.loc[patient]

    m = st.columns(4)
    m[0].metric("Label in the data", "positive" if s.y == 1 else "negative")
    m[1].metric("Mean P(positive) over models", f"{s.mean_p:.2f}")
    m[2].metric("Models calling positive", f"{s.agree:.0%}")
    m[3].metric("Model disagreement (SD)", f"{s.sd:.2f}",
                f"{(stats.sd < s.sd).mean():.0%} percentile", delta_color="off")

    row = D[D.patient == patient][["model", "family", "p"]].merge(pd.Series(keep, name="model"))
    bars = alt.Chart(row).mark_bar().encode(
        x=alt.X("p:Q", scale=alt.Scale(domain=[0, 1]), title="P(positive)"),
        y=alt.Y("model:N", sort="-x", title=None, axis=alt.Axis(labelLimit=260, labelOverlap=False)),
        color=alt.Color("family:N", scale=FAMILY_COLOR, legend=alt.Legend(orient="bottom", title=None)),
        tooltip=["model", "family", alt.Tooltip("p:Q", format=".3f")])
    rule = alt.Chart(pd.DataFrame({"x": [0.5]})).mark_rule(strokeDash=[4, 4]).encode(x="x:Q")
    st.altair_chart((bars + rule).properties(height=max(300, 22 * len(row))), width=W)

    st.subheader("Same patient, different reference labels")
    groups = [["ER_IHC", "ESR1_RNApos", "ER_RPPApos"], ["PR_IHC", "PGR_prevmatch"], ["HER2_STRICT", "ERBB2_AMP"]]
    sib = next((g for g in groups if task in g), [])
    rows = []
    for t in sib:
        d = P[(P.task == t) & (P.patient == patient)]
        if len(d):
            rows.append({"label": tlabel(t), "label value": d.y.iloc[0], "mean P over models": d.p.mean(),
                         "models agreeing with this label": ((d.p >= 0.5) == (d.y.iloc[0] == 1)).mean()})
    if rows:
        st.dataframe(pd.DataFrame(rows).style.format({"mean P over models": "{:.2f}",
                                                      "models agreeing with this label": "{:.0%}"}),
                     hide_index=True, width=W)
        st.caption("Models trained on each label; when the labels disagree the models usually side with the RNA "
                   "label, which is the project's central finding.")

    _explanations(patient)


def _explanations(patient):
    path = os.path.join(CASES, f"{patient}.json")
    mm = csv("bench", "x5", "map_metrics.csv").set_index("patient")
    if not os.path.exists(path) or patient not in mm.index:
        st.caption("Explanation maps exist for 14 patients (choose 'with explanation maps').")
        return
    case = json.load(open(path))
    assets = case.get("assets", {})
    r = mm.loc[patient]
    st.subheader("Explanations and their faithfulness (ER, UNI)")
    m = st.columns(4)
    m[0].metric("Patches", f"{int(r.n_patches):,}")
    m[1].metric("Attention share on tumour (ABMIL)", f"{r.att_abmil_share_tumour:.0%}",
                f"tumour is {r.area_tumour:.0%} of tissue", delta_color="off")
    m[2].metric("Logit change, delete top 5 % vs random", f"{r.logit_del_top5:+.2f}", f"random {r.logit_del_rand5:+.3f}",
                delta_color="off")
    m[3].metric("Patches removed to flip the call", f"{r.pct_removed_to_flip:.0f} %" if pd.notna(r.pct_removed_to_flip)
                else "n/a")
    dl = pd.DataFrame([{"removed": f"{k} %", "order": i, "deletion": kind, "logit change": r[f"logit_del_{tag}{k}"]}
                       for i, k in enumerate([1, 5, 10, 20]) for kind, tag in [("top-contribution patches", "top"),
                                                                               ("random patches", "rand")]])
    c = st.columns([2, 3])
    c[0].altair_chart(alt.Chart(dl).mark_line(point=True).encode(
        x=alt.X("removed:N", sort=alt.SortField("order")), y="logit change:Q",
        color=alt.Color("deletion:N", legend=alt.Legend(orient="bottom", title=None))).properties(
        height=260, title="Deletion test"), width=W)
    sp = pd.DataFrame([{"head": h.upper(), "Spearman vs exact contribution": r[f"spearman_att_{h}_vs_contrib"]}
                       for h in ["abmil", "clam", "dsmil", "acmil"]])
    c[1].dataframe(sp.style.format({"Spearman vs exact contribution": "{:+.2f}"}), hide_index=True, width=W)
    c[1].caption("The linear probe's logit equals the bias plus the mean of exact per-patch contributions, so its map "
                 "is a faithful explanation; attention maps are compared with it.")
    order = ["he", "contribution", "abmil_attention", "clam_attention", "dsmil_attention", "acmil_attention",
             "uni_pca-rgb"]
    show = [k for k in order if k in assets]
    for i in range(0, len(show), 3):
        cols = st.columns(3)
        for col, k in zip(cols, show[i:i + 3]):
            col.image(os.path.join(CASES, assets[k]), caption=k.replace("_", " "), width=W)


# ----------------------------------------------------------------------------------------------------------------
def benchmark():
    st.title("Benchmark")
    sec = st.radio("Section", ["Encoders", "Aggregation heads", "Head-to-head (live)", "Reference label vs ranking",
                               "Label efficiency"], horizontal=True, label_visibility="collapsed", key="sec0")
    lab = encoder_labels()
    if sec == 'Encoders':
        a = csv("bench", "x1", "aucs.csv")
        task = st.selectbox("Task", [t for t in TASK if t in set(a.task)], format_func=tlabel, key="b_task")
        sd = st.toggle("Include mean + SD variants", value=False)
        d = a[a.task == task].copy()
        if not sd:
            d = d[~d.encoder.str.endswith("+sd")]
        d["name"] = d.encoder.map(lab)
        _ci_bars(d, "name", "auc", "lo", "hi", "AUC (95 % CI)")
        st.caption("11 encoders (patch encoders and slide encoders), mean-pooled features + logistic regression, "
                   "full cohort. † = encoder may have seen TCGA in pre-training.")
        s = csv("bench", "x1_subset", "aucs.csv")
        s = s[s.task == task].copy()
        if len(s):
            s["name"] = s.encoder.map(lab)
            st.markdown("**Same task on a fixed random 436-patient subset, including an ImageNet ResNet-50**")
            _ci_bars(s, "name", "auc", "lo", "hi", "AUC (95 % CI)", highlight="ResNet-50 (ImageNet)")
    if sec == 'Aggregation heads':
        enc = st.radio("Encoder", ["UNI", "CONCH"], horizontal=True)
        a = csv("bench", "x2", "aucs.csv" if enc == "UNI" else "aucs_conch_v1_20x.csv")
        task = st.selectbox("Task", [t for t in TASK if t in set(a.task)], format_func=tlabel, key="h_task")
        d = a[a.task == task].copy()
        d["name"] = d.method.map(METHOD)
        _ci_bars(d, "name", "auc", "lo", "hi", "AUC (95 % CI)")
        rt = csv("bench", "x2", "runtime.csv" if enc == "UNI" else "runtime_conch_v1_20x.csv")
        rt["method"] = rt.method.map(METHOD)
        st.dataframe(rt.rename(columns={"sec_per_fit": "seconds per fit", "total_h": "GPU hours", "params": "parameters"})
                     .style.format({"seconds per fit": "{:.0f}", "GPU hours": "{:.1f}", "parameters": "{:,}"}),
                     hide_index=True, width=W)
        st.caption("Trained MIL heads cost GPU hours; mean + SD pooling is a closed-form feature and matches ABMIL.")
    if sec == 'Head-to-head (live)':
        _head_to_head()
    if sec == 'Reference label vs ranking':
        _ranking()
    if sec == 'Label efficiency':
        cur = csv("bench", "x1", "curves.csv").astype({"n_train": str})
        task = st.selectbox("Task", [t for t in TASK if t in set(cur.task)], format_func=tlabel, key="c_task")
        encs = st.multiselect("Encoders", sorted(cur.encoder.unique(), key=lambda e: lab.get(e, e)),
                              default=["titan", "uni_v1", "conch_v1"], format_func=lambda e: lab.get(e, e))
        d = cur[(cur.task == task) & cur.encoder.isin(encs)].groupby(["encoder", "n_train"]).auc.agg(["mean", "std"]).reset_index()
        d["name"] = d.encoder.map(lab)
        d["lo"], d["hi"] = d["mean"] - d["std"], d["mean"] + d["std"]
        base = alt.Chart(d).encode(x=alt.X("n_train:O", sort=["25", "50", "100", "200", "400", "all"],
                                             title="labelled training patients"),
                                   color=alt.Color("name:N", title=None, legend=alt.Legend(orient="bottom")))
        st.altair_chart((base.mark_area(opacity=0.15).encode(y="lo:Q", y2="hi:Q") +
                         base.mark_line(point=True).encode(y=alt.Y("mean:Q", title="AUC", scale=alt.Scale(zero=False)),
                                                           tooltip=["name", "n_train", alt.Tooltip("mean:Q", format=".3f")]))
                        .properties(height=380), width=W)
        st.caption("Mean ± SD over repeated subsamples of the training hospitals. The slide encoder (TITAN) is far "
                   "ahead with 25-50 labels; the curves converge with the full cohort.")


def _ci_bars(d, name, val, lo, hi, title, highlight=None):
    d = d.sort_values(val, ascending=False)
    color = (alt.condition(alt.datum[name] == highlight, alt.value("#d1495b"), alt.value("#4c78a8"))
             if highlight else alt.value("#4c78a8"))
    base = alt.Chart(d).encode(y=alt.Y(f"{name}:N", sort=None, title=None,
                                       axis=alt.Axis(labelLimit=260, labelOverlap=False)))
    ch = (base.mark_bar(opacity=0.85).encode(x=alt.X(f"{val}:Q", title=title, scale=alt.Scale(domain=[0.4, 1.0], clamp=True)),
                                            color=color, tooltip=[name, alt.Tooltip(f"{val}:Q", format=".3f")]) +
          base.mark_rule().encode(x=f"{lo}:Q", x2=f"{hi}:Q") +
          alt.Chart(pd.DataFrame({"x": [0.5]})).mark_rule(strokeDash=[4, 4], color="gray").encode(x="x:Q"))
    st.altair_chart(ch.properties(height=max(200, 26 * len(d))), width=W)


def _head_to_head():
    st.caption("Pick any two models; AUCs and a paired bootstrap of the difference are computed live on the same "
               "patients.")
    P = all_predictions()
    tasks = [t for t in TASK if t in set(P.task)]
    task = st.selectbox("Task", tasks, format_func=tlabel, key="hh_task")
    D = P[P.task == task]
    models = sorted(D.model.unique())
    c = st.columns(2)
    a = c[0].selectbox("Model A", models, index=models.index("UNI · mean + SD pool") if "UNI · mean + SD pool" in models else 0)
    b = c[1].selectbox("Model B", models, index=models.index("UNI · ABMIL") if "UNI · ABMIL" in models else 1)
    w = D[D.model.isin([a, b])].pivot_table(index="patient", columns="model", values="p").dropna()
    y = D.groupby("patient").y.first().reindex(w.index).to_numpy()
    if a == b or len(w) < 30:
        st.info("Choose two different models with overlapping patients.")
        return
    pa, pb = w[a].to_numpy(), w[b].to_numpy()
    rng = np.random.default_rng(0)
    diffs = []
    for _ in range(500):
        i = rng.integers(0, len(y), len(y))
        diffs.append(auc(y[i], pa[i]) - auc(y[i], pb[i]))
    diffs = np.array(diffs)
    lo, hi = np.nanpercentile(diffs, [2.5, 97.5])
    m = st.columns(4)
    m[0].metric("Patients", f"{len(y)}")
    m[1].metric(f"AUC A", f"{auc(y, pa):.3f}")
    m[2].metric(f"AUC B", f"{auc(y, pb):.3f}")
    m[3].metric("A − B (95 % bootstrap CI)", f"{auc(y, pa) - auc(y, pb):+.3f}", f"{lo:+.3f} to {hi:+.3f}", delta_color="off")
    st.write(f"Verdict: **{verdict(lo, hi)}** for A (500 paired bootstrap resamples of patients).")


def _ranking():
    r = csv("week3", "h_ranks.csv")
    tau = csv("week3", "h_tau.csv")
    marker = st.radio("Marker", ["ER", "PR", "HER2"], horizontal=True)
    tt = tau[tau.marker == marker]
    alt_lab = st.selectbox("Alternative reference label", tt.alt.tolist(), format_func=tlabel)
    row = tt[tt.alt == alt_lab].iloc[0]
    ref = row.ref
    d = r[r.marker == marker][["model", f"rank_{ref}", f"rank_{alt_lab}"]].dropna()
    long = pd.concat([pd.DataFrame({"model": d.model, "label": tlabel(ref), "rank": d[f"rank_{ref}"]}),
                      pd.DataFrame({"model": d.model, "label": tlabel(alt_lab), "rank": d[f"rank_{alt_lab}"]})])
    m = st.columns(3)
    m[0].metric("Kendall τ between rankings", f"{row.kendall_tau:.2f}", f"{row.tau_lo:.2f} to {row.tau_hi:.2f}", delta_color="off")
    m[1].metric("P(top model differs)", f"{row.P_top1_differs:.0%}", "bootstrap", delta_color="off")
    m[2].metric("Largest rank shift", f"{int(row.max_rank_shift)} places")
    ch = alt.Chart(long).mark_line(point=True).encode(
        x=alt.X("label:N", title=None, sort=[tlabel(ref), tlabel(alt_lab)]),
        y=alt.Y("rank:Q", scale=alt.Scale(reverse=True), title="rank (1 = best)"),
        color=alt.Color("model:N", legend=alt.Legend(orient="right", title=None)), tooltip=["model", "label", "rank"])
    st.altair_chart(ch.properties(height=460), width=W)
    st.caption(f"{int(row.models)} models on the same {int(row.n)} patients. Top model: {row.top1_ref} with the "
               f"{tlabel(ref)}, {row.top1_alt} with the {tlabel(alt_lab)}. A leaderboard built on one reference label "
               "does not identify a stable winner.")


# ----------------------------------------------------------------------------------------------------------------
def improvements():
    st.title("Training choices: what helps, what doesn't")
    st.caption("Each row is a paired comparison on the same patients and folds: change in AUC versus the baseline with "
               "its 95 % CI. Green = CI above 0, red = CI below 0, grey = no detectable change.")
    task = st.selectbox("Scored against", ["ER_IHC", "ESR1_RNApos", "PR_IHC", "HER2_STRICT"], format_func=tlabel)
    rows = []

    def add(group, name, diff, lo, hi, base):
        if pd.notna(diff):
            rows.append({"group": group, "change": name, "ΔAUC": diff, "lo": lo, "hi": hi, "baseline": base,
                         "verdict": verdict(lo, hi)})

    for enc, f in [("UNI", "aucs.csv"), ("CONCH", "aucs_conch_v1_20x.csv")]:
        a = csv("bench", "x2", f)
        for _, r in a[(a.task == task) & (a.method != "mean")].iterrows():
            add("Aggregation", f"{enc}: {METHOD[r.method]}", r.diff_vs_mean, r.lo_vs_mean, r.hi_vs_mean, "mean pool")
    nl = csv("bench", "x4", "noisy_linear.csv")
    names = {"soft": "soft latent-class labels", "consensus": "train on concordant patients only",
             "smooth": "label smoothing"}
    lab = encoder_labels()
    for _, r in nl[(nl.scored_vs == task) & (nl.variant != "plain")].iterrows():
        add("Labels", f"{lab.get(r.encoder, r.encoder)}: {names.get(r.variant, r.variant)}", r.diff_vs_plain, r.lo, r.hi,
            "hard IHC labels")
    na = csv("bench", "x4", "noisy_abmil.csv")
    for _, r in na[(na.scored_vs == task) & (na.variant != "bce")].iterrows():
        add("Labels", f"UNI ABMIL: {r.variant} loss", r.diff_vs_bce, r.lo, r.hi, "cross-entropy")
    ss = csv("bench", "x4", "site_std.csv")
    for _, r in ss[ss.task == task].iterrows():
        add("Domain shift", f"{lab.get(r.encoder, r.encoder)}: per-hospital standardisation", r["diff"], r.lo, r.hi,
            "plain features")
    dn = csv("bench", "x4", "dann.csv")
    for _, r in dn[dn.task == task].iterrows():
        add("Domain shift", "UNI ABMIL: domain-adversarial (DANN)", r["diff"], r.lo, r.hi, "ABMIL")
    fu = csv("bench", "x4", "fusion.csv")
    for _, r in fu[fu.task == task].iterrows():
        add("Model capacity", f"{r.method} of encoders", r.diff_best, r.lo_best, r.hi_best, f"best single ({r.best})")
    mg = csv("bench", "x4", "multimag.csv")
    for _, r in mg[(mg.task == task) & (mg.features != "20x")].iterrows():
        add("Model capacity", f"UNI: {r.features} magnification", r.diff_vs_20x, r.lo, r.hi, "20x")
    mt = csv("bench", "x4", "multitask.csv")
    for _, r in mt[mt.task == task].iterrows():
        add("Model capacity", "UNI ABMIL: multi-task (ER+PR+HER2+subtype+mRNA)", r["diff"], r.lo, r.hi, "single-task ABMIL")
    rc = csv("bench", "x3", "reg_to_clf.csv")
    for _, r in rc[rc.label == task].iterrows():
        add("Labels", f"{lab.get(r.encoder, r.encoder)}: regress {r.gene.replace('_log2', '')} mRNA, use as score",
            r["diff"], r.lo, r.hi, "classifier")
    D = pd.DataFrame(rows)
    if D.empty:
        st.info("No comparisons for this label.")
        return
    D["row"] = D.group + " · " + D.change
    base = alt.Chart(D).encode(y=alt.Y("row:N", sort=alt.SortField("ΔAUC", order="descending"), title=None,
                                       axis=alt.Axis(labelLimit=420, labelOverlap=False)))
    ch = (base.mark_rule(strokeWidth=2).encode(x=alt.X("lo:Q", title="ΔAUC vs baseline (95 % CI)"), x2="hi:Q",
                                               color=alt.Color("verdict:N", scale=VERDICT_COLOR, legend=alt.Legend(orient="bottom", title=None))) +
          base.mark_point(filled=True, size=70).encode(x="ΔAUC:Q", color=alt.Color("verdict:N", scale=VERDICT_COLOR),
                                                       tooltip=["change", "baseline", alt.Tooltip("ΔAUC:Q", format="+.3f"),
                                                                alt.Tooltip("lo:Q", format="+.3f"), alt.Tooltip("hi:Q", format="+.3f")]) +
          alt.Chart(pd.DataFrame({"x": [0]})).mark_rule(color="gray").encode(x="x:Q"))
    st.altair_chart(ch.properties(height=max(260, 24 * len(D))), width=W)
    cnt = D.verdict.value_counts()
    st.write(f"**{cnt.get('better', 0)} better · {cnt.get('no change', 0)} no change · {cnt.get('worse', 0)} worse** "
             f"(out of {len(D)} comparisons for {tlabel(task)}).")
    st.caption("Untuned paper defaults for the MIL heads; kNN and prototype pooling are expected to be worse. "
               "Regression rows are scored as continuous mRNA used as a classification score.")


# ----------------------------------------------------------------------------------------------------------------
def reliability():
    st.title("Reliability lab")
    st.caption("Ensemble of UNI, H-optimus-0 and TITAN; Platt calibration and split-conformal sets fitted on a "
               "site-grouped inner fold. Move the controls; metrics are recomputed live.")
    E = csv("bench", "x6", "oof_ensemble.csv.gz")
    task = st.radio("Task", E.task.unique().tolist(), horizontal=True, format_func=tlabel)
    d = E[E.task == task].copy()
    y = d.y.to_numpy()
    sec = st.radio("Section", ["Calibration", "Conformal prediction", "Selective prediction", "Distribution shift"], horizontal=True, label_visibility="collapsed", key="sec1")
    if sec == 'Calibration':
        rt = pd.concat([reliability_table(y, d.p_ens.to_numpy()).assign(scores="raw ensemble"),
                        reliability_table(y, d.p_cal.to_numpy()).assign(scores="Platt-calibrated")])
        m = st.columns(3)
        m[0].metric("ECE raw", f"{ece(y, d.p_ens.to_numpy()):.3f}")
        m[1].metric("ECE calibrated", f"{ece(y, d.p_cal.to_numpy()):.3f}")
        m[2].metric("AUC (unchanged by calibration)", f"{auc(y, d.p_cal):.3f}")
        diag = alt.Chart(pd.DataFrame({"x": [0, 1], "y": [0, 1]})).mark_line(strokeDash=[4, 4], color="gray").encode(x="x:Q", y="y:Q")
        ch = alt.Chart(rt).mark_line(point=True).encode(
            x=alt.X("confidence:Q", title="predicted probability", scale=alt.Scale(domain=[0, 1])),
            y=alt.Y("observed:Q", title="observed positive rate", scale=alt.Scale(domain=[0, 1])),
            color=alt.Color("scores:N", legend=alt.Legend(orient="bottom", title=None)), tooltip=["scores", "n"])
        st.altair_chart((diag + ch).properties(height=380), width=W)
        st.caption("Calibration changes what 0.8 means without changing the ranking (AUC).")
    if sec == 'Conformal prediction':
        kind = st.radio("Conformal method", ["standard", "mondrian"], horizontal=True,
                        help="Mondrian = calibrated separately per class, so both classes get the coverage guarantee.")
        inset = np.where(y == 1, d[f"set_{kind}_pos"], d[f"set_{kind}_neg"]).astype(bool)
        both = d[f"set_{kind}_pos"].astype(bool) & d[f"set_{kind}_neg"].astype(bool)
        m = st.columns(4)
        m[0].metric("Coverage (target 0.90)", f"{inset.mean():.3f}")
        m[1].metric("Coverage on positives", f"{inset[y == 1].mean():.3f}")
        m[2].metric("Coverage on negatives", f"{inset[y == 0].mean():.3f}")
        m[3].metric("Abstain rate ({neg, pos})", f"{both.mean():.1%}")
        d["site"] = d.patient.map(site_of)
        d["covered"] = inset
        bs = d.groupby("site").agg(n=("covered", "size"), coverage=("covered", "mean")).reset_index()
        nmin = st.slider("Minimum patients per hospital", 10, 60, 20)
        bs = bs[bs.n >= nmin]
        ch = (alt.Chart(bs).mark_bar().encode(x=alt.X("site:N", title="hospital (TCGA site code)",
                                                    sort=alt.EncodingSortField("coverage", order="descending")),
                                              y=alt.Y("coverage:Q", scale=alt.Scale(domain=[0, 1])),
                                              tooltip=["site", "n", alt.Tooltip("coverage:Q", format=".2f")],
                                              color=alt.condition(alt.datum.coverage < 0.9, alt.value("#d1495b"), alt.value("#4c78a8"))) +
              alt.Chart(pd.DataFrame({"y": [0.9]})).mark_rule(strokeDash=[4, 4]).encode(y=alt.Y("y:Q", title="coverage")))
        st.altair_chart(ch.properties(height=320), width=W)
        st.caption(f"{(bs.coverage < 0.9).sum()} of {len(bs)} hospitals fall below the 90 % target: the guarantee is "
                   "marginal (over all patients), not per hospital.")
    if sec == 'Selective prediction':
        cov = st.slider("Keep the most confident fraction of patients", 0.5, 1.0, 0.8, 0.05)
        conf = np.abs(d.p_cal.to_numpy() - 0.5)
        order = np.argsort(-conf)
        curve = []
        for f in np.linspace(0.3, 1.0, 36):
            k = order[: max(1, int(round(f * len(d))))]
            row = {"coverage": f, "accuracy vs training label": np.mean((d.p_cal.to_numpy()[k] >= 0.5) == (y[k] == 1))}
            ym = d.y_mol.to_numpy()[k]
            ok = ~np.isnan(ym)
            row["accuracy vs molecular label"] = np.mean((d.p_cal.to_numpy()[k][ok] >= 0.5) == (ym[ok] == 1))
            curve.append(row)
        cv = pd.DataFrame(curve).melt("coverage", var_name="scored against", value_name="accuracy")
        k = order[: int(round(cov * len(d)))]
        acc_all = np.mean((d.p_cal >= 0.5) == (y == 1))
        acc_k = np.mean((d.p_cal.to_numpy()[k] >= 0.5) == (y[k] == 1))
        m = st.columns(3)
        m[0].metric("Accuracy, all patients", f"{acc_all:.3f}")
        m[1].metric(f"Accuracy, top {cov:.0%} most confident", f"{acc_k:.3f}", f"{acc_k - acc_all:+.3f}")
        m[2].metric("Patients deferred", f"{len(d) - len(k)}")
        ch = (alt.Chart(cv).mark_line().encode(x=alt.X("coverage:Q", title="fraction of patients kept"),
                                               y=alt.Y("accuracy:Q", scale=alt.Scale(zero=False)),
                                               color=alt.Color("scored against:N", legend=alt.Legend(orient="bottom", title=None))) +
              alt.Chart(pd.DataFrame({"x": [cov]})).mark_rule(strokeDash=[4, 4]).encode(x="x:Q"))
        st.altair_chart(ch.properties(height=320), width=W)
        sel = csv("bench", "x6", "selective.csv")
        s = sel[(sel.task == task) & (sel.vs == "IHC")][["score", "aurc", "auc@80"]].sort_values("aurc")
        st.markdown("**Which uncertainty score ranks errors best?** (lower AURC = better)")
        st.dataframe(s.rename(columns={"score": "uncertainty score", "aurc": "AURC", "auc@80": "AUC on kept 80 %"})
                     .style.format({"AURC": "{:.4f}", "AUC on kept 80 %": "{:.3f}"}), hide_index=True, width=W)
        st.caption("MC-dropout and half-bag SDs are not better than the distance of the probability from 0.5.")
    if sec == 'Distribution shift':
        g = csv("week3", "g_transfer.csv")
        lbl = st.selectbox("Label", g.label.unique().tolist(), format_func=tlabel)
        gg = g[g.label == lbl].assign(setting=lambda x: x.train + " → " + x.test)
        c = st.columns(2)
        for col, metric, title in [(c[0], "auc", "AUC"), (c[1], "ece", "ECE (lower is better)")]:
            col.altair_chart(alt.Chart(gg).mark_bar().encode(
                x=alt.X("setting:N", title="train slide → test slide", sort=["DX → DX", "DX → TS", "TS → TS", "TS → DX"]),
                y=alt.Y(f"{metric}:Q", title=title, scale=alt.Scale(zero=metric == "ece")),
                color=alt.condition("datum.train != datum.test", alt.value("#d1495b"), alt.value("#4c78a8")),
                tooltip=["setting", alt.Tooltip(f"{metric}:Q", format=".3f")]).properties(height=300), width=W)
        cf = csv("bench", "x6", "conformal_frozen.csv")
        st.dataframe(cf, hide_index=True, width=W)
        st.caption("DX = FFPE slide, TS = frozen slide of the same tumour, same patients and folds. Ranking (AUC) "
                   "transfers reasonably; calibration does not.")


# ----------------------------------------------------------------------------------------------------------------
def representations():
    st.title("Representations")
    lab = encoder_labels()
    sec = st.radio("Section", ["Encoder similarity (CKA)", "Hospital leakage", "What the embedding encodes"], horizontal=True, label_visibility="collapsed", key="sec2")
    if sec == 'Encoder similarity (CKA)':
        k = csv("bench", "x5", "cka.csv")
        k["A"], k["B"] = k.enc1.map(lab).fillna(k.enc1), k.enc2.map(lab).fillna(k.enc2)
        st.altair_chart(alt.Chart(k).mark_rect().encode(
            x=alt.X("A:N", title=None), y=alt.Y("B:N", title=None),
            color=alt.Color("cka:Q", scale=alt.Scale(scheme="blues", domain=[0, 1]), title="CKA"),
            tooltip=["A", "B", alt.Tooltip("cka:Q", format=".3f")]).properties(height=420), width=W)
        st.caption("Linear CKA between slide embeddings of the same patients: 1 = identical geometry. High CKA explains "
                   "why fusing encoders adds little.")
    if sec == 'Hospital leakage':
        s = csv("bench", "x1", "site.csv")
        s["name"] = s.encoder.map(lab)
        st.markdown("**How well can a classifier tell which hospital a slide came from?** (chance ≈ 18 %)")
        _ci_bars(s.rename(columns={"accuracy": "acc"}), "name", "acc", "lo", "hi", "hospital-ID accuracy")
        h = csv("bench", "x4", "site_std_hospital_id.csv")
        h["name"] = h.encoder.map(lab)
        st.markdown("**After per-hospital standardisation**")
        st.altair_chart(alt.Chart(h).mark_bar().encode(
            x=alt.X("features:N", title=None), y=alt.Y("accuracy:Q", title="hospital-ID accuracy", scale=alt.Scale(domain=[0, 1])),
            column=alt.Column("name:N", title=None), color=alt.Color("features:N", legend=None),
            tooltip=["name", "features", alt.Tooltip("accuracy:Q", format=".1%")]).properties(width=110, height=240))
        st.caption("Standardising features within each hospital removes hospital identity (below chance) while the "
                   "receptor AUC is unchanged (see Training choices). Random cross-validation would reward this "
                   "leakage; all results here use site-grouped folds.")
    if sec == 'What the embedding encodes':
        e = csv("bench", "x5", "embedding_metrics.csv")
        long = []
        for _, r in e.iterrows():
            for key, nm in [("ER_IHC", "ER (IHC)"), ("ESR1_RNApos", "ER (RNA)"), ("PAM50", "PAM50 subtype"), ("site", "hospital")]:
                long.append({"encoder": r.label, "property": nm,
                             "kNN purity above chance": r[f"knn_purity_{key}"] - r[f"chance_{key}"]})
        L = pd.DataFrame(long)
        st.altair_chart(alt.Chart(L).mark_bar().encode(
            x=alt.X("kNN purity above chance:Q"), y=alt.Y("encoder:N", title=None),
            color=alt.Color("property:N", legend=alt.Legend(orient="bottom", title=None)), yOffset="property:N",
            tooltip=["encoder", "property", alt.Tooltip("kNN purity above chance:Q", format=".3f")]).properties(height=520), width=W)
        st.caption("Share of a slide's nearest neighbours that share the property, minus chance. Unsupervised "
                   "embeddings cluster by hospital far more than by receptor status.")
