"""Data loaders and small metrics for the AI-lab pages of ReceptorCheck.

Everything is read from committed result files under results/ (out-of-fold, site-grouped predictions on the fixed
splits); metrics that depend on user choices (AUC, ECE, coverage, selective accuracy) are recomputed live here.
"""
import glob
import os

import numpy as np
import pandas as pd
import streamlit as st

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results")

TASK = {
    "ER_IHC": "ER · IHC label",
    "ESR1_RNApos": "ER · RNA label",
    "ER_RPPApos": "ER · protein label",
    "PR_IHC": "PR · IHC label",
    "PGR_prevmatch": "PR · RNA label",
    "HER2_STRICT": "HER2 · clinical label",
    "ERBB2_AMP": "HER2 · DNA-amplification label",
    "HER2low_1plus": "HER2 0 vs 1+",
    "HER2_0_vs_low": "HER2 0 vs low",
    "ER_IHC_shuffled": "ER · shuffled labels (negative control)",
}
METHOD = {"mean": "mean pool", "meanstd": "mean + SD pool", "meanmax": "mean + max pool", "knn25": "kNN (k = 25)",
          "proto": "prototype", "abmil": "ABMIL", "clam": "CLAM-SB", "transmil": "TransMIL", "dsmil": "DSMIL",
          "acmil": "ACMIL"}
ENC_NAME = {"uni_v1_20x": "UNI", "conch_v1_20x": "CONCH"}


def p(*parts):
    return os.path.join(RES, *parts)


@st.cache_data
def csv(*parts):
    return pd.read_csv(p(*parts))


@st.cache_data
def encoder_labels():
    a = csv("bench", "x1", "aucs.csv")
    lab = dict(zip(a.encoder, a.label))
    lab["resnet50"] = "ResNet-50 (ImageNet)"
    return lab


@st.cache_data
def all_predictions():
    """Long table: model, family, task, patient, y, p (seed-averaged out-of-fold probabilities)."""
    lab = encoder_labels()
    x1 = csv("bench", "x1", "oof.csv.gz")
    x1 = x1.assign(model=x1.encoder.map(lab).fillna(x1.encoder) + " · linear",
                   family=np.where(x1.encoder.str.endswith("+sd"), "encoder, mean + SD pool", "encoder, mean pool"))
    parts = [x1[["model", "family", "task", "patient", "y", "p"]]]
    for f in sorted(glob.glob(p("bench", "x2", "*_oof.csv.gz"))):
        enc = "conch_v1_20x" if "conch" in os.path.basename(f) else "uni_v1_20x"
        d = pd.read_csv(f)
        d = d[d.exp == "1a"].groupby(["method", "task", "patient"], as_index=False).agg(y=("y", "first"), p=("p", "mean"))
        d["model"] = ENC_NAME[enc] + " · " + d.method.map(METHOD)
        d["family"] = np.where(d.method.isin(["abmil", "clam", "transmil", "dsmil", "acmil"]), "MIL head", "pooling")
        parts.append(d[["model", "family", "task", "patient", "y", "p"]])
    out = pd.concat(parts, ignore_index=True)
    return out.drop_duplicates(["model", "task", "patient"])


def auc(y, s):
    y = np.asarray(y, float)
    s = np.asarray(s, float)
    m = ~(np.isnan(y) | np.isnan(s))
    y, s = y[m], s[m]
    npos, nneg = (y == 1).sum(), (y == 0).sum()
    if npos == 0 or nneg == 0:
        return np.nan
    r = pd.Series(s).rank().to_numpy()
    return (r[y == 1].sum() - npos * (npos + 1) / 2) / (npos * nneg)


def ece(y, s, bins=10):
    y = np.asarray(y, float)
    s = np.asarray(s, float)
    edges = np.linspace(0, 1, bins + 1)
    idx = np.clip(np.digitize(s, edges) - 1, 0, bins - 1)
    tot = 0.0
    for b in range(bins):
        m = idx == b
        if m.any():
            tot += m.mean() * abs(s[m].mean() - y[m].mean())
    return tot


def reliability_table(y, s, bins=10):
    edges = np.linspace(0, 1, bins + 1)
    idx = np.clip(np.digitize(s, edges) - 1, 0, bins - 1)
    rows = []
    for b in range(bins):
        m = idx == b
        if m.sum() >= 5:
            rows.append({"bin": b, "confidence": float(np.mean(s[m])), "observed": float(np.mean(y[m])),
                         "n": int(m.sum())})
    return pd.DataFrame(rows)


def site_of(patient):
    return patient.split("-")[1]
