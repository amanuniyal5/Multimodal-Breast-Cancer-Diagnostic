"""ReceptorCheck AI lab: interactive demo of what H&E foundation-model classifiers learn and when to trust them.

Run:  streamlit run app/receptorcheck.py      (case bundles for the maps: python scripts/app_build_cases.py)
Pages read committed out-of-fold results under results/ (fixed site-grouped splits) and recompute the metrics that
depend on user choices. RESEARCH USE ONLY: not a medical device, not for clinical decisions.
"""
import os
import sys

import streamlit as st

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ai_lab import pages  # noqa: E402

st.set_page_config(page_title="ReceptorCheck · AI lab", layout="wide")
nav = st.navigation({
    "AI lab": [
        st.Page(pages.overview, title="Overview", url_path="overview", default=True),
        st.Page(pages.inspector, title="Model inspector", url_path="inspector"),
        st.Page(pages.benchmark, title="Benchmark", url_path="benchmark"),
        st.Page(pages.improvements, title="Training choices", url_path="training"),
        st.Page(pages.reliability, title="Reliability lab", url_path="reliability"),
        st.Page(pages.representations, title="Representations", url_path="representations"),
    ],
    "Application": [st.Page(os.path.join(HERE, "clinical_view.py"), title="Clinical view (second reader)",
                            url_path="clinical")],
})
nav.run()
