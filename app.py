"""Multi-omics dashboard for studies 2230, 1947 and 1806.   Run:  streamlit run app.py"""
import streamlit as st

import modalities as R
from views import batch_reference, data_setup, explore, integrated, overlap

st.set_page_config(page_title="Skin multi-omics", layout="wide")

# Streamlit forgets the value of a widget when its page is not shown. The file locations of Data setup
# (keys cfg_*) are written back on every run, so they survive a visit to another page.
for _k in [k for k in st.session_state if str(k).startswith("cfg_")]:
    st.session_state[_k] = st.session_state[_k]

pages = {
    "Data": [st.Page(data_setup.render, title="Data setup", url_path="data", default=True),
             st.Page(batch_reference.render, title="Batch & public data", url_path="batch")],
    # one page per dataset of every modality (modalities/), in their order; a draft modality once it is loaded
    "Single modality": [st.Page(R.page_function(v), title=R.title(v.key), url_path=v.key)
                        for v in R.page_views(st.session_state.get("bundle", {}).get("datasets", {}))],
    "Across modalities": [st.Page(integrated.render, title="Integrated analysis", url_path="integrated"),
                          st.Page(overlap.render, title="Overlap & added value", url_path="overlap"),
                          st.Page(explore.render, title="Subset explorer", url_path="explore")],
}
st.navigation(pages).run()
