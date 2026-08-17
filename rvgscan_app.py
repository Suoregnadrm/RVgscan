import pandas as pd
import streamlit as st

from rvgscan_core import parse_pasted_sequences, run_pipeline

st.set_page_config(page_title="RVgscan", layout="wide")

st.markdown("""
<style>
html, body, [data-testid="stAppViewContainer"], .main {
    background-color: #F6F8FB;
    color: #1F2933;
    font-family: "Segoe UI", -apple-system, BlinkMacSystemFont, sans-serif;
}
[data-testid="stHeader"] { background: transparent; }
h1, h2, h3, h4 { color: #1B3A6B; }
p, label, .stMarkdown { color: #33404F; }

.stButton>button {
    background-color: #2E6FBA;
    color: #FFFFFF;
    border-radius: 6px;
    border: none;
    padding: 0.55em 1.8em;
    font-weight: 600;
}
.stButton>button:hover { background-color: #235A99; color: #FFFFFF; }

.stTabs [data-baseweb="tab-list"] { gap: 4px; }
.stTabs [data-baseweb="tab"] {
    background-color: #EEF2F8;
    border-radius: 6px 6px 0 0;
    padding: 8px 18px;
}
.stTabs [aria-selected="true"] { background-color: #FFFFFF; border-bottom: 2px solid #2E6FBA; }

textarea, .stTextArea textarea, [data-baseweb="input"] input {
    background-color: #FFFFFF !important;
    border: 1px solid #D3DBE6 !important;
    color: #1F2933 !important;
}

[data-testid="stFileUploaderDropzone"] {
    background-color: #FFFFFF;
    border: 1px solid #D3DBE6;
}

[data-testid="stDataFrame"] {
    border: 1px solid #DCE3EC;
    border-radius: 8px;
}

hr { border-color: #E1E7F0; }
</style>
""", unsafe_allow_html=True)

st.markdown("## RVgscan")
st.markdown(
    "##### <b><u>R</u></b>ota<b><u>v</u></b>irus <b><u>g</u></b>RNA <b><u>scan</u></b>ner",
    unsafe_allow_html=True,
)
st.write("")

sequences = None
parse_error = None

tab_upload, tab_paste = st.tabs(["Upload CSV", "Paste sequences"])

with tab_upload:
    uploaded = st.file_uploader("Upload .csv file", type=["csv"])
    if uploaded is not None:
        df_in = pd.read_csv(uploaded)
        if "Sequence" in df_in.columns:
            sequences = [str(s).strip().upper() for s in df_in["Sequence"].dropna().tolist()]
        else:
            parse_error = 'CSV must contain a column named "Sequence".'

with tab_paste:
    pasted = st.text_area(
        "Paste your sequence here",
        height=180,
        placeholder=">seq1\nACGTACGT...\n>seq2\nACGTACGT...\n\n(FASTA, one sequence per line, or CSV text with a 'Sequence' column)",
        label_visibility="visible",
    )
    if pasted.strip():
        sequences = parse_pasted_sequences(pasted)

if sequences:
    sequences = [s for s in sequences if s]
    lengths = {len(s) for s in sequences}
    if len(lengths) > 1:
        parse_error = (
            f"Sequences must be the same length (aligned). "
            f"Found lengths: {sorted(lengths)[:5]}{'...' if len(lengths) > 5 else ''}"
        )
        sequences = None

if parse_error:
    st.error(parse_error)
elif sequences:
    st.markdown(f"**{len(sequences):,} sequences**")

st.write("")

# --------------------------------------------------------------------------
# Parameters
# --------------------------------------------------------------------------
st.markdown("#### Parameters")
c1, c2, c3 = st.columns(3)
with c1:
    conservation_pct = st.number_input("Conservation %", min_value=0, max_value=100, value=80)
    max_positions = st.number_input("Max candidate positions", min_value=1, max_value=1000, value=200)
with c2:
    min_gc = st.number_input("Min GC%", min_value=0, max_value=100, value=40)
    max_gc = st.number_input("Max GC%", min_value=0, max_value=100, value=60)
with c3:
    min_fragment_size = st.number_input("Min. size of cleaved fragment (bp)", min_value=0, max_value=2000, value=100)
    min_fragment_diff = st.number_input("Min. difference in fragment length (bp)", min_value=0, max_value=2000, value=0)

st.write("")
submitted = st.button("Submit")

# --------------------------------------------------------------------------
# Run + results
# --------------------------------------------------------------------------
if submitted:
    if not sequences:
        st.error("Please paste or upload sequences first.")
    elif min_gc > max_gc:
        st.error("Min GC% cannot be greater than Max GC%.")
    else:
        progress_bar = st.progress(0, text="Scanning for conserved cut sites...")

        def _progress(done, total):
            frac = done / total if total else 1.0
            progress_bar.progress(min(frac, 1.0), text=f"Designing primers... candidate {done}/{total}")

        try:
            results_df = run_pipeline(
                sequences,
                conservation_pct=conservation_pct,
                max_positions=int(max_positions),
                min_gc=min_gc,
                max_gc=max_gc,
                min_fragment_size=min_fragment_size,
                min_fragment_diff=min_fragment_diff,
                progress_callback=_progress,
            )
        except ValueError as e:
            st.error(str(e))
            results_df = None
        finally:
            progress_bar.empty()

        if results_df is not None:
            if results_df.empty:
                st.warning("No candidates passed these thresholds. Try relaxing the parameters.")
            else:
                st.dataframe(results_df, use_container_width=True, hide_index=True)
                csv_bytes = results_df.to_csv(index=False).encode("utf-8")
                st.download_button(
                    "Download CSV", data=csv_bytes,
                    file_name="rvgscan_results.csv", mime="text/csv",
                )