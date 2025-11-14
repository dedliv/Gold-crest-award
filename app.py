import streamlit as st
import pandas as pd
from io import StringIO
from src.bio_pipeline.pipeline import (
    parse_single_fasta, parse_genbank_features, run_pipeline,
)

st.set_page_config(page_title="Genomic Mutation Explorer", layout="wide")

# Sidebar
st.sidebar.title("Mutation Explorer")
st.sidebar.caption("Reference vs Variant • GenBank Annotation")

ref_file = st.sidebar.file_uploader("Upload Reference FASTA", type=["fa","fasta","fna"], key="ref")
var_file = st.sidebar.file_uploader("Upload Variant FASTA", type=["fa","fasta","fna"], key="var")
gb_file  = st.sidebar.file_uploader("Upload GenBank Annotation", type=["gb","gbk"], key="gb")
fast_mode = st.sidebar.checkbox("Fast alignment (edlib)", value=True, help="Greatly speeds up global alignment for ~30kb genomes.")

col_a, col_b = st.sidebar.columns(2)
run = col_a.button("Analyze", type="primary")
reset = col_b.button("Reset")

if reset:
    st.experimental_rerun()

st.title("Genomic Mutation Explorer")
st.write("Compare a reference and variant sequence, detect mutations, map to genes, classify effects, and visualize results.")

# Placeholders for sections
summary_ph = st.container()
metrics_ph = st.container()
charts_ph = st.container()
table_ph = st.container()
interp_ph = st.expander("Scientific Interpretation", expanded=False)
concl_ph = st.container()

# Step 1/2: File validation and preprocessing
ref_rec = None
var_rec = None
features = []

if ref_file is not None:
    try:
        ref_text = ref_file.getvalue().decode("utf-8", errors="replace")
        ref_rec = parse_single_fasta(StringIO(ref_text))
    except Exception as e:
        st.error(f"Reference FASTA error: {e}")

if var_file is not None:
    try:
        var_text = var_file.getvalue().decode("utf-8", errors="replace")
        var_rec = parse_single_fasta(StringIO(var_text))
    except Exception as e:
        st.error(f"Variant FASTA error: {e}")

if gb_file is not None:
    try:
        gb_text = gb_file.getvalue().decode("utf-8", errors="replace")
        features = parse_genbank_features(StringIO(gb_text))
    except Exception as e:
        st.warning(f"GenBank parse warning: {e}")

with summary_ph:
    st.subheader("File Summary")
    cols = st.columns(3)
    with cols[0]:
        st.write("Reference:")
        if ref_rec:
            st.write(f"ID: {ref_rec.id}")
            st.write(f"Length: {len(ref_rec.seq)} bp")
        else:
            st.write("—")
    with cols[1]:
        st.write("Variant:")
        if var_rec:
            st.write(f"ID: {var_rec.id}")
            st.write(f"Length: {len(var_rec.seq)} bp")
        else:
            st.write("—")
    with cols[2]:
        st.write("GenBank:")
        st.write(f"Features parsed: {len(features)}")

# Run analysis
result = None
if run:
    if not ref_rec or not var_rec:
        st.error("Please upload both Reference and Variant FASTA files.")
    else:
        with st.spinner("Running alignment and mutation analysis..."):
            result = run_pipeline(ref_rec, var_rec, features, fast=fast_mode)

# Display results
if result:
    # Metrics
    with metrics_ph:
        st.subheader("Key Stats")
        mcols = st.columns(4)
        mcols[0].metric("Total Mutations", result["metrics"]["total"]) 
        mcols[1].metric("Substitutions", result["metrics"]["substitutions"]) 
        mcols[2].metric("Insertions", result["metrics"]["insertions"]) 
        mcols[3].metric("Deletions", result["metrics"]["deletions"]) 

    # Charts
    with charts_ph:
        st.subheader("Charts")
        c1, c2 = st.columns([2,1])
        if not result["per_gene"].empty:
            c1.bar_chart(result["per_gene"].set_index("gene")["count"])  # Mutations per gene
        else:
            c1.info("No gene mapping available.")
        if not result["per_type"].empty:
            c2.plotly_chart(result["per_type_fig"])  # Pie chart
        else:
            c2.info("No mutation types available.")

    # Table + Download
    with table_ph:
        st.subheader("Mutation Table")
        df = result["mutations_df"]
        st.dataframe(df, use_container_width=True)
        csv = df.to_csv(index=False).encode("utf-8")
        st.download_button("Download CSV", data=csv, file_name="mutations.csv", mime="text/csv")

    # Interpretation
    with interp_ph:
        st.markdown(result["interpretation"]) 

    # Conclusion
    with concl_ph:
        st.subheader("Conclusion")
        st.write(result["conclusion"])
