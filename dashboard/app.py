import streamlit as st
import pandas as pd
from pathlib import Path

from immunobridge.io_airr import load_airr_tsv, compute_clonotypes
from immunobridge.repertoire import repertoire_summary, build_tcr_graph, community_labels
from immunobridge.specificity import load_vdjdb_demo, annotate_specificity
from immunobridge.io_10x import load_sc_counts, load_sc_meta, embed_umap
from immunobridge.scanvi_hooks import get_latent_with_scanvi
from immunobridge.viz import umap_scatter, bar_top_clones

DATA_DIR = Path(__file__).resolve().parents[1] / "data"

st.set_page_config(page_title="ImmunoBridgeAI", layout="wide")
st.title("ImmunoBridgeAI — Translational Immunogenomics Demo")

st.markdown("This demo ships with tiny example data to showcase the pipeline. Replace with your own datasets for real analyses.")

tab1, tab2, tab3 = st.tabs(["Overview", "Repertoire", "Report"])

with tab1:
    st.subheader("Single-cell Embedding (PCA → UMAP)")
    counts = load_sc_counts(str(DATA_DIR / "sc_demo_counts.csv"))
    meta = load_sc_meta(str(DATA_DIR / "sc_demo_meta.csv"))
    use_scanvi = st.checkbox("Use scVI/scANVI latent if available (fallback to PCA)", value=True)
    if use_scanvi:
        Z = get_latent_with_scanvi(counts, labels=meta['subject'])
        emb = Z.iloc[:, :2].copy()
        emb.columns = ['UMAP1','UMAP2']
    else:
        emb = embed_umap(counts)
    emb = emb.join(meta, how="left")
    color_opt = st.selectbox("Color by:", ["subject","batch","UMAP1"])
    fig = umap_scatter(emb, color=color_opt if color_opt in emb.columns else None)
    st.plotly_chart(fig, use_container_width=True)
    st.dataframe(emb.head())

with tab2:
    st.subheader("Repertoire Mining")
    airr = load_airr_tsv(str(DATA_DIR / "airr_demo.tsv"))
    clones = compute_clonotypes(airr)
    per_clonotype = clones.groupby(["CDR3aa","V","J"])["count"].sum().rename("total_count").reset_index()
    fig2 = bar_top_clones(per_clonotype, n=10)
    st.plotly_chart(fig2, use_container_width=True)

    st.markdown("**TCR clustering** (edit-distance ≤ 2 within same V,J)")
    import networkx as nx
    G = build_tcr_graph(clones)
    comp_df = community_labels(G)
    st.dataframe(comp_df)

    vdjdb = load_vdjdb_demo(str(DATA_DIR / "vdjdb_demo.tsv"))
    annotated = per_clonotype.merge(comp_df, on=["CDR3aa","V","J"], how="left")
    annotated = annotate_specificity(annotated, vdjdb)
    st.markdown("**Specificity annotations (demo only)**")
    st.dataframe(annotated)

with tab3:
    st.subheader("Per-subject Summary & Downloadable Report (Markdown)")
    airr = load_airr_tsv(str(DATA_DIR / "airr_demo.tsv"))
    clones = compute_clonotypes(airr)
    summary = repertoire_summary(clones)
    st.dataframe(summary)

    if st.button("Generate Markdown Report"):
        md = ["# ImmunoBridgeAI Report",
              "",
              "## Repertoire Summary (per subject)",
              summary.to_markdown(index=False),
              "",
              "## Notes",
              "- Demo-only data; replace with real datasets for clinical use.",
              "- Clustering uses simple edit-distance; swap with domain-specific tools in production."]
        report_path = Path("immunobridge_report.md")
        report_path.write_text("\n".join(md), encoding="utf-8")
        st.success(f"Report written to {report_path.resolve()}")
        st.download_button("Download report", data="\n".join(md), file_name="immunobridge_report.md")
