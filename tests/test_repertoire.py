import pandas as pd
from pathlib import Path
from immunobridge.io_airr import load_airr_tsv, compute_clonotypes
from immunobridge.repertoire import shannon_diversity, build_tcr_graph, community_labels
from immunobridge.specificity import load_vdjdb_demo, annotate_specificity
from immunobridge.io_10x import load_sc_counts, load_sc_meta, embed_umap

DATA_DIR = Path(__file__).resolve().parents[1] / "data"

def test_airr_load_and_clones():
    df = load_airr_tsv(str(DATA_DIR / "airr_demo.tsv"))
    assert {"CDR3aa","V","J","count"}.issubset(df.columns)
    clones = compute_clonotypes(df)
    assert "total_count" in clones.columns

def test_diversity_and_graph():
    df = load_airr_tsv(str(DATA_DIR / "airr_demo.tsv"))
    clones = compute_clonotypes(df)
    per_clone = clones.groupby(["CDR3aa","V","J"])["count"].sum()
    H = shannon_diversity(per_clone)
    assert H >= 0.0
    G = build_tcr_graph(clones, dist_threshold=2)
    comps = community_labels(G)
    assert "cluster" in comps.columns

def test_specificity():
    df = load_airr_tsv(str(DATA_DIR / "airr_demo.tsv"))
    vdj = load_vdjdb_demo(str(DATA_DIR / "vdjdb_demo.tsv"))
    clones = compute_clonotypes(df)
    per = clones.groupby(["CDR3aa","V","J"])["count"].sum().rename("total_count").reset_index()
    out = annotate_specificity(per, vdj)
    assert "epitope" in out.columns

def test_single_cell_embedding():
    X = load_sc_counts(str(DATA_DIR / "sc_demo_counts.csv"))
    meta = load_sc_meta(str(DATA_DIR / "sc_demo_meta.csv"))
    emb = embed_umap(X, n_pcs=3)
    assert {"UMAP1","UMAP2"}.issubset(set(emb.columns))
    joined = emb.join(meta, how="left")
    assert joined.shape[0] == emb.shape[0]
