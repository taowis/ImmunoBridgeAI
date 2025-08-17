from __future__ import annotations
import pandas as pd
import numpy as np
from sklearn.decomposition import PCA
import umap

def load_sc_counts(counts_csv: str) -> pd.DataFrame:
    raw = pd.read_csv(counts_csv)
    genes = raw["gene"]
    mat = raw.drop(columns=["gene"]).T
    mat.index.name = "cell"
    mat.columns = genes
    mat = np.log1p(mat)
    return mat

def load_sc_meta(meta_csv: str) -> pd.DataFrame:
    meta = pd.read_csv(meta_csv).set_index("cell")
    return meta

def embed_umap(mat_cells_x_genes: pd.DataFrame, n_pcs: int = 5, n_components: int = 2, random_state: int = 0):
    X = mat_cells_x_genes.values
    npc = min(n_pcs, X.shape[1])
    pcs = PCA(n_components=npc, random_state=random_state).fit_transform(X)
    reducer = umap.UMAP(n_components=n_components, random_state=random_state)
    emb = reducer.fit_transform(pcs)
    return pd.DataFrame(emb, index=mat_cells_x_genes.index, columns=[f"UMAP{i+1}" for i in range(n_components)])
