from __future__ import annotations
import warnings
import pandas as pd
import numpy as np
from sklearn.decomposition import PCA

def _fallback_latent(X: np.ndarray, n_latent: int = 10, random_state: int = 0) -> np.ndarray:
    pcs = PCA(n_components=min(n_latent, X.shape[1]), random_state=random_state).fit_transform(X)
    return pcs

def get_latent_with_scanvi(counts_df: pd.DataFrame,
                           labels: pd.Series | None = None,
                           unlabeled_category: str = "Unknown",
                           n_latent: int = 10,
                           max_epochs_scvi: int = 200,
                           max_epochs_scanvi: int = 40,
                           random_state: int = 0) -> pd.DataFrame:
    """
    Try to compute a latent representation using scVI/scANVI if available.
    If scvi-tools/anndata are not installed, gracefully fall back to PCA.
    counts_df: cells x genes (logged ok)
    labels: optional pandas Series aligned to counts_df.index
    Returns: DataFrame with columns 'Z1'..'Zk'
    """
    try:
        import anndata as ad
        import scvi
        X = counts_df.values.astype(np.float32)
        adata = ad.AnnData(X, obs=pd.DataFrame(index=counts_df.index.copy()))
        adata.var_names = counts_df.columns.astype(str)
        if labels is not None:
            adata.obs["labels"] = labels.reindex(adata.obs.index).fillna(unlabeled_category).astype(str)
            scvi.model.SCVI.setup_anndata(adata)
            m = scvi.model.SCVI(adata, n_latent=n_latent, random_state=random_state)
            m.train(max_epochs=max_epochs_scvi, plan_kwargs={"reduce_lr_on_plateau": True})
            scanvi = scvi.model.SCANVI.from_scvi_model(m, unlabeled_category=unlabeled_category, labels_key="labels")
            scanvi.train(max_epochs=max_epochs_scanvi, plan_kwargs={"reduce_lr_on_plateau": True})
            Z = scanvi.get_latent_representation()
        else:
            scvi.model.SCVI.setup_anndata(adata)
            m = scvi.model.SCVI(adata, n_latent=n_latent, random_state=random_state)
            m.train(max_epochs=max_epochs_scvi, plan_kwargs={"reduce_lr_on_plateau": True})
            Z = m.get_latent_representation()
        Z = pd.DataFrame(Z, index=counts_df.index, columns=[f"Z{i+1}" for i in range(Z.shape[1])])
        return Z
    except Exception as e:
        warnings.warn(f"scVI/scANVI not available or failed ({e}). Falling back to PCA latent.")
        Z = _fallback_latent(counts_df.values, n_latent=n_latent, random_state=random_state)
        return pd.DataFrame(Z, index=counts_df.index, columns=[f"Z{i+1}" for i in range(Z.shape[1])])
