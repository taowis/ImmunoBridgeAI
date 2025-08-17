from __future__ import annotations
import pandas as pd

REQUIRED_COLS = ["sample_id","subject","chain","vdj","V","J","CDR3aa","count"]

def load_airr_tsv(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", comment="#")
    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"Missing AIRR columns: {missing}")
    df["count"] = pd.to_numeric(df["count"], errors="coerce").fillna(0).astype(int)
    df["CDR3aa"] = df["CDR3aa"].astype(str)
    df["V"] = df["V"].astype(str)
    df["J"] = df["J"].astype(str)
    return df

def compute_clonotypes(df: pd.DataFrame) -> pd.DataFrame:
    key_cols = ["CDR3aa","V","J"]
    group_cols = key_cols + ["sample_id","subject"]
    agg = (df.groupby(group_cols)["count"].sum().reset_index())
    tot = agg.groupby(key_cols)["count"].sum().rename("total_count").reset_index()
    return agg.merge(tot, on=key_cols, how="left")
