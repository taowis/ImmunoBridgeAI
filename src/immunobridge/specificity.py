from __future__ import annotations
import pandas as pd

def load_vdjdb_demo(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", comment="#")

def annotate_specificity(clonotypes: pd.DataFrame, vdjdb: pd.DataFrame) -> pd.DataFrame:
    left = clonotypes.copy()
    left["chain"] = "TRB"
    keep_cols = ["chain","CDR3aa","V","J","epitope","organism","confidence"]
    merged = left.merge(vdjdb[keep_cols], on=["chain","CDR3aa","V","J"], how="left")
    return merged
