from __future__ import annotations
import pandas as pd
import numpy as np
import networkx as nx

def shannon_diversity(counts: pd.Series) -> float:
    p = counts[counts>0] / counts.sum()
    if p.empty:
        return 0.0
    return float(-(p*np.log(p)).sum())

def aa_edit_distance(a: str, b: str) -> int:
    la, lb = len(a), len(b)
    dp = [[0]*(lb+1) for _ in range(la+1)]
    for i in range(la+1): dp[i][0] = i
    for j in range(lb+1): dp[0][j] = j
    for i in range(1, la+1):
        for j in range(1, lb+1):
            cost = 0 if a[i-1]==b[j-1] else 1
            dp[i][j] = min(dp[i-1][j]+1, dp[i][j-1]+1, dp[i-1][j-1]+cost)
    return dp[la][lb]

def build_tcr_graph(df: pd.DataFrame, dist_threshold: int = 2) -> nx.Graph:
    key_cols = ["CDR3aa","V","J"]
    uniq = df.drop_duplicates(subset=key_cols)[key_cols].reset_index(drop=True)
    G = nx.Graph()
    for _, row in uniq.iterrows():
        G.add_node((row["CDR3aa"], row["V"], row["J"]))
    for i in range(len(uniq)):
        for j in range(i+1, len(uniq)):
            a = uniq.iloc[i]; b = uniq.iloc[j]
            if a["V"]==b["V"] and a["J"]==b["J"]:
                d = aa_edit_distance(a["CDR3aa"], b["CDR3aa"])
                if d <= dist_threshold:
                    G.add_edge((a["CDR3aa"], a["V"], a["J"]),
                               (b["CDR3aa"], b["V"], b["J"]), weight=d)
    return G

def community_labels(G: "nx.Graph") -> pd.DataFrame:
    comp = list(nx.connected_components(G))
    rows = []
    for cid, nodes in enumerate(comp):
        for n in nodes:
            rows.append({"CDR3aa":n[0], "V":n[1], "J":n[2], "cluster": f"c{cid}"})
    return pd.DataFrame(rows)

def repertoire_summary(clones_df: pd.DataFrame) -> pd.DataFrame:
    key = ["subject","CDR3aa","V","J"]
    per_clone = clones_df.groupby(key)["count"].sum().reset_index()
    out_rows = []
    for subject, subdf in per_clone.groupby("subject"):
        tot = int(subdf["count"].sum())
        uniq = int(subdf.shape[0])
        H = shannon_diversity(subdf["count"])
        out_rows.append({"subject":subject, "total_count":tot, "unique_clonotypes":uniq, "shannon":H})
    return pd.DataFrame(out_rows).sort_values("subject").reset_index(drop=True)
