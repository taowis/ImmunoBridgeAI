from __future__ import annotations
import pandas as pd
import plotly.express as px

def umap_scatter(emb_df: pd.DataFrame, color: str = None):
    if color and color in emb_df.columns:
        fig = px.scatter(emb_df, x="UMAP1", y="UMAP2", color=color, hover_name=emb_df.index)
    else:
        fig = px.scatter(emb_df, x="UMAP1", y="UMAP2", hover_name=emb_df.index)
    fig.update_layout(margin=dict(l=0,r=0,t=30,b=0))
    return fig

def bar_top_clones(df: pd.DataFrame, n: int = 10):
    cols = ["CDR3aa","V","J","total_count"]
    if not set(cols).issubset(df.columns):
        raise ValueError("Expected columns not found for bar_top_clones.")
    tmp = df.sort_values("total_count", ascending=False).head(n)
    tmp = tmp.assign(clonotype = tmp["CDR3aa"] + "|" + tmp["V"] + "|" + tmp["J"])
    fig = px.bar(tmp, x="clonotype", y="total_count")
    fig.update_layout(xaxis_title="Clonotype (CDR3|V|J)", yaxis_title="Total count",
                      margin=dict(l=0,r=0,t=30,b=0))
    return fig
