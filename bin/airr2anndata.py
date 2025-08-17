#!/usr/bin/env python3
import argparse
import pandas as pd

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--airr", required=True, help="AIRR-like TSV")
    ap.add_argument("--out", required=True, help="Output CSV (cells x features toy format)")
    args = ap.parse_args()

    df = pd.read_csv(args.airr, sep="\t", comment="#")
    # Toy conversion: pivot to sample x clonotype-count matrix (sum counts)
    df["clonotype"] = df["CDR3aa"] + "|" + df["V"] + "|" + df["J"]
    mat = df.pivot_table(index="sample_id", columns="clonotype", values="count", aggfunc="sum", fill_value=0)
    # Save a simple CSV representing "AnnData-like" counts matrix
    mat.to_csv(args.out)
    print(f"Wrote {args.out} with shape {mat.shape}")

if __name__ == "__main__":
    main()
