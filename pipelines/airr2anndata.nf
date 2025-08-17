#!/usr/bin/env nextflow

/*
 * Minimal AIRR → "AnnData-like CSV" pipeline (demo)
 * Usage: nextflow run pipelines/airr2anndata.nf --airr data/airr_demo.tsv --outdir results
 */

params.airr = params.airr ?: "data/airr_demo.tsv"
params.outdir = params.outdir ?: "results"

process AIRR_to_CSV {
    tag "$airr_file"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path airr_file from file(params.airr)

    output:
    path "anndata_like.csv"

    script:
    """
    python bin/airr2anndata.py --airr ${airr_file} --out anndata_like.csv
    """
}
