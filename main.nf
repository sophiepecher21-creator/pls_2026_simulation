#!/usr/bin/env nextflow
/*
 * Programming for Life Sciences — Week 12 skeleton.
 *
 * A two-step pipeline: make a family of datasets and collect their summaries.
 *
 *   nextflow run main.nf -profile conda --seeds 1,2,3 --marker_boosts 2.0,5.0,10.0
 *   nextflow run main.nf -profile conda -resume
 */

nextflow.enable.dsl = 2

include { SIMULATE } from './modules/simulate.nf'

params.seeds         = '1,2,3'
params.marker_boosts = '2.0,5.0,10.0'
params.outdir        = 'results'

process COLLECT {
    publishDir params.outdir, mode: 'copy'

    input:
    path summary_files

    output:
    path 'datasets.csv'

    script:
    """
    # Concatenate all summary files, keeping only the first header.
    head -n 1 \$(ls ${summary_files} | head -n 1) > datasets.csv

    for f in ${summary_files}; do
        tail -n +2 \$f >> datasets.csv
    done
    """
}

workflow {
    // Create channels of parameter values.
    seeds = Channel.of(params.seeds.toString().split(',')).map { it.trim().toInteger() }
    marker_boosts = Channel.of(params.marker_boosts.toString().split(',')).map { it.trim().toDouble() }

    // Generate one dataset per seed and marker boost combination.
    datasets = SIMULATE(
        seeds.combine(marker_boosts),
        file("${projectDir}/run.py"),
        file("${projectDir}/src"),
        file("${projectDir}/pyproject.toml"),
        file("${projectDir}/README.md"),
        file("${projectDir}/config/default.yaml"),
        file("${projectDir}/data/raw"),
        file("${projectDir}/data/raw_manifest.sha256")
    )

    // Collect all summary files into one CSV.
    COLLECT(datasets.summaries.collect())
}
