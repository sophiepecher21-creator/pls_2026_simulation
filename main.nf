
#!/usr/bin/env nextflow
/*
 * Programming for Life Sciences — Week 12 skeleton.
 *
 * A three-step pipeline: make a family of datasets, analyze each one, collect the scores.
 *
 *   nextflow run main.nf -profile conda --seeds 1,2,3 --bin_sizes 8,16
 *   nextflow run main.nf -profile conda -resume
 */

nextflow.enable.dsl = 2

include { SIMULATE } from './modules/simulate.nf'
include { ANALYZE  } from './modules/analyze.nf'

params.seeds      = '1,2,3'
params.bin_sizes  = '8,16'
params.outdir     = 'results'

process COLLECT {
    publishDir params.outdir, mode: 'copy'

    input:
    path score_files

    output:
    path 'scores.csv'

    script:
    """
    # Concatenate all score files, keeping only the first header.
    head -n 1 \$(ls ${score_files} | head -n 1) > scores.csv

    for f in ${score_files}; do
        tail -n +2 \$f >> scores.csv
    done
    """
}

workflow {
    // Create channels of parameter values.
    seeds     = Channel.of(params.seeds.toString().split(',')).map { it.trim().toInteger() }
    bin_sizes = Channel.of(params.bin_sizes.toString().split(',')).map { it.trim().toInteger() }

    // Generate one dataset per seed.
    datasets = SIMULATE(seeds)

    // Analyze every dataset with every bin size.
    scored = ANALYZE(datasets.combine(bin_sizes))

    // Collect all score files into one CSV.
    COLLECT(scored.collect())
}

