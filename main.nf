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
params.raw_data      = "${projectDir}/data/raw"

process COLLECT {
    container params.simulation_image
    publishDir params.outdir, mode: 'copy'

    stageInMode 'copy'
    cache 'deep'

    input:
    path summary_files
    path source_code
    path package_config
    path readme
    path license_file

    output:
    path 'datasets.csv'

    script:
    """
    ${params.python} -m pip install --no-deps --no-build-isolation --target .packages .
    PYTHONPATH=.packages ${params.python} -m tissue_sim.collect \\
        --inputs ${summary_files} --out datasets.csv
    """
}

workflow {
    raw_data = file(params.raw_data)
    if (!raw_data.isDirectory()) {
        error "No raw data directory at ${raw_data}. Install the course data packs (see README) or pass --raw_data /path/to/raw."
    }

    source_code = file("${projectDir}/src")
    package_config = file("${projectDir}/pyproject.toml")
    readme = file("${projectDir}/README.md")
    license_file = file("${projectDir}/LICENSE")

    // Create channels of parameter values.
    seeds = Channel.of(params.seeds.toString().split(',')).map { it.trim().toInteger() }
    marker_boosts = Channel.of(params.marker_boosts.toString().split(',')).map { it.trim().toDouble() }

    // Generate one dataset per seed and marker boost combination.
    datasets = SIMULATE(
        seeds.combine(marker_boosts),
        file("${projectDir}/run.py"),
        source_code,
        package_config,
        readme,
        license_file,
        file("${projectDir}/config/default.yaml"),
        raw_data,
        file("${projectDir}/data/raw_manifest.sha256")
    )

    // Sort staged inputs so the collection task is also stable on resume.
    summaries = datasets.summaries.collect().map { files -> files.sort { it.name } }
    COLLECT(summaries, source_code, package_config, readme, license_file)
}
