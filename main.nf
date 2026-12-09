#!/usr/bin/env nextflow
/*
 * Programming for Life Sciences — Week 12.
 *
 * Generate one dataset per seed and marker boost combination.
 * Uses the existing tissue-sim command-line interface.
 */

nextflow.enable.dsl = 2

include { SIMULATE } from './modules/simulate.nf'

params.seeds = '1,2,3'
params.marker_boosts = '2.0,5.0,10.0'


process COLLECT {

    container 'ghcr.io/sophiepecher21-creator/pls_2026_simulation:sha-297de84'

    publishDir params.outdir, mode: 'copy'

    input:
    path datasets

    output:
    path 'datasets.csv'

    script:
    """
    ${params.python} - <<'PY'
    import csv
    from pathlib import Path

    def count_rows(path):
        with path.open(newline='') as handle:
            reader = csv.reader(handle)
            next(reader)
            return sum(1 for row in reader)

    rows = []

    for dataset in Path('.').glob('dataset_seed*_boost*'):
        seed, boost = dataset.name.removeprefix(
            'dataset_seed'
        ).split('_boost')

        rows.append({
            'dataset_id': dataset.name,
            'seed': int(seed),
            'marker_boost': float(boost),
            'n_cells': count_rows(dataset / 'diagnostics/cells.csv'),
            'n_transcripts': count_rows(dataset / 'diagnostics/transcripts.csv')
        })

    if not rows:
        raise ValueError('No datasets found')

    rows.sort(key=lambda row: (row['seed'], row['marker_boost']))

    with open('datasets.csv', 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            'dataset_id', 'seed', 'marker_boost',
            'n_cells', 'n_transcripts'
        ])
        writer.writeheader()
        writer.writerows(rows)
    PY
    """
}


workflow {

    seeds = Channel.fromList(
        params.seeds.toString().split(',').collect {
            it.trim().toInteger()
        }
    )

    boosts = Channel.fromList(
        params.marker_boosts.toString().split(',').collect {
            it.trim().toDouble()
        }
    )

    combinations = seeds.combine(boosts)

    datasets = SIMULATE(
        combinations,
        file("${projectDir}/src"),
        file("${projectDir}/run.py"),
        file("${projectDir}/pyproject.toml"),
        file("${projectDir}/config/default.yaml"),
        file("${projectDir}/data/raw"),
        file("${projectDir}/data/raw_manifest.sha256")
    )
    COLLECT(datasets.map { seed, boost, dataset -> dataset }.collect())
}
