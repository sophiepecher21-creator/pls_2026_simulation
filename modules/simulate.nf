
/*
 * One dataset per seed and marker boost combination.
 * Simulation groups: replace the script block with your own command.
 * Analysis groups: you will not run this process — see the README for how to use datasets
 * produced by a simulation group instead.
 */

process SIMULATE {
    tag "seed=${seed} boost=${marker_boost}"
    container 'ghcr.io/sophiepecher21-creator/pls_2026_simulation:sha-297de84'
    publishDir "${params.outdir}/datasets", mode: 'copy', pattern: 'dataset_*'

    stageInMode 'copy'
    cache 'deep'

    input:
    tuple val(seed), val(marker_boost)
    path run_script
    path source_code
    path package_config
    path readme
    path config_file
    path raw_data
    path manifest

    output:
    tuple val(seed), val(marker_boost), path("dataset_seed${seed}_boost${marker_boost}"), emit: datasets
    path "summary_seed${seed}_boost${marker_boost}.csv", emit: summaries

    script:
    """
    ${params.python} -m pip install --no-deps --no-build-isolation --target .packages .

    PYTHONPATH=.packages ${params.python} ${run_script} \
        --config ${config_file} \
        --data-dir ${raw_data} \
        --seed ${seed} \
        --marker-boost ${marker_boost} \
        --out-dir dataset_seed${seed}_boost${marker_boost}

    n_cells=\$(awk 'END {print NR-1}' dataset_seed${seed}_boost${marker_boost}/diagnostics/cells.csv)
    n_transcripts=\$(awk 'END {print NR-1}' dataset_seed${seed}_boost${marker_boost}/diagnostics/transcripts.csv)

    echo "seed,marker_boost,dataset,n_cells,n_transcripts" > summary_seed${seed}_boost${marker_boost}.csv
    echo "${seed},${marker_boost},dataset_seed${seed}_boost${marker_boost},\$n_cells,\$n_transcripts" >> summary_seed${seed}_boost${marker_boost}.csv
    """
}
