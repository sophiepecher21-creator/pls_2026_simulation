/*
 * One dataset per seed. Simulation groups: replace the script block with your own command.
 * Analysis groups: you will not run this process — see the README for how to use datasets
 * produced by a simulation group instead.
 */

process SIMULATE {
    tag "seed=${seed} boost=${marker_boost}"
    container 'ghcr.io/sophiepecher21-creator/pls_2026_simulation:sha-297de84' // Week 11 image
    publishDir "${params.outdir}/datasets", mode: 'copy'
    stageInMode 'copy'

    input:
    tuple val(seed), val(marker_boost)
    path source
    path runner
    path package_file
    path config_file
    path raw_data
    path raw_manifest

    output:
    tuple val(seed), val(marker_boost), path("dataset_seed${seed}_boost${marker_boost}")

    script:
    """
    export PYTHONPATH="\$PWD/local_package"
    export PYTHONHASHSEED=0
    export OMP_NUM_THREADS=1

    ${params.python} -m pip install --no-deps --no-build-isolation --target local_package .

    ${params.python} ${runner} \
        --config ${config_file} \
        --data-dir ${raw_data} \
        --seed ${seed} \
        --marker-boost ${marker_boost} \
        --out-dir dataset_seed${seed}_boost${marker_boost}
    """
    }
