nextflow.enable.dsl=2
params.inputs = null
params.graph = null
params.outdir = 'graph-output'
params.threads = 8

process BUILD {
    cpus params.threads
    input:
    path genomes
    path engine
    path source
    output:
    path 'graph'
    script:
    """
    mkdir graph
    cd graph
    bash '../${source}/build.sh' .. ${task.cpus}
    """
}

process FIGURE_TABLES {
    publishDir params.outdir, mode: 'copy'
    input:
    path graph
    path source
    output:
    path 'tables'
    script:
    """
    export PYTHONDONTWRITEBYTECODE=1
    unset PYTHONOPTIMIZE
    python3 '${source}/summarise.py' '${graph}' tables
    (cd tables && sha256sum -c '../${source}/expected.sha256')
    mkdir scratch
    TMPDIR="\$PWD/scratch" Rscript --vanilla '${source}/mtr.R' tables '${source}/mtr-codons.tsv' tables/Mtr-gene-order.pdf
    """
}

workflow {
    if ((!params.inputs && !params.graph) || (params.inputs && params.graph))
        error 'Supply either --inputs or --graph'
    source = file(projectDir)
    if (params.graph) {
        FIGURE_TABLES(file(params.graph, checkIfExists: true), source)
    } else {
        BUILD(file("${params.inputs}/genomes", checkIfExists: true),
              file("${params.inputs}/pangenomegraphengine.py", checkIfExists: true), source)
        FIGURE_TABLES(BUILD.out, source)
    }
}
