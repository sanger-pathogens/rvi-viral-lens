
//
// Since files can (currently) only be published via processes, these
// dummy process acts to publsh any file we like. Two processes are
// provided: one for publishing files with an associated meta
// ( for per-sample publishing), and one without (for run-level)
//

process publish_persample_files {
    label "consensus_output"

    input:
        tuple val(meta), path(files)

    output:
        tuple val(meta), path(files)

    script:
    """
    echo "Published: ${files}"
    """
}

process publish_perrun_files {
   label "run_output"

    input:
        path(files)

    output:
        path(files)

    script:
    """
    echo "Published: ${files}"
    """
}
