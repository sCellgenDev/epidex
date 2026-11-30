process RUN_MANIFEST {
    label 'process_single'

    input:
    val  manifest        // pre-rendered JSON: params, versions, provenance, inputs

    output:
    path 'params.json',      emit: json

    script:
    // Written as a process rather than from onComplete so it is covered by the
    // same publishing rules as everything else, and so a resumed run
    // regenerates it instead of leaving a manifest that describes a different
    // invocation.
    //
    // The FASTQ paths are in here, under `inputs`, and nowhere else. They were
    // also written as input_files.tsv on the grounds that a shell should not
    // need a JSON parser to read them; that bought a second file carrying the
    // same four fields from the same channel, with nothing but convention
    // keeping the two in agreement.
    """
    cat > params.json <<'MANIFEST_JSON'
${manifest}
MANIFEST_JSON
    """
}
