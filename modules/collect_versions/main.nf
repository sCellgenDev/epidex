process COLLECT_VERSIONS {
    label 'process_single'

    input:
    val versions

    output:
    path "software_versions.yml", emit: yaml

    exec:
    // Every process reports its tool version on the `versions` topic.
    def unique = versions.collect { entry -> entry instanceof List ? entry[1] : entry }
        .findAll { version -> version }
        .collect { version -> version.toString().trim() }
        .unique()
        .sort()
    task.workDir.resolve('software_versions.yml').text =
        "versions:\n" + unique.collect { version -> "  - \"${version.replace('"', '')}\"\n" }.join()
}
