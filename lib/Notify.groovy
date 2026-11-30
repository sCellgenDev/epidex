/*
 * Completion report, for the log and for the optional e-mail.
 */
class Notify {

    /** Plain text: it has to survive whatever mail client reads it. */
    static String report(Object run) {
        def lines = [
            "Pipeline : ${run.manifest.name} ${run.manifest.version}",
            "Run name : ${run.runName}",
            "Status   : ${run.success ? 'completed' : 'FAILED'}",
            "Started  : ${run.start}",
            "Duration : ${run.duration}",
            "Command  : ${run.commandLine}",
            "Work dir : ${run.workDir}",
            "Results  : ${run.outputDir}",
        ]
        if (!run.success) {
            lines << ''
            lines << "Exit status : ${run.exitStatus}"
            if (run.errorMessage) {
                lines << "Error       : ${run.errorMessage}"
            }
            if (run.errorReport) {
                lines << ''
                lines << run.errorReport.toString()
            }
        }
        return lines.join('\n') + '\n'
    }
}
