/*
 * Boolean parameters.
 */
class Flags {

    private static final List<String> TRUE  = ['true', 'yes', 'on', '1']
    private static final List<String> FALSE = ['false', 'no', 'off', '0', '']

    /**
     * Read a boolean parameter.
     *
     * Nextflow hands every value given on the command line to the script as a
     * String, and in Groovy every non-empty String is truthy -- so a plain
     * `if (params.make_bigwigs)` is TRUE for `--make_bigwigs false`, silently
     * doing the opposite of what was asked. Every boolean parameter is read
     * through here instead.
     *
     * An unrecognised value is an error rather than a silent default: a typo
     * in a flag should stop the run, not quietly change what it produces.
     */
    static boolean on(Object value) {
        if (value == null) {
            return false
        }
        if (value instanceof Boolean) {
            return (Boolean) value
        }
        String text = value.toString().trim().toLowerCase()
        if (text in TRUE) {
            return true
        }
        if (text in FALSE) {
            return false
        }
        throw new IllegalArgumentException(
            "expected a boolean (true/false), got '${value}'")
    }

    /**
     * Read a list parameter.
     *
     * The same trap in another shape: `--ligation_modes all` arrives as the
     * String "all", and iterating a String walks its characters -- a, l, l.
     * A config file gives a real List; the command line gives a String, taken
     * here as comma-separated.
     */
    static List<String> list(Object value) {
        if (value == null) {
            return []
        }
        if (value instanceof Collection) {
            return ((Collection) value).collect { it.toString().trim() }.findAll { it }
        }
        return value.toString().tokenize(',').collect { it.trim() }.findAll { it }
    }
}
