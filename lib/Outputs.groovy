import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.attribute.FileTime

/*
 * Post-publish tidying of the results directory.
 */
class Outputs {

    /** Index suffixes whose modification time samtools, pysam and deeptools compare. */
    private static final List<String> INDEX_SUFFIXES = ['.csi', '.bai', '.tbi']

    /**
     * Make every published index at least as new as the file it indexes.
     *
     * Publishing copies a BAM and its index concurrently and stamps each with
     * the time its own copy finished, so a large BAM routinely lands after its
     * tiny index and every downstream tool then warns that the index is out of
     * date. Measured: a 400 MB BAM published 103 ms after its index.
     *
     * Ordering the copies is not available from a workflow output block, so
     * the timestamps are corrected once, here, after all publishing is done.
     */
    static int restampIndexes(Object outputDir) {
        if (outputDir == null) {
            return 0
        }
        int restamped = 0
        try {
            Path root = outputDir as Path
            if (!Files.isDirectory(root)) {
                return 0
            }
            for (Path index : Files.walk(root).filter { isIndex(it) }.toList()) {
                Path data = index.resolveSibling(stripIndexSuffix(index.getFileName().toString()))
                if (!Files.isRegularFile(data)) {
                    continue
                }
                long dataMillis = Files.getLastModifiedTime(data).toMillis()
                if (Files.getLastModifiedTime(index).toMillis() > dataMillis) {
                    continue
                }
                Files.setLastModifiedTime(index, FileTime.fromMillis(dataMillis + 1000L))
                restamped++
            }
        }
        catch (Exception ignored) {
            // Cosmetic: a results directory that cannot be re-stamped is not a
            // reason to fail a run that has already produced its outputs.
        }
        return restamped
    }

    private static boolean isIndex(Path path) {
        String name = path.getFileName().toString()
        return Files.isRegularFile(path) && INDEX_SUFFIXES.any { name.endsWith(it) }
    }

    private static String stripIndexSuffix(String name) {
        String suffix = INDEX_SUFFIXES.find { name.endsWith(it) }
        return name.substring(0, name.length() - suffix.length())
    }
}
