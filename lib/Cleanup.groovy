import java.nio.file.FileVisitResult
import java.nio.file.Files
import java.nio.file.LinkOption
import java.nio.file.Path
import java.nio.file.SimpleFileVisitor
import java.nio.file.attribute.BasicFileAttributes
import java.util.concurrent.atomic.AtomicLong

/*
 * Per-task cleanup of work-directory intermediates.
 *
 * Nextflow's own `cleanup` setting only empties the work directory once the
 * whole run has finished, so peak disk still holds every generation of
 * intermediates at once. ('eager' is not a supported value in 26.04 -- any
 * truthy value behaves identically, verified by giving it a nonsense one.)
 *
 * This deletes a producer's files as soon as the task that consumed them has
 * emitted, so disk tracks one generation rather than all of them. The cost is
 * that -resume cannot restart from a cleaned task; the pipeline warns about
 * that combination at startup.
 */
class Cleanup {

    private static final AtomicLong FILES = new AtomicLong()
    private static final AtomicLong BYTES = new AtomicLong()

    /**
     * Delete `files`, but only those that live under `workDir`.
     *
     * An item may be a directory a task emitted (RANGE_TASK's range_<k>/):
     * it goes with everything inside it.
     *
     * The guard is what makes this safe to point at a process input: a task
     * stages the user's own FASTQs and reference files alongside its
     * intermediates, and those are never ours to remove. Anything resolving
     * outside the work directory is left alone.
     *
     * Failures are swallowed deliberately. A file that is already gone, or on
     * a read-only mount, is not a reason to fail a run that has otherwise
     * succeeded -- the worst case is that disk is not reclaimed.
     */
    static void discard(Object files, Object workDir) {
        if (workDir == null) {
            return
        }
        Path root = (workDir as Path).toAbsolutePath()
        for (Object item : flatten(files)) {
            if (!(item instanceof Path)) {
                continue
            }
            try {
                Path path = ((Path) item).toAbsolutePath()
                if (!path.startsWith(root) || path == root) {
                    continue
                }
                if (Files.isDirectory(path, LinkOption.NOFOLLOW_LINKS)) {
                    removeTree(path)
                    continue
                }
                if (!Files.isRegularFile(path)) {
                    continue
                }
                long size = Files.size(path)
                if (Files.deleteIfExists(path)) {
                    FILES.incrementAndGet()
                    BYTES.addAndGet(size)
                }
            }
            catch (Exception ignored) {
            }
        }
    }

    /**
     * Delete a directory and everything in it, counting the files.
     *
     * Symbolic links are removed as links, never followed, so a staged input
     * inside the directory takes nothing outside it along. An entry that
     * cannot be removed is skipped and leaves its parents in place.
     */
    private static void removeTree(Path dir) {
        Files.walkFileTree(dir, new SimpleFileVisitor<Path>() {
            @Override
            FileVisitResult visitFile(Path file, BasicFileAttributes attrs) {
                try {
                    long size = attrs.isRegularFile() ? attrs.size() : 0L
                    if (Files.deleteIfExists(file) && attrs.isRegularFile()) {
                        FILES.incrementAndGet()
                        BYTES.addAndGet(size)
                    }
                }
                catch (Exception ignored) {
                }
                return FileVisitResult.CONTINUE
            }

            @Override
            FileVisitResult visitFileFailed(Path file, IOException exc) {
                return FileVisitResult.CONTINUE
            }

            @Override
            FileVisitResult postVisitDirectory(Path visited, IOException exc) {
                try {
                    Files.deleteIfExists(visited)
                }
                catch (Exception ignored) {
                }
                return FileVisitResult.CONTINUE
            }
        })
    }

    /** Channel items are arbitrarily nested lists of paths and metadata. */
    private static List flatten(Object value) {
        if (value == null) {
            return []
        }
        if (value instanceof Collection) {
            return ((Collection) value).collectMany { flatten(it) }
        }
        return [value]
    }

    /**
     * Remove this run's emptied task directories once Nextflow has cleaned up.
     *
     * `cleanup` deletes each task directory (work/ab/cdef...) but not its
     * two-character parent (work/ab/), so a successful run left the work
     * directory full of empty ones. Nextflow's cleanup runs after the session
     * is destroyed -- after every onComplete handler -- so the pruning is
     * registered here and done at JVM exit, when the task directories are gone.
     *
     * Which parents are this run's is read from the directories themselves:
     * the two-hex-character ones, empty, and modified since the run started.
     * Deleting a task directory touches its parent, so every parent this run
     * emptied qualifies. (The task cache cannot say: its index is written only
     * when the session closes, and it is empty while onComplete runs.) An
     * empty parent from an older run is left alone, and one holding another
     * run's tasks is not empty -- the work directory sits beside --outdir and
     * may be shared. The work directory itself goes only if nothing at all is
     * left in it.
     *
     * Best effort, like everything here: a directory that cannot be read or
     * removed is skipped, and nothing it does can fail a finished run.
     */
    static void pruneEmptyAtExit(Object started) {
        Path root
        long since
        try {
            // Looked up here: neither `workflow` nor `params` is visible from
            // inside an onComplete handler.
            root = (nextflow.Global.session.workDir as Path).toAbsolutePath()
            since = started.toInstant().toEpochMilli() - 1000
        }
        catch (Exception ignored) {
            return
        }
        Runtime.getRuntime().addShutdownHook(new Thread({
            try {
                def children = Files.newDirectoryStream(root)
                List<Path> parents = []
                try {
                    for (Path child : children) {
                        if (child.fileName.toString() ==~ /[0-9a-f]{2}/ && Files.isDirectory(child)
                                && Files.getLastModifiedTime(child).toMillis() >= since) {
                            parents << child
                        }
                    }
                }
                finally {
                    children.close()
                }
                for (Path parent : parents) {
                    removeIfEmpty(parent, root)
                }
                removeIfEmpty(root, root.parent)
            }
            catch (Exception ignored) {
            }
        } as Runnable))
    }

    /** Delete `dir` if it is an empty directory under `root`; never throws. */
    private static void removeIfEmpty(Path dir, Path root) {
        try {
            if (dir == null || root == null || !dir.startsWith(root) || !Files.isDirectory(dir)) {
                return
            }
            def entries = Files.newDirectoryStream(dir)
            boolean empty
            try {
                empty = !entries.iterator().hasNext()
            }
            finally {
                entries.close()
            }
            if (empty) {
                Files.delete(dir)
            }
        }
        catch (Exception ignored) {
        }
    }

    /** One line for the completion report, or null when nothing was removed. */
    static String summary() {
        long files = FILES.get()
        if (files == 0) {
            return null
        }
        return "Intermediates removed during the run: ${files} files, " +
               new nextflow.util.MemoryUnit(BYTES.get()).toString()
    }
}
