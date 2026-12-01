import java.nio.file.AccessDeniedException
import java.nio.file.FileAlreadyExistsException
import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.StandardCopyOption
import java.security.MessageDigest

/*
 * The pipeline image, downloaded from the epidex GitHub release when a run
 * started with `nextflow run` finds it missing.
 *
 * The same protocol as bin/epidex/image.py, which does this for `epidex run`
 * before Nextflow starts: the release's epidex-<version>.sif is written to a
 * .part file beside its destination, checked against the release's
 * epidex-<version>.sif.sha256, and only then given its name. It runs in the
 * Nextflow head job, before any task is submitted, so no task ever downloads
 * an image. EPIDEX_RELEASE_URL and EPIDEX_REPO override where it comes from.
 */
class Image {

    /** A .part file younger than this is another download still running. */
    static final long STALE_MS = 2L * 3600 * 1000

    static String releaseUrl(String version) {
        String repo = System.getenv('EPIDEX_REPO') ?: 'scellgendev/epidex'
        String base = System.getenv('EPIDEX_RELEASE_URL') ?:
            "https://github.com/${repo}/releases/download/v${version}".toString()
        return "${base.replaceAll('/+$', '')}/epidex-${version}.sif".toString()
    }

    /**
     * Download epidex-<version>.sif to dest and check it. Returns null when
     * the image is in place, otherwise what went wrong (nothing is left
     * behind under dest's name).
     */
    static String download(String version, Path dest, Closure log) {
        String arch = System.getProperty('os.arch').toLowerCase()
        if (!(arch in ['amd64', 'x86_64'])) {
            return "this machine is ${arch}; the published image is x86_64 only. " +
                   "Build one here instead: containers/build_image.sh"
        }
        String url = releaseUrl(version)
        String expected
        try {
            expected = open(url + '.sha256').getText('UTF-8').trim().split(/\s+/)[0].toLowerCase()
        }
        catch (Exception e) {
            return "could not read the checksum ${url}.sha256 (${e.message}). " +
                   "Is there a release v${version}, and does this machine have internet access?"
        }
        if (!(expected ==~ /[0-9a-f]{64}/)) {
            return "${url}.sha256 holds no SHA-256 checksum"
        }

        Path part = dest.resolveSibling(dest.fileName.toString() + '.part')
        if (Files.exists(part) &&
                System.currentTimeMillis() - Files.getLastModifiedTime(part).toMillis() < STALE_MS) {
            return "another download of the image seems to be running (${part}). " +
                   "Wait for it to finish, or delete that file if it is left over."
        }
        Files.deleteIfExists(part)
        try {
            Files.createFile(part)
        }
        catch (FileAlreadyExistsException e) {
            return "another download of the image started at the same moment (${part})"
        }
        catch (AccessDeniedException e) {
            return "cannot write the image to ${dest.parent}"
        }

        log("Downloading the pipeline image (once): ${url}")
        MessageDigest digest = MessageDigest.getInstance('SHA-256')
        long done = 0
        try {
            URLConnection connection = connect(url)
            long total = connection.contentLengthLong
            int shown = -1
            connection.inputStream.withCloseable { InputStream input ->
                Files.newOutputStream(part).withCloseable { OutputStream output ->
                    byte[] buffer = new byte[1 << 20]
                    int n
                    while ((n = input.read(buffer)) > 0) {
                        output.write(buffer, 0, n)
                        digest.update(buffer, 0, n)
                        done += n
                        if (total > 0 && (int) (done * 10 / total) != shown) {
                            shown = (int) (done * 10 / total)
                            log("  ${(long) (done / 1e6)} of ${(long) (total / 1e6)} MB")
                        }
                    }
                }
            }
        }
        catch (Exception e) {
            Files.deleteIfExists(part)
            return "the download failed (${e.message})"
        }

        String actual = digest.digest().encodeHex().toString()
        if (actual != expected) {
            Files.deleteIfExists(part)
            return "checksum mismatch: expected ${expected}, got ${actual}; nothing was installed"
        }
        part.toFile().setExecutable(true, false)
        Files.move(part, dest, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE)
        log("  checksum OK: ${dest}")
        return null
    }

    private static URLConnection connect(String url) {
        URLConnection connection = URI.create(url).toURL().openConnection()
        connection.setRequestProperty('User-Agent', 'epidex-image-download')
        connection.connectTimeout = 60_000
        connection.readTimeout = 60_000
        return connection
    }

    private static InputStream open(String url) {
        return connect(url).inputStream
    }
}
