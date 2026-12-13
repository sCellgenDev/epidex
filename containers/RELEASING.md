# Releasing a version and its image

Each release on GitHub carries the pipeline image built from exactly that
release's code. The first `epidex run` of a clone downloads it from there
(checksum checked), so users never have to build it. Hosting it there is free for a public repository
(release files up to 2 GB each).

## Once: the GitHub command-line tool

```bash
micromamba install -n epidex -c conda-forge gh     # or any other way to get gh
gh auth login            # GitHub.com > HTTPS > "Login with a web browser":
                         # copy the code, open the link on any computer
```

You need write access to `scellgendev/epidex`. If the organisation uses single
sign-on, authorise the login for it when GitHub asks.

## Per release

1. **Set the version** in `nextflow.config` (`manifest.version`, the
   default `container_image` that names `epidex-<version>.sif`, and the
   docker profile's `ghcr.io/scellgendev/epidex:<version>`), in
   `pyproject.toml` and in `containers/Dockerfile` (`ARG VERSION`). Add the changes to `CHANGELOG.md`. Commit and push, so
   `main` holds exactly what is released.

2. **Build the image from that commit**, on an x86_64 machine, with a clean
   working tree (`git status` shows nothing):

   ```bash
   containers/build_image.sh
   ```

3. **Check it** before publishing:

   ```bash
   apptainer exec epidex-<version>.sif epidex-demux --help > /dev/null && echo "image OK"
   ```

   and run a small dataset end to end.

4. **Checksum and release.** The tag is created on the current `main`:

   ```bash
   v=<version>
   sha256sum epidex-$v.sif > epidex-$v.sif.sha256
   gh release create v$v epidex-$v.sif epidex-$v.sif.sha256 \
       --repo scellgendev/epidex --target main --title "epidex $v" \
       --notes "Pipeline image for x86_64 Linux. The first epidex run downloads it automatically (or: containers/download_image.sh). The image bundles third-party software under its own licences; see containers/THIRD_PARTY_LICENSES.md for the list and where to obtain the sources."
   ```

   The upload of about 450 MB takes a few minutes. Do this right after
   pushing the version: until the release exists, the first `epidex run` of a
   fresh clone has no image to download.

5. **The Docker image follows by itself.** Publishing the release starts the
   `image` workflow (`.github/workflows/image.yml`), which builds
   `containers/Dockerfile` for linux/amd64 and linux/arm64 and pushes
   `ghcr.io/scellgendev/epidex:<version>` and `:latest` (about 30 to 60
   minutes; follow it under Actions). After its very first run, once: open
   the organisation's **Packages > epidex > Package settings**, set the
   visibility to **Public**, and connect it to the `epidex` repository.
   Remember to update the tag in `nextflow.config`'s docker profile with the
   version (step 1).

6. **Test the download** on another machine, or after moving the local copy
   aside:

   ```bash
   mv epidex-$v.sif epidex-$v.sif.local
   containers/download_image.sh && cmp epidex-$v.sif epidex-$v.sif.local && rm epidex-$v.sif.local
   ```

## Fixing a release

To replace the image of an existing release (the same version, rebuilt):

```bash
sha256sum epidex-$v.sif > epidex-$v.sif.sha256
gh release upload v$v epidex-$v.sif epidex-$v.sif.sha256 --repo scellgendev/epidex --clobber
```

Prefer a new version for anything that changes results: users who already
downloaded an image keep the old one, and `download_image.sh` does not
replace an existing image without `--force`.

## A development pre-release

To let testers outside your cluster run work from `development` before it is
released, publish it as a pre-release with a `-dev` version, for example
`0.3.3-dev`:

1. Set the version as in step 1 above, on `development`, and push.
2. Build and check the image as in steps 2 and 3, from that commit.
3. Release it as a pre-release on `development`:

   ```bash
   v=0.3.3-dev
   sha256sum epidex-$v.sif > epidex-$v.sif.sha256
   gh release create v$v epidex-$v.sif epidex-$v.sif.sha256 \
       --repo scellgendev/epidex --target development --prerelease \
       --title "epidex $v (development)" \
       --notes "Development build for testing; not a release."
   ```

The tester clones that tag (`git clone --branch v0.3.3-dev ...`) and their
first `epidex run` downloads the image, as for a release. The Docker image is
built too and tagged `:0.3.3-dev` only; `:latest` stays on the last full
release. Before the real release, set the version without `-dev`.
