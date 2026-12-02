# Chooses a task's temporary directory on the node the task runs on.
#
# Sourced by every task before it starts (conf/base.config, beforeScript),
# on the host, before the container. It makes a private directory for the
# task and sets
#
#   EPIDEX_TMP_HOST  that directory; the container runtime binds it onto
#                    /var/tmp (conf/binds.config, the docker profile) and sets
#                    TMPDIR=/var/tmp inside, so it is visible wherever it is
#   TMPDIR           the same directory, for anything run on the host
#
#   . tmpdir.sh ATTEMPT NEED_BYTES TMP_DIR
#
#   ATTEMPT     task.attempt; each retry asks for twice the space
#   NEED_BYTES  the task's estimated temporary space (ext.tmp_bytes in
#               conf/modules.config); 0 for a task that writes little
#   TMP_DIR     params.tmp_dir, tried first; empty: not set
#
# Nothing here is specific to one cluster. Places are tried in order:
#
#   1. TMP_DIR, when set
#   2. what the scheduler made for this job: $SLURM_TMPDIR, then
#      <root>/<job id> under the usual local roots (/scratch/12345 ...),
#      then $TMPDIR, $TMP, $TEMP, $LOCAL_SCRATCH, $LOCALSCRATCH
#   3. the node's own local disks: /scratch, /localscratch, /local,
#      /lscratch, /tmp, /var/tmp (local file systems only)
#   4. the task's work directory, only when none of the above will do
#
# A place is used when it is writable and the space can be reserved there:
# the check allocates the bytes (fallocate, nothing is written) and frees them,
# which also meets a per-user quota that `df` does not show. A memory-backed
# (tmpfs) place is used only by tasks that write little. Every task checks for
# at least EPIDEX_TMP_FLOOR (512 MB). A $TMPDIR inherited from the job that
# submitted this one points at a directory on another node, which does not
# exist here, and is passed over.
#
# What was passed over, and why, goes to the task's .command.log.

EPIDEX_TMP_FLOOR=$((512 * 1048576))

# usage: epidex_tmp_fits DIR NEED SMALL_OK; sets epidex_tmp_why when it fails
epidex_tmp_fits() {
    local dir=$1 need=$2 small_ok=$3 avail fstype probe err
    epidex_tmp_why=''
    if [ ! -d "$dir" ] || [ ! -w "$dir" ]; then
        epidex_tmp_why='not writable'
        return 1
    fi
    if [ "$(uname -s)" = Linux ]; then
        fstype=$(stat -f -c %T "$dir" 2>/dev/null || true)
        if [ "$fstype" = tmpfs ] && [ "$small_ok" != 1 ]; then
            epidex_tmp_why='in memory (tmpfs)'
            return 1
        fi
    fi
    avail=$(df -Pk "$dir" 2>/dev/null | awk 'NR == 2 { printf "%.0f", $4 * 1024 }')
    if [ -n "$avail" ] && [ "$avail" -lt "$need" ]; then
        epidex_tmp_why="$(( avail / 1048576 )) MB free"
        return 1
    fi
    if command -v fallocate >/dev/null 2>&1; then
        probe="$dir/.epidex-probe.$$"
        if ! err=$(fallocate -l "$need" "$probe" 2>&1); then
            rm -f "$probe"
            case $err in
                *[Nn]ot\ supported*) ;;    # a file system without fallocate: df stands
                *[Qq]uota*) epidex_tmp_why="$(( need / 1048576 )) MB is over the user's quota"; return 1 ;;
                *)          epidex_tmp_why="cannot reserve $(( need / 1048576 )) MB"; return 1 ;;
            esac
        fi
        rm -f "$probe"
    fi
    return 0
}

# A guessed node-wide root must be a local disk: a network file system is no
# faster than the work directory.
epidex_tmp_local() {
    [ "$(uname -s)" = Linux ] || return 0
    case $(stat -f -c %T "$1" 2>/dev/null) in
        nfs*|lustre|gpfs|beegfs|cifs|smb*|fuse*|ceph*|panfs|9p) return 1 ;;
    esac
    return 0
}

epidex_choose_tmpdir() {
    local attempt=$1 need=$2 explicit=$3
    local small_ok=0 places='' place kind id root var value tried='' made=''
    [ "$need" -gt 0 ] 2>/dev/null || { need=0; small_ok=1; }
    [ "$need" -ge "$EPIDEX_TMP_FLOOR" ] || need=$EPIDEX_TMP_FLOOR
    while [ "$attempt" -gt 1 ]; do need=$(( need * 2 )); attempt=$(( attempt - 1 )); done

    # kind|path, one per line: "set" places are the job's or the user's,
    # "node" places are guessed and must be local.
    if [ -n "$explicit" ]; then
        mkdir -p "$explicit" 2>/dev/null
        places="set|$explicit"
    fi
    [ -n "${SLURM_TMPDIR:-}" ] && places="$places
set|$SLURM_TMPDIR"
    for id in "${SLURM_JOB_ID:-}" "${PBS_JOBID:-}" "${LSB_JOBID:-}" "${JOB_ID:-}"; do
        [ -n "$id" ] || continue
        for root in /scratch /localscratch /local /lscratch /scratch/local /tmp /var/tmp; do
            [ -d "$root/$id" ] && places="$places
set|$root/$id"
        done
    done
    for var in TMPDIR TMP TEMP LOCAL_SCRATCH LOCALSCRATCH; do
        eval "value=\${$var:-}"
        [ -n "$value" ] && places="$places
set|$value"
    done
    for root in /scratch /localscratch /local /lscratch /tmp /var/tmp; do
        places="$places
node|$root"
    done

    while IFS='|' read -r kind place; do
        [ -n "$place" ] || continue
        case "
$tried
" in *"
$place
"*) continue ;; esac
        tried="$tried
$place"
        [ -d "$place" ] || continue
        if [ "$kind" = node ] && ! epidex_tmp_local "$place"; then continue; fi
        if epidex_tmp_fits "$place" "$need" "$small_ok" &&
           made=$(mktemp -d "$place/epidex.XXXXXX" 2>/dev/null); then
            break
        fi
        echo "epidex: temporary files not in $place: ${epidex_tmp_why:-not writable}" >&2
        made=''
    done <<EOF
$places
EOF

    if [ -z "$made" ]; then
        made="$PWD/.tmp"
        mkdir -p "$made"
        echo "epidex: WARNING: no local disk on $(hostname) has $(( need / 1048576 )) MB for temporary files; using the work directory, which is slower. See the Troubleshooting page, 'Disk quota exceeded'." >&2
    else
        echo "epidex: temporary files in $made" >&2
    fi
    export EPIDEX_TMP_HOST="$made"
    export TMPDIR="$made"
}

epidex_choose_tmpdir "$@"
unset -f epidex_choose_tmpdir epidex_tmp_fits epidex_tmp_local
unset epidex_tmp_why EPIDEX_TMP_FLOOR
