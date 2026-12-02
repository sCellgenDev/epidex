# Chooses a task's temporary directory and exports it as TMPDIR.
#
# Sourced by every task before it starts (conf/base.config, beforeScript). It
# runs on the host, before the container and before the inputs are staged;
# Nextflow passes TMPDIR on into the container.
#
#   . tmpdir.sh ATTEMPT NEED_BYTES TMP_DIR VISIBLE_ROOTS
#
#   ATTEMPT        task.attempt
#   NEED_BYTES     the task's estimated temporary space (ext.tmp_bytes in
#                  conf/modules.config); 0 for a task that writes little
#   TMP_DIR        params.tmp_dir; empty: $TMPDIR, else /tmp
#   VISIBLE_ROOTS  the host's top-level directories that the container sees
#                  at the same path, space separated; '*' when it sees all
#
# The first choice is used when it is writable, visible inside the container,
# not in memory (tmpfs) for a task that needs space, and has room for the
# estimate. Otherwise, and on every retry, the task's own work directory is
# used, which is always visible and lives on the run's storage. The reason
# goes to the task's log.

epidex_choose_tmpdir() {
    local attempt=$1 need=$2 dir=${3:-${TMPDIR:-/tmp}} visible=$4
    local reason='' root avail fstype
    if [ "$attempt" -gt 1 ]; then
        reason="attempt $attempt"
    elif ! mkdir -p "$dir" 2>/dev/null || [ ! -w "$dir" ]; then
        reason="$dir is not writable"
    else
        root=/$(cd "$dir" && pwd -P | cut -d/ -f2)
        case " $visible " in
            *" * "*|*" $root "*) ;;
            *) reason="$dir is not visible inside the container (add $root to container_binds)" ;;
        esac
        if [ -z "$reason" ] && [ "$need" -gt 0 ]; then
            avail=$(df -Pk "$dir" 2>/dev/null | awk 'NR == 2 { printf "%.0f", $4 * 1024 }')
            fstype=$(stat -f -c %T "$dir" 2>/dev/null || true)
            if [ "$fstype" = tmpfs ]; then
                # Counts against the job's memory, not its disk.
                reason="$dir is in memory (tmpfs) and the task needs about $(( need / 1048576 )) MB"
            elif [ -z "$avail" ] || [ "$avail" -lt "$need" ]; then
                reason="$dir has $(( ${avail:-0} / 1048576 )) MB free and the task needs about $(( need / 1048576 )) MB"
            fi
        fi
    fi
    if [ -n "$reason" ]; then
        dir="$PWD/.tmp"
        mkdir -p "$dir"
        echo "epidex: temporary files in the work directory: $reason" >&2
    fi
    export TMPDIR="$dir"
}

epidex_choose_tmpdir "$@"
unset -f epidex_choose_tmpdir
