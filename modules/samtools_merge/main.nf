// The chunks of one library and genome become one coordinate-sorted BAM in
// two steps: SAMTOOLS_MERGE_GROUP merges one group of whole contigs across all
// chunks (params.merge_groups groups, all at once, plus the reads with no
// position), and SAMTOOLS_MERGE_CONCAT joins the groups in header order and
// indexes the result.
//
// Why not one `samtools merge` over every chunk: that is a single merge loop.
// On one cluster it was CPU-bound at ~35 MB/s; on another it was held to
// 2.4 MB/s by the storage, reading 98 files 32 KB at a time. Each group task
// reads only its own contigs' blocks, through the chunk indexes TAG_CHUNK
// writes, so both the work and the read requests are spread over the groups.
// Measured on 98 chunks of a PBMC library (188 GB in, 127 GB out): 55.5 min
// as one merge, 18.5 min with 16 groups, the output identical read for read
// (documentation: performance, "Merging the chunks").
//
// Still a k-way merge of the already-sorted chunks, not a concatenate-then-
// sort: the per-chunk sorts run inside the chunk tasks, off the critical path
// (documentation: performance, "Options considered and not taken").
//
// No label on either process: a withLabel selector outranks a process-body
// directive, and the time limits here are derived from the inputs. cpus and
// memory come from conf/modules.config and the profiles.

process SAMTOOLS_MERGE_GROUP {
    tag   "${meta.id} ${group}"

    // The group's share of the input at a conservative 2 MB/s -- about what
    // the slower cluster managed for one merge -- so a large library is not
    // first given a limit it cannot meet and then restarted from zero.
    time { Sizing.mergeGroupTime(bams, params.merge_groups as int, task.attempt) }

    input:
    tuple val(meta), path(bams), path(indexes), val(group)

    output:
    tuple val(meta), path("${meta.id}.group_${group}.bam"), emit: piece

    script:
    def out = "${meta.id}.group_${group}.bam"
    if (group == 'unplaced') {
        // Reads with no position at all sort after every contig. `merge -R`
        // does not take "*", and a merge would emit these chunk by chunk in
        // list order anyway (equal keys go to the lowest input first), which
        // concatenating the per-chunk extracts reproduces exactly.
        """
        ls -1 *.tags.bam > bam_list.txt
        mkdir unplaced
        i=0
        while read -r bam; do
            i=\$((i + 1))
            samtools view --no-PG -b -o unplaced/\$(printf '%05d' \$i).bam "\$bam" '*'
        done < bam_list.txt
        samtools cat --no-PG -o ${out} unplaced/*.bam
        rm -rf unplaced
        """
    }
    else {
        // Every group task derives the same partition from the chunk indexes
        // (idxstats reads only the index) and keeps its own share: contiguous
        // runs of whole contigs in header order, so the groups concatenate
        // into a sorted file, as even in reads as the contigs allow (the
        // smallest possible largest group, found by bisection). Whole contigs
        // because a region query returns every read overlapping it, so a
        // boundary inside a contig would put the reads across it in two groups.
        """
        ls -1 *.tags.bam > bam_list.txt
        while read -r bam; do samtools idxstats "\$bam"; done < bam_list.txt \\
          | awk -v n=${params.merge_groups as int} -v k=${group as int} '
                \$1 != "*" {
                    if (!(\$1 in reads)) { m++; name[m] = \$1; len[\$1] = \$2 }
                    reads[\$1] += \$3 + \$4; total += \$3 + \$4
                }
                function pack(cap,    g, acc, i, r) {
                    g = 1; acc = 0
                    for (i = 1; i <= m; i++) {
                        r = reads[name[i]]
                        if (acc > 0 && acc + r > cap) { g++; acc = 0 }
                        acc += r; grp[i] = g
                    }
                    return g
                }
                END {
                    lo = 0; hi = total
                    for (i = 1; i <= m; i++) if (reads[name[i]] > lo) lo = reads[name[i]]
                    while (lo < hi) { mid = int((lo + hi) / 2); if (pack(mid) <= n) hi = mid; else lo = mid + 1 }
                    pack(lo)
                    for (i = 1; i <= m; i++) if (grp[i] == k) print name[i] "\\t0\\t" len[name[i]]
                }' > group.bed

        if [ -s group.bed ]; then
            samtools merge -@ ${task.cpus} -L group.bed -b bam_list.txt -o ${out}
        else
            # Fewer contigs than groups: this group is empty, but still a BAM
            # with the header, so the join needs no special case.
            samtools view --no-PG -H -b -o ${out} "\$(head -1 bam_list.txt)"
        fi
        """
    }
}

process SAMTOOLS_MERGE_CONCAT {
    tag   "${meta.id}"

    // One sequential pass to join the groups and one to index the result:
    // 255 MB/s measured, 20 MB/s assumed.
    time { Sizing.mergeConcatTime(pieces, task.attempt) }

    input:
    tuple val(meta), path(pieces)

    output:
    tuple val(meta), path("${meta.id}.merged.bam"), path("${meta.id}.merged.bam.{csi,bai}"), emit: bam
    tuple val(meta), eval('samtools --version | head -1'), topic: versions

    script:
    // Groups in header order, then the reads with no position. `samtools cat`
    // copies the compressed blocks without decoding them and keeps the first
    // group's header, which is the merged one. The count check stops a
    // missing group from becoming a silently incomplete BAM.
    //
    // CSI by default: BAI cannot address contigs over 512 Mbp, which the
    // axolotl assembly exceeds.
    """
    { ls -1 ${meta.id}.group_[0-9]*.bam | sort; ls -1 ${meta.id}.group_unplaced.bam; } > piece_list.txt
    test "\$(wc -l < piece_list.txt)" -eq ${(params.merge_groups as int) + 1}
    samtools cat -b piece_list.txt -o ${meta.id}.merged.bam
    samtools index -@ ${task.cpus} ${params.bam_index == 'bai' ? '-b' : '-c'} ${meta.id}.merged.bam
    """
}
