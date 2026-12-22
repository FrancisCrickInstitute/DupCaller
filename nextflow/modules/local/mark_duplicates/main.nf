process MARK_DUPLICATES {
    tag "${sample_id}:${type}"
    cache 'lenient'   // see BWA_MEM2_SORT
    // 4.3.0.0--py36hdfd78af_0
    container 'quay.io/biocontainers/gatk4@sha256:49f91bc0fcb704271c18a519715bf161141c0a00be4cf49c7ef2866de1f59a46'
    // Kept for calling again later without realigning (DupCaller.nf --from_bams).
    // By default -resume leaves an existing file alone, even one cut off when an earlier head
    // job was killed mid-copy. 'lenient' replaces a BAM only when its size is wrong.
    publishDir "${params.outdir}/bam", mode: 'copy', pattern: '*.bam', overwrite: 'lenient', enabled: params.publish_bams.toString() != 'false'
    publishDir "${params.outdir}/bam", mode: 'copy', pattern: '*.{bai,txt}', overwrite: true, enabled: params.publish_bams.toString() != 'false'

    input:
    tuple val(sample_id), val(type), path(bam), path(bai)

    output:
    tuple val(sample_id), val(type),
          path("${sample_id}_${type}.mkdped.bam"),
          path("${sample_id}_${type}.mkdped.bam.bai"), emit: bam
    path "${sample_id}_${type}.mkdp_metrics.txt", emit: metrics

    script:
    // Sort files spill to tmp/ in the task work dir, not Java's default tmp dir
    // (often a small node-local /tmp). Picard makes its TMP_DIR world-readable and
    // writable, and on storage where a new directory's owner bits are empty (access
    // granted by group ACL) that leaves the owner unable to enter it. So TMP_DIR is
    // a subdirectory, not the work dir (whose loss would also hide the exit code
    // from Nextflow), and it gets owner rwx first, which Picard's change keeps.
    def heap_gb = Math.max(1, (task.memory.toGiga() * 0.8) as int)
    """
    if [ "\$(head -c 1 ${bam} | od -An -tx1 | tr -d ' ')" = "00" ]; then
        echo "ERROR: ${bam} was cleared after an earlier run marked duplicates on it; delete the BWA_MEM2_SORT work directory of ${sample_id}:${type} (or run without -resume)" >&2
        exit 1
    fi

    mkdir -p tmp && chmod u+rwx tmp
    gatk --java-options "-Xmx${heap_gb}g -Djava.io.tmpdir=\$PWD/tmp" MarkDuplicates \\
        -I ${bam} \\
        -O ${sample_id}_${type}.mkdped.bam \\
        -M ${sample_id}_${type}.mkdp_metrics.txt \\
        --TMP_DIR \$PWD/tmp \\
        --READ_NAME_REGEX "(?:.*:)?([0-9]+)[^:]*:([0-9]+)[^:]*:([0-9]+)[^:]*\$" \\
        --DUPLEX_UMI \\
        --TAGGING_POLICY OpticalOnly \\
        --BARCODE_TAG DB \\
        --CREATE_INDEX true

    # The GATK image has no samtools; MarkDuplicates writes X.mkdped.bai.
    mv ${sample_id}_${type}.mkdped.bai ${sample_id}_${type}.mkdped.bam.bai

    for f in ${bam} ${bai}; do
        real=\$(readlink -f "\$f")
        [ -e "\$(dirname "\$real")/.command.run" ] || continue   # only another task's output
        size=\$(stat -c %s "\$real")
        truncate -s 0 "\$real" && truncate -s "\$size" "\$real" \\
            || echo "WARNING: could not clear \$real" >&2
    done
    rm -rf tmp
    """

    stub:
    """
    touch ${sample_id}_${type}.mkdped.bam ${sample_id}_${type}.mkdped.bam.bai ${sample_id}_${type}.mkdp_metrics.txt
    """
}
