process FEATURECOUNTS {

  input:
    val(meta)
    tuple path(genomeFasta), path(genomeGtf)
    val(gtf_features)
    val(strandedness)
    path(bam_files)

  output:
    path("FeatureCounts${params.assay_suffix}.tsv"),   emit: counts
    path("FeatureCounts${params.assay_suffix}.tsv.summary"), emit: summary
    path("versions.yml"),                           emit: versions

  script:
    def pairedOption = meta.paired_end ? "-p --countReadPairs -d 10 -D 1000 -P -B" : ""
    def strandOption = (strandedness == "unstranded") ? 0 : (strandedness == "sense") ? 1 : 2
    """
    # Build a list of BAM files
    bam_list=\$(ls *.bam | tr '\n' ' ')

    if ${meta.paired_end}; then
      bam_check=\$(mktemp .bam_check.XXXXXX)
      trap 'rm -f "\$bam_check"' EXIT
      empty_bams=0
      for bam in *.bam; do
        rm -f "\$bam_check"
        if ! propmapped -i "\$bam" -o "\$bam_check"; then
          echo "ERROR: FEATURECOUNTS could not inspect sample BAM '\$bam'." >&2
          exit 1
        fi
        if [[ ! -s "\$bam_check" ]]; then
          echo "ERROR: FEATURECOUNTS did not get mapping statistics for sample BAM '\$bam'." >&2
          exit 1
        fi
        total=\$(awk -F, 'NF >= 4 && \$(NF-2) ~ /^[0-9]+\$/ {print \$(NF-2)}' "\$bam_check")
        if [[ ! "\$total" =~ ^[0-9]+\$ ]]; then
          echo "ERROR: FEATURECOUNTS could not determine the read count for sample BAM '\$bam'." >&2
          exit 1
        fi
        if [[ "\$total" == 0 ]]; then
          echo "ERROR: FEATURECOUNTS cannot count paired-end sample BAM '\$bam': it contains no alignment records. Review this sample's alignment and filtering results." >&2
          empty_bams=1
        fi
      done
      if [[ "\$empty_bams" == 1 ]]; then
        exit 1
      fi
    fi

    # Get all unique feature types in the reference GTF file
    GTF_FEATURES=\$(grep -v '^#' "${genomeGtf}" | cut -f3 | sort | uniq | tr '\n' ',' | sed 's/,\$//')

    # Run featureCounts using the renamed files
    featureCounts ${pairedOption} \\
      -T ${task.cpus} \\
      -G ${genomeFasta} \\
      -a ${genomeGtf} \\
      -t "\${GTF_FEATURES}" \\
      -s ${strandOption} \\
      -M \\
      --fraction \\
      -o "FeatureCounts${params.assay_suffix}.tsv" \\
      \$bam_list

    # Clean up sample/column names: remove .bam extensions and assay_suffix
    sed -i -E "2s/(_sorted)?\\.bam//g; 2s/${params.assay_suffix}//g" FeatureCounts${params.assay_suffix}.tsv
    sed -i -E "1s/(_sorted)?\\.bam//g; 1s/${params.assay_suffix}//g" FeatureCounts${params.assay_suffix}.tsv.summary

    echo '"${task.process}":' > versions.yml
    echo "    subread: \$(featureCounts -v 2>&1 | awk '{print \$2}' | sed 's/^v//' | tr -d '\n')" >> versions.yml
    """
}
