process QUANTIFY_RSEM_GENES {
  // An R script that extracts gene counts by sample to a table
  // tag "Dataset-wide"

  input:
    path(samples_txt)
    path(genes_results)
    val(output_label)

  output:
    tuple path("RSEM_Unnormalized_Counts${output_label}${params.assay_suffix}.csv"), path("RSEM_NumNonZeroGenes${output_label}${params.assay_suffix}.csv"), emit: publishables

  script:
    """
    Quantitate_non-zero_genes_per_sample_RSEM.R ${samples_txt} "${params.assay_suffix}" "${output_label}" ${genes_results}
    """

}