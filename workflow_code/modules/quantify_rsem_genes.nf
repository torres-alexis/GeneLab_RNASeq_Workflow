process QUANTIFY_RSEM_GENES {
  // An R script that extracts gene counts by sample to a table
  // tag "Dataset-wide"

  input:
    path("samples.txt")
    path("03-RSEM_Counts/*")
    val(output_label)

  output:
    tuple path("RSEM_Unnormalized_Counts${output_label}${params.assay_suffix}.csv"), path("RSEM_NumNonZeroGenes${output_label}${params.assay_suffix}.csv"), emit: publishables

  script:
    """
    Quantitate_non-zero_genes_per_sample_RSEM.R "${params.assay_suffix}" "${output_label}"
    """

}