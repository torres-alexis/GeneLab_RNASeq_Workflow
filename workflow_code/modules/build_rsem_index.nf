process BUILD_RSEM_INDEX {
  // Builds RSEM index, this is ercc-spike-in, organism, and ensembl version specific
  tag "Refs: ${ genome_fasta }, ${ genome_gtf }, Source: ${reference_source}${reference_source.toLowerCase().contains('ensembl') ? ', Version: ' + reference_version : ''}${ params.genome_subsample ? ', GenomeSubsample: ' + params.genome_subsample : ''}"

  // Validate the shared store on every run, including -resume.
  cache false
  stageInMode 'symlink'
  stageOutMode 'move'

  input:
    path(derived_store_path, stageAs: '_index_cache')
    val(organism_sci)
    val(reference_source)
    val(reference_version)
    tuple path(genome_fasta), path(genome_gtf)
    val(meta)

  output:
    path('index'), emit: index_dir

  script:
    // e.g. 'mus_musculus' should become 'Mmus'
    organism_str = "${ meta.organism_sci.substring(0,1).toUpperCase() }${ meta.organism_sci.split('_')[1].substring(0,3).toLowerCase() }"
    def runtime = (task.container ?: task.conda ?: 'local').toString()
    def runtimeArg = "'" + runtime.replace("'", "'\"'\"'") + "'"
    """
    cat > .build-index.sh <<'BUILD_INDEX'
    set -euo pipefail

    mkdir  index
    rsem-prepare-reference --gtf ${ genome_gtf } ${ genome_fasta } index/${ organism_str }

    BUILD_INDEX
    validated_index_cache.sh _index_cache rsem ${genome_fasta} ${genome_gtf} ${runtimeArg} .build-index.sh
    """
}
