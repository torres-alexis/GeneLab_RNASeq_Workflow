process BUILD_BOWTIE2_INDEX {
  // Builds Bowtie 2 index, this is ERCC-spike-in and organism-specific
  tag "Refs: ${ genome_fasta.baseName }, ${ genome_gtf.baseName }, Source: ${reference_source}${reference_source.toLowerCase().contains('ensembl') ? ', Version: ' + reference_version : ''}${params.genome_subsample ? ', GenomeSubsample: ' + params.genome_subsample : ''}"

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
    def runtime = (task.container ?: task.conda ?: 'local').toString()
    def runtimeArg = "'" + runtime.replace("'", "'\"'\"'") + "'"
    """
    cat > .build-index.sh <<'BUILD_INDEX'
    set -euo pipefail

    mkdir -p index

    bowtie2-build --threads "\$1" \
      --seed 1 \
      -f ${ genome_fasta } \
      index/reference

    BUILD_INDEX
    validated_index_cache.sh _index_cache bowtie2 ${genome_fasta} ${genome_gtf} ${runtimeArg} .build-index.sh ${task.cpus}
    """
}
