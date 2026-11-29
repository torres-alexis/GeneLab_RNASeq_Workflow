process BUILD_STAR_INDEX {
  // Builds STAR index, this is ercc-spike-in, organism, read length and ensembl version specific
  tag "Refs: ${ genome_fasta }, ${ genome_gtf }, Source: ${reference_source}${reference_source.toLowerCase().contains('ensembl') ? ', Version: ' + reference_version : ''}, MaxReadLength: ${ max_read_length }${ params.genome_subsample ? ', GenomeSubsample: ' + params.genome_subsample : ''}"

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
    val(max_read_length) // Based on fastQC report for all samples


  output:
    path('index'), emit: index_dir

  script:
    def runtime = (task.container ?: task.conda ?: 'local').toString()
    def runtimeArg = "'" + runtime.replace("'", "'\"'\"'") + "'"
    """
    cat > .build-index.sh <<'BUILD_INDEX'
    set -euo pipefail

    #################################################
    # Determine genomeSAindexNbases as per manual:
    # 
    # Manual Excerpt: 
    # genomeSAindexNbases         14
    # int: length (bases) of the SA pre-indexing string. Typically between 10 and 15. Longer strings will use much more memory, but allow faster searches. 
    # For small genomes, the parameter --genomeSAindexNbases must be scaled down to min(14, log2(GenomeLength)/2 - 1). 
    #################################################
    min() {
        printf "%s\\n" "\${@:2}" | sort "\$1" | head -n1
    }

    # Get bases in the fasta file
    # We subtract the number of lines to remove newline characters from the count
    NUM_BASES=\$(( \$(grep -v '>' ${ genome_fasta } | wc -c) - \$(grep -v '>' ${ genome_fasta } | wc -l)))
    echo NUM_BASES=\$NUM_BASES

    # Compute parameter using formula: min(14, log2(GenomeLength)/2 - 1)
    COMPUTED_GenomeSAindexNbases=\$(awk -v a=\$NUM_BASES 'BEGIN { print " ", int(((log(a)/log(2))/2)-1) }')
    echo "log2(GenomeLength)/2 - 1 = \${COMPUTED_GenomeSAindexNbases}"
    COMPUTED_GenomeSAindexNbases=\$(min -g 14 \$COMPUTED_GenomeSAindexNbases)


    STAR --runThreadN "\$1" \
    --runMode genomeGenerate \
    --limitGenomeGenerateRAM "\$2" \
    --genomeSAindexNbases \$COMPUTED_GenomeSAindexNbases \
    --genomeDir index \
    --genomeFastaFiles ${ genome_fasta } \
    --sjdbGTFfile ${ genome_gtf } \
    --sjdbOverhang ${ max_read_length.toInteger() - 1 }
    BUILD_INDEX
    validated_index_cache.sh _index_cache star ${genome_fasta} ${genome_gtf} ${runtimeArg} .build-index.sh ${task.cpus} ${task.memory.toBytes() - 100000000}
    """
}
