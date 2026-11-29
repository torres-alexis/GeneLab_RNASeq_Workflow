process GENERATE_MD5SUMS {
    tag { type }

    input:
        tuple path(ch_outdir), val(type)
    output:
        path("*md5sum${params.assay_suffix}.tsv"), emit: md5sum

    script:
        def quote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
        def assay_suffix_arg = params.assay_suffix ? "--assay_suffix ${quote.call(params.assay_suffix)}" : ""
        """
        generate_md5sums.py --outdir ${ch_outdir} ${assay_suffix_arg} --${type}
        """
}
