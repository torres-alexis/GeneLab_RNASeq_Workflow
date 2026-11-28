// Run with workflow_code/nextflow.config and a preinstalled Conda prefix.
include { GTF_TO_PRED } from '../workflow_code/modules/gtf_to_pred.nf'
include { PRED_TO_BED } from '../workflow_code/modules/pred_to_bed.nf'
workflow {
    GTF_TO_PRED(params.ucsc_test_outdir, 'synthetic', 'test', '1',
                file("${projectDir}/fixtures/ucsc/mixed.gtf"))
    PRED_TO_BED(params.ucsc_test_outdir, 'synthetic', 'test', '1', GTF_TO_PRED.out.genome_pred)
    PRED_TO_BED.out.genome_bed.view()
}
