params {
    version: Boolean
    stage_only: Boolean
    post_processing: Boolean
    validate_params: Boolean
    skip_vv: Boolean
    drop_unalignable: Boolean
    force_single_end: Boolean
    use_dummy_gene_counts: Boolean
}

include { RNASEQ } from './workflows/rnaseq.nf'
include { STAGE } from './subworkflows/stage.nf'

include { GENERATE_MD5SUMS } from './modules/generate_md5sums.nf'
include { UPDATE_ASSAY_TABLE } from './modules/update_assay_table.nf'
include { CAPTURE_PROCESSING_RECORDS } from './modules/capture_processing_records.nf'

def dp_tools_plugin() {
    return params.dp_tools_plugin
        ? file(params.dp_tools_plugin)
        : file(params.mode == 'microbes'
            ? "${projectDir}/bin/dp_tools__NF_RCP_Bowtie2"
            : "${projectDir}/bin/dp_tools__NF_RCP")
}

def print_banner() {
    if (params.version) {
        println """${workflow.manifest.name}
Workflow Version: ${workflow.manifest.version}"""
        exit 0
    }

    println """
${workflow.manifest.name}
Workflow Version: ${workflow.manifest.version}
""".stripIndent()

    if (params.limit_samples_to || params.truncate_to || params.force_single_end || params.genome_subsample) {
        println("WARNING: Debugging options enabled!")
        println("Sample limit: ${params.limit_samples_to ?: 'Not set'}")
        println("Read truncation: ${params.truncate_to ? "First ${params.truncate_to} records" : 'Not set'}")
        println("Reference genome subsampling: ${params.genome_subsample ? "Region '${params.genome_subsample}'" : 'Not set'}")
        println("Force single-end analysis: ${params.force_single_end ? 'Yes' : 'No'}")
    } else {
        println("No debugging options enabled")
    }
}

def as_list(x) {
    if ( x == null ) return []
    if ( x instanceof Collection && !(x instanceof CharSequence) ) return x as List
    return [x]
}

workflow {
    main:
        if (params.help || params.helpFull) {
            exit 0
        }
        if (params.stage_only && params.post_processing) {
            error "Specify only one of --stage_only or --post_processing"
        }
        if (params.stage_only) {
            STAGE_ONLY()
            ch_pub = STAGE_ONLY.out.published
        } else if (params.post_processing) {
            POST_PROCESSING()
            ch_pub = POST_PROCESSING.out.published
        } else {
            print_banner()
            def run = [run_name: workflow.runName, session_id: workflow.sessionId.toString(),
                       command: workflow.commandLine, entry_point: params.entry_point,
                       accession: params.accession, mode: params.mode, assay_suffix: params.assay_suffix,
                       profile: workflow.profile, nextflow_version: nextflow.version.toString(),
                       workflow_version: workflow.manifest.version, revision: workflow.revision,
                       commit_id: workflow.commitId, script_id: workflow.scriptId,
                       started: workflow.start.toString(), resumed: workflow.resume,
                       launch_dir: workflow.launchDir.toString(), project_dir: workflow.projectDir.toString(),
                       work_dir: workflow.workDir.toString(), output_dir: workflow.outputDir.toString(),
                       config_files: workflow.configFiles.collect { config -> config.toString() },
                       parameters: WorkflowProvenance.jsonValue(params as Map)] + WorkflowProvenance.sourceRevision(workflow.projectDir)
            if (!workflow.preview && !workflow.stubRun) WorkflowProvenance.begin(workflow.outputDir, run)
            RNASEQ(
                channel.value(workflow.outputDir),
                channel.value(dp_tools_plugin()),
                channel.value(params.reference_table),
                params.accession ? channel.value(params.accession) : null,
                params.isa_archive ? channel.fromPath(params.isa_archive) : null,
                params.runsheet ? channel.fromPath(params.runsheet) : null,
                channel.value(params.api_url),
                channel.value(params.reference_store_path),
                channel.value(params.derived_store_path)
            )
            ch_pub = RNASEQ.out.published
            if (!workflow.preview && !workflow.stubRun) {
                CAPTURE_PROCESSING_RECORDS(ch_pub.count(), workflow.outputDir, params.assay_suffix, run,
                    RNASEQ.out.processing_samples, RNASEQ.out.processed_directory)
            }
        }
    publish:
        published = ch_pub
    onComplete:
        if (!params.help && !params.helpFull && !params.version && !workflow.preview) {
            def ignored = workflow.stats.ignoredCount
            def failed = !workflow.success || (workflow.failOnIgnore && ignored > 0)
            if (!workflow.stubRun && !params.post_processing && !params.stage_only) {
                try {
                    WorkflowProvenance.finish(workflow.outputDir, workflow.runName, workflow.sessionId.toString(), !failed)
                } catch (Exception e) {
                    failed = true
                    log.error "Could not finalize processing records: ${e.message}"
                    nextflow.Global.session.abort(e)
                }
            }
            def status = failed
                ? 'FAILED'
                : ignored > 0 ? 'COMPLETED WITH IGNORED TASK FAILURES' : 'COMPLETED'
            def execution = params.stage_only ? 'staging' : params.post_processing ? 'post-processing' : 'analysis'
            println """
${workflow.manifest.name} execution summary
Execution status: ${status}
Run name: ${workflow.runName}
Execution: ${execution}${workflow.stubRun ? ' (stub run)' : ''}
Entry point: ${params.entry_point}
Duration: ${workflow.duration}
Output directory: ${workflow.outputDir}
Ignored task failures: ${ignored}
""".stripIndent()
        }
}

output {
    published {
        path { dest, f -> f >> dest }
    }
}

workflow STAGE_ONLY {
    main:
        print_banner()
        STAGE(
            channel.value(workflow.outputDir),
            channel.value(dp_tools_plugin()),
            params.accession ? channel.value(params.accession) : null,
            params.isa_archive ? channel.fromPath(params.isa_archive) : null,
            params.runsheet ? channel.fromPath(params.runsheet) : null,
            channel.value(params.api_url)
        )
        ch_pub = STAGE.out.published
    emit:
        published = ch_pub
}

workflow POST_PROCESSING {
    main:
        print_banner()
        ch_processed_directory = channel.fromPath("${workflow.outputDir}/${params.accession}", checkIfExists: true)
        UPDATE_ASSAY_TABLE(ch_processed_directory)
        GENERATE_MD5SUMS(ch_processed_directory.combine(channel.of('raw', 'processed')))
        def root = params.accession
        ch_pub = UPDATE_ASSAY_TABLE.out.assay_table.flatMap { f ->
            as_list(f).collect { x -> ["${root}/GeneLab/updated_curation_tables/${x.name}".toString(), x] }
        }.mix(
            GENERATE_MD5SUMS.out.md5sum.map { f -> ["${root}/GeneLab/${f.name}".toString(), f] }
        )
    emit:
        published = ch_pub
}
