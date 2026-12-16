process AIVA_AGENT {
    tag "${meta.scope}:${meta.id}"
    label 'process_single'
    label 'error_retry'

    // The secret directive keeps the API key out of .command.sh; stub runs (CI) have no key to pass
    secret { workflow.stubRun ? [] : ['AIVA_LLM_API_KEY'] }

    conda "${moduleDir}/environment.yml"
    container "docker.io/mhspl/aiva-agent:1.0.2"

    input:
    tuple val(meta), val(vcf_spec), val(bam_spec), val(manifest), path(vcfs, stageAs: 'vcf/*'), path(bams, stageAs: 'bam/*'), path(prompt, stageAs: 'aiva_prompt.txt'), path(clinical, stageAs: 'clinical_information.txt'), path(template, stageAs: 'report_template.html')
    path(qc, stageAs: 'qc/files/?/*')
    path(multiqc, stageAs: 'qc/multiqc/*')
    path(reference, stageAs: 'reference/*')

    output:
    tuple val(meta), path("*.aiva.html"), emit: html
    tuple val(meta), path("*.aiva.md"), emit: report
    // Not on the versions topic: AIVA reads the collated versions file, so it cannot also feed it
    tuple val("${task.process}"), val('aiva_agent'), eval("aiva_agent --version | sed 's/^aiva_agent //'"), emit: versions_aiva_agent

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def bam_arg = bam_spec ? "--bam '${bam_spec}'" : ''
    // Indent continuation lines to match the script block, which Nextflow strips
    def manifest_lines = manifest.readLines().join('\n    ')
    """
    export LLM_API_KEY="\${AIVA_LLM_API_KEY}"
    # Containers run as the calling user, whose HOME is often not writable
    [ -w "\${HOME:-/}" ] || export HOME="\$PWD"

    cat <<'END_OF_MANIFEST' > manifest.tsv
    ${manifest_lines}
    END_OF_MANIFEST

    cp aiva_prompt.txt prompt.txt
    if [ -f clinical_information.txt ]; then
        { echo; echo "## Clinical information for ${meta.id}"; echo; cat clinical_information.txt; } >> prompt.txt
    fi
    cat <<'END_OF_CONTEXT' >> prompt.txt

    ## Where your inputs are

    You are the last step of nf-core/sarek for ${meta.scope} ${meta.id}. Your working directory holds:

    - manifest.tsv: every file you were given, with its alias, patient, sample, status, caller and variant type. Read it first.
    - vcf/: annotated VCFs, loaded as the VCF views named by their alias in manifest.tsv.
    - bam/: alignments, loaded as the BAM views named by their alias, when the run kept BAM files.
    - qc/files/: the QC reports and software versions from every pipeline step. qc/multiqc/: MultiQC's parsed tables, when MultiQC ran.
    - reference/: the reference FASTA, its index and dictionary.
    - report_template.html: the report template.

    Fill in report_template.html following the instructions in its comments, and write the finished report to ${prefix}.aiva.html in your working directory. Then answer with a short Markdown summary of the report.
    END_OF_CONTEXT

    aiva_agent \\
        --vcf '${vcf_spec}' \\
        ${bam_arg} \\
        --prompt-file prompt.txt \\
        --workdir . \\
        --state-dir ./.aiva \\
        --output ${prefix}.aiva.md \\
        ${args}

    if [ ! -s ${prefix}.aiva.html ]; then
        echo "AIVA finished without writing ${prefix}.aiva.html" >&2
        exit 1
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.aiva.html
    touch ${prefix}.aiva.md
    """
}
