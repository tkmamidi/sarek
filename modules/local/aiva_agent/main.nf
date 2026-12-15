process AIVA_AGENT {
    tag "${meta.id}"
    label 'process_single'
    label 'error_retry'

    // The secret directive keeps the API key out of .command.sh; stub runs (CI) have no key to pass
    secret { workflow.stubRun ? [] : ['AIVA_LLM_API_KEY'] }

    conda "${moduleDir}/environment.yml"
    container "docker.io/mhspl/aiva-agent:1.0.2"

    input:
    tuple val(meta), path(vcf), path(tbi), path(prompt, stageAs: 'aiva_prompt.txt')

    output:
    tuple val(meta), path("*.aiva.md"), emit: report
    tuple val("${task.process}"), val('aiva_agent'), eval("aiva_agent --version | sed 's/^aiva_agent //'"), emit: versions_aiva_agent, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    export LLM_API_KEY="\${AIVA_LLM_API_KEY}"
    # Containers run as the calling user, whose HOME is often not writable
    [ -w "\${HOME:-/}" ] || export HOME="\$PWD"

    aiva_agent \\
        --vcf ${vcf} \\
        --prompt-file ${prompt} \\
        --workdir . \\
        --state-dir ./.aiva \\
        --output ${prefix}.aiva.md \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.aiva.md
    """
}
