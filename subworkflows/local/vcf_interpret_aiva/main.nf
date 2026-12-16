//
// INTERPRETATION: AIVA agent over everything the run produced, per patient and/or for the cohort
//

include { AIVA_AGENT } from '../../../modules/local/aiva_agent'

workflow VCF_INTERPRET_AIVA {
    take:
    vcf_ann // channel: [ val(meta), vcf.gz, vcf.gz.tbi ] annotated VCFs
    alignments // channel: [ val(meta), bam, bai ] (may be empty)
    qc_files // channel: value, list of QC reports and software versions (may be empty)
    multiqc_data // channel: value, list holding MultiQC's data folder (may be empty)
    reference // channel: value, list of [ fasta, fai, dict ]
    scopes // list: 'patient' and/or 'cohort'
    prompt_file // file or null: prompt for every run, overriding the per-scope default
    report_template // file or null: HTML template for every run, overriding the per-scope default
    prompts // map: patient id (or 'cohort') -> clinical information file, added to the prompt

    main:
    // One VCF per original call set: when several annotators ran, keep the most fully annotated
    vcf_best = vcf_ann
        .map { meta, vcf, tbi -> [[meta.id, meta.file_name ?: vcf.simpleName], [meta, vcf, tbi]] }
        .groupTuple()
        .map { _key, entries -> entries.max { entry -> annotationRank(entry[1]) } }

    vcf_keyed = vcf_best.flatMap { meta, vcf, tbi ->
        def record = fileRecord('vcf', meta, meta.file_name ?: vcf.simpleName, [vcf, tbi])
        scopeKeys(meta, scopes).collect { key -> [key, record] }
    }

    bam_keyed = alignments.flatMap { meta, bam, bai ->
        def record = fileRecord('bam', meta, meta.id, [bam, bai])
        scopeKeys(meta, scopes).collect { key -> [key, record] }
    }

    aiva_input = vcf_keyed
        .mix(bam_keyed)
        .groupTuple()
        .filter { _key, records -> records.any { record -> record.kind == 'vcf' } }
        .combine(qc_files.map { files -> [files] })
        .combine(multiqc_data.map { data -> [data] })
        .combine(reference.map { files -> [files] })
        .map { key, records, qc, multiqc, reference_files ->
            def scope = key[0]
            def id = key[1]
            def sorted = records.toSorted { a, b -> a.kind <=> b.kind ?: a.alias <=> b.alias }
            def vcfs = sorted.findAll { record -> record.kind == 'vcf' }
            def bams = sorted.findAll { record -> record.kind == 'bam' }
            def prompt = prompt_file ?: file("${projectDir}/assets/aiva/${scope}_prompt.txt", checkIfExists: true)
            def template = report_template ?: file("${projectDir}/assets/aiva/${scope}_report_template.html", checkIfExists: true)
            [
                [id: id, scope: scope],
                aivaSpec(vcfs),
                aivaSpec(bams),
                manifestText(sorted),
                vcfs.collect { record -> record.files }.flatten(),
                bams.collect { record -> record.files }.flatten(),
                qc,
                multiqc,
                reference_files,
                prompt,
                prompts[id] ?: [],
                template,
            ]
        }

    AIVA_AGENT(aiva_input)

    emit:
    html = AIVA_AGENT.out.html // channel: [ val(meta), *.aiva.html ]
    report = AIVA_AGENT.out.report // channel: [ val(meta), *.aiva.md ]
}

// Higher for richer annotation: snpEff then VEP > VEP > snpEff > others
def annotationRank(vcf) {
    def name = vcf.name
    return (name.contains('_VEP') ? 2 : 0) + (name.contains('_snpEff') ? 1 : 0)
}

// One file AIVA reads, with what the manifest says about it
def fileRecord(kind, meta, name, files) {
    return [
        kind: kind,
        alias: aivaAlias(name),
        patient: meta.patient ?: '',
        sample: meta.sample ?: meta.id,
        status: sampleStatus(meta),
        caller: kind == 'vcf' ? (meta.variantcaller ?: '') : '',
        type: kind == 'vcf' ? variantType(meta.variantcaller) : 'alignment',
        files: files,
    ]
}

// AIVA's --vcf or --bam value: alias=path pairs separated by commas
def aivaSpec(records) {
    return records.collect { record -> "${record.alias}=${record.kind}/${record.files[0].name}" }.join(',')
}

// AIVA aliases must be identifiers: letters, digits and underscores, not starting with a digit
def aivaAlias(name) {
    def alias = name.toString().replaceAll(/\.vcf$/, '').replaceAll(/[^A-Za-z0-9_]/, '_')
    return alias ==~ /^[A-Za-z].*/ ? alias : "s_${alias}"
}

// Which runs a file belongs to: its patient's and/or the cohort's. Files without a patient (joint calling) go to the cohort only.
def scopeKeys(meta, scopes) {
    def keys = []
    if ('patient' in scopes && meta.patient) {
        keys << ['patient', meta.patient]
    }
    if ('cohort' in scopes) {
        keys << ['cohort', 'cohort']
    }
    return keys
}

def sampleStatus(meta) {
    if (meta.tumor_id && meta.normal_id) {
        return 'tumor_vs_normal'
    }
    if (meta.status == 1) {
        return 'tumor'
    }
    if (meta.status == 0) {
        return 'normal'
    }
    return ''
}

def variantType(caller) {
    def sv_callers = ['manta', 'tiddit', 'svdb', 'indexcov']
    def cnv_callers = ['cnvkit', 'ascat', 'controlfreec']
    if (caller in sv_callers) {
        return 'sv'
    }
    if (caller in cnv_callers) {
        return 'cnv'
    }
    return 'small'
}

def manifestText(records) {
    def header = ['alias', 'kind', 'patient', 'sample', 'status', 'caller', 'variant_type', 'path'].join('\t')
    def rows = records.collect { record ->
        [record.alias, record.kind, record.patient, record.sample, record.status, record.caller, record.type, "${record.kind}/${record.files[0].name}"].join('\t')
    }
    return ([header] + rows).join('\n')
}
