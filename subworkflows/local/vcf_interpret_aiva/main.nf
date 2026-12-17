//
// INTERPRETATION: AIVA agent over the run's variants, alignments and coverage, per patient and/or for the cohort
//

include { AIVA_AGENT                                } from '../../../modules/local/aiva_agent'
include { HTSLIB_BGZIPTABIX as AIVA_CNV_BGZIPTABIX } from '../../../modules/nf-core/htslib/bgziptabix'

workflow VCF_INTERPRET_AIVA {
    take:
    vcf_ann         // channel: [mandatory] [ val(meta), vcf.gz, vcf.gz.tbi ] annotated VCFs
    cnv             // channel: [optional]  [ val(meta), vcf ] CNVkit calls, uncompressed and unannotated
    alignments      // channel: [optional]  [ val(meta), bam, bai ]
    coverage        // channel: [optional]  [ val(meta), mosdepth summary.txt ]
    reference       // channel: [mandatory] value, list of [ fasta, fai, dict ]; fai and dict may be absent
    scopes          // list:    'patient' and/or 'cohort'
    prompt_file     // file:    [optional]  prompt for every run, overriding the per-scope default
    report_template // file:    [optional]  HTML template for every run, overriding the per-scope default
    prompts         // map:     patient id (or 'cohort') -> clinical information file, added to the prompt
    assay           // string:  'WES' or 'WGS'

    main:
    def prompt_files = scopes.collectEntries { scope -> [scope, prompt_file ?: file("${projectDir}/assets/aiva/${scope}_prompt.txt", checkIfExists: true)] }
    def templates = scopes.collectEntries { scope -> [scope, report_template ?: file("${projectDir}/assets/aiva/${scope}_report_template.html", checkIfExists: true)] }

    // AIVA reads VCFs through a tabix index
    AIVA_CNV_BGZIPTABIX(cnv.map { meta, vcf -> [meta, vcf, [], []] }, 'compress', true, 'vcf')
    cnv_indexed = AIVA_CNV_BGZIPTABIX.out.output.join(AIVA_CNV_BGZIPTABIX.out.index, failOnDuplicate: true, failOnMismatch: true)

    vcf_keyed = vcf_ann.mix(cnv_indexed).flatMap { meta, vcf, tbi ->
        def record = fileRecord('vcf', meta, vcf.name, [vcf, tbi])
        scopeKeys(meta, scopes).collect { key -> [key, record] }
    }

    bam_keyed = alignments.flatMap { meta, bam, bai ->
        def record = fileRecord('bam', meta, meta.id, [bam, bai])
        scopeKeys(meta, scopes).collect { key -> [key, record] }
    }

    coverage_keyed = coverage.flatMap { meta, summary ->
        def record = fileRecord('qc', meta, summary.name, [summary])
        scopeKeys(meta, scopes).collect { key -> [key, record] }
    }

    aiva_input = vcf_keyed
        .mix(bam_keyed, coverage_keyed)
        .groupTuple()
        .filter { _key, records -> records.any { record -> record.kind == 'vcf' } }
        .map { key, records ->
            def scope = key[0]
            def id = key[1]
            // Sorted on the full path too, so a resumed run builds the same task inputs
            def sorted = uniqueAliases(records.toSorted { a, b -> a.kind <=> b.kind ?: a.alias <=> b.alias ?: a.files[0].toString() <=> b.files[0].toString() })
            def vcfs = staged(sorted.findAll { record -> record.kind == 'vcf' })
            def bams = staged(sorted.findAll { record -> record.kind == 'bam' })
            def qc = staged(sorted.findAll { record -> record.kind == 'qc' })
            [
                [id: id, scope: scope, assay: assay],
                aivaSpec(vcfs),
                aivaSpec(bams),
                manifestText(bams + qc + vcfs),
                vcfs.collect { record -> record.files[0] },
                vcfs.collect { record -> record.files[1] },
                bams.collect { record -> record.files[0] },
                bams.collect { record -> record.files[1] },
                qc.collect { record -> record.files[0] },
                prompt_files[scope],
                prompts[id] ?: [],
                templates[scope],
            ]
        }

    AIVA_AGENT(aiva_input, reference)

    emit:
    html     = AIVA_AGENT.out.html                // channel: [ val(meta), *.aiva.html ]
    report   = AIVA_AGENT.out.report              // channel: [ val(meta), *.aiva.md ]
    versions = AIVA_AGENT.out.versions_aiva_agent // channel: [ process, tool, version ]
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
        type: kind == 'vcf' ? variantType(meta.variantcaller) : (kind == 'bam' ? 'alignment' : 'coverage'),
        files: files,
    ]
}

// Each file goes in its own numbered folder, matching the module's stageAs: two samples' files can share a name
def staged(records) {
    return records.withIndex(1).collect { record, i -> record + [path: "${record.kind}/${i}/${record.files[0].name}"] }
}

// Suffix repeated aliases with _2, _3, ...
def uniqueAliases(records) {
    def counts = [:]
    return records.collect { record ->
        counts[record.alias] = (counts[record.alias] ?: 0) + 1
        counts[record.alias] == 1 ? record : record + [alias: "${record.alias}_${counts[record.alias]}"]
    }
}

// AIVA's --vcf or --bam value: alias=path pairs separated by commas
def aivaSpec(records) {
    return records.collect { record -> "${record.alias}=${record.path}" }.join(',')
}

// AIVA aliases must be identifiers: letters, digits and underscores, not starting with a digit
def aivaAlias(name) {
    def alias = name.toString().replaceAll(/(\.ann)?\.vcf(\.gz)?$/, '').replaceAll(/[^A-Za-z0-9_]/, '_')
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
        [record.alias, record.kind, record.patient, record.sample, record.status, record.caller, record.type, record.path].join('\t')
    }
    return ([header] + rows).join('\n')
}
