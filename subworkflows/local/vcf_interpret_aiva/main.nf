//
// INTERPRETATION: AIVA agent on annotated VCFs
//

include { AIVA_AGENT } from '../../../modules/local/aiva_agent'

workflow VCF_INTERPRET_AIVA {
    take:
    vcf_ann // channel: [ val(meta), vcf.gz, vcf.gz.tbi ]
    default_prompt // channel: value, path to the prompt used when an id has no prompt of its own
    prompts // channel: value, Map of id -> prompt file (may be empty)

    main:
    // Each VCF costs an agent run, so keep one per id and variant caller: the most fully annotated one
    vcf_for_aiva = vcf_ann
        .map { meta, vcf, tbi -> [[meta.id, meta.variantcaller], [meta, vcf, tbi]] }
        .groupTuple()
        .map { _key, entries -> entries.max { entry -> annotationRank(entry[1]) } }

    aiva_input = vcf_for_aiva
        .combine(default_prompt)
        .combine(prompts)
        .map { meta, vcf, tbi, default_prompt_, prompts_ -> [meta, vcf, tbi, prompts_[meta.id] ?: default_prompt_] }

    AIVA_AGENT(aiva_input)

    emit:
    report = AIVA_AGENT.out.report // channel: [ val(meta), *.aiva.md ]
}

// Higher for richer annotation: snpEff then VEP > VEP > snpEff > others
def annotationRank(vcf) {
    def name = vcf.name
    return (name.contains('_VEP') ? 2 : 0) + (name.contains('_snpEff') ? 1 : 0)
}
