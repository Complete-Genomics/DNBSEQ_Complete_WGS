nextflow.enable.dsl=2

if (params.input) { ch_input = file(params.input) } else { exit 1, 'Input samplesheet not specified!' }
if (params.gatk_version != "v3" && params.gatk_version != "v4") { exit 1, 'wrong gatk version!'}
if (!params.use_megabolt && params.dv_version == "v0.7" ) { exit 1, 'dv v0.7 can only be used in megabolt!'}

include {
    parse_sample;
    parse_sample_frombam;
    bam;
    bam2                  } from "${params.MOD}/parseSample"
include { WF_align_pf;
        WF_align_stlfr;
        WF_align_stlfr2;
        bqsr as bqsrStlfrLariat;
        bqsrMegabolt;
        sampleBam as sampleBamPf;
        sampleBam as sampleBamStlfrLariat;
        stLFRQC             } from "${params.MOD}/align"
include {
    WF_mergebam;
    intersect as intersectLariat;
    mergeBam as mergeBamLariat } from "${params.MOD}/mergebam"
include {
    WF_callvariants;
	gatk_interval;
	gatherVcfsHc;
	gatherVcfsVqsr;
	inferDvSex;
	deepvariant;
    dvMegabolt;
    hcMegabolt;
    vqsrMegabolt;
    hc;
    hcSplit;
    vqsrSnp;
    vqsrIndel } from "${params.MOD}/callvariants"
include { WF_phase;
        getchrs;
        splitBam4phasing;
        splitvcf as splitVcfLariatDv;
        splitvcf as splitVcfLariatGatk;
        phase as phaseLariatDv;
        phase as phaseLariatGatk;
        phaseCat as phaseCatLariatDv;
        phaseCat as phaseCatLariatGatk;
        phaseCat as phaseCatRef;
        ideogram;
        cumuplot;
        hapblock2bed        } from "${params.MOD}/phase"
include {
    coverage;
    coverage as coveragePf;
    coverageMean;
    coverageMean as coverageMeanPf;
    coverageAvg;
    cmrg_cnt                              } from "${params.MOD}/genedepth"
include { vcfstats } from "${params.MOD}/vcfstats"

include {
    vcfeval;
    vcfeval as vcfevalLariatDv;
    vcfeval as vcfevalLariatGatk;
    variant_fix } from "${params.MOD}/vcfeval"
include {
    variant_stats as varStatsLariatDv;
    variant_stats as varStatsLariatGatk } from "${params.MOD}/variantstats"
include { mapq as mapq_frombam; WF_markdup_inputbam } from "${params.MOD}/bam"

include {
    bamdepth;
    bamdepth as bamdepthPf;
    barcodeStat;
    sameChrBCratio;
    samtools_flagstat;
    samtools_flagstat as samtoolsFlagstatPf;
    samtools_stats;
    samtools_stats as samtoolsStatsPf;
    insertsize;
    insertsize as insertsizePf;
    gcbias;
    eachstat_cov;
    eachstat_depth;
    samtools_depth;
    samtools_depth as samtoolsDepthPf;
    samtools_depth as samtoolsDepthMerge;
    samtools_depth0;
    samtools_depth0 as samtoolsDepth0Pf;
    samtools_depth0 as samtoolsDepth0Merge;
    splitDepth as splitDepthPf;
    splitDepth as splitDepthStlfr;
    genomeDepth as genomeDepthPf;
    genomeDepth as genomeDepthStlfr;
    align_cat;
    eachstat_aligncat;
    align_cat as alignCatPf } from "${params.MOD}/bamstats"

include { vep;
    vep as vep_frombam;
    vep_data } from "${params.MOD}/annot"
include {gangstr} from "${params.MOD}/gangstr"
include {frag1; frag2} from "${params.MOD}/frag"
include {pangenie;
    pangenie_plot;
    pangenie_var_plot;
    pangenie_frombam } from "${params.MOD}/pangenie"
include {specimmune} from "${params.MOD}/specimmune"
include {avi} from "${params.MOD}/avi"
include {WF_haplodenovo} from "${params.MOD}/haplodenovo"

include {report0;
    report0 as reportLariatGatk1;
    report0 as reportLariatDv;
    report01 as reportFromBam;
    report;
    reportref;
    report_stlfronly;
    FQC;
    html } from "${params.MOD}/report"

def ch_libpf = "pf"
def ch_libstlfr = "stlfr"
def ch_merge = "merge"

def ch_bwa = "bwa"
def ch_lariat = "lariat"
def ch_dv = "dv"
def ch_gatk = "gatk"


workflow CWGS {
    parse_sample(ch_input).set {ch_datapath}
    // ch_datapath.view()


    ch_datapath.branch { meta, path ->
        fq_stlfr    : meta.type == 'fq'     && meta.lib == 'stlfr'
            [meta.id, path]
        fq_stlfr2   : meta.type == 'fq'     && meta.lib == 'stlfr2'
            [meta.id, path]
        fq_pf       : meta.type == 'fq'     && meta.lib == 'pf'
            [meta.id, path]
        bam_stlfr   : meta.type == 'bam'    && meta.lib == 'stlfr'
            [meta.id, path]
        bam_stlfr2  : meta.type == 'bam'    && meta.lib == 'stlfr2'
            [meta.id, path]
        bam_pf      : meta.type == 'bam'    && meta.lib == 'pf'
            [meta.id, path]
    }.set {ch_data}

    // samplesheet bams skip the aligners' markdup; --markdup_bam false|auto|true marks them here
    ch_data.bam_stlfr.map { id, bam -> [id, 'stlfr', bam] }
        .mix(ch_data.bam_stlfr2.map { id, bam -> [id, 'stlfr2', bam] },
             ch_data.bam_pf.map { id, bam -> [id, 'pf', bam] })
        .set { ch_inputbam }
    WF_markdup_inputbam(ch_inputbam).branch { id, lib, bam ->
        stlfr  : lib == 'stlfr'
            [id, bam]
        stlfr2 : lib == 'stlfr2'
            [id, bam]
        pf     : lib == 'pf'
            [id, bam]
    }.set { ch_inputbam_md }

    // regular stLFR (PE, lariat/bwa)
    ch_inputbam_md.stlfr.mix(WF_align_stlfr(ch_data.fq_stlfr)).set {ch_stlfrbam_only}

    // stLFR2 SE 600/700bp (vg, barcodes at read end, header reformatted inside vg process)
    // a fastq is only aligned when no bam of the same library was given for that sample
    // (fastq + bam in one row: the bam is used, the fastq is kept e.g. for PanGenie)
    ch_data.fq_stlfr2.join(ch_data.bam_stlfr2, remainder: true)
        .filter { it[1] != null && it[2] == null }
        .map { id, fq, bam -> [id, fq] }
        .set { ch_fq_stlfr2_align }
    ch_inputbam_md.stlfr2.mix(WF_align_stlfr2(ch_fq_stlfr2_align)).set {ch_stlfr2bam}

    // combined stlfr-side bam channel fed into mergebam
    ch_stlfrbam_only.mix(ch_stlfr2bam).set {ch_stlfrbam}

    // user-supplied PF bams skip WF_align_pf (including its final MAPQ filter), so apply --pfmapq here;
    // stlfr2 bams must already carry BX tags; without --markdup_bam they must also be duplicate-marked
    ch_data.fq_pf.join(ch_data.bam_pf, remainder: true)
        .filter { it[1] != null && it[2] == null }
        .map { id, fq, bam -> [id, fq] }
        .set { ch_fq_pf_align }
    mapq_frombam(ch_inputbam_md.pf).mix(WF_align_pf(ch_fq_pf_align)).set {ch_pfbam}

    // merge (or just combine)
    WF_mergebam(ch_stlfrbam.join(ch_pfbam)).set {ch_mergebam}

    // bamstats – stLFRQC only for regular stLFR (not stlfr2 SE reads)
    stLFRQC(ch_stlfrbam_only).report.set {ch_lfr}
    samtoolsDepthMerge('merge', ch_mergebam).set {ch_depthreport}


    // Call variants only on the merged stLFR + PF BAM.
    WF_callvariants(ch_mergebam).set {ch_dvvcf}

    // --dv_vcf_override SD1,SD2: take these samples' VCF from ${outdir}/<id>/align/dv_override/
    // (same file names, e.g. chrX/chrY re-called by a patch script) instead of the cached caller output.
    // With -resume only the steps downstream of the VCF rerun, and only for these samples.
    def dv_override_ids = params.dv_vcf_override ? params.dv_vcf_override.toString().tokenize(',')*.trim() : []
    ch_dvvcf.map { id, vcf ->
        if (!(id in dv_override_ids)) return [id, vcf]
        def vcfs = vcf instanceof List ? vcf : [vcf]
        [id, vcfs.collect { file("${params.outdir}/${id}/align/dv_override/${it.name}", checkIfExists: true) }]
    }.set {ch_mergevcf}

    // vcfeval (hg38)
    vcfeval('merge', ch_mergevcf).set {ch_vcfeval}

    // cmrg (hg38)
    coverage('merge', ch_mergebam)      .set {ch_cmrgMergebamhistbed}
    coverageMean('merge', ch_mergebam)  .set {ch_cmrgMergebammeanbed}
    
    // phase
    WF_phase(ch_stlfrbam.join(ch_mergevcf)).vcf.set {ch_phasedvcf}
    WF_phase.out.hb.set {hb}
    WF_phase.out.report.set {ch_phasereport}

    ideogram(hb)
    cumuplot(hb)
    hapblock2bed(hb)

    // per-haplotype overlapping-window de novo assembly
    if (params.run_haplodenovo) {
        WF_haplodenovo(ch_mergebam.join(ch_phasedvcf))
    }

    // sv
    // --reuse_pangenie: do not rerun PanGenie (needs the PF fastq); take the VCF published by an
    // earlier run, so the plots below are redrawn against the new hapblock. Samples whose VCF is
    // missing or empty (failed PanGenie) are skipped by the filter.
    if (params.reuse_pangenie) {
        hb.map { id, h -> [id, file("${params.outdir}/${id}/pangenie_genotyping_biallelic.vcf.gz")] }
          .filter { id, v -> v.exists() && v.size() > 0 }
          .set {ch_pangenie}
    } else {
        pangenie(ch_data.fq_pf).set {ch_pangenie}
    }
    pangenie_plot(ch_pangenie.join(hb))
    pangenie_var_plot(ch_pangenie)
    gangstr(ch_mergebam)
    specimmune(ch_pfbam)   // PF bam after --pfmapq filter (*.pf.mapqltN.bam), not the merged bam

    // annot
    // --reuse_annot: VEP/AVI take the phased VCF, so any phasing change would rerun them;
    // skip them and let the html read the results published by an earlier run.
    ch_annot = Channel.empty()
    if (!params.reuse_annot) {
        vep_data(vep_frombam(ch_phasedvcf).html)
        avi(vep_frombam.out.vcf)   // AlphaGenome AVI on the VEP VCF, top N for the html report
        ch_annot = vep_data.out.mix(avi.out.report)
    }

    // WF_report()
    if (params.ref == 'hg38' || params.ref.contains('GRCh38')) {
        // Inputs may be missing (e.g. no stLFRQC for SE600-only samples, or a failed step).
        // remainder:true keeps the sample; a placeholder file makes report.py print FAIL for those fields.
        def nofile = { name -> file("${params.SCRIPT}/missing/${name}") }
        ch_phasedvcf
            .join(ch_lfr, remainder: true)
            .join(ch_cmrgMergebamhistbed, remainder: true)
            .join(ch_cmrgMergebammeanbed, remainder: true)
            .join(ch_depthreport, remainder: true)
            .join(ch_phasereport, remainder: true)
            .filter { it[1] != null }   // phased VCF is the anchor; without it there is nothing to report on
            .map { id, vcf, lfr, hist, mean, depth, phase ->
                [id, vcf, lfr ?: nofile('NO_LFR'), hist ?: nofile('NO_HISTBED'), mean ?: nofile('NO_MEANBED'),
                 depth ?: nofile('NO_DEPTH'), phase ?: nofile('NO_PHASE')]
            }
            .set { ch_report0_in }
        report0(ch_report0_in).collect().set {ch_reports}
        report(ch_reports).mix(ch_annot, specimmune.out, cumuplot.out, pangenie_var_plot.out, pangenie_plot.out).collect().set {ch_flg}
        html(ch_flg)
    }
}

// DEPRECATED: CWGS_frombam / CWGS_frombam_stLFRonly / CWGS_frombam_PFonly are no longer
// maintained and no longer run: their phasing calls still use the old process signatures
// from before phase.nf was refactored. Use the CWGS entry and give BAMs in the samplesheet
// (stlfrbam / stlfr2bam / pfbam columns); --frombam is not needed.
workflow CWGS_frombam {
    exit 1, 'CWGS_frombam is deprecated: use -entry CWGS with stlfrbam/stlfr2bam/pfbam columns in the samplesheet.'

    if (params.ref.startsWith('/')) {
        getchrs().set { txt }
        chrs = txt.splitText().map { it.trim() }.collect()
    }
    if (!params.fromMergedBam) {
        println("!!! run CWGS from stlfr and pf bams")
        parse_sample_frombam(ch_input).set { ch_parsed_frombam }
        ch_parsed_frombam.bam.set    { ch_bam }
        ch_parsed_frombam.fq_pf.set  { ch_fq_pf_frombam }   // pf1/pf2 from samplesheet for pangenie
        bam(ch_bam).stlfr.set {ch_lariatbam}
        bam.out.pf.set {ch_pfbam}       

        if (params.sampleBam) { 
            sampleBamPf(ch_libpf, ch_bwa, ch_pfbam).set {ch_pfbam} 
            sampleBamStlfrLariat(ch_libstlfr, ch_lariat, ch_lariatbam).set {ch_lariatbam}
        }
        mapq_frombam(ch_pfbam).set {ch_pfbam}
        ch_pfdvvcf = Channel.empty()
        ch_vcfevalPf = Channel.empty()
        if (!params.ref.startsWith('/')) {
            coveragePf(ch_libpf, ch_pfbam).join(coverageMeanPf(ch_libpf, ch_pfbam)).set { ch_PfGeneCov }
            // mosdepthPf(ch_libpf, ch_pfbam).set {ch_}
            //depth bed
            // depth_pf(ch_libpf, ch_bwa, ch_pfbam).set {ch_pfbed}

            //pf bam stats
            samtoolsFlagstatPf(ch_libpf, ch_pfbam).set {ch_flagstat2}
            samtoolsStatsPf(ch_libpf, ch_pfbam).set {ch_stat2}
            samtoolsDepthPf(ch_libpf, ch_pfbam).set {ch_depthreport2} 

            insertsizePf(ch_libpf, ch_pfbam).insertsize.set {ch_insertsize2} 
            alignCatPf(ch_libpf, ch_flagstat2.join(ch_stat2).join(ch_depthreport2).join(ch_insertsize2)).set {ch_aligncatpf} //info
            bamdepthPf(ch_libpf, ch_pfbam).set {ch_pfbamdepth}

            //merge bam
            intersectLariat(ch_lariat, ch_lariatbam.join(ch_pfbam)).set {ch_bed}
            mergeBamLariat(ch_lariat, ch_pfbam.join(ch_lariatbam).join(ch_bed)).set {ch_mergeLariatBam} 
        } else {
            println("!!! run CWGS from merge bam")
            parse_sample_frombam(ch_input).bam.set {ch_bam}
            bam2(ch_bam).stlfr.set {ch_lariatbam}
            bam2.out.merge.set {ch_mergeLariatBam}
        }
        

        // //pf bam stats
        // samtoolsFlagstatPf(ch_libpf, ch_pfbam).set {ch_flagstat2}
        // samtoolsStatsPf(ch_libpf, ch_pfbam).set {ch_stat2}
        // samtoolsDepthPf(ch_libpf, ch_pfbam).set {ch_depthreport2} 

        // insertsizePf(ch_libpf, ch_pfbam).insertsize.set {ch_insertsize2} 
        // bamdepthPf(ch_libpf, ch_pfbam).set {ch_pfbamdepth}

        //merge bam
        intersectLariat(ch_lariat, ch_lariatbam.join(ch_pfbam)).set {ch_bed}
        mergeBamLariat(ch_lariat, ch_pfbam.join(ch_lariatbam).join(ch_bed)).set {ch_mergeLariatBam} 
    } else {
        println("!!! run CWGS from merge bam")
        parse_sample_frombam(ch_input).bam.set {ch_bam}
        bam2(ch_bam).stlfr.set {ch_lariatbam}
        bam2.out.merge.set {ch_mergeLariatBam}
    }
    

        if (params.ref == 'hs37d5') {chrs = (1..22).collect { it.toString() } + ['X', 'Y']}
        else {chrs = (1..22).collect { "chr$it" } + ["chrX", "chrY"]}

        if (params.var_tool.contains("gatk") && !params.use_megabolt && params.split_by_intervals) { //run gatk-hc with -L and then vqsr on each vcf
            gatk_interval().splitText().map { it.trim() }.collect().set {intervals}
        }


        if (params.var_tool.contains("gatk") && params.run_bqsr && !params.use_megabolt) { // not use megabolt
            bqsrStlfrLariat(ch_libstlfr, ch_lariat, ch_lariatbam).set {ch_lariatbam}
        } else if (params.var_tool.contains("gatk") && params.run_bqsr && params.use_megabolt) { // use megabolt
            bqsrMegabolt(ch_lariatbam).set {ch_lariatbam}
        }
            

        // split stLFR bam for phasing
        splitBam4phasing(ch_lariat, ch_lariatbam, chrs).set {ch_eachbamlariat}
        frag2(frag1(ch_eachbamlariat).groupTuple())

    if (params.var_tool.contains("dv")) {
        if (params.use_megabolt && params.dv_version == 'v0.6') {dvMegabolt(ch_lariat, ch_mergeLariatBam).set {ch_mergevcf}}
		else {
			inferDvSex(ch_mergeLariatBam).set {ch_dv_sex}
			deepvariant(ch_lariat, ch_mergeLariatBam.join(ch_dv_sex)).set {ch_mergevcf}
		}
        
        if (params.ref == 'hg38' || params.ref.contains('GRCh38')) {
            vcfevalLariatDv(ch_merge, ch_mergevcf).set {ch_vcfevalLariatDv}//report 52 
            varStatsLariatDv(ch_mergevcf) //report 51

            //phase
            splitVcfLariatDv(ch_lariat, ch_dv, ch_mergevcf, chrs).eachvcf.set {ch_eachvcf}
            vcfs = splitVcfLariatDv.out.vcf.groupTuple(size: chrs.size())
            ch_eachbamlariat.combine(ch_eachvcf, by: [0,1]).set {ch_eachchr}
            pvcfs = phaseLariatDv(ch_lariat, ch_dv, ch_eachchr).phasedvcf.groupTuple(size: chrs.size())
            lfs = phaseLariatDv.out.lf.groupTuple(size: chrs.size())
            hbs = phaseLariatDv.out.hapblock.groupTuple(size: chrs.size())
            stats = phaseLariatDv.out.stat.groupTuple(size: chrs.size())
            phaseCatLariatDv(ch_lariat, ch_dv, vcfs.join(pvcfs).join(lfs).join(hbs).join(stats)).report.set {ch_phasereport}//report
            // phaseCat_cwx(ch_lariat, ch_dv, vcfs.join(pvcfs).join(lfs).join(hbs).join(stats))

            pvcfs.join(lfs).join(hbs).map { items ->
                def id = items[0]
                def paths = items[1..-1]
                return [id, paths]
            } set {ch_phaseallLariatDv}

        }
        if (params.var_tool.contains("gatk")) {
            if (params.use_megabolt) {
                if (params.run_vqsr) {
                    vqsrMegabolt(ch_lariat, hcMegabolt(ch_lariat, ch_mergeLariatBam)).set {ch_mergevcf2}
                } else {
                    hcMegabolt(ch_lariat, ch_mergeLariatBam).set {ch_mergevcf2}
                }
            } else {
                if (params.split_by_intervals) {
                    hcSplit(ch_lariat, ch_mergeLariatBam, intervals).set {ch_mergevcfSplit}
                    gatherVcfsHc(ch_lariat, ch_mergevcfSplit.groupTuple()).set {ch_mergevcf2}
                    if (params.run_vqsr) {
                        vqsrSnp(ch_lariat, ch_mergevcf2).set {ch_vqsrsnp}
                        vqsrIndel(ch_lariat, ch_mergevcf2).set {ch_vqsrindel}
                        gatherVcfsVqsr(ch_lariat, ch_vqsrsnp.join(ch_vqsrindel)).set{ch_mergevcf2}
                    }
                    
                } else {
                    hc(ch_lariat, ch_mergeLariatBam).set {ch_mergevcf2}
                    if (params.run_vqsr) {
                        vqsrSnp(ch_lariat, hc(ch_lariat, ch_mergeLariatBam)).set {ch_vqsrsnp}
                        vqsrIndel(ch_lariat, hc(ch_lariat, ch_mergeLariatBam)).set {ch_vqsrindel}
                        gatherVcfsVqsr(ch_lariat, ch_vqsrsnp.join(ch_vqsrindel)).set{ch_mergevcf2}
                    } 
                }
            }
            vcfevalLariatGatk(ch_merge, ch_mergevcf2).set {ch_vcfevalLariatGatk}
            varStatsLariatGatk(ch_mergevcf2)

            //phase
            splitVcfLariatGatk(ch_lariat, ch_gatk, ch_mergevcf2, chrs).eachvcf.set {ch_eachvcf2}
            vcfs2 = splitVcfLariatGatk.out.vcf.groupTuple()
            ch_eachbamlariat.combine(ch_eachvcf2, by: [0,1]).set {ch_eachchr2}
            pvcfs2 = phaseLariatGatk(ch_lariat, ch_gatk, ch_eachchr2).phasedvcf.groupTuple()  
            lfs2 = phaseLariatGatk.out.lf.groupTuple()  
            hbs2 = phaseLariatGatk.out.hapblock.groupTuple()  
            stats2 = phaseLariatGatk.out.stat.groupTuple()  
            phaseCatLariatGatk(ch_lariat, ch_gatk, vcfs2.join(pvcfs2).join(lfs2).join(hbs2).join(stats2)).report.set {ch_phasereport2}//report
            pvcfs2.join(lfs2).join(hbs2).set {ch_phaseallLariatGatk}
        }
        

        //phase
        splitVcfLariatDv(ch_lariat, ch_dv, ch_mergevcf, chrs).eachvcf.set {ch_eachvcf}
        vcfs = splitVcfLariatDv.out.vcf.groupTuple(size: chrs.size())
        ch_eachbamlariat.combine(ch_eachvcf, by: [0,1]).set {ch_eachchr}
        pvcfs = phaseLariatDv(ch_lariat, ch_dv, ch_eachchr).phasedvcf.groupTuple(size: chrs.size())
        lfs = phaseLariatDv.out.lf.groupTuple(size: chrs.size())
        hbs = phaseLariatDv.out.hapblock.groupTuple(size: chrs.size())
        stats = phaseLariatDv.out.stat.groupTuple(size: chrs.size())
        if (!params.ref.startsWith('/')) {
            phaseCatLariatDv(ch_lariat, ch_dv, vcfs.join(pvcfs).join(lfs).join(hbs).join(stats)).report.set {ch_phasereport}//report
            vep_frombam(phaseCatLariatDv.out.phasedvcf)
            phaseCatLariatDv.out.phasedvcf.set {ch_phasedvcf}
        } else {
            phaseCatRef(ch_lariat, ch_dv, txt, vcfs.join(pvcfs).join(lfs).join(hbs)).report.set {ch_phasereport}
            phaseCatRef.out.phasedvcf.set {ch_phasedvcf}
        }

        pvcfs.join(lfs).join(hbs).map { items ->
            def id = items[0]
            def paths = items[1..-1]
            return [id, paths]
        } set {ch_phaseallLariatDv}

    }
    if (params.var_tool.contains("gatk")) {
        if (params.use_megabolt) {
            if (params.run_vqsr) {
                vqsrMegabolt(ch_lariat, hcMegabolt(ch_lariat, ch_mergeLariatBam)).set {ch_mergevcf2}
            } else {
                hcMegabolt(ch_lariat, ch_mergeLariatBam).set {ch_mergevcf2}
            }
        } else {
            if (params.split_by_intervals) {
                hcSplit(ch_lariat, ch_mergeLariatBam, intervals).set {ch_mergevcfSplit}
                gatherVcfsHc(ch_lariat, ch_mergevcfSplit.groupTuple()).set {ch_mergevcf2}
                if (params.run_vqsr) {
                    vqsrSnp(ch_lariat, ch_mergevcf2).set {ch_vqsrsnp}
                    vqsrIndel(ch_lariat, ch_mergevcf2).set {ch_vqsrindel}
                    gatherVcfsVqsr(ch_lariat, ch_vqsrsnp.join(ch_vqsrindel)).set{ch_mergevcf2}
                }
                
            } else {
                hc(ch_lariat, ch_mergeLariatBam).set {ch_mergevcf2}
                if (params.run_vqsr) {
                    vqsrSnp(ch_lariat, hc(ch_lariat, ch_mergeLariatBam)).set {ch_vqsrsnp}
                    vqsrIndel(ch_lariat, hc(ch_lariat, ch_mergeLariatBam)).set {ch_vqsrindel}
                    gatherVcfsVqsr(ch_lariat, ch_vqsrsnp.join(ch_vqsrindel)).set{ch_mergevcf2}
                } 
            }
        }
        vcfevalLariatGatk(ch_merge, ch_mergevcf2).set {ch_vcfevalLariatGatk}
        varStatsLariatGatk(ch_mergevcf2)

        //phase
        splitVcfLariatGatk(ch_lariat, ch_gatk, ch_mergevcf2, chrs).eachvcf.set {ch_eachvcf2}
        vcfs2 = splitVcfLariatGatk.out.vcf.groupTuple()
        ch_eachbamlariat.combine(ch_eachvcf2, by: [0,1]).set {ch_eachchr2}
        pvcfs2 = phaseLariatGatk(ch_lariat, ch_gatk, ch_eachchr2).phasedvcf.groupTuple()  
        lfs2 = phaseLariatGatk.out.lf.groupTuple()  
        hbs2 = phaseLariatGatk.out.hapblock.groupTuple()  
        stats2 = phaseLariatGatk.out.stat.groupTuple()  
        phaseCatLariatGatk(ch_lariat, ch_gatk, vcfs2.join(pvcfs2).join(lfs2).join(hbs2).join(stats2)).report.set {ch_phasereport2}//report
        pvcfs2.join(lfs2).join(hbs2).set {ch_phaseallLariatGatk}
    }
    
    stlfrbam = ch_lariatbam 
    ch_mergebam = ch_mergeLariatBam
    ch_eachbam = ch_eachbamlariat


    //stlfr bam stats
    bamdepth(ch_libstlfr, stlfrbam).set {ch_stlfrbamdepth}
    // samtools_flagstat(ch_libstlfr, stlfrbam).set {ch_flagstat}
    // samtools_stats(ch_libstlfr, stlfrbam).set {ch_stat}
    // insertsize(ch_libstlfr, stlfrbam).insertsize.set {ch_insertsize} 

    
    samtools_depth(ch_libstlfr, stlfrbam).set {ch_depthreport}
    samtools_flagstat(ch_libstlfr, stlfrbam).set {ch_stlfrflagstat}
    stLFRQC(stlfrbam).report.set {ch_lfr}

    ch_reports = Channel.empty() 
    if (params.align_tool.contains("lariat") && params.var_tool.contains("gatk")) {
        ch_vcf = ch_mergevcf2
        ch_phase = ch_phasereport2
        phaseall = ch_phaseallLariatGatk
        hapcutstat = phaseCatLariatGatk.out.hapcutstat
        hb = phaseCatLariatGatk.out.hb
        if (!params.fromMergedBam) {
            reportLariatGatk1(ch_lariat, ch_gatk, ch_vcf.join(ch_aligncatstlfr).join(ch_aligncatpf).join(ch_phase).join(ch_avgCov).join(ch_vcfevalLariatDv).join(ch_vcfevalPf).join(ch_stlfrbamdepth).join(ch_pfbamdepth)).collect().mix(ch_reports).set {ch_reports}
        }
        
    } 
    if (params.align_tool.contains("lariat") && params.var_tool.contains("dv")) {
        ch_vcf = ch_phasedvcf
        ch_phase = ch_phasereport
        hb = phaseCatLariatDv.out.hb
        ideogram(hb)
        cumuplot(hb)
        hapblock2bed(hb)

        if (!params.fromMergedBam) {
            if (params.ref == 'hg38' || params.ref.contains('GRCh38')) {
                coverage(ch_merge, ch_mergebam).set {ch_cmrgMergebamhistbed}
                coverageMean(ch_merge, ch_mergebam).set {ch_cmrgMergebammeanbed}
                samtoolsDepthMerge(ch_merge, ch_mergebam).set {ch_mergedepthreport}

                vep_data(vep_frombam(ch_phasedvcf).html)
                avi(vep_frombam.out.vcf)

                gangstr(ch_mergebam)
                specimmune(ch_pfbam)   // PF bam after --pfmapq filter (*.pf.mapqltN.bam), not the merged bam

                pangenie(ch_fq_pf_frombam).set {ch_pangenie}
                pangenie_plot(ch_pangenie.join(hb))
                pangenie_var_plot(ch_pangenie)

                if (params.run_haplodenovo) {
                    WF_haplodenovo(ch_mergebam.join(ch_phasedvcf))
                }

                reportFromBam(ch_lariat, ch_dv, ch_vcf.join(ch_lfr).join(ch_stlfrflagstat).join(ch_flagstat2).join(ch_depthreport).join(ch_depthreport2).join(ch_mergedepthreport).join(ch_stlfrbamdepth).join(ch_pfbamdepth).join(ch_cmrgMergebamhistbed).join(ch_cmrgMergebammeanbed).join(ch_phase).join(ch_vcfevalLariatDv)).set {ch_report}

                ch_report.collect().mix(ch_reports).set {ch_reports}
                report(ch_reports)

                ch_reports.mix(vep_data.out, avi.out.report, specimmune.out, cumuplot.out, pangenie_var_plot.out, pangenie_plot.out).collect().set {ch_flg}
                html(ch_flg)

            } else {
                reportref(ch_lariat, ch_dv, ch_vcf.join(ch_lfr).join(ch_depthreport).join(ch_phase)).set {ch_report}

                ch_report.collect().mix(ch_reports).set {ch_reports}
                report(ch_reports)
            }
        }
    } 
}
// DEPRECATED: see CWGS_frombam.
workflow CWGS_frombam_stLFRonly {
    exit 1, 'CWGS_frombam_stLFRonly is deprecated: use -entry CWGS with BAM columns in the samplesheet.'

    if (params.ref.startsWith('/')) {
        getchrs().set { txt }
        chrs = txt.splitText().map { it.trim() }.collect()
    }
    if (!params.fromMergedBam) {
        println("!!! run CWGS from stlfr bams")
        parse_sample_frombam(ch_input).bam.set {ch_bam}
        bam(ch_bam).stlfr.set {ch_lariatbam}

        if (params.sampleBam) { 
            sampleBamStlfrLariat(ch_libstlfr, ch_lariat, ch_lariatbam).set {ch_lariatbam}
        }

    } else {
        println("!!! run CWGS from merge bam")
        parse_sample_frombam(ch_input).bam.set {ch_bam}
        bam2(ch_bam).stlfr.set {ch_lariatbam}
        bam2.out.merge.set {ch_mergeLariatBam}
    }
    

    if (params.var_tool.contains("gatk") && !params.use_megabolt && params.split_by_intervals) { //run gatk-hc with -L and then vqsr on each vcf
        gatk_interval().splitText().map { it.trim() }.collect().set {intervals}
    }


    if (params.var_tool.contains("gatk") && params.run_bqsr && !params.use_megabolt) { // not use megabolt
        bqsrStlfrLariat(ch_libstlfr, ch_lariat, ch_lariatbam).set {ch_lariatbam}
    } else if (params.var_tool.contains("gatk") && params.run_bqsr && params.use_megabolt) { // use megabolt
        bqsrMegabolt(ch_lariatbam).set {ch_lariatbam}
    }
        

    // split stLFR bam for phasing
    splitBam4phasing(ch_lariat, ch_lariatbam, chrs).set {ch_eachbamlariat}
    frag2(frag1(ch_eachbamlariat).groupTuple())

    if (params.var_tool.contains("dv")) {
        if (params.use_megabolt && params.dv_version == "v0.6" ) {dvMegabolt(ch_lariat, ch_mergeLariatBam).set {ch_vcf}}
		else {
			inferDvSex(ch_mergeLariatBam).set {ch_dv_sex}
			deepvariant(ch_lariat, ch_mergeLariatBam.join(ch_dv_sex)).set {ch_vcf}
		}
        

        //phase
        splitVcfLariatDv(ch_lariat, ch_dv, ch_vcf, chrs).eachvcf.set {ch_eachvcf}
        vcfs = splitVcfLariatDv.out.vcf.groupTuple(size: chrs.size())
        ch_eachbamlariat.combine(ch_eachvcf, by: [0,1]).set {ch_eachchr}
        pvcfs = phaseLariatDv(ch_lariat, ch_dv, ch_eachchr).phasedvcf.groupTuple(size: chrs.size())
        lfs = phaseLariatDv.out.lf.groupTuple(size: chrs.size())
        hbs = phaseLariatDv.out.hapblock.groupTuple(size: chrs.size())
        stats = phaseLariatDv.out.stat.groupTuple(size: chrs.size())
        if (!params.ref.startsWith('/')) {
            phaseCatLariatDv(ch_lariat, ch_dv, vcfs.join(pvcfs).join(lfs).join(hbs).join(stats)).report.set {ch_phasereport}//report
            phaseCatLariatDv.out.phasedvcf.set {ch_phasedvcf}
        } else {
            phaseCatRef(ch_lariat, ch_dv, txt, vcfs.join(pvcfs).join(lfs).join(hbs)).report.set {ch_phasereport}
            phaseCatRef.out.phasedvcf.set {ch_phasedvcf}
        }

        pvcfs.join(lfs).join(hbs).map { items ->
            def id = items[0]
            def paths = items[1..-1]
            return [id, paths]
        } set {ch_phaseallLariatDv}

    }
    if (params.var_tool.contains("gatk")) {
        if (params.use_megabolt) {
            if (params.run_vqsr) {
                vqsrMegabolt(ch_lariat, hcMegabolt(ch_lariat, ch_mergeLariatBam)).set {ch_mergevcf2}
            } else {
                hcMegabolt(ch_lariat, ch_mergeLariatBam).set {ch_mergevcf2}
            }
        } else {
            if (params.split_by_intervals) {
                hcSplit(ch_lariat, ch_mergeLariatBam, intervals).set {ch_mergevcfSplit}
                gatherVcfsHc(ch_lariat, ch_mergevcfSplit.groupTuple()).set {ch_mergevcf2}
                if (params.run_vqsr) {
                    vqsrSnp(ch_lariat, ch_mergevcf2).set {ch_vqsrsnp}
                    vqsrIndel(ch_lariat, ch_mergevcf2).set {ch_vqsrindel}
                    gatherVcfsVqsr(ch_lariat, ch_vqsrsnp.join(ch_vqsrindel)).set{ch_mergevcf2}
                }
                
            } else {
                hc(ch_lariat, ch_mergeLariatBam).set {ch_mergevcf2}
                if (params.run_vqsr) {
                    vqsrSnp(ch_lariat, hc(ch_lariat, ch_mergeLariatBam)).set {ch_vqsrsnp}
                    vqsrIndel(ch_lariat, hc(ch_lariat, ch_mergeLariatBam)).set {ch_vqsrindel}
                    gatherVcfsVqsr(ch_lariat, ch_vqsrsnp.join(ch_vqsrindel)).set{ch_mergevcf2}
                } 
            }
        }
        vcfevalLariatGatk(ch_merge, ch_mergevcf2).set {ch_vcfevalLariatGatk}
        varStatsLariatGatk(ch_mergevcf2)

        //phase
        splitVcfLariatGatk(ch_lariat, ch_gatk, ch_mergevcf2, chrs).eachvcf.set {ch_eachvcf2}
        vcfs2 = splitVcfLariatGatk.out.vcf.groupTuple()
        ch_eachbamlariat.combine(ch_eachvcf2, by: [0,1]).set {ch_eachchr2}
        pvcfs2 = phaseLariatGatk(ch_lariat, ch_gatk, ch_eachchr2).phasedvcf.groupTuple()  
        lfs2 = phaseLariatGatk.out.lf.groupTuple()  
        hbs2 = phaseLariatGatk.out.hapblock.groupTuple()  
        stats2 = phaseLariatGatk.out.stat.groupTuple()  
        phaseCatLariatGatk(ch_lariat, ch_gatk, vcfs2.join(pvcfs2).join(lfs2).join(hbs2).join(stats2)).report.set {ch_phasereport2}//report
        pvcfs2.join(lfs2).join(hbs2).set {ch_phaseallLariatGatk}
    }
    
    stlfrbam = ch_lariatbam 
    ch_eachbam = ch_eachbamlariat


    //stlfr bam stats
    bamdepth(ch_libstlfr, stlfrbam).set {ch_stlfrbamdepth}
    samtools_flagstat(ch_libstlfr, stlfrbam).set {ch_flagstat}
    // samtools_stats(ch_libstlfr, stlfrbam).set {ch_stat}
    // insertsize(ch_libstlfr, stlfrbam).insertsize.set {ch_insertsize} 

    samtools_depth(ch_libstlfr, stlfrbam).set {ch_stlfrbamdepthreport}
    // align_cat(ch_libstlfr, ch_flagstat.join(ch_stat).join(ch_depthreport).join(ch_insertsize)).set {ch_aligncatstlfr} //info
    stLFRQC(stlfrbam).report.set {ch_lfr}

    ch_reports = Channel.empty() 
    if (params.align_tool.contains("lariat") && params.var_tool.contains("gatk")) {
        ch_vcf = ch_mergevcf2
        ch_phase = ch_phasereport2
        phaseall = ch_phaseallLariatGatk
        hapcutstat = phaseCatLariatGatk.out.hapcutstat
        hb = phaseCatLariatGatk.out.hb
        if (!params.fromMergedBam) {
            reportLariatGatk1(ch_lariat, ch_gatk, ch_vcf.join(ch_aligncatstlfr).join(ch_aligncatpf).join(ch_phase).join(ch_avgCov).join(ch_vcfevalLariatDv).join(ch_vcfevalPf).join(ch_stlfrbamdepth).join(ch_pfbamdepth)).collect().mix(ch_reports).set {ch_reports}
        }
        
    } 
    if (params.align_tool.contains("lariat") && params.var_tool.contains("dv")) {
        ch_vcf = ch_phasedvcf
        ch_phase = ch_phasereport
        

        if (!params.fromMergedBam) {
            report_stlfronly(ch_lariat, ch_dv, ch_vcf.join(ch_lfr).join(ch_flagstat).join(ch_phase).join(ch_stlfrbamdepth).join(ch_stlfrbamdepthreport)).set {ch_report}
            ch_report.collect().mix(ch_reports).set {ch_reports}
            FQC(report(ch_reports))
        }
    } 
}
// DEPRECATED: see CWGS_frombam.
workflow CWGS_frombam_PFonly {
    exit 1, 'CWGS_frombam_PFonly cannot call variants: DeepVariant requires merge.bam input.'
    
    parse_sample_frombam(ch_input).bam.set {ch_bam}
    bam(ch_bam).stlfr.set {ch_lariatbam}
    bam.out.pf.set {ch_pfbam}       

    if (params.sampleBam) {  sampleBamPf(ch_libpf, ch_bwa, ch_pfbam).set {ch_pfbam} }
    mapq_frombam(ch_pfbam).set {ch_pfbam}
    coveragePf(ch_libpf, ch_pfbam).join(coverageMeanPf(ch_libpf, ch_pfbam)).set { ch_PfGeneCov }

    //pf bam stats
    samtoolsFlagstatPf(ch_libpf, ch_pfbam).set {ch_flagstat2}
    samtoolsStatsPf(ch_libpf, ch_pfbam).set {ch_stat2}
    samtoolsDepthPf(ch_libpf, ch_pfbam).set {ch_depthreport2} 

    insertsizePf(ch_libpf, ch_pfbam).insertsize.set {ch_insertsize2} 
    alignCatPf(ch_libpf, ch_flagstat2.join(ch_stat2).join(ch_depthreport2).join(ch_insertsize2)).set {ch_aligncatpf} //info
    bamdepthPf(ch_libpf, ch_pfbam).set {ch_pfbamdepth}

}
workflow.onComplete {
    def hprcPangenome = params.dv_pangenome ?: params.vg_pangenome_gbz
    def hprcName = hprcPangenome ? hprcPangenome.tokenize('/').last() : 'not configured'
    def hapcut2Path = params.SCRIPT_HapCUT2 ?: 'not configured'
    def hapcut2Version = hapcut2Path
    def hapcut2Match = (hapcut2Path =~ /HapCUT2-([^\/]+)/)
    if (hapcut2Match.find()) {
        hapcut2Version = hapcut2Match.group(1)
    }

    println "CWGS started at: $workflow.start"
    println "CWGS completed at: $workflow.complete"
    println "The duration is: $workflow.duration"
    println "Execution status: ${ workflow.success ? 'OK' : 'failed' }"
    println "Tool versions:"
    println "  DeepVariant: ${params.dv_version} (${params.dv_binary_path}; ${params.dv_container})"
    println "  HPRC pangenome: ${hprcName} (${hprcPangenome})"
    println "  HapCUT2: ${hapcut2Version} (${hapcut2Path})"
}

workflow {
    println "Cmd line: $workflow.commandLine"
    println "CWGS started at: $workflow.start"
    if (params.frombam || params.fromMergedBam) {
        exit 1, '--frombam / --fromMergedBam are deprecated: run without them and give BAMs in the samplesheet (stlfrbam / stlfr2bam / pfbam columns).'
    }
    CWGS()
}
