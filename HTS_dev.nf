nextflow.enable.dsl=2

workflow {
    // 1. Prepare Input Channels 
    dataset = []
    params.sample.each { key, value ->
        def sample_name = key
        def fqs = value.tokenize(";")
        dataset.add([sample_name, fqs])
    }
    datasets = Channel.fromList(dataset)
    reference_genome = params.genome_version == 'hg38' ? "${params.hg38}" : (params.genome_version == 'hg19_decoy' ? "${params.hg19_decoy}" : "${params.hg19}")
    ref_name = params.genome_version == 'hg38' ? "hg38" : "hg19"

    // R&D Logic: Standard Samples Definitions
    def getSampleType = { sample_name ->
        if (sample_name ==~ /^CN001477.*/ || sample_name ==~ /^NA12878.*/) {
            return "NA12878"
        } else if (sample_name ==~ /^CN001917.*/ || sample_name ==~ /^NA24385.*/) {
            return "NA24385"
        } else {
            return null
        }
    }

    sample_ref_map = [
        'NA12878': [
            params.sample_refs.NA12878[ref_name].vcf,
            params.sample_refs.NA12878[ref_name].vcf_tbi,
            params.sample_refs.NA12878[ref_name].vcf_bed
        ],
        'NA24385': [
            params.sample_refs.NA24385[ref_name].vcf,
            params.sample_refs.NA24385[ref_name].vcf_tbi,
            params.sample_refs.NA24385[ref_name].vcf_bed
        ]
    ]

    ref_sdf = params.genome_version == 'hg38' ? "${params.hg38_sdf}" : "${params.hg19_sdf}"
    cmrg_bed = params.genome_version == 'hg38'? "${params.hg38_cmrg_bed}" : "${params.hg19_cmrg_bed}"
    omim_gene_bed = params.genome_version == 'hg38'? "${params.hg38_omim_bed}" : (params.genome_version == 'hg19_decoy' ? "${params.hg19_decoy_omim_bed}" : "${params.hg19_omim_bed}")
    

    // 2. Pre-processing & Basic QC
    cutadapt(datasets)
    run_fastp(cutadapt.out[0])
    run_fastqc_after_trim(cutadapt.out[0])
    
    // 3. Split Fastq for Parallel Mapping 
    split_fq(run_fastp.out[0])
    
    maping_sets = split_fq.out[0]
        .flatMap { sample_name, fq_files ->
            def grouped_files = fq_files.groupBy { fq ->
                fq.getBaseName().split('\\.').find { it.contains('part') }
            }

            grouped_files.collect { part, files ->
                def r1 = files.find { it.getBaseName().contains('_R1') }
                def r2 = files.find { it.getBaseName().contains('_R2') }
                def paired_files = r2 ? [r1, r2] : [r1]  
                return [sample_name, part, paired_files] 
            }
        }
        
    // 4. BWA Mapping (Parallel across part chunks)
    mapping(maping_sets, reference_genome)
    
    // 5. Merge BAM parts, sort and index
    merge_sort_bam(mapping.out.groupTuple())
    
    // 6. Mark deduplicates
    sambamba_dedup(merge_sort_bam.out[0], ref_name)
    
    // 7. Split BAM by chromosome for Parallel Variant Calling
    split_bams = split_bam(sambamba_dedup.out[0])
    
    chr_bam_bai_datasets = split_bams
        .flatMap { sample_name, bam_files, bai_files ->
            // Extract chromosome string and match with bai file
            bam_files.collect { bam -> 
                def chr = bam.getBaseName().split('\\.').find { it.contains('chr') } 
                def bai_file = bai_files.find { it.getBaseName().contains(chr) }
                return [sample_name, chr, bam, bai_file]
            }
        }
        
    // 8. Call variants with DeepVariant
    deepvariant(chr_bam_bai_datasets, reference_genome)

    // 9. Merge all chromosome VCFs into sample VCF
    merge_vcf_in = deepvariant.out
    .map { sample_name, chr, vcf_file -> 
        // 重新组织数据结构
        [sample_name, [chr, vcf_file]]
    }
    .groupTuple(by: 0)  // 按 sample_name 分组
    .map { sample_name, records ->
        // records 是 [[chr1, file1], [chr2, file2], ...] 的列表
        def sorted_vcfs = records
            .sort { a, b -> 
                // 提取染色体数字进行排序
                def chrA = a[0].replace('chr', '').replace('X', '23').replace('Y', '24').replace('M', '25')
                def chrB = b[0].replace('chr', '').replace('X', '23').replace('Y', '24').replace('M', '25')
                chrA.toInteger() <=> chrB.toInteger()
            }
            .collect { it[1] }  // 只提取文件
        
        [sample_name, sorted_vcfs]
    }
    // .view { "Sample: $it[0], VCF count: ${it[1].size()}" }
    merge_vcf(merge_vcf_in)

    // 10. Annotate Variants with VEP/SpliceAI (per chromosome)
    anno_vcf(deepvariant.out)

    // 11. Merge all annotated chromosome VCFs into annotated sample VCF
    merge_annotated_vcf_in = anno_vcf.out
    .map { sample_name, chr, vcf_file -> 
        // 重新组织数据结构
        [sample_name, [chr, vcf_file]]
    }
    .groupTuple(by: 0)  // 按 sample_name 分组
    .map { sample_name, records ->
        // records 是 [[chr1, file1], [chr2, file2], ...] 的列表
        def sorted_vcfs = records
            .sort { a, b -> 
                // 提取染色体数字进行排序
                def chrA = a[0].replace('chr', '').replace('X', '23').replace('Y', '24').replace('M', '25')
                def chrB = b[0].replace('chr', '').replace('X', '23').replace('Y', '24').replace('M', '25')
                chrA.toInteger() <=> chrB.toInteger()
            }
            .collect { it[1] }  // 只提取文件
        
        [sample_name, sorted_vcfs]
    }
    merge_annotated_vcf(merge_annotated_vcf_in)

    // 12. True-set benchmarking evaluation (R&D only)
    sample_vcfs = merge_vcf.out[0]
    .map { sample_name, vcf, tbi -> 
    // println "SampleVCF: ${sample_name} ${vcf.exists() ? 'exists' : 'missing'}" // 添加存在性检查
    [sample_name, vcf, tbi] }
    vcf_eval_input = sample_vcfs
        .map { sample_item ->
            def sample_name = sample_item[0]
            def vcf_file = sample_item[1]
            def tbi_file = sample_item[2]
            
            // 使用函数确定样本类型
            def sample_type = getSampleType(sample_name)
            def ref_data = sample_ref_map[sample_type]
            
            if (ref_data) {
                // 标准样本：包含完整的参考数据
                [
                    sample_name,
                    vcf_file,
                    tbi_file,
                    ref_data[0],  // known_vcf
                    ref_data[1],  // known_vcf_tbi
                    ref_data[2],  // known_vcf_bed
                    cmrg_bed,
                    ref_sdf
                ]
            } else {
                // 非标准样本：只包含基本数据，参考数据设为空或默认值
                [
                    sample_name,
                    vcf_file,
                    tbi_file,
                    null,  // known_vcf
                    null,  // known_vcf_tbi
                    null,  // known_vcf_bed
                    cmrg_bed,
                    ref_sdf
                ]
            }
        }
        // .filter { it != null }

    // vcf_eval_input.view{ "vcf_eval input: $it" }.set { vcf_eval_in }
    vcf_eval(vcf_eval_input)
}


workflow.onError {
    println "Oops... Pipeline execution stopped with the following message: ${workflow.errorMessage}"
}

// ==========================================
// Definitions for Data Trimming & Quality QC
// ==========================================

process cutadapt {
    tag "${sample_name}_cutadapt_step"
    publishDir "${params.workdir}/${sample_name}", pattern: "*.txt", mode: 'copy'

    input:
    tuple val(sample_name), path(fq)

    output:
    tuple val(sample_name), path("${sample_name}_trimmed_R*.fq.gz")
    tuple val(sample_name), file("${sample_name}.cutadapt.report.txt")

    script:
    if (params.seqmode == "SE") {
        """
        ${params.cutadapt} ${params.cutadapt_par} -a "file:${params.adapter_1}" -o ${sample_name}_trimmed_R1.fq.gz   ${fq[0]} --report minimal 1>${sample_name}.cutadapt.report.txt
        """
    } else if (params.seqmode == "PE") {
        """
        ${params.cutadapt} ${params.cutadapt_par} -a "file:${params.adapter_1}" -A "file:${params.adapter_2}" -o ${sample_name}_trimmed_R1.fq.gz -p ${sample_name}_trimmed_R2.fq.gz ${fq[0]} ${fq[1]} --report minimal 1>${sample_name}.cutadapt.report.txt
        """
    }
}

process run_fastp {
    tag "${sample_name}_fastp_step"
    publishDir "${params.workdir}/${sample_name}", pattern:"*.json", mode: 'copy'
    publishDir "${params.workdir}/${sample_name}", pattern:"*.html", mode: 'copy'
    publishDir "${params.workdir}/${sample_name}", pattern:"*.png", mode: 'copy'
    publishDir "${params.workdir}/${sample_name}", pattern:"*.fq.gz", mode: 'symlink'
    
    input:
    tuple val(sample_name), path(fq)

    output:
    tuple val(sample_name), path("${sample_name}_clean_R*.fq.gz")
    tuple val(sample_name),file("${sample_name}.json")
    tuple val(sample_name),file("${sample_name}.after_filtering.png"),file("${sample_name}.before_filtering.png")
    file("${sample_name}.html")

    script:
    if (params.seqmode == "SE") {
        """
        export LD_LIBRARY_PATH=/usr/local/lib
        export LD_LIBRARY_PATH=/mnt/gpfs/Users/lilei/software/miniconda3/lib/
        ${params.fastp} ${params.fastp_par} -i ${fq} -o ${sample_name}_clean_R1.fq.gz -j ${sample_name}.json -h ${sample_name}.html
        ${params.python} /mnt/gpfs/Users/lilei/pipeline/WGS/src/plot_fastq_ATCG_distribution_v2.py ${sample_name}.json -o ${sample_name}
        """
    } else if (params.seqmode =="PE") {
        """
        export LD_LIBRARY_PATH=/usr/local/lib
        export LD_LIBRARY_PATH=/mnt/gpfs/Users/lilei/software/miniconda3/lib/
        ${params.fastp} ${params.fastp_par} -i ${fq[0]} -I ${fq[1]} -o ${sample_name}_clean_R1.fq.gz -O ${sample_name}_clean_R2.fq.gz -j ${sample_name}.json -h ${sample_name}.html
        ${params.python} /mnt/gpfs/Users/lilei/pipeline/WGS/src/plot_fastq_ATCG_distribution_v2.py ${sample_name}.json -o ${sample_name}
        """
    }
}

process run_fastqc_after_trim {
    tag "${sample_name}_fastqc_after_trim_step"
    input:
    tuple val(sample_name), path(fq)

    output:
    file("${sample_name}.fastqc_after_trim.done")

    script:
    """
    mkdir -p ${params.workdir}/${sample_name}
    ${params.fastqc} ${fq} -o ${params.workdir}/${sample_name}
    touch ${sample_name}.fastqc_after_trim.done
    """
}

process split_fq {
    tag "${sample_name}_split_fq_step"

    input:
    tuple val(sample_name), path(fq)

    output:
    tuple val(sample_name), path("${sample_name}_clean_R*.part*.fq.gz")

    script:
    if (params.seqmode == "SE") {
        """
        ${params.seqkit} split2 -j 10 -p 10 -O ./ -1 ${fq} -e .gz
        """
    } else if (params.seqmode =="PE") {
        """
        ${params.seqkit} split2 -j 10 -p 10 -O ./ -1 ${fq[0]} -2 ${fq[1]} -e.gz
        """
    }
}


// ==========================================
// Definitions for Alignment & Processing
// ==========================================

process mapping {
    label "big_mem_2"
    tag "${sample_name}" + "_mapping_step"
    publishDir "${params.workdir}/${sample_name}", pattern: '*txt', mode: 'copy'
    memory '18 GB'
    
    input:
    tuple val(sample_name), val(part), path(fq)
    val(reference)
    
    output:
    tuple val(sample_name), file("${sample_name}.${part}.bam")
    
    script:
        """
        ${params.bwa} mem -t 20  -R '@RG\\tID:${sample_name}\\tSM:${sample_name}\\tLB:${sample_name}\\tPL:CYGNUS\\tCN:FGRT' ${reference} ${fq} > ${sample_name}.${part}.sam
        ${params.samtools} view -bS -@ 10 -o  ${sample_name}.${part}.bam ${sample_name}.${part}.sam
        """
}

process merge_sort_bam {
    label "big_mem"
    tag "${sample_name}" + "sort_bam"
    memory '18 GB'
    
    input:
    tuple val(sample_name), path(bam)
    
    output:
    tuple val(sample_name), file("${sample_name}.sorted.bam"), file("${sample_name}.sorted.bam.bai")

    script:
        """
        ${params.samtools} merge -@ ${params.bwa_t} -o ${sample_name}.merged.bam ${bam.join(' ')}
        ${params.samtools} sort -@ ${params.bwa_t} -o ${sample_name}.sorted.bam ${sample_name}.merged.bam
        ${params.sambamba} index ${sample_name}.sorted.bam
        """
}

process sambamba_dedup {
    tag "${sample_name}" + "_dedup_step"
    memory '18 GB'
    label "big_mem_2"
    
    input:
    tuple val(sample_name), path(bam), path(bai)
    val(ref_name)

    output:
    tuple val(sample_name), file("${sample_name}.sorted.markdup.done")
    
    script:
    if (params.seqmode == "PE") {
        """
        mkdir -p ${params.workdir}/${sample_name}
        ${params.java} -jar ${params.picard} MarkDuplicates --TMP_DIR ./ --MAX_FILE_HANDLES_FOR_READ_ENDS_MAP 4000 --ADD_PG_TAG_TO_READS false -I ${bam} -O ${params.workdir}/${sample_name}/${sample_name}.sorted.markdup.bam -M ${params.workdir}/${sample_name}/${sample_name}.markdup.metrics.txt -REMOVE_DUPLICATES false -CREATE_INDEX true -VALIDATION_STRINGENCY SILENT 
        ${params.sambamba} index ${params.workdir}/${sample_name}/${sample_name}.sorted.markdup.bam
        sh /mnt/gpfs/Software/Bioinfo/IGV-Viwer/apache2/bin/bam2igv.sh -d ${ref_name} ${params.workdir}/${sample_name}/${sample_name}.sorted.markdup.bam -o ${params.workdir}/${sample_name}/${sample_name}.jnlp

        touch ${sample_name}.sorted.markdup.done
        """
    } else if (params.seqmode == "SE") {
        """
        mkdir -p ${params.workdir}/${sample_name}
        cp ${bam} ${params.workdir}/${sample_name}/${sample_name}.sorted.markdup.bam
        cp ${bai} ${params.workdir}/${sample_name}/${sample_name}.sorted.markdup.bam.bai
        sh /mnt/gpfs/Software/Bioinfo/IGV-Viwer/apache2/bin/bam2igv.sh -d ${ref_name} ${params.workdir}/${sample_name}/${sample_name}.sorted.markdup.bam -o ${params.workdir}/${sample_name}/${sample_name}.jnlp
        
        touch ${sample_name}.sorted.markdup.done
        """
    }
}


// ==========================================
// Processes for Variant Calling
// ==========================================

process split_bam {
    tag "${sample_name}_split_bam_step"
    memory '18 GB'

    input:
    tuple val(sample_name),file(markdup_done)

    output:
    tuple val(sample_name), file("${sample_name}.chr*.sorted.bam"), file("${sample_name}.chr*.sorted.bam.bai")

    script:
    """
    if [ "${params.genome_version}" == "hg19_decoy" ]; then
        chromosomes=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y)
    else
        chromosomes=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM)
    fi

    for chr in \${chromosomes[@]}; do
        if [[ "\$chr" != chr* ]]; then
            output_chr="chr\$chr"  
        else
            output_chr="\$chr"     
        fi

        ${params.sambamba} slice ${params.workdir}/${sample_name}/${sample_name}.sorted.markdup.bam \$chr -o ${sample_name}.\${output_chr}.sorted.bam
        ${params.sambamba} index ${sample_name}.\${output_chr}.sorted.bam
        cp ${sample_name}.\${output_chr}.sorted.bam ${params.workdir}/${sample_name}/${sample_name}.\${output_chr}.sorted.bam
        cp ${sample_name}.\${output_chr}.sorted.bam.bai ${params.workdir}/${sample_name}/${sample_name}.\${output_chr}.sorted.bam.bai
    done
    """
}

process deepvariant{
    tag "${sample_name}" + "_deepvariant_step"
    publishDir "${params.workdir}/${sample_name}", pattern: '*.vcf.gz', mode: 'copy'
    label "big_mem_2"
    
    input:
    tuple val(sample_name), val(chr), file(bam), file(bai)
    val(reference_genome)
    
    output:
    // Notice deepvariant outputs to tuple format required by anno_vcf
    tuple val(sample_name), val(chr), file("${sample_name}.${chr}.deepvariant.vcf.gz")

    script:
    def reference_genome = params.genome_version == 'hg38' ? params.hg38 : (params.genome_version == 'hg19_decoy' ? params.hg19_decoy : params.hg19)
    def ref_dir = new File(reference_genome).parent 
    def ref_file = "${params.genome_version}.${chr}.fa"
    def bind = "-B ${params.workdir}/${sample_name}:/input -B ${ref_dir}:/ref_dir"

    if (params.sequencer == "FGRT") {
        """
        singularity run --env LC_ALL=C.UTF-8,LANG=C.UTF-8 -B `pwd`:`pwd` $bind -B /mnt/gpfs/Users/lilei/software/deepvariant/FGRT_model/checkpoints:/FGRT_model \
        /mnt/gpfs/Users/lilei/software/deepvariant/deepvariant_1.6.1.sif \
        /opt/deepvariant/bin/run_deepvariant \
        --model_type=WGS \
        --customized_model /FGRT_model/ckpt-24816  \
        --ref /ref_dir/${ref_file} \
        --reads /input/${bam} \
        --output_vcf `pwd`/${sample_name}.${chr}.deepvariant.vcf.gz \
        --output_gvcf `pwd`/${sample_name}.${chr}.deepvariant.g.vcf.gz \
        --intermediate_results_dir `pwd`/deepvariant \
        --postprocess_cpus 4 --num_shards 10
        """
    } else {
        """
        singularity run --env LC_ALL=C.UTF-8,LANG=C.UTF-8 -B `pwd`:`pwd` $bind /mnt/gpfs/Users/lilei/software/deepvariant/deepvariant_1.6.1.sif \
        /opt/deepvariant/bin/run_deepvariant \
        --model_type=WGS \
        --ref /ref_dir/${ref_file} \
        --reads /input/${bam} \
        --output_vcf `pwd`/${sample_name}.${chr}.deepvariant.vcf.gz \
        --output_gvcf `pwd`/${sample_name}.${chr}.deepvariant.g.vcf.gz \
        --intermediate_results_dir `pwd`/deepvariant \
        --postprocess_cpus 4 --num_shards 10
        """
    }

}

process merge_vcf {
    tag "${sample_name}" + "_merge_split_chr_vcf_step"
    publishDir "${params.workdir}/${sample_name}/", pattern: "*.vcf.gz", mode: 'copy'
    publishDir "${params.workdir}/${sample_name}/", pattern: "*.tbi", mode: 'copy'

    input:
    // FIX: Change input to include chromosome information
    tuple val(sample_name), file(vcf_files)
    
    output:
    tuple val(sample_name), file("${sample_name}.combined.filter.vcf.gz"), file("${sample_name}.combined.filter.vcf.gz.tbi")
    
    script:
    """
    /mnt/gpfs/Software/bcftools concat ${vcf_files.join(' ')} -o ${sample_name}.combined.filter.vcf
    bgzip -f ${sample_name}.combined.filter.vcf
    tabix -p vcf ${sample_name}.combined.filter.vcf.gz
    """
}
// ==========================================
// VEP/SpliceAI Annotation Process
// ==========================================
process anno_vcf {
    tag "${sample_name}_anno_vcf_step"
    publishDir "${params.workdir}/${sample_name}", pattern: '*.vep.snpEff.vcf*', mode: 'copy'
    label "big_mem_2"

    input:
    // Ingests DeepVariant single VCFs (per chromosome chunks)
    tuple val(sample_name), val(chr), path(vcf)

    output:
    // Passes the newly annotated zipped VCF alongside unmodified gVCF mapping
    tuple val(sample_name), val(chr), file("${sample_name}.${chr}.vep.snpEff.vcf")

    script:
    def out_prefix = vcf.name.replace('.vcf.gz', '')
    """
    ${params.singularity} exec -B `pwd`:`pwd` -B /mnt/gpfs/Users/lilei/tools/vep:/vep_path \
    -B ${params.workdir}/${sample_name}:/input \
    -B /mnt/gpfs/Users/fanlei/project/21.wgs_method_quality/01.database/MaxEntScan/fordownload:/fordownload \
    -B /mnt/gpfs/Users/lilei/tools/vep/plugin/plugin_data:/plugin_data \
    /mnt/gpfs/Users/lilei/tools/vep/vep.sif vep -i /input/${sample_name}.${chr}.deepvariant.vcf.gz \
    -fork 10 -o ${sample_name}.${chr}.vep.vcf \
    --format vcf --refseq --cache --offline --force_overwrite --dir_cache /vep_path/cache/GRCh37 \
    --plugin MaxEntScan,/fordownload --plugin SpliceAI,snv=/plugin_data/spliceai_scores.masked.snv.hg19.vcf.gz,indel=/plugin_data/spliceai_scores.masked.indel.hg19.vcf.gz \
    --custom file=/vep_path/database/dbsnp_151_hg19.vcf.gz,short_name=dbsnp_151,format=vcf,type=exact,coords=0,fields=RS \
    --custom file=/vep_path/database/dbnsfp42a_hg19.vcf.gz,short_name=dbnsfp42a,format=vcf,type=exact,coords=0,fields=SIFT_score%SIFT_pred%SIFT4G_score%SIFT4G_pred%Polyphen2_HDIV_score%Polyphen2_HDIV_pred%Polyphen2_HVAR_score%Polyphen2_HVAR_pred%MutationTaster_score%MutationTaster_pred%MutationAssessor_score%MutationAssessor_pred%REVEL_score%REVEL_rankscore%ClinPred_score%ClinPred_pred%CADD_raw%CADD_phred%PROVEAN_score%PROVEAN_pred%LRT_score%LRT_pred%GERP++_RS%GERP++_RS_rankscore%phyloP100way_vertebrate%phyloP100way_vertebrate_rankscore%phyloP30way_mammalian%phyloP30way_mammalian_rankscore \
    --dir_plugins /vep_path/plugin/VEP_plugins --plugin dbscSNV,/vep_path/database/dbsnv1.1/dbscSNV1.1_GRCh37.txt.gz --custom file=/vep_path/database/ExAC.r1.sites.vep.vcf.gz,short_name=ExAC,format=vcf,type=exact,coords=0,fields=AC%AC_EAS%AN_EAS%AC_Het%AC_Hom%AC_Hemi%AF \
    --custom file=/vep_path/database/gnomad.exomes.r2.1.1.sites.vcf.gz,short_name=gnomad,format=vcf,type=exact,coords=0,fields=controls_AC%controls_AN%controls_nhomalt%controls_AF%controls_AC_eas%controls_AN_eas%controls_nhomalt_eas%controls_AF_eas%AC_male%AN_male%AF_male \
    --custom file=/vep_path/database/gnomad.genomes.r2.1.1.sites.vcf.gz,short_name=gnomad_wgs,format=vcf,type=exact,coords=0,fields=controls_AC%controls_AN%controls_nhomalt%controls_AF%controls_AC_eas%controls_AN_eas%controls_nhomalt_eas%controls_AF_eas%AC_male%AN_male%AF_male \
    --custom file=/vep_path/database/WBBC.vcf.gz,short_name=WBBC,format=vcf,type=exact,coords=0,fields=AC%AN%AF \
    --custom file=/vep_path/database/clinvar.vcf.gz,short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN%CLNSIGCONF \
    --custom file=/vep_path/database/pubmed_pro_2021.4_hg19.vcf.gz,short_name=hgmd,format=vcf,type=exact,coords=0,fields=CLASS \
    --fasta /vep_path/FASTA/v37/Homo_sapiens.GRCh37.dna_sm.primary_assembly.fa.gz \
    --assembly GRCh37 --distance 500  --no_escape --show_ref_allele --check_existing --exclude_predicted --mane -hgvsg -hgvs --vcf --symbol --mane_select --canonical --numbers --af --af_1kg

    ${params.java} -jar /mnt/gpfs/Users/lilei/software/snpEff/snpEff/snpEff.jar -ud 500  GRCh37.p13 ${sample_name}.${chr}.vep.vcf > ${sample_name}.${chr}.vep.snpEff.vcf

    bgzip -f -c ${sample_name}.${chr}.vep.snpEff.vcf > ${sample_name}.${chr}.vep.snpEff.vcf.gz
    """
}

process merge_annotated_vcf {
    tag "${sample_name}" + "_merge_split_chr_vcf_step"
    publishDir "${params.workdir}/${sample_name}/", pattern: "*.vcf.gz", mode: 'copy'
    publishDir "${params.workdir}/${sample_name}/", pattern: "*.tbi", mode: 'copy'

    input:
    // FIX: Change input to include chromosome information
    tuple val(sample_name), file(vcf_files)
    
    output:
    tuple val(sample_name), file("${sample_name}.combined.annotated.vcf.gz"), file("${sample_name}.combined.annotated.vcf.gz.tbi")
    
    script:
    """
    /mnt/gpfs/Software/bcftools concat ${vcf_files.join(' ')} -o ${sample_name}.combined.annotated.vcf
    bgzip -f ${sample_name}.combined.annotated.vcf
    tabix -p vcf ${sample_name}.combined.annotated.vcf.gz
    """
}

// ==========================================
// R&D Variant Evaluation (True-set Benchmarking)
// ==========================================

process vcf_eval {
    tag "${sample_name}" + "_vcf_eval_step"
    publishDir "${params.workdir}/${sample_name}/", pattern: "*.txt", mode: 'copy'
    errorStrategy 'ignore'

    input:
    tuple val(sample_name), file(vcf), file(tbi),val(known_vcf), val(known_vcf_tbi), val(known_vcf_bed), val(cmrg_bed), val(ref_sdf)

    output:
    tuple val(sample_name), file("${sample_name}.vcf_eval.done")
    
    script:
    if (known_vcf && known_vcf_tbi && known_vcf_bed) {
        """
        rm -rf ${params.workdir}/${sample_name}/rtg_eval
        rm -rf ${params.workdir}/${sample_name}/rtg_eval_cmrg
        ${params.java} -jar /mnt/gpfs/Users/lilei/software/jar/rtg-tools-3.12.1/RTG.jar vcfeval -b ${known_vcf} -c ${vcf} -e ${known_vcf_bed} -t ${ref_sdf} --roc-subset hom,het,snp,non-snp,mnp,indel -o ${params.workdir}/${sample_name}/rtg_eval
        ${params.java} -jar /mnt/gpfs/Users/lilei/software/jar/rtg-tools-3.12.1/RTG.jar vcfeval -b ${known_vcf} -c ${vcf} -e ${cmrg_bed} -t ${ref_sdf} --roc-subset hom,het,snp,non-snp,mnp,indel -o ${params.workdir}/${sample_name}/rtg_eval_cmrg
        touch ${sample_name}.vcf_eval.done
        """
    } else {
        """
        touch ${sample_name}.vcf_eval.done
        """
    }
}
