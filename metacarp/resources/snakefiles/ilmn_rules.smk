samples_ilmn = [ sample for sample, meta in config['input'].items() if str(meta.get('tech')) == 'ilmn' ]

working_dir = Path(config['output']['dir_working'])

rule all_ilmn:
    """
    This rules ensures that the required output files are generated.
    """
    input:
        REPORT = lambda wildcards: expand(rules.classify_short_reads.output.REPORT,ilmn=samples_ilmn),
        MAPPED = lambda wildcards: expand(rules.merge_bam.output.MAPPED, ilmn=samples_ilmn)

rule filter_short_reads:
    """
    Filters reads using fastp
    """
    input:
        FQ_1P = lambda wildcards: str(config['input'][wildcards.ilmn]['fq_fw']),
        FQ_2P = lambda wildcards: str(config['input'][wildcards.ilmn]['fq_rv'])
    output:
        ILMN_1P = temp( working_dir / 'trim' / 'illumina' / '{ilmn}' / '{ilmn}_trimmed_1.fastq.gz'),
        ILMN_2P = temp(working_dir / 'trim' / 'illumina' / '{ilmn}' / '{ilmn}_trimmed_2.fastq.gz'),
        ILMN_U = temp(working_dir / 'trim' / 'illumina' / '{ilmn}' / '{ilmn}_trimmed_U.fastq.gz')
    params:
        min_len=50
    threads: 4
    shell:
        """
        fastp \
            --in1 {input.FQ_1P} \
            --in2 {input.FQ_2P} \
            --out1 {output.ILMN_1P} \
            --out2 {output.ILMN_2P} \
            --unpaired1 {output.ILMN_U} \
            --unpaired2 {output.ILMN_U} \
            -l {params.min_len} \
            --thread {threads} \
            --cut_front \
            --cut_front_window_size 1 \
            --cut_front_mean_quality 10 \
            --cut_tail \
            --cut_tail_window_size 1 \
            --cut_tail_mean_quality 10 \
            --cut_right \
            --cut_right_window_size 4 \
            --cut_right_mean_quality 20
        """

rule classify_short_reads:
    """
    Run kraken2 on the filtered reads
    """
    input:
        ILMN_1P = working_dir / 'trim' / 'illumina' / '{ilmn}' / '{ilmn}_trimmed_1.fastq.gz',
        ILMN_2P = working_dir / 'trim' / 'illumina' / '{ilmn}' / '{ilmn}_trimmed_2.fastq.gz'
    output:
        OUT = temp(working_dir / 'kraken2' / '{ilmn}' / 'kraken_out.txt'),
        REPORT = working_dir / 'kraken2' / '{ilmn}' / 'out.kreport'
    params:
        DB = Path(config['kraken_db']),
    threads: 4
    shell:
        """
        ml kraken2_remote/2.1.1;
        kraken2 \
            --threads {threads} \
            --gzip-compressed \
            --db {params.DB} \
            --out {output.OUT} \
            --report {output.REPORT} \
            --paired {input.ILMN_1P} {input.ILMN_2P}
        """

rule map_pe_reads:
    """
    Mapping reads with minimap2
    """
    input:
        ILMN_1P = working_dir / 'trim' / 'illumina' / '{ilmn}' / '{ilmn}_trimmed_1.fastq.gz',
        ILMN_2P = working_dir / 'trim' / 'illumina' / '{ilmn}' / '{ilmn}_trimmed_2.fastq.gz',
        MMI = working_dir / 'reference' /'{ilmn}' / 'refgenomes.mmi'
    output:
        PAIRED_MAPPED = temp(working_dir / 'mapping' / '{ilmn}' / 'map_pe' / 'mapped_paired_reads.sorted.bam')
    params:
        minimap2_preset = 'sr',
        tmp_dir = working_dir
    threads: 8
    shell:
        """
        minimap2 \
            -a -x {params.minimap2_preset} \
            -t {threads} \
            {input.MMI} {input.ILMN_1P} {input.ILMN_2P} |
            samtools view -b - |
            samtools sort - -o {output.PAIRED_MAPPED} -T {params.tmp_dir}
        """

rule map_se_reads:
    """
    Mapping se reads with minimap2
    """
    input:
        ILMN_U = working_dir / 'trim' / 'illumina' / '{ilmn}' / '{ilmn}_trimmed_U.fastq.gz',
        MMI = working_dir / 'reference' / '{ilmn}' / 'refgenomes.mmi'
    output:
        SINGLE_MAPPED = temp(working_dir / 'mapping' / '{ilmn}' / 'map_se' / 'mapped_single_reads.sorted.bam')
    params:
        minimap2_preset = 'sr',
        tmp_dir = working_dir
    threads: 4
    shell:
        """
        minimap2 \
            -a -x {params.minimap2_preset} \
            -t {threads} \
            {input.MMI} {input.ILMN_U} |
            samtools view -b - |
            samtools sort - -o {output.SINGLE_MAPPED} -T {params.tmp_dir}
        """

rule merge_bam:
    """
    Mapping bam files for se and pe reads
    """
    input:
        SINGLE_MAPPED = working_dir / 'mapping' / '{ilmn}' / 'map_se' / 'mapped_single_reads.sorted.bam',
        PAIRED_MAPPED = working_dir / 'mapping' / '{ilmn}' / 'map_pe' / 'mapped_paired_reads.sorted.bam'
    output:
        MAPPED = temp(working_dir / 'mapping' / '{ilmn}' / 'mapped_reads.sorted.bam')
    threads: 4
    shell:
        """
        samtools merge -o {output.MAPPED} \
            {input.PAIRED_MAPPED} \
            {input.SINGLE_MAPPED}               
        """