samples_ont = [sample for sample, meta in config['input'].items() if str(meta.get('tech')) == 'ont' ]

working_dir = Path(config['output']['dir_working'])

rule all_ont:
    """
    This rules ensures that the required output files are generated.
    """
    input:
        FILTER = lambda wildcards: expand(rules.filter_long_reads.output.ONT, ont=samples_ont),
        REPORT = lambda wildcards: expand(rules.classify_long_reads.output.REPORT, ont=samples_ont),
        MAPPED = lambda wildcards: expand(rules.map_long_reads.output.MAPPED, ont=samples_ont)

rule filter_long_reads:
    """
    Filters reads using nanofilt
    """
    input:
        FQ = lambda wildcards: str(config['input'][wildcards.ont]['fq'])
    output:
        ONT = temp(working_dir / 'trim' / 'ont' / '{ont}' / '{ont}_trimmed.fastq.gz')
    params:
        q = 10,
    threads: 4
    shell:
        """
        gunzip -c {input.FQ} |
            NanoFilt -q {params.q} |
            pigz -p {threads} \
            > {output.ONT}
        """

rule classify_long_reads:
    """
    Run kraken2 on the filtered reads
    """
    input:
        ONT = working_dir / 'trim' / 'ont' / '{ont}' / '{ont}_trimmed.fastq.gz'
    output:
        OUT = temp(working_dir / 'kraken2' / '{ont}' / 'kraken_out.txt'),
        REPORT = working_dir / 'kraken2' / '{ont}' / 'out.kreport'
    params:
        DB = Path(config['kraken_db'])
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
            {input.ONT}
        """

rule map_long_reads:
    """
    Mapping reads with minimap2.
    """
    input:
        ONT = working_dir / 'trim' / 'ont' / '{ont}' / '{ont}_trimmed.fastq.gz',
        MMI = working_dir / 'reference' / '{ont}' / 'refgenomes.mmi'
    output:
        MAPPED = temp(working_dir / 'mapping' / '{ont}' / 'mapped_reads.sorted.bam')
    params:
        minimap2_preset = 'map-ont',
        tmp_dir = working_dir
    threads: 8
    shell:
        """
        minimap2 \
            -a -x {params.minimap2_preset} \
            {input.MMI} {input.ONT} \
            -t {threads} |
            samtools view -b - |
            samtools sort - -o {output.MAPPED} -T {params.tmp_dir}
        """
