import logging
import json
from importlib.resources import files
from pathlib import Path
import pandas as pd

from metacarp.app.command import Command
from metacarp.camel_gene_detection.app.components.html.htmlreport import HtmlReport
from metacarp.app.utils import workflowutils
from metacarp.app.utils.loggingutils import initialize_logging

initialize_logging()

rule summary:
    """
    Make summary report
    """
    input:
        ALLERGENS = 'combined/stats_allergens.tsv',
        UNCLASSIFIED = 'combined/stats_unclassified.tsv',
        MAPPING_STATS= lambda wildcards: expand(rules.sort_index_stats.output.STATS,sample=config['input'].keys()),
    output:
        HTML = Path(config['output']['html'])
    params:
        config = config,
        dir_out=Path(config['output']['dir']),
        usual_suspects=Path(config['usual_suspects']),
        allergens=Path(config['allergens']),
        cutoff_unclassified = config['filters']['cutoff_unclassified'],
        confidence_cutoffs = config['filters']['cutoff_confidence'],
    run:
        from metacarp.app.utils import reportutils

        #parse json file with confidence cutoffs
        with open(Path(params.confidence_cutoffs)) as json_file:
            confidence_cutoffs = json.load(json_file)

        # Initialize report
        report = HtmlReport(Path(output.HTML),Path(params.dir_out))
        if not Path(params.dir_out).exists():
            Path(params.dir_out).mkdir(parents=True)
        report.initialize('MetaCARP report',Path(str(files('metacarp').joinpath('resources/style.css'))))
        report.add_pipeline_header('MetaCARP')

        # Add sections
        report.add_html_object(reportutils.create_analysis_info_section(params.config))
        report.add_html_object(reportutils.create_parameter_section(Path(params.usual_suspects), params.config))
        report.add_html_object(reportutils.create_confidence_cutoff_section(confidence_cutoffs))
        report.add_html_object(reportutils.create_unclassified_section(Path(input.UNCLASSIFIED), params.cutoff_unclassified))
        report.add_html_object(reportutils.create_allergens_section(Path(params.allergens), Path(input.ALLERGENS)))
        for sample in input.MAPPING_STATS:
            name = sample.split('/')[1]
            if config['input'][name]['tech'] == 'ont':
                report.add_html_object(reportutils.create_mapping_section(Path(sample),confidence_cutoffs['ont']))
            else:
                report.add_html_object(reportutils.create_mapping_section(Path(sample),confidence_cutoffs['ilmn']))
        # Save report
        report.save()

if lambda wildcards: str(config['input'][wildcards.sample]['tech']) == 'illumina':
    rule filter_short_reads:
        """
        Filters reads using fastp
        """
        input:
            FQ_1P = lambda wildcards: str(config['input'][wildcards.sample]['fq_fw']),
            FQ_2P= lambda wildcards: str(config['input'][wildcards.sample]['fq_rv'])
        output:
            ILMN_1P= temp('trim/{sample}/{sample}_trimmed_1P.fastq.gz'),
            ILMN_2P= temp('trim/{sample}/{sample}_trimmed_2P.fastq.gz'),
            ILMN_U= temp('trim/{sample}/{sample}_trimmed_U.fastq.gz'),
        params:
            min_len=50,
        threads: 4
        shell:
            """
            fastp --in1 {input.FQ_1P} --in2 {input.FQ_2P} --out1 {output.ILMN_1P} --out2 {output.ILMN_2P} --unpaired1 {output.ILMN_U} --unpaired2 {output.ILMN_U} -l {params.min_len} --thread {threads} --cut_front --cut_front_window_size 1 --cut_front_mean_quality 10 --cut_tail --cut_tail_window_size 1 --cut_tail_mean_quality 10 --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20
            """

    rule classify_short_reads:
        """
        Run kraken2 on the filtered reads
        """
        input:
            ILMN_1P='trim/{sample}/{sample}_trimmed_1P.fastq.gz',
            ILMN_2P='trim/{sample}/{sample}_trimmed_2P.fastq.gz'
        output:
            OUT = temp('kraken2/{sample}/kraken_out.txt'),
            REPORT= 'kraken2/{sample}/out.kreport',
        params:
            DB = Path(config['kraken_db']),
        threads: 4
        shell:
            """
            ml kraken2_remote/2.1.1
            kraken2 --threads {threads} --gzip-compressed --db {params.DB} --out {output.OUT} --report {output.REPORT} --paired {input.ILMN_1P} {input.ILMN_2P}
            """

    rule map_short_reads:
        """
        Mapping reads with minimap2
        """
        input:
            ILMN_1P='trim/{sample}/{sample}_trimmed_1P.fastq.gz',
            ILMN_2P='trim/{sample}/{sample}_trimmed_2P.fastq.gz',
            ILMN_U='trim/{sample}/{sample}_trimmed_U.fastq.gz',
            MMI = 'reference/{sample}/refgenomes.mmi'
        output:
            MAPPED = temp('mapping/{sample}/mapped_reads.sorted.bam'),
            PAIRED_MAPPED= temp('mapping/{sample}/mapped_paired_reads.sorted.bam'),
            SINGLE_MAPPED= temp('mapping/{sample}/mapped_single_reads.sorted.bam'),
            ILMN_1P= temp('trim/{sample}/{sample}_trimmed_1.fastq.gz'),
            ILMN_2P= temp('trim/{sample}/{sample}_trimmed_2.fastq.gz')
        params:
            minimap2_preset='sr',
            tmp_dir=Path(config['output']['dir_working'])
        threads: 24
        shell:
            """
            mv {input.ILMN_1P} {output.ILMN_1P}; mv {input.ILMN_2P} {output.ILMN_2P}; #change names of paired end files so minimap2 will treat them as paired reads
            minimap2 -a -x {params.minimap2_preset} -t {threads} {input.MMI} {output.ILMN_1P} {output.ILMN_2P} \
                  | samtools view -b - | samtools sort - -o {output.PAIRED_MAPPED} -T {params.tmp_dir};
            minimap2 -a -x {params.minimap2_preset} -t {threads} {input.MMI} {input.ILMN_U} \
                              | samtools view -b - | samtools sort - -o {output.SINGLE_MAPPED} -T {params.tmp_dir};
            samtools merge -o {output.MAPPED} {output.PAIRED_MAPPED} {output.SINGLE_MAPPED}               
            """

if lambda wildcards: str(config['input'][wildcards.sample]['tech']) == 'ont':
    rule filter_long_reads:
        """
        Filters reads using nanofilt
        """
        input:
            FQ = lambda wildcards: str(config['input'][wildcards.sample]['fq'])
        output:
            ONT = temp('trim/{sample}/{sample}_trimmed.fastq.gz')
        params:
            q = 10,
        threads: 4
        shell:
            """
            gunzip -c {input.FQ} | NanoFilt -q {params.q} | pigz -p {threads} > {output.ONT}
            """

    rule classify_long_reads:
        """
        Run kraken2 on the filtered reads
        """
        input:
            ONT='trim/{sample}/{sample}_trimmed.fastq.gz'
        output:
            OUT = temp('kraken2/{sample}/kraken_out.txt'),
            REPORT= 'kraken2/{sample}/out.kreport',
        params:
            DB = Path(config['kraken_db']),
        threads: 4
        shell:
            """
            ml kraken2_remote/2.1.1
            kraken2 --threads {threads} --gzip-compressed --db {params.DB} --out {output.OUT} --report {output.REPORT} {input.ONT}
            """

    rule map_long_reads:
        """
        Mapping reads with minimap2.
        """
        input:
            ONT='trim/{sample}/{sample}_trimmed.fastq.gz',
            MMI = 'reference/{sample}/refgenomes.mmi'
        output:
            MAPPED = temp('mapping/{sample}/mapped_reads.sorted.bam')
        params:
            minimap2_preset='map-ont',
            tmp_dir=Path(config['output']['dir_working'])
        threads: 24
        shell:
            """
            minimap2 -a -x {params.minimap2_preset} {input.MMI} {input.ONT} \
                -t {threads} | samtools view -b - | samtools sort - -o {output.MAPPED} -T {params.tmp_dir};
            """

rule get_kraken_results:
    """
    extract info for organisms with a presence above the provided cutoff + add usual suspects
    extract info for allergens
    extract info for unclassified reads
    """
    input:
        KRAKEN_REPORT = 'kraken2/{sample}/out.kreport'
    output:
        ALL_TAXIDS = 'stats/{sample}/taxids.tsv',
        KRAKEN_ALLERGENS= 'stats/{sample}/kraken_allergens.tsv',
        KRAKEN_UNCLASSIFIED = 'stats/{sample}/kraken_unclassified.tsv'
    params:
        cutoff_prok_fungi=config['filters']['cutoff_prok_fungi'],
        cutoff_euk=config['filters']['cutoff_euk'],
        cutoff_allergens=config['filters']['cutoff_allergens'],
        cutoff_unclassified=config['filters']['cutoff_unclassified'],
        usual_suspects=Path(config['usual_suspects']),
        allergens=Path(config['allergens'])
    run:
        taxids, allergens, unclassified = workflowutils.extract_kraken_info(input.KRAKEN_REPORT,
            params.cutoff_prok_fungi,
            params.cutoff_euk,
            params.cutoff_allergens,
            params.usual_suspects,
            params.allergens)
        taxids.to_csv(output.ALL_TAXIDS,sep='\t',index=False, header=True)
        allergens.to_csv(output.KRAKEN_ALLERGENS, sep='\t', index=False, header=True)
        unclassified.to_csv(output.KRAKEN_UNCLASSIFIED,sep='\t',index=False, header=True)

rule download_kraken_genomes:
    """
    Download the genomes from kraken results, combined with usual suspects
    """
    input:
        ALL_TAXIDS = 'stats/{sample}/taxids.tsv',
    output:
        REFERENCE= temp('reference/{sample}/refgenomes.fna'),
    params:
        intermediary_files = temp(lambda wildcards: Path('intermediary_download_files') / wildcards.sample),
        dir_gen = temp(lambda wildcards: Path('genomes') / wildcards.sample),
    run:
        Path(params.dir_gen).mkdir(parents=True,exist_ok=True)
        Path(params.intermediary_files).mkdir(parents=True,exist_ok=True)

        # Download reference genomes for each taxid
        workflowutils.download_genomes(input.ALL_TAXIDS, params.intermediary_files, params.dir_gen)

        # Concatenate all reference genomes to generate reference for mapping
        shell("cat {params.dir_gen}/*.fna > {output.REFERENCE}")

rule make_bed_files:
    input:
        REFERENCE = 'reference/{sample}/refgenomes.fna',
        ALL_TAXIDS = 'stats/{sample}/taxids.tsv',
    output:
        BED = 'genomes/{sample}/bed_ready.txt'
    params:
        dir_gen = lambda wildcards: Path('genomes') / wildcards.sample,
    run:
        workflowutils.make_bed_files(input.ALL_TAXIDS, params.dir_gen)
        with open(output.BED,'w') as file:
            file.write('done')

rule index_reference:
    """
    Index reference sequences with minimap2
    """
    input:
        CONCATENATED_REFGENS = 'reference/{sample}/refgenomes.fna'
    output:
        MMI = temp('reference/{sample}/refgenomes.mmi')
    params:
        minimap2_preset= lambda wildcards: 'map-ont' if config['input'][wildcards.sample]['tech'] == 'ont' else 'sr',
    threads: 24
    shell:
        """
        minimap2 -I750G -x {params.minimap2_preset} -d {output.MMI} {input.CONCATENATED_REFGENS};
        """

rule filter_alignment:
    """
    Filter alignment to remove 'multimapping' reads and unmapped reads
    """
    input:
        MAPPED = 'mapping/{sample}/mapped_reads.sorted.bam',
    output:
        DISCARDED = temp('mapping/{sample}/discarded_reads.bam'),
        FILTERED = temp('mapping/{sample}/filtered_reads.sorted.bam'),
    params:
        mapq_cutoff = 30,
        tmp_dir=Path(config['output']['dir_working'])
    threads: 4
    shell:
        """
        samtools view -F 2304 -q {params.mapq_cutoff} {input.MAPPED} --unoutput {output.DISCARDED} -o {output.FILTERED} -T {params.tmp_dir}
        samtools index -c {output.FILTERED};
        """

rule split_bam:
    input:
        FILTERED= 'mapping/{sample}/filtered_reads.sorted.bam',
        ALL_TAXIDS = 'stats/{sample}/taxids.tsv',
        BED= 'genomes/{sample}/bed_ready.txt'
    output:
        SPLIT_BAM = 'mapping/{sample}/done.txt',
    params:
        reads_basename = lambda wildcards: Path('mapping') / wildcards.sample,
        dir_genomes= lambda wildcards: Path('genomes') / wildcards.sample,
    threads: 2
    run:
        workflowutils.split_bam(input.ALL_TAXIDS, input.FILTERED, params.reads_basename, params.dir_genomes)
        with open(output.SPLIT_BAM,'w') as file:
            file.write('done')

rule sort_index_stats:
    """
    Sort bam file, calculate depth, median depth, breadth of coverage, number of mapped reads for each taxid 
    and summarize info for each sample
    """
    input:
        SPLIT_BAM = 'mapping/{sample}/done.txt',
        ALL_TAXIDS = 'stats/{sample}/taxids.tsv',
    output:
        STATS = 'stats/{sample}/summary.tsv'
    params:
        reads_basename = lambda wildcards: Path('mapping') / wildcards.sample,
        stats_basename = lambda wildcards: Path('stats') / wildcards.sample,
        dir_genomes= lambda wildcards: Path('genomes') / wildcards.sample,
        tmp_dir=Path(config['output']['dir_working']),
    threads: 2
    run:
        taxids = workflowutils.get_taxids(input.ALL_TAXIDS)
        summary = []
        for taxid in taxids:
            try:
                refgen_bam = str(list(params.reads_basename.glob(taxid + '.bam'))[0])
            except IndexError:
                logger.info("Warning: Skipped {0} because file was missing".format(taxid))
                continue
                # sort bam file
            shell("samtools sort {refgen_bam} -T {params.tmp_dir} > {params.reads_basename}/{taxid}.sorted.bam")
            depthfile = taxid + '_depth.tsv'
            shell("samtools depth -a -b {params.dir_genomes}/{taxid}.bed {params.reads_basename}/{taxid}.sorted.bam > {params.reads_basename}/{depthfile}")
            data_depth = pd.read_table(Path(params.reads_basename / depthfile),names=['chr', 'pos', 'depth'])
            depth = data_depth['depth'].mean() if not data_depth.empty else 0.0
            breadth = (100 * (sum(data_depth['depth'] > 0) / len(data_depth))) if sum(data_depth['depth'] > 0) != 0 else 0.0

            # calculate the amount of mapped reads
            command = Command(' '.join([
                'samtools view',
                '-F 0x4',
                f'{params.reads_basename}/{taxid}.sorted.bam',
                '| cut -f1',
                '| sort',
                '| uniq',
                '| wc -l',
            ]))
            command.run(params.tmp_dir)
            reads = int(command.stdout)
            summary.append([taxid, round(depth,1), round(breadth,1), reads])
        summary = pd.DataFrame(summary,columns=['taxid', 'depth', 'breadth', 'reads'])
        other_info = pd.read_csv(input.ALL_TAXIDS,sep='\t')
        other_info.taxid = other_info.taxid.astype('str')
        summary = summary.merge(other_info,left_on='taxid',right_on='taxid')
        summary = summary.sort_values(by='reads',ascending=False)
        summary.to_csv(output.STATS,sep='\t',index=False)

rule stats_unclassified_combine:
    """
    Combines the results for screening for unclassified reads.
    """
    input:
        STATS= lambda wildcards: expand(rules.get_kraken_results.output.KRAKEN_UNCLASSIFIED,sample=config['input'].keys())
    output:
        TSV = 'combined/stats_unclassified.tsv'
    params:
        samples = config['input'].keys()
    run:
        records_out = []
        for sample, tsv_file in zip(params.samples, [Path(x) for x in input.STATS]):
            data_sample = pd.read_table(tsv_file)
            if not data_sample.empty:
                records_out.append({
                    'sample': sample,
                    'abundance': data_sample.at[0,'abundance'],
                    'reads': data_sample.at[0,'reads']
                })
            else:
                logging.info(f'No unclassified reads detected for sample {sample}')
        data_out = pd.DataFrame(records_out)
        data_out.to_csv(output.TSV,sep='\t',index=False)

rule stats_allergens_combine:
    """
    Combines the results for screening for allergens.
    """
    input:
        STATS= lambda wildcards: expand(rules.get_kraken_results.output.KRAKEN_ALLERGENS,sample=config['input'].keys())
    output:
        TSV = 'combined/stats_allergens.tsv'
    params:
        samples = config['input'].keys()
    run:
        records_out = []
        for sample, tsv_file in zip(params.samples, [Path(x) for x in input.STATS]):
            data_sample = pd.read_table(tsv_file)
            if not data_sample.empty:
                for index, row in data_sample.iterrows():
                    print(row)
                    records_out.append({
                        'sample': sample,
                        'species': row['species'],
                        'abundance': row['abundance'],
                        'reads': row['reads']
                    })
            else:
                logging.info(f'No allergens detected for sample {sample}')
        data_out = pd.DataFrame(records_out)
        data_out.to_csv(output.TSV,sep='\t',index=False)