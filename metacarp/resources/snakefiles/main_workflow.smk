import logging
import json
import shutil
from importlib.resources import files
from pathlib import Path
import pandas as pd

from metacarp.app.command import Command
from metacarp.camel_gene_detection.app.components.html.htmlreport import HtmlReport
from metacarp.app.utils import workflowutils
from metacarp.app.utils.loggingutils import initialize_logging

include: "ilmn_rules.smk"
include: "ont_rules.smk"

initialize_logging()

working_dir = Path(config['output']['dir_working'])

rule summary:
    """
    Make summary report
    """
    input:
        ALLERGENS = working_dir / 'combined' / 'stats_allergens.tsv',
        UNCLASSIFIED = working_dir / 'combined' / 'stats_unclassified.tsv',
        MAPPING_STATS = lambda wildcards: expand(rules.sort_index_stats.output.STATS,sample=config['input'].keys())
    output:
        HTML = Path(config['output']['html'])
    params:
        config = config,
        dir_out=Path(config['output']['dir']),
        usual_suspects=Path(config['usual_suspects']),
        allergens=Path(config['allergens']),
        cutoff_unclassified = config['filters']['cutoff_unclassified'],
        confidence_cutoffs = config['filters']['cutoff_confidence']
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
            name = Path(sample).parent.name
            if config['input'][name]['tech'] == 'ont':
                report.add_html_object(reportutils.create_mapping_section(Path(sample),confidence_cutoffs['ont']))
            else:
                report.add_html_object(reportutils.create_mapping_section(Path(sample),confidence_cutoffs['ilmn']))

        # Save report
        report.save()

rule get_kraken_results:
    """
    Extract info for organisms with a presence above the provided cutoff + add usual suspects
    Extract info for allergens
    Extract info for unclassified reads
    """
    input:
        KRAKEN_REPORT = working_dir / 'kraken2' / '{sample}'/ 'out.kreport'
    output:
        ALL_TAXIDS = working_dir / 'stats' / '{sample}/taxids.tsv',
        KRAKEN_ALLERGENS = working_dir / 'stats' / '{sample}/kraken_allergens.tsv',
        KRAKEN_UNCLASSIFIED = working_dir / 'stats' / '{sample}/kraken_unclassified.tsv'
    params:
        cutoff_prok_fungi = config['filters']['cutoff_prok_fungi'],
        cutoff_euk = config['filters']['cutoff_euk'],
        cutoff_allergens = config['filters']['cutoff_allergens'],
        cutoff_unclassified = config['filters']['cutoff_unclassified'],
        usual_suspects = Path(config['usual_suspects']),
        allergens = Path(config['allergens'])
    threads: 1
    run:
        taxids, allergens, unclassified = workflowutils.extract_kraken_info(
            input.KRAKEN_REPORT,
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
        ALL_TAXIDS = working_dir / 'stats' / '{sample}/taxids.tsv'
    output:
        REFERENCE = temp(working_dir / 'reference' / '{sample}/refgenomes.fna'),

    params:
        dir_gen = lambda wildcards: working_dir / 'genomes' / wildcards.sample,
        dir_ref = lambda wildcards: working_dir / 'reference' / wildcards.sample,
        intermediary_files = lambda wildcards: working_dir / 'intermediary_download_files' / wildcards.sample
    threads: 1
    run:
        Path(params.dir_gen).mkdir(parents=True,exist_ok=True)
        Path(params.intermediary_files).mkdir(parents=True,exist_ok=True)

        # Download reference genomes for each taxid
        workflowutils.download_genomes(
            input.ALL_TAXIDS,
            params.intermediary_files,
            params.dir_gen)

        # Concatenate all reference genomes to generate reference for mapping
        command = Command(' '.join([
            'cat',
            f'{params.dir_gen.absolute()}/*.fna',
            '>',
            f'{params.dir_ref.absolute()}/refgenomes.fna',
        ]))
        command.run(params.dir_gen)

rule make_bed_files:
    input:
        REFERENCE = working_dir / 'reference' / '{sample}' / 'refgenomes.fna',
        ALL_TAXIDS = working_dir / 'stats' / '{sample}' / 'taxids.tsv'
    output:
        BED = working_dir / 'genomes' / '{sample}' / 'bed_ready.txt'
    params:
        dir_gen = lambda wildcards: working_dir / 'genomes' / wildcards.sample
    threads: 1
    run:
        workflowutils.make_bed_files(input.ALL_TAXIDS, params.dir_gen)
        with open(output.BED,'w') as file:
            file.write('done')

rule index_reference:
    """
    Index reference sequences with minimap2
    """
    input:
        CONCATENATED_REFGENS = working_dir / 'reference' / '{sample}' / 'refgenomes.fna'
    output:
        MMI = temp(working_dir / 'reference' / '{sample}' / 'refgenomes.mmi')
    params:
        minimap2_preset = lambda wildcards: 'map-ont' if config['input'][wildcards.sample]['tech'] == 'ont' else 'sr'
    threads: 4
    shell:
        """
        minimap2 \
            -I750G -x {params.minimap2_preset} \
            -d {output.MMI} \
            {input.CONCATENATED_REFGENS}
        """

rule filter_alignment:
    """
    Filter alignment to remove 'multimapping' reads and unmapped reads
    """
    input:
        MAPPED = working_dir / 'mapping' / '{sample}' / 'mapped_reads.sorted.bam'
    output:
        DISCARDED = temp(working_dir / 'mapping' / '{sample}' / 'discarded_reads.bam'),
        FILTERED = temp(working_dir / 'mapping' / '{sample}' / 'filtered_reads.sorted.bam'),
        INDEX = temp(working_dir / 'mapping' / '{sample}' / 'filtered_reads.sorted.bam.csi')
    params:
        mapq_cutoff = 30,
        tmp_dir = working_dir
    threads: 4
    shell:
        """
        samtools view \
            -F 2304 \
            -q {params.mapq_cutoff} \
            {input.MAPPED} \
            --unoutput {output.DISCARDED} \
            -o {output.FILTERED} \
            -T {params.tmp_dir}
        samtools index -c {output.FILTERED}
        """

rule split_bam:
    """
    Split bam file according to taxid
    """
    input:
        FILTERED = working_dir / 'mapping' / '{sample}' / 'filtered_reads.sorted.bam',
        ALL_TAXIDS = working_dir / 'stats' / '{sample}' / 'taxids.tsv',
        BED = working_dir / 'genomes' / '{sample}' / 'bed_ready.txt'
    output:
        SPLIT_BAM = working_dir / 'mapping' / '{sample}' / 'done.txt'
    params:
        reads_basename = lambda wildcards: working_dir / 'mapping' / wildcards.sample,
        dir_genomes = lambda wildcards: working_dir / 'genomes' / wildcards.sample
    threads: 2
    run:
        workflowutils.split_bam(
            input.ALL_TAXIDS,
            input.FILTERED,
            params.reads_basename,
            params.dir_genomes)
        with open(output.SPLIT_BAM,'w') as file:
            file.write('done')

rule sort_index_stats:
    """
    Sort bam file, calculate depth, mean depth, breadth of coverage, number of mapped reads for each taxid 
    and summarize info for each sample
    """
    input:
        SPLIT_BAM = working_dir / 'mapping' / '{sample}' / 'done.txt',
        ALL_TAXIDS = working_dir / 'stats' / '{sample}' / 'taxids.tsv'
    output:
        STATS = working_dir / 'stats' / '{sample}' / 'summary.tsv'
    params:
        reads_basename = lambda wildcards: working_dir / 'mapping' / wildcards.sample,
        dir_genomes = lambda wildcards: working_dir / 'genomes' / wildcards.sample,
        tmp_dir = working_dir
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
            depth, breadth, reads = workflowutils.sort_index_stats(taxid,params.reads_basename,params.tmp_dir,params.dir_genomes)
            if reads > 4:
                summary.append([taxid, round(depth,1), round(breadth,1), reads])

        summary = pd.DataFrame(summary,columns=['taxid', 'depth', 'breadth', 'reads'])
        other_info = pd.read_csv(input.ALL_TAXIDS,sep='\t')
        other_info.taxid = other_info.taxid.astype('str')
        summary = summary.merge(other_info,left_on='taxid',right_on='taxid')
        summary = summary.sort_values(by='reads',ascending=False)
        summary.to_csv(output.STATS,sep='\t',index=False)
        shutil.rmtree(params.reads_basename)
        shutil.rmtree(params.dir_genomes)

rule stats_unclassified_combine:
    """
    Combines the results for screening for unclassified reads.
    """
    input:
        STATS = lambda wildcards: expand(rules.get_kraken_results.output.KRAKEN_UNCLASSIFIED,sample=config['input'].keys())
    output:
        TSV = working_dir / 'combined' / 'stats_unclassified.tsv'
    params:
        samples = config['input'].keys()
    threads: 1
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
        TSV = working_dir / 'combined' / 'stats_allergens.tsv'
    params:
        samples = config['input'].keys()
    threads: 1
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