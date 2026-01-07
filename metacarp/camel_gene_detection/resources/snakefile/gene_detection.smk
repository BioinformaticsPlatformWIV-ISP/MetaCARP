from pathlib import Path


from metacarp.camel_gene_detection.app.camel import Camel
from metacarp.camel_gene_detection.app.components.genedetection.genedetectionutils import GeneDetectionUtils
from metacarp.camel_gene_detection.app.pipeline.step import Step
from metacarp.camel_gene_detection.app.snakemake.snakemakeutils import SnakemakeUtils
from metacarp.camel_gene_detection.resources.snakefile import gene_detection

camel = Camel.get_instance()

# Include workflows for the different detection methods
include: gene_detection.SNAKEFILE_GENE_DETECTION_BLAST
include: gene_detection.SNAKEFILE_GENE_DETECTION_KMA
include: gene_detection.SNAKEFILE_GENE_DETECTION_SRST2

# Common rules
rule gene_detection_db_manager:
    """
    Retrieves the FASTA file and the metadata from a database folder.
    """
    output:
        FASTA = Path(config['working_dir']) / 'gene_detection' / '{db}' / 'db_manager' / 'fasta.io',
        FASTA_clustered = Path(config['working_dir']) / 'gene_detection' / '{db}' / 'db_manager' / 'fasta-clust.io',
        INFORMS = Path(config['working_dir']) / 'gene_detection' / '{db}' / 'db_manager' / 'informs.io'
    params:
        db_path = lambda wildcards: config['gene_detection'][wildcards.db]['path'],
        running_dir = lambda wildcards: Path(config['working_dir']) / 'gene_detection' / wildcards.db
    run:
        from metacarp.camel_gene_detection.app.io.tooliodirectory import ToolIODirectory
        from metacarp.camel_gene_detection.app.tools.pipelines.genedetection.dbmanager import DBManager
        db_manager = DBManager(camel)
        db_manager.add_input_files({'DIR': [ToolIODirectory(Path(str(params.db_path)))]})
        step = Step(str(rule), db_manager, camel, Path(str(params.running_dir)), wildcards)
        step.run_step()
        SnakemakeUtils.dump_tool_outputs(db_manager, output)

rule gene_detection_get_hits:
    """
    Retrieves the hits based on the detection method species in the configuration.
    """
    input:
        INFORMS_DB = rules.gene_detection_db_manager.output.INFORMS,
        VAL_hits = lambda wildcards: str(Path(config['working_dir']) / str(gene_detection.OUTPUT_GENE_DETECTION_HITS_METHOD).format(db=wildcards.db, method=GeneDetectionUtils.get_detection_method_key(config, wildcards.db))),
        INFORMS_hits = lambda wildcards: str(Path(config['working_dir']) / str(gene_detection.OUTPUT_GENE_DETECTION_INFORMS_METHOD).format(db=wildcards.db, method=GeneDetectionUtils.get_detection_method_key(config, wildcards.db)))
    output:
        VAL_hits = Path(config['working_dir']) / 'gene_detection' / '{db}' / 'hit_selection' / 'hits-standardized.io',
        INFORMS = Path(config['working_dir']) / gene_detection.OUTPUT_GENE_DETECTION_INFORMS
    run:
        import shutil
        shutil.copyfile(str(input.VAL_hits), output.VAL_hits)
        # Add a tag for the database to distinguish commands in the output
        informs = SnakemakeUtils.load_object(Path(str(input.INFORMS_hits)))
        informs['_tag'] = SnakemakeUtils.load_object(Path(str(input.INFORMS_DB)))['title']
        SnakemakeUtils.dump_object(informs, Path(output.INFORMS))

rule gene_detection_map_names:
    """
    Maps the standardized names (seq_X) to the original ones.
    Renames the TSV file based on the sample name and database.
    """
    input:
        INFORMS_db = rules.gene_detection_db_manager.output.INFORMS,
        HITS = rules.gene_detection_get_hits.output.VAL_hits
    output:
        HITS = Path(config['working_dir']) / gene_detection.OUTPUT_GENE_DETECTION_ALL_HITS,
        TSV = Path(config['working_dir']) / 'gene_detection' / '{db}' / 'metadata' / 'tsv.io'
    params:
        dir_working = lambda wildcards: Path(config['working_dir']) / 'gene_detection' / wildcards.db / 'metadata',
        sample_name = config['sample_name'],
        db_config = lambda wildcards: config['gene_detection'][wildcards.db]
    run:
        from metacarp.camel_gene_detection.app.io.tooliofile import ToolIOFile
        from metacarp.camel_gene_detection.app.io.tooliovalue import ToolIOValue
        from metacarp.camel_gene_detection.app.components.filesystemhelper import FileSystemHelper
        informs_db = SnakemakeUtils.load_object(Path(input.INFORMS_db))
        hits = SnakemakeUtils.load_object(Path(input.HITS))

        # Map standardized names to original ones
        hits_updated = []
        for hit in [io.value for io in hits]:
            seq_id = hit.locus
            hit.locus = informs_db['mapping'].get_metadata(seq_id, 'allele')
            hit.accession = informs_db['mapping'].get_metadata(seq_id, 'accession', '-')
            if params.db_config.get('metadata') is not None:
                key = params.db_config['metadata']['key']
                hit.add_metadata(params.db_config['metadata']['name'], informs_db['mapping'].get_metadata(seq_id, key))
            hits_updated.append(hit)
        SnakemakeUtils.dump_object([ToolIOValue(hit) for hit in hits_updated], Path(output.HITS))

        # Save tabular output
        if len(hits_updated) >= 1:
            output_path = Path(str(params.dir_working)) / 'hits-{}-{}.tsv'.format(
                FileSystemHelper.make_valid(params.sample_name), FileSystemHelper.make_valid(informs_db['name']))
            with output_path.open('w') as handle:
                handle.write('\t'.join(hits_updated[0].table_column_names))
                handle.write('\n')
                for hit in hits_updated:
                    handle.write('\t'.join(hit.to_table_row()))
                    handle.write('\n')
            SnakemakeUtils.dump_object([ToolIOFile(output_path)], Path(output.TSV))
        else:
            SnakemakeUtils.dump_object([], Path(output.TSV))

rule gene_detection_get_column_names:
    """
    Retrieves the column names for the gene detection output.
    This method is necessary in case output needs to be generated when no hits are detected.
    """
    output:
        INFORMS_columns = Path(config['working_dir']) / gene_detection.OUTPUT_GENE_DETECTION_COLUMNS
    params:
        detection_method = lambda wildcards: GeneDetectionUtils.get_detection_method_key(config, wildcards.db),
        db_config = lambda wildcards: config['gene_detection'][wildcards.db]
    run:
        from metacarp.camel_gene_detection.app.components.blast.blasthitstatistics import BlastHitStatistics
        from metacarp.camel_gene_detection.app.components.genedetection.genedetectionblasthit import GeneDetectionBlastHit
        from metacarp.camel_gene_detection.app.components.genedetection.genedetectionsrst2hit import GeneDetectionSRST2Hit
        from metacarp.camel_gene_detection.app.components.genedetection.genedetectionkmahit import GeneDetectionKMAHit

        # Create empty hit
        if params.detection_method == 'blast':
            empty_hit = GeneDetectionBlastHit('Locus', None, BlastHitStatistics('subject', 0, '', 'query', 0, 0, '', 0.0, '+'))
        elif params.detection_method == 'srst2':
            empty_hit = GeneDetectionSRST2Hit('DB_cluster', 'Locus', None, 0, '', '', 0.0, 0.0, 0.0)
        elif params.detection_method == 'kma':
            empty_hit = GeneDetectionKMAHit('DB_cluster', 'Locus', None, '', 0, 0, 0.0, 0.0, 0.0)
        else:
            raise ValueError(f"Invalid detection method: {params.detection_method}")

        # Add metadata columns
        if 'metadata' in params.db_config:
            empty_hit.add_metadata(params.db_config['metadata']['name'], '')

        # Save column names
        columns = empty_hit.html_column_names
        SnakemakeUtils.dump_object(columns, Path(output.INFORMS_columns))


rule gene_detection_report:
    """
    Creates HTML reports for the gene detection.
    """
    input:
        VAL_Hits = rules.gene_detection_map_names.output.HITS,
        TSV = rules.gene_detection_map_names.output.TSV,
        INFORMS_db_info = rules.gene_detection_db_manager.output.INFORMS,
        INFORMS_detection = rules.gene_detection_get_hits.output.INFORMS
    output:
        VAL_HTML = Path(config['working_dir']) / gene_detection.OUTPUT_GENE_DETECTION_REPORT
    params:
        running_dir = lambda wildcards: Path(config['working_dir']) / 'gene_detection' / wildcards.db / 'report',
        config_data = lambda wildcards: config['gene_detection'][wildcards.db],
        input_type = config['input_type'],
        detection_method = lambda wildcards: GeneDetectionUtils.get_detection_method_key(config, wildcards.db),
    run:
        from metacarp.camel_gene_detection.app.tools.pipelines.genedetection.htmlreportergenedetection import HtmlReporterGeneDetection

        # Create step
        reporter = HtmlReporterGeneDetection(camel)
        step = Step(str(rule), reporter, camel, Path(str(params.running_dir)), wildcards)

        # Parameters
        if 'force_detection_method' in params.config_data:
            reporter.update_parameters(forced_detection_method = params.config_data['force_detection_method'])
        if params.config_data.get('hidden', False) is True:
            reporter.update_parameters(hidden=True)
        if params.input_type == 'fasta' and params.detection_method in ('kma', 'srst2'):
            reporter.update_parameters(pseudo_reads=True)

        # Optional message
        if 'message' in params.config_data:
            reporter.update_parameters(message=params.config_data['message']['content'])
        if ('message' in params.config_data) and ('category' in params.config_data['message']):
            reporter.update_parameters(message_category=params.config_data['message']['category'])

        # Run tool
        SnakemakeUtils.add_pickle_inputs(reporter, input)
        step.run_step()
        SnakemakeUtils.dump_tool_outputs(reporter, output)

rule gene_detection_create_empty_report:
    """
    Creates an empty HTML report for the gene detection.
    """
    input:
        INFORMS_db_info = rules.gene_detection_db_manager.output.INFORMS
    output:
        VAL_HTML = Path(config['working_dir']) / gene_detection.OUTPUT_GENE_DETECTION_REPORT_EMPTY
    params:
        running_dir = lambda wildcards: Path(config['working_dir']) / 'gene_detection' / wildcards.db / 'report'
    run:
        from metacarp.camel_gene_detection.app.components.html.htmlreportsection import HtmlReportSection
        from metacarp.camel_gene_detection.app.io.tooliovalue import ToolIOValue
        db_info = SnakemakeUtils.load_object(Path(input.INFORMS_db_info))
        section = HtmlReportSection(db_info['title'], 3)
        section.add_paragraph('Analysis disabled')
        SnakemakeUtils.dump_object([ToolIOValue(section)], Path(output.VAL_HTML))

rule gene_detection_dump_summary_info:
    """
    Dumps the summary information from the gene detection in tabular format.
    """
    input:
        INFORMS_hits = Path(config['working_dir']) / 'gene_detection' / '{db}' / 'hit_selection' / 'selected-hits.io'
    output:
        TSV = Path(config['working_dir']) / gene_detection.OUTPUT_GENE_DETECTION_SUMMARY
    run:
        import json
        informs = SnakemakeUtils.load_object(Path(input.INFORMS_hits))
        hit_info = []
        blast_stats = []
        for hit in informs:
            hit_info.append(hit.value.to_table_row())
        with open(output.TSV, 'w') as handle:
            handle.write('hits_{}\t{}'.format(wildcards.db, json.dumps(hit_info)))
            handle.write('\n')
