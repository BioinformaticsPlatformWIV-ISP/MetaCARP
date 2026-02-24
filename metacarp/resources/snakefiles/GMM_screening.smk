from pathlib import Path
import pandas as pd

from metacarp.camel_gene_detection.scripts.genedetection.maingenedetection import MainGeneDetection

samples_ilmn = [ sample for sample, meta in config['input'].items() if str(meta.get('tech')) == 'ilmn' ]
samples_ont = [sample for sample, meta in config['input'].items() if str(meta.get('tech')) == 'ont' ]
working_dir = Path(config['output']['dir_working'])

rule summary:
    """
    Make summary report
    """
    input:
        HTML_ILMN = expand(Path(config['output']['dir']) / '{ilmn}' / 'report-{ilmn}.html', ilmn=samples_ilmn),
        HTML_ONT = expand(Path(config['output']['dir']) / '{ont}' / 'report-{ont}.html', ont=samples_ont),
    output:
        TSV = Path(config['output']['tsv'])
    run:
        all_detected_genes =[]
        for html_file in[Path(x) for x in input.HTML_ILMN]:
            sample_name = html_file.parent.name
            try:
                tsv_genes = next(html_file.parent.glob('**/hits-*.tsv'))
            except StopIteration:
                print(f'No genes detected in sample: {sample_name}')
                continue
            # Parse output for a single sample
            data_genes = pd.read_table(tsv_genes)
            for row in data_genes.to_dict('records'):
                all_detected_genes.append({'sample': sample_name, **row})

        for html_file in[Path(x) for x in input.HTML_ONT]:
            sample_name = html_file.parent.name
            try:
                tsv_genes = next(html_file.parent.glob('**/hits-*.tsv'))
            except StopIteration:
                print(f'No genes detected in sample: {sample_name}')
                continue
            # Parse output for a single sample
            data_genes = pd.read_table(tsv_genes)
            for row in data_genes.to_dict('records'):
                all_detected_genes.append({'sample': sample_name, **row})
        # Save combined output
        pd.DataFrame(all_detected_genes).to_csv(output.TSV, sep='\t', index=False)

rule filter_short_reads:
    """
    Filters reads using fastp
    """
    input:
        FQ_1P = lambda wildcards: str(config['input'][wildcards.ilmn]['fq_fw']),
        FQ_2P = lambda wildcards: str(config['input'][wildcards.ilmn]['fq_rv'])
    output:
        FQ_1P = temp(working_dir / 'trim' / 'ilmn' / '{ilmn}' / '{ilmn}_trimmed_1.fastq.gz'),
        FQ_2P = temp(working_dir / 'trim' / 'ilmn' /'{ilmn}' / '{ilmn}_trimmed_2.fastq.gz'),
        FQ_U = temp(working_dir / 'trim' / 'ilmn' / '{ilmn}' / '{ilmn}_trimmed_U.fastq.gz')
    params:
        min_len = 50
    threads: 8
    shell:
        """
        fastp \
            --in1 {input.FQ_1P} \
            --in2 {input.FQ_2P} \
            --out1 {output.FQ_1P} \
            --out2 {output.FQ_2P} \
            --unpaired1 {output.FQ_U} \
            --unpaired2 {output.FQ_U} \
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

rule filter_long_reads:
    """
    Filters reads using NanoFilt
    """
    input:
        FQ = lambda wildcards: str(config['input'][wildcards.ont]['fq'])
    output:
        FQ = temp(working_dir / 'trim' / 'ont' / '{ont}' / '{ont}_trimmed.fastq.gz')
    params:
        q = 10
    threads: 8
    shell:
        """
        gunzip -c {input.FQ} |
            NanoFilt -q {params.q} |
            pigz -p {threads} \
            > {output.FQ}
        """

rule index_db:
    """
    Copy db files to working directory and generate kma index
    """
    input:
        DB = config['db'],
    output:
        DB = temp(working_dir / 'db' / 'db_metadata.txt')
    params:
        db_dir_in = Path(config['db']).parent,
        db_dir_out = working_dir / 'db',
        basename = Path(config['db']).stem
    threads: 2
    shell:
        """
        cp -r {params.db_dir_in}/* {params.db_dir_out}
        mkdir -p {params.db_dir_out}/kma
        kma index -i {input.DB} -o {params.db_dir_out}/kma/{params.basename}
        """

rule run_gmm_workflow_paired:
    """
    Runs the gmm detection workflow on a single Illumina paired-end sample
    """
    input:
        FQ_1P = working_dir / 'trim' / 'ilmn' / '{ilmn}' / '{ilmn}_trimmed_1.fastq.gz',
        FQ_2P = working_dir / 'trim' / 'ilmn' / '{ilmn}' / '{ilmn}_trimmed_2.fastq.gz',
        DB = working_dir / 'db' / 'db_metadata.txt'
    output:
        HTML = Path(config['output']['dir']) / '{ilmn}' / 'report-{ilmn}.html'
    params:
        DB = working_dir / 'db',
        dir_working = lambda wildcards: working_dir / 'gmm_detection' / 'ilmn' / wildcards.ilmn,
        dir_output = lambda wildcards: Path(config['output']['dir']) / wildcards.ilmn,
        min_identity = config['filters']['min_identity'],
        min_coverage = config['filters']['min_coverage']
    threads: 8
    run:
        # Run gene detection workflow
        args = [ '--database-dir', str(params.DB),
                '--fastq-pe', input.FQ_1P, input.FQ_2P,
                '--working-dir', str(params.dir_working),
                '--output-dir', str(params.dir_output),
                '--output-html', output.HTML,
                '--detection-method', 'kma',
                '--kma-min-percent-identity', str(params.min_identity),
                '--kma-min-percent-coverage', str(params.min_coverage)
                ]
        main = MainGeneDetection(args)
        main.run()

rule run_gmm_workflow_single:
    """
    Runs the gmm detection workflow on a single-end (ont) sample.
    """
    input:
        FQ = working_dir / 'trim' / 'ont' / '{ont}' / '{ont}_trimmed.fastq.gz',
        DB = working_dir / 'db' / 'db_metadata.txt'
    output:
        HTML = Path(config['output']['dir']) / '{ont}' / 'report-{ont}.html'
    params:
        DB = working_dir / 'db',
        dir_working = lambda wildcards: working_dir / 'gmm_detection' / 'ont' / wildcards.ont,
        dir_output = lambda wildcards: Path(config['output']['dir']) / wildcards.ont,
        min_identity = config['filters']['min_identity'],
        min_coverage = config['filters']['min_coverage']
    threads: 8
    run:
        # Run gene detection workflow
        args = ['--database-dir', str(params.DB),
                '--fastq-se', input.FQ,
                '--working-dir', str(params.dir_working),
                '--output-dir', str(params.dir_output),
                '--output-html', output.HTML,
                '--detection-method', 'kma',
                '--input-type', 'ont',
                '--kma-min-percent-identity', str(params.min_identity),
                '--kma-min-percent-coverage', str(params.min_coverage)
                ]
        main = MainGeneDetection(args)
        main.run()