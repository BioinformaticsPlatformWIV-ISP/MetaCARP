import logging
import shutil
from importlib.resources import files
from pathlib import Path
import pandas as pd

from metacarp.camel_gene_detection.scripts.genedetection.maingenedetection import MainGeneDetection

rule summary:
    """
    Make summary report
    """
    input:
        HTML = lambda wildcards: expand(Path(config['output']['dir']) / '{sample}' / 'report-{sample}.html', sample=config['input'].keys()),
    output:
        TSV = Path(config['output']['tsv'])
    run:
        all_detected_genes =[]
        for html_file in[Path(x) for x in input.HTML]:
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
        pd.DataFrame(all_detected_genes).to_csv(output.TSV,sep='\t',index=False)

if lambda wildcards: str(config['input'][wildcards.sample]['tech']) == 'ilmn':
    rule filter_short_reads:
        """
        Filters reads using fastp
        """
        input:
            FQ_1P=lambda wildcards: str(config['input'][wildcards.sample]['fq_fw']),
            FQ_2P=lambda wildcards: str(config['input'][wildcards.sample]['fq_rv'])
        output:
            FQ_1P=Path(config['output']['dir_working']) / '{sample}' / 'trim' / '{sample}_trimmed_1.fastq.gz',
            FQ_2P=Path(config['output']['dir_working']) / '{sample}' / 'trim' / '{sample}_trimmed_2.fastq.gz',
            FQ_U= Path(config['output']['dir_working']) / '{sample}' / 'trim' / '{sample}_trimmed_U.fastq.gz',
        params:
            min_len=50,
            dir_reports = lambda wildcards: Path(config['output']['dir_working']) / wildcards.sample / 'trim'
        threads: config['threads']
        shell:
            """
            fastp -r {params.dir_reports} --in1 {input.FQ_1P} --in2 {input.FQ_2P} --out1 {output.FQ_1P} --out2 {output.FQ_2P} \
             --unpaired1 {output.FQ_U} --unpaired2 {output.FQ_U} -l {params.min_len} --thread {threads} \
              --cut_front --cut_front_window_size 1 --cut_front_mean_quality 10 --cut_tail --cut_tail_window_size 1 \
               --cut_tail_mean_quality 10 --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20
            """

    rule run_gmm_workflow_paired:
        """
        Runs the gmm detection workflow on a single Illumina paired-end sample.
        """
        input:
            FQ_1P=Path(config['output']['dir_working']) / '{sample}' / 'trim' / '{sample}_trimmed_1.fastq.gz',
            FQ_2P=Path(config['output']['dir_working']) / '{sample}' / 'trim' / '{sample}_trimmed_2.fastq.gz',
        output:
            HTML= Path(config['output']['dir']) / '{sample}' / 'report-{sample}.html'
        params:
            DB=config['db'],
            dir_working=lambda wildcards: Path(config['output']['dir_working']) / wildcards.sample,
            dir_output=lambda wildcards: Path(config['output']['dir']) / wildcards.sample,
            min_identity=config['filters']['min_identity'],
            min_coverage= config['filters']['min_coverage'],
        threads: config['threads']
        run:
            # Run gene detection workflow
            args = [ '--database-dir', params.DB,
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


if lambda wildcards: str(config['input'][wildcards.sample]['tech']) == 'ont':
    rule filter_long_reads:
        """
        Filters reads using nanofilt
        """
        input:
            FQ = lambda wildcards: str(config['input'][wildcards.sample]['fq'])
        output:
            FQ= Path(config['output']['dir_working']) / '{sample}' / 'trim' / '{sample}_trimmed.fastq.gz',
        params:
            q = 10,
        threads: config['threads']
        shell:
            """
            gunzip -c {input.FQ} | NanoFilt -q {params.q} | pigz -p {threads} > {output.FQ}
            """

    rule run_gmm_workflow_single:
        """
        Runs the gmm detection workflow on a single-end (ont) sample.
        """
        input:
            FQ= Path(config['output']['dir_working']) / '{sample}' / 'trim' / '{sample}_trimmed.fastq.gz',
        output:
            HTML= Path(config['output']['dir']) / '{sample}' / 'report-{sample}.html'
        params:
            DB=config['db'],
            dir_working=lambda wildcards: Path(config['output']['dir_working']) / wildcards.sample,
            dir_output=lambda wildcards: Path(config['output']['dir']) / wildcards.sample,
            min_identity=config['filters']['min_identity'],
            min_coverage=config['filters']['min_coverage'],
        run:
            # Run gene detection workflow
            args = ['--database-dir', params.DB,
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