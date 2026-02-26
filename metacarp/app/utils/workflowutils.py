from pathlib import Path
import shutil
import pandas as pd
import numpy as np
import pysam
import subprocess

from metacarp.app.command import Command
from metacarp.app.utils.loggingutils import logger

def extract_kraken_info(kraken_report: Path, cutoff_prok_fungi: float, cutoff_euk: float, cutoff_allergens: float, usual_suspects: Path, allergen_file: Path)-> pd.DataFrame:
    """
    - Get a list of taxids from the kraken results according to the cutoffs for prokaryotes/fungi and eukaryotes.
    - get info on unclassified reads
    - get info on presence of allergens
    :param kraken_report: kraken report file
    :param cutoff_prok_fungi: cutoff for prokaryotes and fungi
    :param cutoff_euk: cutoff for eukaryotes
    :param cutoff_allergens: cutoff for allergens
    :param usual_suspects: Path to file with usual suspects to include
    :param allergen_file: Path to file with allergens to screen for
    :return: pandas dataframes with unclassified reads, allergens, and selected taxids
    """
    column_names = ['abundance', 'frags1', 'frags2', 'rank', 'taxid', 'name']
    taxa = pd.read_csv(kraken_report, sep='\t', names= column_names)
    sample = Path(kraken_report).parent.name
    usual = pd.read_csv(usual_suspects, sep='\t')
    usual_taxids = usual.taxid.tolist()
    allergens = pd.read_csv(allergen_file, sep='\t')
    allergens_taxids = allergens.taxid.tolist()
    taxids = {}
    allergens = {}
    unclassified = {}
    for organism in taxa.index:
        # screen for unclassified reads
        if taxa['rank'][organism] == 'U':
            unclassified[sample] = [taxa['abundance'][organism], taxa['frags1'][organism]]
        # screen for allergens
        if taxa['taxid'][organism] in allergens_taxids and taxa['abundance'][organism] >= cutoff_allergens:
                allergens[taxa['name'][organism]] = [taxa['abundance'][organism], taxa['frags1'][organism]]
        #screen for taxa above provided cutoffs
        if taxa['rank'][organism] == 'D' and taxa['name'][organism].strip() == 'Bacteria':
            group = 'Bacteria'
        elif taxa['rank'][organism] == 'K' and taxa['name'][organism].strip() == 'Metazoa':
            group = 'Animals'
        elif taxa['rank'][organism] == 'K' and taxa['name'][organism].strip() == 'Viridiplantae':
            group = 'Plants'
        elif taxa['rank'][organism] == 'K' and taxa['name'][organism].strip() == 'Fungi':
            group = 'Fungi'
        elif taxa['rank'][organism] == 'D' and taxa['name'][organism].strip() == 'Viruses':  # exclude viruses from further analysis
            group = 'Viruses'
        if taxa['rank'][organism] == 'S' and taxa['abundance'][organism] >= cutoff_prok_fungi:
            if group in ['Bacteria', 'Fungi'] and ' sp. ' not in taxa['name'][organism]:  # exclude species without a species level classification
                taxids[taxa['name'][organism].strip()]= [taxa['taxid'][organism], group, taxa['abundance'][organism]]
            if group in ['Animals', 'Plants'] and taxa['abundance'][organism] >= cutoff_euk:
                taxids[taxa['name'][organism].strip()]= [taxa['taxid'][organism], group, taxa['abundance'][organism]]
        elif taxa['rank'][organism] == 'S' and taxa['taxid'][organism] in usual_taxids: # if species is in the usual suspect list, add it regardless of the abundance
            taxids[taxa['name'][organism].strip()] = [taxa['taxid'][organism], group, taxa['abundance'][organism]]
    unclassified = pd.DataFrame.from_dict(unclassified, orient='index', columns=['abundance', 'reads'])
    allergens = pd.DataFrame.from_dict(allergens, orient='index', columns=['abundance', 'reads'])
    allergens['species'] = allergens.index
    taxids = pd.DataFrame.from_dict(taxids, orient='index', columns=['taxid', 'group', 'abundance'])
    taxids['species'] = taxids.index
    #now add the remaining usual suspects to the table
    usual['abundance'] = np.nan
    missing_usual = usual[~usual.taxid.isin(taxids.taxid)]
    all_taxids = pd.concat([taxids, missing_usual])
    return all_taxids, allergens, unclassified

def get_taxids(all_taxids: Path) -> set:
    """
    Get list of taxids
    :param all_taxids: species detected above cutoff with kraken2 + usual suspects
    :return: list of unique taxids
    """
    taxids = pd.read_csv(all_taxids, sep='\t')
    return taxids.taxid.astype(str).tolist()

def download_genomes(all_taxids: Path, dir_intermediary: Path, dir_genomes: Path) -> None:
    """
    Download reference genomes for a list of taxids
    :param all_taxids: species detected above cutoff with kraken2 + usual suspects
    :param dir_intermediary: directory for intermediary download files
    :param dir_genomes: directory to collect downloaded genomes
    :return: None
    """
    taxids = get_taxids(all_taxids)
    for taxid in taxids:
        logger.info(f'Getting genome for {taxid}')
        outdir = Path(dir_intermediary / taxid).mkdir(parents=True, exist_ok=True)
        outfile = Path(dir_intermediary / taxid / 'dataset.zip').as_posix()
        try:
            subprocess.run(
                ['datasets', 'download', 'genome', 'taxon', taxid,
                    '--reference',
                    '--filename', outfile], capture_output=True, check=True)

            command = Command(' '.join([
                'unzip',
                '-qq',
                f'-o {dir_intermediary.absolute()}/{taxid}/dataset.zip',
                f'-d {dir_intermediary.absolute()}/{taxid}'
                ]))
            command.run(dir_intermediary.parent)

            # sort in reverse order so refseq (GCF..) will be used if available, otherwise genbank (GCA..)
            command = Command(' '.join([
                f'ref=$(find {dir_intermediary.absolute()}/{taxid}/ncbi_dataset/data/GC*/*.fna | sort -r | head -n 1)',
                '&&',
                f'cp $ref {dir_genomes.absolute()}/{taxid}.fna'
            ]))
            command.run(dir_genomes.parent)

        except subprocess.CalledProcessError as e:
            logger.info(f'Error occurred: {e}.')
            #logger.info(f'Error output: {e.stderr}.')
            logger.info(f'Warning: genome download failed for {taxid}.')

        shutil.rmtree(dir_intermediary.absolute())

def make_bed_files(all_taxids: Path, dir_genome: Path) -> None:
    """
    Make bed files for reference genomes
    :param all_taxids: species detected above cutoff with kraken2 + usual suspects
    :param dir_genome: directory with downloaded genomes
    :return: None
    """
    taxids = get_taxids(all_taxids)
    for taxid in taxids:
        try:
            ref_genome = pysam.FastaFile(str(list(dir_genome.glob(taxid + '*.fna'))[0]))
        except:
            print('Warning: skipping taxid ' + str(taxid), flush=True)
            continue
        region_names = []
        region_lens = []
        for seq_name in ref_genome.references:
            region_names.append(seq_name)
            region_lens.append(ref_genome.get_reference_length(seq_name))

        bed_file = str(dir_genome) + '/' + taxid + '.bed'
        with open(bed_file, 'w') as file:
            for region_name, region_len in zip(region_names, region_lens):
                line = f"{region_name}\t0\t{region_len}\n"
                file.write(line)

def split_bam(all_taxids: Path, bam: Path, reads_basename: Path, dir_genomes: Path) -> None:
    """
    Split alignment to concatenated reference into separate bam files per taxid
    :param all_taxids: species detected above cutoff with kraken2 + usual suspects
    :param bam: bam file with alignments to all reference genomes
    :param reads_basename: directory to save split bam files
    :param dir_genomes: directory with downloaded genomes
    :return: None
    """
    taxids = get_taxids(all_taxids)
    bamfile = pysam.AlignmentFile(bam, 'rb')
    genome_region_dict = {}
    genome_bamfiles = {}
    for taxid in taxids:
        region_names = []
        region_file = str(dir_genomes) + '/' + taxid + '.bed'
        # create dict with reference genomes and their respective regions
        try:
            with open(region_file, 'r') as file:
                for line in file:
                    columns = line.strip().split()
                    region_names.append(columns[0])
        except:
            print("Warning: Skipped {0} because file was missing".format(taxid), flush=True)
            continue
        genome_region_dict[taxid] = region_names

        # create a bam file for this genome, the header has to be identical to the original bam file for the splitting to work
        bamfile_name = str(reads_basename) + f'/{taxid}.bam'
        genome_bamfiles[taxid] = pysam.AlignmentFile(bamfile_name, 'wb', template=bamfile)

    # put mapped reads in separate bam files per reference genome
    for read in bamfile:
        if not read.is_unmapped:
            reference = read.reference_name
            for taxid in genome_region_dict.keys():
                if reference in genome_region_dict[taxid]:
                    genome_bamfiles[taxid].write(read)

def sort_index_stats(taxid: str, reads_basename: Path, tmp_dir: Path, dir_genomes: Path) -> set:
    """
    Calculate alignment metrics (depth and breadth of coverage and number of mapped reads) for a given taxid
    :param taxid: taxid to calculate alignment metrics for
    :param reads_basename: directory with split bam files
    :param dir_genomes: directory with downloaded genomes
    :return: tuple of (depth of coverage, breadth of coverage, number of mapped reads)
    """
    refgen_bam = str(list(reads_basename.glob(taxid + '.bam'))[0])
    # sort bam file
    command = Command(' '.join([
        'samtools sort',
        refgen_bam,
        '-T', f'{tmp_dir}',
        '>',
        f'{reads_basename}/{taxid}.sorted.bam',
    ]))
    command.run(tmp_dir)

    # calculate the amount of mapped reads
    command = Command(' '.join([
        'samtools view',
        '-F 0x4',
        f'{reads_basename}/{taxid}.sorted.bam',
        '| cut -f1',
        '| sort',
        '| uniq',
        '| wc -l',
    ]))
    command.run(tmp_dir)
    reads = int(command.stdout)

    # calculate depth and breadth of coverage if there are at least 50 mapped reads:
    if reads > 4:
        depthfile = taxid + '_depth.tsv'
        command = Command(' '.join([
            'samtools depth',
            '-aa',
            '-b', f'{dir_genomes}/{taxid}.bed',
            f'{reads_basename}/{taxid}.sorted.bam',
            '>',
            f'{reads_basename}/{depthfile}'
        ]))
        command.run(tmp_dir)

        data_depth = pd.read_table(Path(reads_basename / depthfile), names=['chr', 'pos', 'depth'])
        depth = data_depth['depth'].mean() if not data_depth.empty else 0.0
        breadth = (100 * (sum(data_depth['depth'] > 0) / len(data_depth))) if sum(data_depth['depth'] > 0) != 0 else 0.0
    else:
        depth = 0.0
        breadth = 0.0

    return depth, breadth, reads
def sanitize_input_name(name: str, extension: str) -> str:
    """
    Sanitizes the input file name.
    :param name: Name
    :param extension: Expected file extension (e.g., 'bam' or 'fasta')
    :return: None
    """
    invalid_chars = '/!@#$\\'

    # Replace spaces by dashes
    name = name.replace(' ','_')

    # Avoid double dot before the extension
    if name.endswith('.'):
        name = name[:-1]

    # Add extension
    if not name.endswith(f'.{extension}'):
        return f'{name}.{extension}'

    # Return sample name without invalid characters
    return ''.join(c for c in name if c not in invalid_chars)