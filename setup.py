from pathlib import Path

from setuptools import setup, find_packages

from metacarp.version import __version__

with open(Path(__file__).parent / 'README.md', encoding='utf-8') as handle:
    long_description = handle.read()

setup(
    name='METACARP',
    version=__version__,
    description = 'Workflow to screen shotgun metagenomic samples for the presence of biological impurities.',
    long_description=long_description,
    long_description_content_type="text/markdown",
    url='https://github.com/BioinformaticsPlatformWIV-ISP/METACARP', #this does not exist (yet)
    license='GPL',
    author="Jolien D'aes",
    author_email = 'bioit@sciensano.be',
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: GNU General Public License v3 or later (GPLv3+)",
        "Programming Language :: Python :: 3",
            ],
    keywords='nanopore illumina metagenomics food contamination',
    packages=find_packages() + ['metacarp.resources'],
    python_requires='>=3',
    install_requires=[
        'PuLP==2.7.0',
        'PyYAML>=6.0',
        'beautifulsoup4>=4.11.1',
        'biopython',
        'numpy>=1.26.4',
        'pandas>=2.1.0',
        'pysam==0.23.3',
        'nanofilt==2.8.0',
        'snakemake==7.18.2',
        'yattag>=1.14.0',
    ],
    package_data={
        'metacarp': [
            'resources/citations/*.json',
            'resources/allergens.tsv',
            'resources/usual_suspects.tsv',
            'resources/confidence_cutoffs.json',
            'resources/main_workflow.smk',
            'resources/style.css',
        ]},
    entry_points={
        'console_scripts': [
            'METACARP=metacarp.run_metacarp:main',
            'METACARP_galaxy=metacarp.galaxy:main',
        ],
    }

)
