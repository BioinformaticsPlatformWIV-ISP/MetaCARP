#! /bin/bash
#module load metacarp_env;
#. /usr/local/bin/lmod/metacarp/0.0.1/venv/bin/activate
. /home/jodaes/metacarp_env/bin/activate
#export PYTHONPATH=/usr/local/bin/lmod/metacarp/0.0.1
export PYTHONPATH=/home/jodaes/PycharmProjects/MetaCARP
ml fastp/0.23.4 samtools/1.17 minimap2/2.26 ncbi-datasets/16.40.1
python /home/jodaes/PycharmProjects/MetaCARP/metacarp/galaxy.py "$@"
#python /usr/local/bin/lmod/metacarp/0.0.1/metacarp/galaxy.py "$@"

