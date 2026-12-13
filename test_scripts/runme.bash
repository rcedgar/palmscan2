#!/bin/bash -e

# Regression tests. Run from test_scripts/, writes test_output/.
# test_output/ is committed, so the effect of a change shows as a diff.

if [ x$palmscan2 == x ] ; then
	if [ -s ../bin/palmscan2 ] ; then
		palmscan2=../bin/palmscan2
	else
		palmscan2=`which palmscan2`
	fi
fi

mkdir -p ../test_output
cd ../test_output

# Single thread so that output order is deterministic.

# test_data/pdb/ is 39 high-quality RdRp structures, one chain each,
#   from hiqual_rdrp_structures/pdb_final/.
# pdb.files lists them, paths are relative to test_output/.
#   The list file must have extension .files.
# -misses so that a structure which stops being found still has a row.
$palmscan2 \
  -search3d ../test_data/pdb.files \
  -misses \
  -tsv search3d.tsv \
  -pml search3d.pml \
  -threads 1 \
  -log search3d.log

# hiqual_rdrp.fa is the sequences of the same chains, made by
#   palmscan2 -pdb2fa ../test_data/pdb.files -fasta ../test_data/hiqual_rdrp.fa
$palmscan2 \
  -search_pssms ../test_data/hiqual_rdrp.fa \
  -tsv search_pssms.tsv \
  -fev search_pssms.fev \
  -report_pssms search_pssms_report.txt \
  -fasta search_pssms_pp.fa \
  -threads 1 \
  -log search_pssms.log
