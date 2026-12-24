#!/bin/bash
# Zone peaks of more UWO/NIST generic low buildings (validation.md section 6).
#
#     tools/uwo_buildings.sh WORKDIR
#
# For each open-country data set below: download it from NIST (1.2-1.9 GB
# each), extract its HDF4 files, run tools/uwo_peaks.py and
# tools/uwo_peaks_asce.py into WORKDIR/<set>.csv and <set>_asce.csv, and delete
# the data. A set whose CSVs exist is skipped. About 20 minutes a set.
set -e
B=https://s3.amazonaws.com/nist-el/resilience_multihazards/winddata
T=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1" && cd "$1"
for p in ss20-test5/ou1/ou1 ss20-test5/ox1/ox1 ss20-test3/ii1/ii1 ss20-test3/ik1/ik1 \
         ss20-test3/im1/im1 ss20-test4/jn1/jn1 ss20-test4/jp1/jp1; do
  n=$(basename $p)
  [ -s $n.csv ] && [ -s ${n}_asce.csv ] && continue
  echo "== $n $(date +%T)"
  curl -s -f -o $n.zip $B/$p.zip
  rm -rf $n && mkdir $n
  (cd $n && unzip -q ../$n.zip && for z in $(find . -name '*.zip'); do unzip -q -o $z; done)
  rm -f $n.zip $n.csv ${n}_asce.csv
  hdfs=$(find $n -iname '*.hdf' | sort)
  echo "$(echo $hdfs | wc -w) HDF files"
  python3 "$T/uwo_peaks.py" $n.csv $hdfs > /dev/null
  python3 "$T/uwo_peaks_asce.py" ${n}_asce.csv $hdfs > /dev/null
  rm -rf $n
done
echo done
