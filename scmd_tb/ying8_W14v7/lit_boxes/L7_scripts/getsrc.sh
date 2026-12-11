#!/bin/bash
# usage: getsrc.sh <arxiv_id> <dirname>  -> dl/m15/<dirname>/src.bin, extracted into x/
CA=/dartfs-hpc/scratch/f007058/envs/fidanka-env/lib/python3.9/site-packages/certifi/cacert.pem
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/dl/m15/$2
mkdir -p $D/x && cd $D && curl -s -L -m 120 --cacert $CA -o src.bin "https://arxiv.org/e-print/$1"
t=$(file -b src.bin)
case "$t" in
 *gzip*) (cd x && (tar xzf ../src.bin 2>/dev/null || (zcat ../src.bin > main.tex))) ;;
 *tar*) (cd x && tar xf ../src.bin) ;;
 *PDF*) mv src.bin paper.pdf; pdftotext -layout paper.pdf paper.txt ;;
 *) cp src.bin x/main.tex ;;
esac
echo "$1 -> $D: $t"; ls x | head -30
