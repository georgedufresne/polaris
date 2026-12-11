#!/bin/bash
# usage: arx.sh '<search_query>' <max> <outname>   (writes dl/m15/arxiv_api/<outname>.xml, prints id|date|title)
CA=/dartfs-hpc/scratch/f007058/envs/fidanka-env/lib/python3.9/site-packages/certifi/cacert.pem
D=/dartfs-hpc/scratch/f007058/scmd_tb/ying8_W14v7/lit_boxes/dl/m15/arxiv_api
curl -s -m 60 --cacert $CA "https://export.arxiv.org/api/query?search_query=$1&max_results=${2:-20}&sortBy=submittedDate" -o $D/$3.xml
/dartfs-hpc/scratch/f007058/envs/fidanka-env/bin/python -I -c "
import sys,re
t=open(sys.argv[1]).read()
for e in t.split('<entry>')[1:]:
    i=re.search(r'<id>(.*?)</id>',e).group(1).split('/abs/')[-1]
    ti=' '.join(re.search(r'<title>(.*?)</title>',e,re.S).group(1).split())
    p=re.search(r'<published>(.*?)</published>',e).group(1)[:10]
    print(i,p,ti[:150])
" $D/$3.xml
