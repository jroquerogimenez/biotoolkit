#!/bin/bash


aws s3api list-objects-v2 --bucket czb-tabula-muris-senis --prefix Bulk/190214_A00111_0269_AHH3J3DSXX__190214_A00111_0270_BHHMFWDSXX/fastqs/ \
    --query 'Contents[?contains(Key, `R1_001.fastq.gz`)].Key' --output text \
| tr '\t' '\n' \
| sed 's|^|s3://czb-tabula-muris-senis/|' \
| xargs -I {} -P 32 sh -c 'aws s3 cp "{}" /data/fastq/'