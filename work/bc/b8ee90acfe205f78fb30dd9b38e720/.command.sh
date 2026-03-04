#!/bin/bash -ue
samtools faidx hs37d5.fa
gatk CreateSequenceDictionary \
    -R hs37d5.fa \
    -O hs37d5.dict
