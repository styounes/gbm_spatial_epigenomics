#!/bin/bash

export PATH=$HOME/meme/bin:$HOME/meme/libexec/meme-5.5.7:$PATH
export datadir=/media/styounes/SData/MEGA/spatial_gbm/motif_enrichment
export fastadir=/media/styounes/WData/Bioinformatics/reference/hg38

cd $datadir

bed2fasta -s -both -o sox10.genehancer.bed.fa sox10.genehancer.bed $fastadir/hg38.fa
fimo --oc ./sox10_fimoresults --verbosity 2 --bgfile --nrdb-- --thresh 1.0E-4 sox10_motifs.meme sox10.genehancer.bed.fa

bed2fasta -s -both -o vegfa.genehancer.bed.fa vegfa.genehancer.bed $fastadir/hg38.fa
fimo --oc ./vegfa_fimoresults --verbosity 2 --bgfile --nrdb-- --thresh 1.0E-4 vegfa_motifs.meme vegfa.genehancer.bed.fa

bed2fasta -s -both -o clu.genehancer.bed.fa clu.genehancer.bed $fastadir/hg38.fa
fimo --oc ./fos_clu_fimoresults --verbosity 2 --bgfile --nrdb-- --thresh 1.0E-4 fos_motif.meme clu.genehancer.bed.fa

bed2fasta -s -both -o fos.genehancer.bed.fa fos.genehancer.bed $fastadir/hg38.fa
fimo --oc ./ascl1_olig1_fos_fimoresults --verbosity 2 --bgfile --nrdb-- --thresh 1.0E-4 ascl1_olig1_motifs.meme fos.genehancer.bed.fa

bed2fasta -s -both -o ascl1.genehancer.bed.fa ascl1.genehancer.bed $fastadir/hg38.fa
fimo --oc ./fos_ascl1_fimoresults --verbosity 2 --bgfile --nrdb-- --thresh 1.0E-4 fos_motif.meme ascl1.genehancer.bed.fa