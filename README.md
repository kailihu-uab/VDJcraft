# VDJcraft

A V(D)J recombination detection for long-read transcriptome data.

Author: Kaili Hu

Email: klhu0502@uab.edu

Draft date: Dec. 2nd, 2025

## Quick Start
```
# quick using VDJcraft with fastq
./VDJcraft -I input.fastq -ref genome.fa -o output_folder -f output

# VDJcraft discovery with custom parameter
./VDJcraft -I input.fastq -ref T2T.fa -t -p 95 -d 70 -o output_folder -f output

# VDJcraft discovery of potential novel events
./VDJcraft -I test.fastq -n -ref GRCh38.p14.genome.fa -o output_folder -f output

# VDJcraft discovery with other references
./VDJcraft -I test.fastq -hs37 -ref GRCh37.genome.fa -o output_folder -f output
```
## Paper to cite
```
Hu,Kaili,et al.(2026) "Comprehensive characterization of V(D)J recombination from long-read transcriptomic data with VDJcraft".MSID#: BIORXIV/2026/715879.doi: https://doi.org/10.64898/2026.04.01.715879
```

## Description

VDJcraft is a tool for VDJC identification with long-read transcriptome sequencing data. The input should be sequencing reads file: fastq or fa (PacBio Iso-Seq, Nanopore, or mixed platform). The output is a list of confident VDJC gene list and their CDR nt sequences and amino acid sequences. By default, VDJcraft uses Human GRCh38 and IMGT VDJC database.

When using custom reference, make sure the chromosome name in BAM, and reference_genome.fa are identical. By default, VDJcraft use GRCh38 as reference, please download latest human reference from GENCODE.<br />

This program was tested on a x86_64 Linux system with a 128GB physical memory.


## Depencency

Dependencies for VDJcraft:

* python3 (tested with version 3.8.16)
* minimap2  (tested with version 2.26)
* samtools  (tested with version 1.17)
* blastn (tested with version 2.14.0+)


## Installation

```
git clone https://github.com/kailihu-uab/VDJcraft.git
```

Install conda:
To simplify the environment setup process, Anaconda3 (https://www.anaconda.com/) or Miniconda(https://repo.anaconda.com/miniconda/) is recommended.

After conda installed or loaded, run commands as below to load dependencies:
```
conda create --name vdjcraft python=3 -y
conda activate vdjcraft
conda install -c conda-forge -c bioconda samtools blast biopython pandas -y
conda install -c bioconda minimap2 
```

After installing dependencies, run commands as below:
```
cd VDJcraft/
chmod +x VDJcraft
./VDJcraft -h
```

Then,please also add this directory to your PATH (optional):
```
export PATH=$PWD/VDJcraft/:$PATH
```


A test dataset is available to verify successful installation(GRCh38 reference fasta need to be downloadeded from GENCODE):
```
./VDJcraft -I test.fastq -ref GRCh38.p14.genome.fa -o test_output -f vdjcraft_test
```
Output should be identical to vdjcraft_report.csv in the testdata folder, with 16 identification.
(The VDJC identification on test dataset should finish within several minutes with 1 CPUs and 1GB memory.)

## General usage


```
VDJcraft [-h] -I <input.fastq>

V(D)J recombination caller for long-read sequencing data

optional arguments:
    -h, --help            show this help message and exit
    -I, --fastq           Input fastq.
    -b, --bam             Input bam alignment file
    -ref, --ref           Enter your human reference genome.
    -R, --database        Database
    -o, --outs            Set output folder.
    -f, --outfile         Output result file.
    -ont, --ontfq         Enter your input ONT file.
    -t, --t2t             If using T2T as human refence genome, has to use this which corresponds to T2T BED file.
    -hs37, --hs37         If using GRCh37 as human refence genome, has to use this which corresponds to hg37 BED file.
    -M, --Mm              If using GRCm39 as mouse refence genome, has to use this which corresponds to GRCm39 BED file.
    -p, --VJIdent         Enter preferred identifation percentage for VJC genes, default = 90.
    -d, --DIdent          Enter preferred identifation percentage for D genes, default = 80.
    -s, --score           Enter preferred matching score, default = 300.
    -n, --shm             SHM analysis.
    -g, --germline        enter GERMLINE input (default IMGT).
    -r, --corr            Enter to process error correction module.
    -L, --lineage         subclone calling and lineage tree per clonotype
    --min-step-mutations  MIN_STEP_MUTATIONS(-L: new mutations a subclonotype must add over its parent, otherwise it merges into the parent (default 1))
    --min-mut-reads       MIN_MUT_READS (-L: reads that must carry a mutation before it can define a subclonotype (default 2))
    --min-node-reads      MIN_NODE_READS (-L: reads a subclonotype needs to exist (default 2))
```

## Use cases
VDJcraft requires an input of sequencing reads (Fasta or Fastq format) or bam file:

VDJcraft can be applied with built-in Human reference genome (hg38) and annotation (Ensembl v104):
```
./VDJcraft -I test.fastq  -ref human_refence.fa(eg.GRCh38.p14.genome.fa) -o output_folder -f output
```
Or with custom reference genome and filteration cutoff for VJC and D genes:
```
./VDJcraft -I test.fastq -t -p 95 -d 85 -ref T2T.fa -o output_folder -f output
```

VDJcraft can be applied with ONT fastq or fasta file with parameter '-ont':
```
./VDJcraft -ont ONT.fastq  -ref human_refence.fa -o output_folder -f output
```

VDJcraft can be applied with error correction (-e) and somatic hypermutation (-e -n):
```
./VDJcraft -I test.fastq -e -n -o output_folder -f output
```

### Options of VDJcraft
#### 1. -e, error correction
Error correction is an optional module to perform. You can use '-e' to apply the module to address potential sequencing errors.
```
./VDJcraft -I test.fastq -e -ref GRCh37.genome.fa -o output_folder -f output
```

#### 2. -n, generating events caused by somatic hypermutation(SHM).
Error correction (-e) is required if user apply SHM analysis. IMGT database is the default germline database (you can use '-g' to specify your own germline database):
```
./VDJcraft -I test.fastq -e -n -ref GRCh38.p14.genome.fa -o output_folder -f output
```

#### 3. -ref, reference genome
Input reference genome allows VDJcraft to align transcript sequences and refine VDJC positions of candidate reads extraction. Make sure to provide the corresponding parameter with same reference file used for read alignment.Default
lt is GRCh38, custom reference can be: -t, T2T ref; -hg37, GRCh37; -M, GRCm39.
This option adjusts different referenct corresponding VDJC position bed files. By default, GRCh38 is applied, custom reference can be: -t, T2T ref; -hg37, GRCh37; -M, GRCm39

```
./VDJcraft -I test.fastq -hs37 -ref GRCh37.genome.fa -o output_folder -f output
```

#### 4. --R, IMGT database
Input IMGT database can be generated by users for second path of local realignment. Users are welcome to generate IMGT database fasta file to be blastn database. Make sure to index the custom self_generate_IMGT.fa by 'makeblastdb -in self_generate_IMGT.fa -dbtype nucl -out self_generate_IMGT'.
By default, VDJcraft using latest version updated in 2025 on IMGT is provided.
```
./VDJcraft -I test.fastq -R self_generate_IMGT.fa -ref GRCh38.p14.genome.fa -o output_folder -f output
```

#### 5. -n, lineage tree construction.
BCR lineage tree based on V gene mutation pattern is available to perform. IMGT database is the default germline database (you can use '-g' to specify your own germline database). You need to use '-e -n -L' to perform lineage analysis. Tables will be generated. You need to use R package to visualize the tree:
Optional parameter: 
--min-step-mutations MIN_STEP_MUTATIONS -L: new mutations a subclonotype must add over its parent, otherwise it merges into the parent (default 1)
--min-mut-reads MIN_MUT_READS -L: reads that must carry a mutation before it can define a subclonotype (default 2)
--min-node-reads MIN_NODE_READS -L: reads a subclonotype needs to exist (default 2)
```
./VDJcraft -I test.fastq -e -n -L -ref GRCh38.p14.genome.fa -o output_folder -f output
```

## Output files
The output directory includes (test file output results are in test_out folder):
```
vdjcraft_report.tsv                     Final report of VDJcraft. A list of confident VDJC identifications from long-read transcriptome data, including count,v_gene,d_gene,j_gene,c_gene,cdr_sequence,aa_sequence
vdjc_original.tsv                       A list of confident VDJ original calls before error correction from input fastq file. Includes gene names, gene sequences, name of VDJC-supporting reads.
vdjc_corrected.fa                       Corrected sequences after error correction.
vdjc_corrected.tsv                      Report after error correction.
cdr1.tsv                                A full list of detected CDR1 identification and sequences, includes read name, related V genes, CDR1 sequences.
cdr2.tsv                                A full list of detected CDR2 identification and sequences, includes read name, related V genes, CDR2 sequences.
cdr3.tsv                                A full list of detected CDR3 identification and sequences, includes read name, related V genes, CDR3 sequences.
blastout.txt                            Results of candidate reads aligned with IMGT database.
raw_gene.txt                            A list of VJC gene raw signals after blast.
raw_dgene.txt                           A list of D gene raw signals after blast
shm_per_clone.tsv                       list mutation number and fractions in each clonotype in different regions.
shm_report.tsv                          Mutation summary report.
vdjcraft.subclones_tree.tsv             Table generated for lineage tree.
Other files                             Intermediate files during detection.
(temp_folder/                           Intermediate bam files during raw signal detection. Removed by default.)


