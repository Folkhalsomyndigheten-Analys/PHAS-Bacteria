# PHAS-Bacteria
_**nextflow pipeline for the analysis of bacterial genomes**_

## Table of contents
- [Introduction](#introduction)
- [Pipeline Summary](#pipeline-summary)
- [Quick Start](#quick-start)
- [Prerequisites](#prerequisites)
- [Usage](#usage)
   * [Configuration](#configuration)
   * [Input](#input)
   * [Running the pipeline](#running-the-pipeline)
   * [Output](#output)
   * [Parameters](#parameters)
   * [Core nextflow arguments](#core-nextflow-arguments)
- [Contact](#contact)  
- [Contributing](#contributing)  
- [License](#license)  


## Introduction
**PHAS-Bacteria** is a bioinformatics pipeline processing NGS sequencing data from
bacterial samples. Briefly, it performs read quality control and assembly, 
whereafter the assembly is annotated (see 
[Pipeline Summary](#pipeline-summary) for details). The pipeline supports 
short reads data from Illumina and Ion Torrent, as well as long reads data from 
Nanopore. If short and long reads are supplied in the same run, the pipeline can
be run in `--hybrid` mode enabling hybrid assembly. 

The pipeline is built using [Nextflow][] with [DSL 2 syntax][dsl2] allowing for 
a modular workflow. It uses [Docker][] containers for each process/module which 
makes it easier to update software dependencies. It also makes it easier to 
modify existing, or incorporate new modules.

[Back to top](#phas-bacteria)

## Pipeline Summary
<img src="pipeline_overview_metro.svg" alt="pipeline overview" width="1200"/>

_Figure 1 Pipeline overview_

The pipeline is composed of the following steps:

1. ##### **Read QC**  
   a. Quality control of raw sequence data (Illumina and Ion data only) 
   ([FastQC][])  
   b. Trim adapter and bad quality sequences ([fastp][] for Illumina and Ion 
   data, [fastplong][] for Nanopore data)     
   c. Filter reads for host contamination ([Hostile][]; optional via 
      [`--hostile_db`](#hostiledb))  
   d. Contamination check of filtered reads ([Kraken2][], visualized with 
      [Krona][])
   
2. ##### **Subsampling --OPTIONAL--**
   In the case of oversequenced samples, the pipeline can be run with the 
   [`--subsampling`](#subsampling) option. The subsampling workflow calculates 
   kmer frequencies using [ntCard][] from which coverage is estimated. If the 
   number of bases with >100x coverage is greater then 5e8, the sample is 
   subsampled using [rasusa][] to an approximate coverage of 100x.  

3. ##### **Assembly**
   Reads are assembled depending on [`--platform`](#platform): 
   - Illumina and Ion data - [SPAdes][] 
   - Nanopore - [flye][] (alternatively [Unicycler][] with [`--assembler_long_reads`](#assemblerlongreads) 
   option) and [medaka `consensus`][medaka]
   - Hybrid - [Unicycler][]

4. ##### **Determine species** 
   a. Determine species ([ReferenceSeeker][])  
   b. Determine best reference genome to use for QUAST

5. ##### **Assembly QC** 
   Assembly is quality controlled ([QUAST][] and [BUSCO][]).

6. ##### **Annotate**  
   a. Annotate assembly ([Bakta][])  
   b. Multilocus sequence typing ([MLSTcheck][])  
   c. Identify and characterize bacterial plasmid contigs ([Platon][])  
   d. Identify antimicrobial resistance genes and associated point mutations 
   ([AMRFinderPlus])

7. ##### **Variant calling**
   This process uses a custom reference file 
   ([data/point_mutations_reference.fasta](data/point_mutations_reference.fasta))
   with specific genes of interest. The workflow then calls variants based from 
   this reference file to detect read depth at each position.

8. ##### **Genus/Species specific analyses**
   * _E. coli_ serotyping ([ECTyper][])  
   * _M. tuberculosis_ 
      * Profiling ([TB Profiler][])
      * Lineages and resistance mutations ([Mykrobe][])
   * _Salmonella_ serotyping ([SeqSero2][])
   * _Staphylococcus aureus_
      * Spa typing ([spaTyper][])
      * SCCmec typing ([staphopia-sccmec][https://github.com/staphopia/staphopia-sccmec])
   * _Streptococcus pyogenes_ emm typing ([emmtyper][])
   * _Legionella pneumophila_ sequence base typing ([legsta][])
   * _Haemphilus influenzae_ serotyping ([hicap][])
   * _shigella _ serotyping ([shigatyper][])
   * _Listeria _ serotyping ([Lissero][])

9. ##### **Create report**  
   Summarizes the outputs from QUAST, BUSCO, ReferenceSeeker, Bakta, MLSTcheck, 
   Platon and AMRFinderPlus in a `sampleID_bacteria_report.html` file

10. ##### **Other processes**
   a. SQS: Sequencing quality score is calculated as the percentage of reads with
      quality score of 20 (Q20).  
   b. LQS: Library quality score is calculated as the percentage of bases with 
      at least 10x coverage.

[Back to top](#phas-bacteria)

## Quick Start
1. Make sure the system has the specified [prerequisites](#prerequisites).
2. Clone or download this repository.
3. [Create a `.config` file](#configuration) with paths to the required databases
   and any other run settings.
4. Run the pipeline with a single command:
   ```
   nextflow run main.nf \
      -profile prod \
      -c path_to/config_file.config \
      --platform "ion" \
      --input "PHAS-Bacteria/data/test_reads_se.fastq.gz" 
   ```
   Results will be written to a `results` folder, unless `--output` is specified.  

[Back to top](#phas-bacteria)

## Prerequisites
The pipeline requires a Linux system (Ubuntu >= 20.04) with:
* [Nextflow][nf-install] (`>=22.10.0.5826`)
* [Docker][d-install] (`>=20.10.16`)

Your user must be able to run Docker without elevated privileges (see the
[Docker post-install guide](https://docs.docker.com/engine/install/linux-postinstall/)
if needed).

[Back to top](#phas-bacteria)

## Usage
The pipeline handles input from Illumina, IonTorrent or Nanopore in `.fastq` 
(also gzipped) or `.bam` format. By default, the input is assumed to be 
`.fastq`, in the case of `.bam` input, `--bam_input` must be used on the command 
line or set to true in the config file. Read input files can be supplied 
[directly](#direct-file-paths) as input or specified in a 
[samplesheet](#samplesheet). Path to this/these input files as well as other 
parameters are specified on the command line or in a [`.config` file](#c). The 
pipeline can further run in either [sample](#sample-mode) or 
[batch](#batch-mode) mode. If both short and long reads are available for the 
same sample, [hybrid assembly](#hybrid-assembly) can be performed.    

### Configuration

Before running the pipeline, some configuration needs to be done. This is most 
easily done by supplying one or more `.config` files. In these, run parameters as 
well as settings for output, cloud storage, resource allocation, etc can be 
set. The following parameters must be defined:

```groovy
params {
    busco_db = "" 
    busco_lineage = "bacteria_odb10"
    bakta_db = ""
    platon_db = ""
    amrfinder_db = ""
    kraken_db = ""
    hostile_db = ""
    krona_db = ""
    referenceseeker_db = ""
    taxonomy_db = ""
    assembler_long_reads = "flye"      // alternative: unicycler
}
```

See the [Parameters section](#parameters) for detailed descriptions of the 
various parameters and the Core nextflow arguments [-C](#c) paragraph for 
instructions on how to run with alternative `.config` files. 

### Input
Jump to:
* [Direct file paths](#direct-file-paths)
* [Samplesheet](#samplesheet)
* [File formats](#file-formats)

The input is passed to the pipeline with the `--input` command and can be either
the [direct file paths](#direct-file-paths) or a [samplesheet](#samplesheet). 

#### Direct file paths
Direct file paths can only be used when running one sample at the time, i.e. in 
sample mode. 
```
--input "path_to_files/sample01.fastq.gz"
```

In the case of paired end reads, the path must use `{1,2}` notation to specify
the read pairs:
```
--input "path_to_files/sample01_R{1,2}.fastq.gz"
```

**Note**: Input must also follow additional requirements:
* File names must be unique
* For valid extensions, see [File formats](#file-formats)
* Path must be enclosed in quotes

#### Samplesheet
The pipeline accepts a samplesheet as input:
```
--input manifest.csv
```

The samplesheet is a comma separated file with the basic format:
```
id,file
sample01,path_to/sample01.fastq.gz
sample02,path_to/sample02.fastq.gz
```

Depending on the platform, the samplesheet will have slightly different headers 
and columns:

| Platform                          | Column headers                 |
| :--------------                   | :----------------------------  |
| illumina                          | id,forward,reverse             |
| ion                               | id,file                        |
| nanopore                          | id,long_reads                  |
| nanopore (with `--split_fastq`)   | id,split_reads                 |
| hybrid_single                     | id,reads,long_reads            |
| hybrid_paired                     | id,forward,reverse,long_reads  |


**Note**: Input must also follow additional requirements: 
* File names must be unique
* Valid file extension: `.csv`
* Samplesheet can also specifiy `.bam` files in which case the command line 
  parameter `--bam_input` must be used. 
* `.bam` and `.fastq` formats cannot be mixed in the same samplesheet.
* For nanopore split, a path to the folder with all the FASTQ splits must be
  specified, not the file name itself.

#### File formats
The pipeline accepts files in `.fastq`, `.fastq.gz`, and `.bam`. Since running 
`.bam` files requires `--bam_input` to be specified, it is not possible to mix
this file type with the `.fastq` ones in the same run. 

### Running the pipeline
Assuming that parameters have been configured either in the 
[`nextflow.config`](nextflow.config) or in an alternative `.config` file (see 
the [Configuration](#configuration) section, the typical command for running the 
pipeline is as follows: 
```bash
nextflow run main.nf \
   -profile prod \
   --input "path_to/manifest.csv" \
   --platform "ion" \
   --sample_id "unique_id_01" \
   --sample_name "test_sample"
```

This will launch the pipeline with the `prod` configuration profile. There are 
two profiles bundled with the pipeline, `test` and `prod` (see 
[`-profile`](#profile) for information about profiles). These both run with 
Docker containers pulled from [`quay.io`][].

#### Sample mode
The pipeline can be run in sample mode, in which only one sample is supplied to 
the pipeline either as a [direct file path](#direct-file-paths) or 
[samplesheet](#samplesheet). The following applies:
* Parameters `--sample_id` and `--sample_name` have to be specified

#### Batch mode
The pipeline can be run in batch mode, in which case the following applies:
* Input to `--input` must be a [samplesheet](#samplesheet)
* Parameters `--sample_id` and `--sample_name` should not be specified
* All samples supplied must be generated by the same platform (illumina, ion or 
  nanopore)
* All files must have the same extension; either `.fastq` (`.fastq.gz`) or `.bam`

#### Split batch mode (Nanopore)
The pipeline can run with Nanopore splitted FASTQ, in which case the following 
 applies:
* Input to `--input` must be a [samplesheet](#samplesheet)
* `--split_fastq` must be specified
* Sample sheet must contain two columns id,split_reads
* split_reads column should contain a path to a folder, not a file
* Parameters `--sample_id` and `--sample_name` should not be specified
* All samples supplied must be generated by the same platform (nanopore)
* All files must have the same extension; `.fastq` (`.fastq.gz`) 

#### Hybrid assembly 
The pipeline allows for hybrid assembly should samples have both short and long
reads. Use command options `--platform hybrid_single` or `hybrid_paired` for 
nanopore + ion torrent data and nanopore + illumina data, respectively. The 
options are only supported when providing a [samplesheet](#samplesheet) file to 
`--input`.

### Output
Jump to 
* [Customize output](#customize-output)

Output is by default written to a `results` folder in the current working 
directory but can be specified with the [`--output`](#output-1) command. If 
running with the `prod` profile, the output will look as follows:

```bash
./results
│ sampleID_results.json # Results summarized in .json format
│ sampleID_bacteria_report.html # Results summarized in a .html report format
│ 
└─amrfinder 
│ │ *_amr.log
│ │ *_amr.tsv 
└─bakta
│ │ # full bakta output 
│ contamination
│ │ *_kraken2_report # report used to create Krona plot
│ │ *_kraken2.log
│ │ *_kraken2.tsv
│ │ *_kraken2.version
│ │ *_krona.html # Krona output
└─hostile # only when '--hostile_db' is set
│ │ *_clean*.fastq.gz # host-filtered reads
│ │ *_hostile.json
└─fastp
│ │ *_trimmed.fastq.gz # trimmed reads
└─fastqc
│ │ *_fastqc.html
│ │ *_fastqc.zip
└─flye # only with '--platform "nanopore"'
│ │ *.fasta # contigs
└─medaka_consensus # only with '--platform "nanopore"'
│ │ *_consensus.fasta # consensus sequence
└─mlst_check 
│ │ *_mlst.allele.csv
│ │ *_mlst.genomic.csv
│ │ *_mlst.log
│ │ *_mlst.version
└─platon
│ │ # full platon output
└─quast
│ │ # full quast output
└─referenceseeker
│ │ *_refseeker.tsv
│ │ *_refseeker.version
└─spades # only with '--platform "ion"' or 'platform "illumina"'
│ │ *.scaffolds.fasta
└─unicycler # only with '--platform "nanopore" --assembler_long_reads "unicycler"'
```
_Links to descriptions of full outputs: [Bakta][bakta-out], [Platon][platon-out], [QUAST][quast-out]_.

#### Customize output
Customized output can also be specified in the `.config` file using the 
[process scope][nf-process] and [publishDir directive][nf-pubdir], e.g:
```groovy
process {
   withName: "processname" {
      publishDir = [path: "${params.output}/somepath", mode: "copy"]
   } 
}
```

### Parameters
Jump to: 
* [Input/Output](#inputoutput)
* [Optional run settings](#optional-run-settings)
* [Databases](#databases)
* [Miscellaneous](#miscellaneous)

#### Input/Output
##### `--input`
Path to reads or manifest, see [Input section](#input).

##### `--platform` 
Quoted string indicating the sequencing platform for the reads. 
Accepts either of `"illumina"`, `"ion"` or `"nanopore"`.

##### `--bam_input` 
Optional. A boolean indicating if input read files are in `.bam` format. By 
default `false`. 

##### `--output` 
Optional. Path to output folder. By default `"./results"`. Will be created if it 
does not exist. 

#### Optional run settings 
##### `--hybrid` 
Optional. A boolean indicating whether hybrid assembly should be performed. By 
default `false`.

##### `--subsampling` 
Optional. A boolean indicating whether sample should be evaluated for and 
potentially subjected to subsampling. By default `false`. Briefly, if `true`, 
kmer frequencies is calculated with [ntcard][] which are used to estimate the
coverage (e.g. see [this tutorial](genome-size)). For samples with > 5e8 bases 
at 100x coverage, the number of bases for achieving 100x coverage is estimated 
and fed to [rasusa][] that performes the subsampling.

##### `--assembler_long_reads` 
Optional. A quoted string indicating which assembler to use for long reads (i.e. 
`--platform "nanopore"`). By default `"flye"` with the alternative to run with 
`"unicycler"`.

##### `--split_fastq` 
Optional. A boolean indicating whether the Fastq files are splitted in 
multiple chunks. By default `false`.

##### `--medaka_model`
Optional. A quoted string indicating which model to use for medaka polishing for long read assemblies.

#### Databases
The pipeline relies on many external databases. These are easiest supplied in a 
[`.config` file](#c) but can also be supplied on the command line with 
the following tags:

##### `--busco_db` 
Path to BUSCO database. Can be manually downloaded [here][busco-db].

##### `--busco_lineage` 
BUSCO lineage data set to use, by default "bacteria_odb10". To see available 
data sets download BUSCO and run `busco --list-datasets`.

##### `--bakta_db` 
Path to Bakta DB. Can be downloaded [here][bakta-db].

##### `--platon_db` 
Path to Platon DB. Can be downloaded [here][platon-db].

##### `--amrfinder_db` 
Path to AMRFinderPlus DB. Instructions on downloading can be found 
[here][amr-db].

##### `--kraken_db`
Path to Kraken2 DB (contamination / taxonomic profiling). Instructions can be 
found [here][kraken-db].

##### `--hostile_db` 
Optional. Path to a pre-downloaded [Hostile][] index directory used for host 
read removal (e.g. `human-t2t-hla.argos-bacteria-985_rs-viral-202401_ml-phage-202401`). 
If not provided, host filtering is skipped. See [Hostile indexes][hostile-indexes].

##### `--krona_db` 
Path to Krona DB. Instructions can be found [here][krona-db].

##### `--referenceseeker_db` 
Path to ReferenceSeeker DB. Instructions can be found [here][refseek-db].

##### `--taxonomy_db` 
Path to an NCBI taxonomy SQLite DB. Instructions can be found [here][tax-db].

#### Miscellaneous 
##### `--sample_id` 
Optional. A quoted string indicating the sample ID. Will be used in the 
generation of `sampleID_results.json` and `sampleID_bacteria_report.html` files.
If not specified the pipeline will use file names as sample IDs. By default 
empty. **Use only when running in [sample mode](#sample-mode)**. 

##### `--sample_name`
Optional. A quoted string indicating the sample name. Will be used in the 
generation of `sampleID_results.json` and `sampleID_bacteria_report.html` files. 
Can be same as `--sample_id`. If not specified the pipeline will use file names 
as sample names. By default empty. **Use only when running in [sample mode](#sample-mode)**. 

##### `--rmd_template` 
Optional. Path to an R Markdown file from which the report will be generated. By default,
[assets/bacteria_report.Rmd](assets/bacteria_report.Rmd) is used.

##### `--rmd_stylesheet`
Optional. Path to a CSS stylesheet used by the `--rmd_template`.

### Core nextflow arguments
Jump to:
* [-profile](#profile)
* [-C](#c)
* [-resume](#resume)

#### -profile
Use this parameter to choose a configuration profile. Profiles are defined in 
the `.config` files and can give configuration presets for different compute 
environments. Two profiles are bundled with the pipeline: `test` and `prod` (see
[nextflow.config](nextflow.config) for the specific settings). Additional 
profiles can be added in alternative `.config` files, e.g. by 
adding:
```
profiles {
   my_profile {
      ...
   }
}
```

Note that multiple profiles can be loaded, for example: 
`-profile test,my_profile` - the order of arguments is important! They are 
loaded in sequence, so later profiles can overwrite earlier profiles.

If -profile is not specified, the pipeline will run locally and expect all 
software to be installed and available on the PATH. This is not recommended.

#### -C
Use `-C` or `-c` to specify the path to a specific config file. `-C` will 
overwrite any default `.config` file, whereas `-c` will merge the specified 
files with the default. Multiple files can be given, in which case the order in 
which they are given will determine which one will take precedence.  

For a full description of how to use this tag and the options for `.config`
files, see [Nextflow's configuration documentation][nf-config].

#### -resume
Use `-resume` to execute the script using the cached results. This is useful to 
continue executions that was stopped by an error.

[Back to top](#phas-bacteria)

## Contact
| Name                     | Roll         | Email                                                  |
| :-----                   | :-----       | :-----                                                 |
| Oskar Karlsson Lindsjö   | Project lead | oskar.k.Lindsjo@folkhalsomyndigheten.se                |
| Hadrien Gourlé           | Developer, maintainer    | hadrien.gourle@folkhalsomyndigheten.se                 |
| Marcela Pereira          | Developer    | marcela.pereira@folkhalsomyndigheten.se                |

[Back to top](#phas-bacteria)

## Contributing
_TODO_

[Back to top](#phas-bacteria)

## License  
Copyright (C) 2026 Folkhälsomyndigheten

PHAS-Bacteria is free software: you can redistribute it and/or modify it under
the terms of the GNU Affero General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option) any
later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE. See the [LICENSE](LICENSE) file for details.

SPDX-License-Identifier: AGPL-3.0-or-later

[Back to top](#phas-bacteria)

[Nextflow]: https://www.nextflow.io/
[nf-install]: https://www.nextflow.io/docs/latest/getstarted.html
[nf-config]: https://www.nextflow.io/docs/latest/config.html#
[nf-process]: https://www.nextflow.io/docs/latest/config.html#scope-process
[nf-pubdir]: https://www.nextflow.io/docs/latest/process.html#publishdir
[nf-aws]: https://www.nextflow.io/docs/latest/amazons3.html
[Docker]: https://www.docker.com/
[d-install]: https://docs.docker.com/engine/install/ubuntu/
[dsl2]: https://www.nextflow.io/docs/latest/dsl2.html
[Nathalie Nilsson]: mailto:nathalie.nilsson@konsult.folkhalsomyndigheten.se
[Hadrien Gourlé]: mailto:hadrien.gourle@folkhalsomyndigheten.se
[Alonso Serrano Alvarez]: mailto:alonso.serrano.alvarez@konsult.folkhalsomyndigheten.se
[quay.io]: https://quay.io/
[fastqc]: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
[fastp]: https://github.com/OpenGene/fastp
[fastplong]: https://github.com/OpenGene/fastplong
[kraken2]: https://ccb.jhu.edu/software/kraken2/
[krona]: https://github.com/marbl/Krona/wiki
[hostile]: https://github.com/bede/hostile
[hostile-indexes]: https://github.com/bede/hostile#indexes
[SPAdes]: https://github.com/ablab/spades
[flye]: https://github.com/fenderglass/Flye
[medaka]: https://github.com/nanoporetech/medaka
[unicycler]: https://github.com/rrwick/Unicycler
[ReferenceSeeker]: https://github.com/oschwengers/referenceseeker
[QUAST]: http://quast.sourceforge.net/
[BUSCO]: https://busco.ezlab.org/
[Bakta]: https://github.com/oschwengers/bakta
[MLSTcheck]: https://github.com/sanger-pathogens/mlst_check
[Platon]: https://github.com/oschwengers/platon
[AMRFinderPlus]: https://github.com/ncbi/amr/wiki
[busco-db]: https://busco-data.ezlab.org/v5/data/
[bakta-db]: https://bakta.readthedocs.io/en/latest/BAKTA.html#database-download
[bakta-out]: https://bakta.readthedocs.io/en/latest/BAKTA.html#output
[platon-db]: https://github.com/oschwengers/platon#database
[platon-out]: https://github.com/oschwengers/platon#inputoutput
[amr-db]: https://github.com/ncbi/amr/wiki/AMRFinderPlus-database
[kraken-db]: https://github.com/DerrickWood/kraken2/wiki/Manual#custom-databases
[krona-db]: https://github.com/marbl/Krona/wiki/Installing
[refseek-db]: https://github.com/oschwengers/referenceseeker#databases
[tax-db]: https://pypi.org/project/taxadb/#creating-the-database
[quast-out]: https://quast.sourceforge.net/docs/manual.html#sec3
[ntcard]: https://github.com/bcgsc/ntCard
[genome-size]: https://bioinformatics.uconn.edu/genome-size-estimation-tutorial/
[rasusa]: https://github.com/mbhall88/rasusa
[ECTyper]: https://github.com/phac-nml/ecoli_serotyping
[TB Profiler]: https://github.com/jodyphelan/TBProfiler
[Mykrobe]: https://github.com/Mykrobe-tools/mykrobe
[SeqSero2]: https://github.com/denglab/SeqSero2
[spaTyper]: https://github.com/HCGB-IGTP/spaTyper
[staphopia-sccmec]: https://github.com/staphopia/staphopia-sccmec
[emmtyper]: https://github.com/MDU-PHL/emmtyper
[legsta]: https://github.com/tseemann/legsta
[hicap]: https://github.com/scwatts/hicap
[shigatyper]: https://github.com/CFSAN-Biostatistics/shigatyper
[lissero]: https://github.com/MDU-PHL/LisSero