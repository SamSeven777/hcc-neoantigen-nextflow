# HCC Multi-Omics Neoantigen Discovery Pipeline



## Introduction

This repository contains a reproducible, scalable Nextflow pipeline designed to identify and prioritize candidate mutation-derived neoantigens in hepatocellular carcinoma (HCC). 

Traditional neoantigen prediction relies heavily on DNA sequencing to identify somatic variants, which often results in a high false-positive rate of predicted peptides that are never actually manufactured by the tumor cell. This pipeline addresses that limitation by integrating paired tumor/normal transcriptomic and translatomic data, culminating in cross-validation with mass spectrometry.

The workflow integrates three distinct biological layers to confidently predict MHC-presented peptides:
* **RNA-seq (The Transcriptome):** Utilizes matched tumor-normal pairs to call somatic variants (SNVs/indels) and quantify RNA expression. This ensures candidate mutations are actively transcribed.
* **Ribo-seq (The Translatome):** Maps Ribosome-Protected Fragments (RPFs) to confirm that the mutated transcripts are actively translated in the correct reading frame. This step filters out untranslated variants and enables the discovery of novel, tumor-specific open reading frames (ORFs).
* **Immunopeptidomics (The Presentome):** Cross-references the *in silico* predicted, translated neoantigens against customized mass spectrometry (MS) searches of MHC-eluted peptides to provide direct physical evidence of antigen presentation.

Built natively for High-Performance Computing (HPC) environments, the pipeline uses SLURM for job orchestration and relies entirely on Singularity/Conda environments to ensure strict reproducibility.

---

## Project Structure

The repository follows standard Nextflow architectural best practices, separating biological parameters from infrastructure execution and script logic.

* **`main.nf`**: The core workflow script. This defines the data channels and connects the individual processing steps (alignments, variant calling, filtering, etc.) from start to finish.
* **`nextflow.config`**: The master configuration file. This handles infrastructure setup, defines the SLURM executor, enables Singularity/Conda, and groups settings into execution profiles (e.g., `slurm`, `local`).
* **`params.config`**: The biological input configuration. This stores all user-defined, experiment-specific variables, including paths to input FASTQ files, reference genomes, and scientific thresholds (e.g., MS FDR cutoffs, MHC binding affinity limits).
* **`conf/`**: Contains modular configuration files to keep the root `nextflow.config` clean. This includes `base.config` (default CPU/memory limits) and `modules.config` (process-specific resource tuning and container definitions).
* **`bin/`**: Houses custom, executable utility scripts (e.g., Python scripts for parsing Ribo-seq ORFs or intersecting MS data with VCFs). Nextflow automatically adds this directory to the `$PATH` during execution.
* **`containers/`**: The designated cache directory where Nextflow will automatically download and store all Singularity images (.sif files) required by the pipeline.
* **`envs/`**: Contains Conda `environment.yml` files used to build reproducible software environments for custom scripts that do not have dedicated Biocontainers.
* **`data/`**: The local data directory. 
  * `fastq/`: Raw paired tumor/normal sequencing data.
  * `reference/`: Reference genomes, GTF annotations, STAR indices, and custom MS databases. *(Note: Large files should not be tracked by git).*
* **`results/`**: The primary output directory where Nextflow will publish the final, organized analytical results (BAMs, VCFs, predicted peptide lists).
* **`work/`**: The Nextflow scratch directory. This is where the pipeline executes individual tasks and caches intermediate files. It can be safely deleted once a successful run is finalized.
* **`logs/`**: Contains SLURM execution logs, Nextflow execution reports, and pipeline trace files for debugging and performance profiling.


nextflow/24.10