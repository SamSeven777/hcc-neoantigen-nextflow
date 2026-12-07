# HCC Multi-Omics Neoantigen Discovery Pipeline

This Nextflow workflow uses public hepatocellular carcinoma (HCC) sequencing data to ask which tumor variants overlap regions with evidence of translation and could yield peptides that bind the patient's HLA class I alleles.

## From sequencing reads to peptide candidates

```mermaid
flowchart TD
    RNA["Tumor and matched normal RNA-seq"] --> RA["fastp, rRNA and mitochondrial depletion, STAR"]
    RA --> Variants["GATK preprocessing and paired Mutect2 calls"]
    Ribo["Ribo-seq reads"] --> BA["fastp, rRNA and mitochondrial depletion, STAR"]
    BA --> ORFs["RiboTricer · select tumor ORF calls"]
    Variants --> Overlap["Intersect variants with tumor ORF intervals by patient"]
    ORFs --> Overlap
    RNA -->|Original normal reads| HLA["OptiType · patient HLA class I alleles"]
    HLA --> Predict["pVACseq with NetMHCpan"]
    Overlap --> Predict
    Predict --> Peptides["Predicted peptide binders"]
```

The ORF overlap supplies regional evidence of translation. Proving that the mutant peptide is presented would require peptide-level evidence. FragPipe on the Windows workstation is a separate immunopeptidomics analysis.

The [workflow](main.nf) defines all stages in the figure. The [archive record](ARCHIVE.md) confirms historical outputs for alignment, variant calling and HLA typing. End-to-end peptide prediction and a match to a FragPipe spectrum remain unverified.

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