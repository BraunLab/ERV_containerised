# ERV_pipelines

## Overview

This repository provides containerized workflows for quantifying endogenous retrovirus (ERV) expression from RNA-Seq data. It supports analysis starting from **FASTQ** or **BAM** files and uses containerized environments for reproducibility via **Apptainer/Singularity**.

The repository implements two main ERV quantification approaches:

* **hQ (hervQuant)** – Vincent Lab methodology ([GitHub link](https://unclineberger.org/vincentlab/resources/))
* **eNM (ERV NatMed)** – Based on [Braun et al., *Nature Medicine*, 2020](https://www.nature.com/articles/s41591-020-0839-y)

---

## Repository Structure

ERV_containersied/
├── enm_pipeline.def                # Singularity definition file for eNM pipeline
├── ERV_quantification-eNM.docx     # Documentation for eNM pipeline
├── ERV_quantification-hervQuant.docx # Documentation for hQ pipeline
├── hq_pipeline.def                 # Singularity definition file for hQ pipeline
├── README.md                       # This documentation file
├── wf_erv_natmed.sif.sh            # eNM workflow (containerized)
└── wf_hervQuant.bam.sif.v1.sh      # hQ workflow (containerized)

**Notes:**
- `.def` files define container build specifications.
- `.sif` files are built from `.def` files using `apptainer build`.
- `.sh` files are workflow scripts to execute pipelines using the `.sif` containers.

---

## Containerized Pipelines

### **hervQuant (hQ) Pipeline**
- Aligns reads with **STAR**
- Filters mapped reads for ERV sequences
- Quantifies expression with **Salmon**

Script:  
`wf_hervQuant.bam.sif.v1.sh` or `wf_hervQuant.fq.sif.v1.sh`

### **eNM (ERV NatMed) Pipeline**
- Aligns reads with **Bowtie2**
- Quantifies expression with **HTSeq**

Script:  
`wf_erv_natmed.sif.sh`

---

## How to Build the Singularity (`.sif`) Container

From the `.def` files provided in this repository, build the container as follows:

```bash
# For hervQuant pipeline
apptainer build hq.sif hq_pipeline.def

# For eNM pipeline
apptainer build enm.sif enm_pipeline.def

Requirements:
	•	Apptainer (or Singularity) installed
	•	Internet access to pull required base images and dependencies during build

⸻

Support

For questions or issues, please contact:
📧 deepak(dot)poduval(at)yale(dot)edu

---

