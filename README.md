
# GwasQcPipeline

QC pipeline for Illumina SNP Array data generated at [CGR](https://dceg.cancer.gov/about/organization/cgr).

See [KNOWN_ISSUES.md](KNOWN_ISSUES.md) for open bugs and workarounds.

## Usage

If you use this workflow in a paper, please cite the URL of this repository (https://github.com/NCI-CGR/GwasQcPipeline).

The documentation of this pipeline is at https://nci-cgr.github.io/GwasQcPipeline/
```

# Installing GwasQcPipeline on ccad3

- Load anaconda and create the GwasQcPipeline production environment
```
$ ml anaconda
$ conda create -n GwasQcPipeline-1.8.0-ccad3 -y python=3.9 pip "mamba=1.5.10"
$ conda activate GwasQcPipeline-1.8.0-ccad3
```
- Install GwasQcPipeline source code
```
(GwasQcPipeline-1.8.0-ccad3) $ pip install /DCEG/CGF/Bioinformatics/Production/software/GwasQcPipeline_New/v1.8.0/cgr_gwas_qc-1.8.0-py3-none-any.whl
(GwasQcPipeline-1.8.0-ccad3) $ cgr --help
(GwasQcPipeline-1.8.0-ccad3) $ cgr version
v1.8.0
```

## Usage
```
cgr submit --ccad2 --local-mem-mb 16000
```
