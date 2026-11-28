# Conda module environments

Use `-profile local,conda` to enable the environments in `conf/by_conda_env.config`.
Processes that use only Python and shell utilities use `core.yml`; tool-specific
selectors override it. Nextflow creates and activates the selected environment.
No shell initialization or modification of the Conda base environment is needed.

To install all environments ahead of time:

```sh
python workflow_code/setup_conda.py --prefix "$HOME/conda-envs/rnaseq-v2.1.2"
```

Then add these options to your normal workflow command:

```sh
-profile local,conda --conda_env_root "$HOME/conda-envs/rnaseq-v2.1.2"
```

Without `--conda_env_root`, Nextflow creates environments from the YAML recipes
in its own Conda cache. Do not combine Conda and container profiles.

The setup helper leaves existing environments untouched and logs each installation
under `<prefix>/setup-logs/`. Check `status.json` and the individual logs before
using an environment. Existing environments are not automatically revalidated or
updated when recipes change. Use a new prefix to install changed recipes. A failed
pip installation may leave a partial Conda prefix; inspect it before retrying.
`--only core fastqc` selects individual environments. `--platform` explicitly
selects a Conda subdir; Intel macOS packages require Rosetta on Apple Silicon.

| Recipe | Modules |
| --- | --- |
| core | Python metadata, copying, fetching, filtering, shell utilities |
| fastqc | FASTQC and raw/trimmed aliases |
| trimgalore | TRIMGALORE |
| star | STAR index and alignment |
| bowtie2 | Bowtie2 index and alignment |
| samtools | BAM conversion, sorting, statistics, genome subsampling |
| rsem | RSEM index and counting |
| subread | FEATURECOUNTS |
| ucsc | GTF_TO_PRED, PRED_TO_BED |
| rseqc | Coverage, strand inference, distance, read distribution |
| qualimap | Both Qualimap QC modules |
| rnaseq_r | Quantification tables, DESeq2, annotations, PCA, extended DGE tables |
| dp_tools | ISA_TO_RUNSHEET, MULTIQC, all VV-labelled modules |
| ercc_analysis | ERCC_ANALYSIS |

Tool versions follow the existing container configuration where specified.
The dp_tools recipe pins the source commit for release 1.3.8 and MultiQC 1.26.
R report environments include Pandoc and R Markdown; RSeQC includes its R plotting
dependencies. The core environment includes wget and AWS CLI for supported fetch
URIs. Dependency installation does not download datasets or reference genomes.

Recipes pin principal tools, not every transitive dependency. They are not lockfiles.
Installation and executable/import checks do not establish end-to-end analytical
validation. See [Nextflow Conda documentation](https://docs.seqera.io/nextflow/conda)
for environment caching and activation behavior.

The R environments pin `bioconductor-data-packages` build `hdfd78af_1`: build
`hdfd78af_2` fails on macOS while looking for an incorrectly named R package tarball.

UCSC conversion tools use **469 on Linux** (`ucsc.yml`) and **482 on macOS**
(`macos/ucsc.yml`). Bioconda provides both 469 tools for `linux-64`, but not
for either macOS architecture. The setup helper selects the recipe based on
`--platform`, `CONDA_SUBDIR`, or the host OS; Nextflow selects based on its host OS.
Both variants install to the `ucsc` subdirectory when using the setup helper.
Cross-platform installs cannot run on the host without an appropriate runtime.
Use a separate prefix for each platform. Conversion results require validation
before treating versions 469 and 482 as analytically equivalent.

## Verification

- All 14 macOS environments installed and passed executable or dependency-import checks.
- Nextflow 26.10.6 activated preinstalled core and FastQC environments successfully.
- Nextflow automatically selected and created the macOS UCSC recipe successfully.
- Both Linux UCSC 469 packages resolved and installed through Conda. Their binaries
  completed a synthetic one-exon GTF → genePred → BED conversion in the local
  Linux/amd64 runtime with networking disabled.
- Installer tests: `python -B -m unittest discover -s tests -p test_conda_setup.py -v`.

These checks cover environment installation and activation, not a full RNA-seq
workflow run or analytical equivalence of UCSC 469 and 482.
