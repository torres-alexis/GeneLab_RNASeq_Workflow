#!/usr/bin/env python
""" This script takes as input a text file with software versions reported in format:
"TaskName":
    "SoftwareName": version

"TaskName2":
    "SoftwareName2": version2

and outputs a markdown table with the format:

|Program|Version|Relevant Links|
|---|---|---|
"""
from __future__ import annotations
import sys
import re
from pathlib import Path
import json
import yaml
import pandas as pd

CONFIG = {
    "rnaseq": [
        ["NF_RCP", "https://github.com/nasa/GeneLab_Data_Processing/tree/master/RNAseq"],
        ["Nextflow", "https://github.com/nextflow-io/nextflow"],
        ["dp_tools", "https://github.com/J-81/dp_tools"],
        ["FastQC", "https://www.bioinformatics.babraham.ac.uk/projects/fastqc/"],
        ["MultiQC", "https://multiqc.info/"],
        ["Cutadapt", "https://cutadapt.readthedocs.io/en/stable/"],
        ["TrimGalore!", "https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/"],
        ["STAR", "https://github.com/alexdobin/STAR"],
        ["RSEM", "https://github.com/deweylab/RSEM"],
        ["Bowtie2", "https://github.com/BenLangmead/bowtie2"],
        ["Subread", "https://subread.sourceforge.net/"],
        ["SAMtools", "http://www.htslib.org/"],
        ["gtfToGenePred", "http://hgdownload.cse.ucsc.edu/admin/exe/"],
        ["genePredToBed", "http://hgdownload.cse.ucsc.edu/admin/exe/"],
        ["infer_experiment.py", "http://rseqc.sourceforge.net/#infer-experiment-py"],
        ["geneBody_coverage.py", "http://rseqc.sourceforge.net/#genebody-coverage-py"],
        ["inner_distance.py", "http://rseqc.sourceforge.net/#inner-distance-py"],
        ["read_distribution.py", "http://rseqc.sourceforge.net/#read-distribution-py"],
        ["R", "https://www.r-project.org/"],
        ["Bioconductor", "https://bioconductor.org"],
        ["BiocParallel", "https://bioconductor.org/packages/release/bioc/html/BiocParallel.html"],
        ["DESeq2", "https://bioconductor.org/packages/release/bioc/html/DESeq2.html"],
        ["tximport", "https://github.com/mikelove/tximport"],
        ["tidyverse", "https://www.tidyverse.org"],
        ["dplyr", "https://dplyr.tidyverse.org/"],
        ["knitr", "https://yihui.org/knitr/"],
        ["stringr", "https://github.com/tidyverse/stringr"],
        ["yaml", "https://github.com/yaml/yaml"],
        ["pandas", "https://github.com/pandas-dev/pandas"],
        ["seaborn", "https://seaborn.pydata.org/"],
        ["matplotlib", "https://matplotlib.org/stable"],
        ["numpy", "https://numpy.org/"],
        ["scipy", "https://scipy.org/"]
    ]
}

class QuotedStringDumper(yaml.SafeDumper):
    """YAML dumper that always quotes strings to avoid downstream numeric coercion."""


def _represent_str_always_quoted(dumper, data: str):
    return dumper.represent_scalar("tag:yaml.org,2002:str", data, style='"')


QuotedStringDumper.add_representer(str, _represent_str_always_quoted)

def normalize_name(name: str, known_names: list) -> str:
    """Match software name against known names, ignoring case and special chars"""
    name_clean = re.sub(r'[^a-zA-Z0-9]', '', name.lower())
    for known, _ in known_names:
        if re.sub(r'[^a-zA-Z0-9]', '', known.lower()) == name_clean:
            return known
    print(f"Warning: Unknown software detected: {name}")
    return name

def main(versions_json_path: Path, output_path: Path, assay: str = 'rnaseq', workflow: str = None, workflow_version: str = None):
    software_urls = {name: url for name, url in CONFIG[assay]}
    known_names = CONFIG[assay]
    
    observed = {}
    records = []
    if workflow and workflow_version:
        observed[workflow] = {workflow_version}

    # Node pairs retain repeated task keys from concatenated version files.
    with versions_json_path.open() as stream:
        document = yaml.compose(stream)
    if not isinstance(document, yaml.MappingNode):
        raise ValueError('Expected task-to-software version mappings')
    for task, packages in document.value:
        if not isinstance(packages, yaml.MappingNode):
            raise ValueError(f'Expected package mapping for {task.value}')
        for software, value in packages.value:
            if not isinstance(value, yaml.ScalarNode) or value.tag == 'tag:yaml.org,2002:null':
                raise ValueError(f'Missing or non-scalar version for {software.value}')
            name = normalize_name(software.value, known_names)
            observed.setdefault(name, set()).add(value.value)
            record = {'task': task.value, 'program': name, 'version': value.value}
            if record not in records:
                records.append(record)
    processed_versions = {name: '; '.join(sorted(values)) for name, values in observed.items()}
    output_path.with_suffix('.json').write_text(json.dumps(records, indent=2) + '\n')

    results = []
    for program, ver in processed_versions.items():
        results.append({
            "Program": program,
            "Version": ver,  # Already cleaned string
            "Relevant Links": software_urls.get(program, "")
        })

    df = pd.DataFrame(results)
    if not df.empty:
        # Create YAML dict before setting index (keep versions as strings)
        versions_dict = {row["Program"]: row["Version"] for _, row in df.iterrows()}
        
        # Now set index for markdown output
        df = df.set_index(keys="Program")
        
        # Split known and unknown software
        config_order = [name for name, _ in CONFIG[assay]]
        known_software = [x for x in config_order if x in df.index]
        unknown_software = [x for x in df.index if x not in config_order]
        unknown_software.sort()
        
        df = df.reindex(known_software + unknown_software)

        # Write outputs
        df.to_markdown(output_path, index=True)
        
        yaml_output = output_path.with_suffix('.yaml')
        with yaml_output.open('w') as f:
            yaml.dump(versions_dict, f, sort_keys=False, default_flow_style=False, Dumper=QuotedStringDumper)
        
        print(f"Wrote {output_path} and {yaml_output}")
    else:
        print("No software versions found to process")

if __name__ == "__main__":
    import click

    @click.command()
    @click.argument('input', type=click.Path(exists=True))
    @click.argument('output', type=click.Path())
    @click.option('--assay', type=click.Choice(['rnaseq']), default='rnaseq')
    @click.option('--workflow', type=str, help='Workflow name')
    @click.option('--workflow_version', type=str, help='Workflow version')
    def cli(input, output, assay, workflow, workflow_version):
        main(Path(input), Path(output), assay, workflow, workflow_version)

    cli()