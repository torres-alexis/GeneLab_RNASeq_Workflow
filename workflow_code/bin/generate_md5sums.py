#!/usr/bin/env python3

import os
import sys
import hashlib
import argparse
import re

def calculate_md5(filepath):
    """Calculate MD5 hash for a file."""
    md5_hash = hashlib.md5()
    
    # Follow symlinks to get the actual file
    actual_path = os.path.realpath(filepath) if os.path.islink(filepath) else filepath
    
    try:
        with open(actual_path, "rb") as f:
            # Read in chunks in case of large files
            for chunk in iter(lambda: f.read(4096), b""):
                md5_hash.update(chunk)
        return md5_hash.hexdigest()
    except Exception as e:
        sys.stderr.write(f"Error calculating MD5 for {filepath}: {str(e)}\n")
        return "ERROR"

def raise_walk_error(error):
    raise error

def is_raw_file(filepath):
    """Check if file is a raw FASTQ or raw multiqc file (zip or html)."""
    # Match raw fastq files but not trimming reports
    if "/Fastq/" in filepath and filepath.endswith("raw.fastq.gz") and "_raw.fastq.gz_" not in filepath:
        return True
    # Match raw multiqc reports (zip or html)
    if "raw_multiqc" in filepath and (filepath.endswith(".zip") or filepath.endswith(".html")):
        return True
    return False

def should_include(filepath, outdir):
    """Check if file should be included in MD5 calculation."""
    # Skip files in VV_Logs
    if "/VV_Logs/" in filepath:
        return False
    # Skip files in GeneLab except for qc_metrics and software_versions
    if "/GeneLab/" in filepath and not (filepath.endswith("qc_metrics" + args.assay_suffix + ".csv") or filepath.endswith("software_versions" + args.assay_suffix + ".md")):
        return False
    # Skip any files with 'fastqc' in the path or filename (case-insensitive)
    if 'fastqc' in filepath.lower():
        return False
    # STAR: Only keep specific outputs
    star_keep_patterns = [
        re.compile(r"_Aligned\.toTranscriptome\.out\.bam$"),
        re.compile(r"_Log\.final\.out$"),
        re.compile(r"_SJ\.out\.tab$"),
        re.compile(r"_Unmapped\.out\.mate1$"),
        re.compile(r"_Unmapped\.out\.mate2$")
    ]
    basename = os.path.basename(filepath)
    if re.search(r"(?:^|_)FeatureCounts.*\.tsv\.summary$", basename):
        return False
    if any(pat.search(basename) for pat in star_keep_patterns):
        return True
    # If it's a STAR output but not in the keep list, filter it out
    star_output_keywords = [
        "Aligned.sortedByCoord.out.bam", "Aligned.out.bam", "ReadsPerGene.out.tab", "Log.out", "Log.progress.out"
    ]
    if any(keyword in basename for keyword in star_output_keywords):
        return False
    # Skip fixed STAR output files (case-insensitive)
    fixed_star_files = [
        "Log.final.out", "SJ.out.tab", "sjdbList.out.tab", "sjdbInfo.txt"
    ]
    if basename.lower() in [f.lower() for f in fixed_star_files]:
        return False
    # RSeQC: Only keep MultiQC reports (zip or html)
    if "RSeQC_Analyses" in filepath:
        if "MultiQC_Reports" not in filepath:
            return False
        # In MultiQC_Reports, only allow .zip or .html
        if not (filepath.endswith('.zip') or filepath.endswith('.html')):
            return False
    # ERCC: only the analysis HTML
    if "ERCC_Analysis" in filepath:
        return basename == f"ERCC_analysis{args.assay_suffix}.html"
    # RSEM: Only keep .genes.results and .isoforms.results (including _rRNArm variants)
    if basename.endswith('.genes.results') or basename.endswith('.isoforms.results'):
        return True
    rsem_other_patterns = ['.cnt', '.model', '.theta']
    if any(basename.endswith(ext) for ext in rsem_other_patterns):
        return False
    # Skip ISA.zip
    if filepath.endswith("ISA.zip"):
        return False
    # Skip NumNonZeroGenes files (STAR / RSEM / FeatureCounts)
    if basename in [
        f"STAR_NumNonZeroGenes{args.assay_suffix}.csv",
        f"RSEM_NumNonZeroGenes{args.assay_suffix}.csv",
        f"NumNonZeroGenes{args.assay_suffix}.csv"
    ]:
        return False
    # Filter rRNArm contrasts and SampleTable
    suffix = re.escape(args.assay_suffix)
    if re.fullmatch(rf"(contrasts|SampleTable)(_.*)?_rRNArm{suffix}\.csv", basename):
        return False
    # Filter organism-part unnormalized counts
    unnorm = re.fullmatch(
        rf"(RSEM|FeatureCounts)_Unnormalized_Counts(?P<label>.*){suffix}\.csv",
        basename,
    )
    if unnorm and unnorm.group("label") not in ("", "_rRNArm"):
        return False
    return True

def main():
    parser = argparse.ArgumentParser(description='Generate MD5 sum files for GeneLab data.')
    parser.add_argument('--outdir', required=True, help='Output directory containing files to process')
    parser.add_argument('--assay_suffix', default='', help='Suffix for assay type (e.g., _GLbulkRNAseq, default: empty)')
    parser.add_argument('--raw', action='store_true')
    parser.add_argument('--processed', action='store_true')

    global args
    args = parser.parse_args()

    raw = args.raw or not (args.raw or args.processed)
    processed = args.processed or not (args.raw or args.processed)

    raw_md5_file = f"raw_md5sum{args.assay_suffix}.tsv"
    processed_md5_file = f"processed_md5sum{args.assay_suffix}.tsv"

    if raw:
        open(raw_md5_file, 'w').close()
    if processed:
        open(processed_md5_file, 'w').close()

    outdir = os.path.abspath(args.outdir)
    raw_count = 0
    processed_count = 0

    print(f"Scanning directory: {outdir}")
    ancestors = {}
    for root, _, files in os.walk(outdir, followlinks=True, onerror=raise_walk_error):
        real_root = os.path.realpath(root)
        parents = ancestors.get(os.path.dirname(root), ())
        if real_root in parents:
            raise OSError(f"Directory symlink cycle: {root}")
        ancestors[root] = parents + (real_root,)
        for filename in files:
            filepath = os.path.join(root, filename)
            logical_path = "/" + os.path.relpath(filepath, outdir)
            if not should_include(logical_path, outdir):
                continue
            basename = os.path.basename(filepath)
            if is_raw_file(logical_path):
                if not raw:
                    continue
                md5sum = calculate_md5(filepath)
                with open(raw_md5_file, 'a') as f:
                    f.write(f"{basename}\t{md5sum}\n")
                raw_count += 1
            else:
                if not processed:
                    continue
                md5sum = calculate_md5(filepath)
                with open(processed_md5_file, 'a') as f:
                    f.write(f"{basename}\t{md5sum}\n")
                processed_count += 1

    if raw:
        print(f"Added {raw_count} files to {raw_md5_file}")
    if processed:
        print(f"Added {processed_count} files to {processed_md5_file}")

    def dedup_file(filename):
        seen = set()
        lines = []
        with open(filename, 'r') as f:
            for line in f:
                key = line.split('\t', 1)[0]
                if key not in seen:
                    seen.add(key)
                    lines.append(line)
        with open(filename, 'w') as f:
            f.writelines(lines)

    if raw:
        dedup_file(raw_md5_file)
    if processed:
        dedup_file(processed_md5_file)

if __name__ == "__main__":
    main()
