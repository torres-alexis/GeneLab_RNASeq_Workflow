#!/usr/bin/env python

import os
import sys
import pandas as pd
import argparse
import glob
import csv
import datetime
import string
import enum
from pathlib import Path
import itertools
import numpy as np
import re

from dge_status import read_dge_skips

def safe_str_conversion(df, factor_columns):
    """Convert factor columns to strings to handle None/NaN values."""
    df = df.copy()  # Avoid SettingWithCopyWarning
    for col in factor_columns:
        if col in df.columns:
            # Replace None, NaN, and 'None' string with 'None' consistently
            df[col] = df[col].fillna('None').replace('None', 'None').astype(str)
    return df

def safe_list_to_str(data_list):
    """Convert list elements to strings, handle None/NaN values."""
    return [str(item) if item is not None and not pd.isna(item) else 'None' for item in data_list]

# Cap details length so VV_log.csv doesn't break csv parsing
_VV_DETAILS_MAX_CHARS = 20000
_VV_DETAILS_MAX_ITEMS = 8


def format_limited_list(items, max_items=_VV_DETAILS_MAX_ITEMS, sep=", "):
    """Join list items, show only the first max_items."""
    items = list(items)
    if len(items) <= max_items:
        return sep.join(str(x) for x in items)
    head = sep.join(str(x) for x in items[:max_items])
    return f"{head}{sep}... and {len(items) - max_items} more"


def cap_details(details, max_chars=_VV_DETAILS_MAX_CHARS):
    """Truncate details string if too long."""
    details = "" if details is None else str(details)
    if len(details) <= max_chars:
        return details
    return f"{details[:max_chars]}... [truncated, {len(details)} chars total]"

#############################################################################
# Differential Gene Expression (DGE) Validation Checks
#############################################################################
# Checks from dp_tools; ERCC results checks replace with ERCC gene presence checks
# - expect presence in unnormalized counts and absence in normalized counts
#
# File Existence Checks:
# - check_deseq2_normcounts_existence: DESeq2 normalized counts files (.tsv)
# - check_deseq2_dge_existence: DESeq2 DGE output files (.tsv)
# - check_ercc_presence: ERCC genes in unnormalized counts, absent in normalized counts
#
# Metadata Validation:
# - check_sample_table_against_runsheet: SampleTable IDs vs post-DGE expected
# - check_sample_table_for_correct_group_assignments: conditions match runsheet factors
# - check_contrasts_table_headers: Contrast headers match expected comparisons (e.g., A vs B)
# - check_contrasts_table_rows: Contrast rows contain correct group names
#
# DGE Table Content Validation:
# - check_dge_table_annotation_columns_exist: Required gene ID and annotation columns
# - check_dge_table_sample_columns_exist: All sample count columns present
# - check_dge_table_sample_columns_constraints: Sample counts ≥ 0
# - check_dge_table_group_columns_exist: Group mean/stdev columns for each condition
# - check_dge_table_group_columns_constraints: Group stats null/negative checks
# - check_dge_table_comparison_statistical_columns_exist: Log2fc/Stat/P.value/Adj.p.value columns
# - check_dge_table_group_statistical_columns_constraints: No nulls in Log2fc/Stat, no negatives in p-values
# - check_dge_table_fixed_statistical_columns_exist: All.mean/All.stdev/LRT.p.value columns
# - check_dge_table_fixed_statistical_columns_constraints: No nulls/negatives in means/stdevs, no negative p-values
# - check_dge_table_log2fc_within_reason: Log2fc values match direct calculation, signs correct
#
#############################################################################

def parse_runsheet(runsheet_path):
    """
    Parse the runsheet to extract sample information and dataset metadata.
    
    Args:
        runsheet_path: Path to the runsheet CSV file
        
    Returns:
        tuple: (sample_names, paired_end_values, metadata_dict)
            - sample_names: List of sample names
            - paired_end_values: Dictionary of paired-end values by sample
            - metadata_dict: Dictionary of metadata values
    """
    if not os.path.exists(runsheet_path):
        print(f"Error: Runsheet file not found: {runsheet_path}")
        sys.exit(1)
    
    try:
        # Try to read the runsheet using pandas
        df = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df.columns = df.columns.astype(str)
        df['Sample Name'] = df['Sample Name'].astype(str)
        
        # Check for required columns
        required_columns = ['Sample Name', 'paired_end']
        missing_columns = [col for col in required_columns if col not in df.columns]
        
        if missing_columns:
            print(f"Error: Runsheet missing required columns: {', '.join(missing_columns)}")
            sys.exit(1)
        
        # Extract sample names and paired_end values
        sample_names = df['Sample Name'].tolist()
        paired_end_values = dict(zip(df['Sample Name'], df['paired_end']))
        
        # Check for tissue/group column (future support)
        tissue_groups = {}
        if 'tissue' in df.columns:
            tissue_groups = dict(zip(df['Sample Name'], df['tissue']))
        
        # Additional metadata that might be useful
        metadata = {}
        for col in df.columns:
            if col not in ['Sample Name']:
                # For columns that have the same value for all samples, store a single value
                unique_values = df[col].unique()
                if len(unique_values) == 1:
                    metadata[col] = unique_values[0]
        
        return sample_names, paired_end_values, tissue_groups, metadata
    
    except Exception as e:
        print(f"Error parsing runsheet: {str(e)}")
        sys.exit(1)

def check_directory_structure(outdir):
    """
    Check if the expected directory structure exists.
    
    Args:
        outdir: Output directory path
        
    Returns:
        bool: True if structure is valid, False otherwise
    """
    # Check for main directories
    required_dirs = [
        os.path.join(outdir, "04-DESeq2_NormCounts"),
        os.path.join(outdir, "05-DESeq2_DGE")
    ]
    
    # Optional rRNArm directories
    optional_dirs = [
        os.path.join(outdir, "04-DESeq2_NormCounts_rRNArm"),
        os.path.join(outdir, "05-DESeq2_DGE_rRNArm")
    ]
    
    missing_dirs = [d for d in required_dirs if not os.path.isdir(d)]
    
    if missing_dirs:
        print(f"Warning: Missing required directories: {', '.join(missing_dirs)}")
        return False
    
    return True

def initialize_vv_log():
    """Initialize or append to the VV_log.csv file."""
    vv_log_path = "VV_log.csv"
    
    if not os.path.exists(vv_log_path):
        with open(vv_log_path, 'w') as f:
            f.write("component,sample_id,check_name,status,flag_code,message,details\n")
    
    return vv_log_path

def log_check_result(log_path, component, sample_id, check_name, status, message="", details=""):
    """Log check result to the VV_log.csv file."""
    def escape_field(field, is_details=False):
        if not isinstance(field, str):
            field = str(field)
        field = field.replace('\n', '; ')
        if is_details and ',' in field:
            field = field.replace(', ', '; ')
        if ',' in field or '"' in field:
            field = field.replace('"', '""')
            field = f'"{field}"'
        return field

    # Map status strings to flag codes
    flag_codes = {
        "GREEN": "20",
        "YELLOW": "30",
        "RED": "50",
        "HALT": "80"
    }

    # Get flag code based on status
    flag_code = flag_codes.get(status, "80")
    
    component = escape_field(component)
    sample_id = escape_field(sample_id)
    check_name = escape_field(check_name)
    status = escape_field(status)
    message = escape_field(message)
    details = escape_field(cap_details(details), True)
    
    with open(log_path, 'a') as f:
        f.write(f"{component},{sample_id},{check_name},{status},{flag_code},{message},{details}\n")

def check_deseq2_normcounts_existence(outdir, log_path, assay_suffix="_GLbulkRNAseq", mode="default", counts_suffix=None):
    """Check if DESeq2 normalized counts files exist.
    
    Args:
        outdir: Path to the NormCounts directory (not the parent outdir)
        log_path: Path to the log file
        assay_suffix: Suffix to append to filenames
        mode: Processing mode, either 'default' or 'microbes'
        
    Returns:
        bool: True if all required files exist, False otherwise
    """
    component = "dge_NormCounts"
    
    # Strip any stratification suffix from component name
    if "_" in os.path.basename(outdir):
        stratum = os.path.basename(outdir).split("_")[-1]
        if "rRNArm" in stratum:
            component = f"{component}_{stratum}"
        else:
            component = f"{component}_{stratum}"
    
    counts_suffix = assay_suffix if counts_suffix is None else counts_suffix
    counts_root = os.path.abspath(os.path.dirname(outdir))
    if mode == "microbes":
        unnorm_file = os.path.join(counts_root, "03-FeatureCounts", f"FeatureCounts_Unnormalized_Counts{counts_suffix}.csv")
    else:
        unnorm_file = os.path.join(counts_root, "03-RSEM_Counts", f"RSEM_Unnormalized_Counts{counts_suffix}.csv")
    
    # List of expected files
    expected_files = [
        unnorm_file,
        f"Normalized_Counts{assay_suffix}.csv",
        f"VST_Counts{assay_suffix}.csv"
    ]
    
    missing_files = []
    
    for file in expected_files:
        file_path = os.path.join(outdir, file)
        if not os.path.exists(file_path):
            missing_files.append(file_path)
    
    if missing_files:
        print(f"WARNING: Missing DESeq2 normalized counts files: {', '.join(missing_files)}")
        log_check_result(log_path, component, "all", "check_deseq2_normcounts_existence", "HALT", 
                         f"Missing DESeq2 normalized counts files", f"Missing files: {missing_files}")
        return False
    else:
        print(f"All DESeq2 normalized counts files found")
        log_check_result(log_path, component, "all", "check_deseq2_normcounts_existence", "GREEN", 
                         f"All DESeq2 normalized counts files found", "")
        return True

def check_deseq2_dge_existence(outdir, log_path, assay_suffix="_GLbulkRNAseq", stratum=""):
    """Check if DESeq2 DGE files exist.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        log_path: Path to the log file
        assay_suffix: Suffix to append to filenames
        
    Returns:
        bool: True if all required files exist, False otherwise
    """
    component = "dge"
    
    # Strip any stratification suffix from component name
    if "_" in os.path.basename(outdir):
        path_stratum = os.path.basename(outdir).split("_")[-1]
        if "rRNArm" in path_stratum:
            component = f"{component}_{path_stratum}"
        else:
            component = f"{component}_{path_stratum}"

    expected_files = [f"differential_expression{assay_suffix}.csv"]
    if not is_rrna_stratum(stratum):
        expected_files = [
            f"contrasts{assay_suffix}.csv",
            f"differential_expression{assay_suffix}.csv",
            f"SampleTable{assay_suffix}.csv",
        ]
    
    missing_files = []
    
    for file in expected_files:
        file_path = os.path.join(outdir, file)
        if not os.path.exists(file_path):
            missing_files.append(file_path)
    
    if missing_files:
        print(f"WARNING: Missing DESeq2 DGE files: {', '.join(missing_files)}")
        log_check_result(log_path, component, "all", "check_deseq2_dge_existence", "HALT", 
                         f"Missing DESeq2 DGE files", f"Missing files: {missing_files}")
        return False
    else:
        print(f"All DESeq2 DGE files found")
        log_check_result(log_path, component, "all", "check_deseq2_dge_existence", "GREEN", 
                         "All DESeq2 DGE files found", "")
        return True

def r_style_make_names(s: str) -> str:
    """Recreates R's make.names function for individual strings.
    This function is often used to create syntactically valid names in R which are then saved in R outputs.
    Source: https://www.rdocumentation.org/packages/base/versions/3.6.2/topics/make.names

    Args:
        s (str): A string to convert

    Returns:
        str: A string converted in the same way as R's make.names function
    """
    EXTRA_WHITELIST_CHARACTERS = "_ΩπϴλθijkuΑΒΓΔΕΖΗΘΙΚΛΜΝΞΟΠΡΣΤΥΦΧΨΩαβγδεζηθικλμνξοπρστυφχψω_µ" # Note: there are two "μμ" like characters one is greek letter mu, the other is the micro sign
    VALID_CHARACTERS = string.ascii_letters + string.digits + "." + EXTRA_WHITELIST_CHARACTERS
    REPLACEMENT_CHAR = "."
    new_string_chars = list()
    for char in s:
        if char in VALID_CHARACTERS:
            new_string_chars.append(char)
        else:
            new_string_chars.append(REPLACEMENT_CHAR)
    return "".join(new_string_chars)


def organism_part_label(value: str) -> str:
    return str(value).strip().replace(" ", "_")


def dge_file_suffix(assay_suffix, stratum=""):
    if stratum:
        return f"_{stratum}{assay_suffix}"
    return assay_suffix


def is_rrna_stratum(stratum):
    return stratum == "rRNArm" or stratum.endswith("_rRNArm")


def side_table_suffix(assay_suffix, stratum=""):
    if not is_rrna_stratum(stratum):
        return assay_suffix
    prefix = f"_{stratum}"
    return prefix.replace("_rRNArm", "", 1) + assay_suffix[len(prefix):]


def log2fc_flag_csv_name(assay_suffix):
    return f"log2fc_flag_characterization{assay_suffix}.csv"


def factor_value_columns(df):
    return [c for c in df.columns if str(c).startswith("Factor Value[") and str(c).endswith("]")]


def grouping_factor_columns(df, stratum_factor=""):
    cols = factor_value_columns(df)
    if not stratum_factor:
        return cols
    drop = f"Factor Value[{stratum_factor}]"
    return [c for c in cols if c != drop]


def filter_runsheet_to_stratum(df, stratum_factor="", stratum_value=""):
    if not stratum_factor or not stratum_value:
        return df
    factor_col = f"Factor Value[{stratum_factor}]"
    if factor_col not in df.columns:
        return df.iloc[0:0]
    want = organism_part_label(str(stratum_value).replace("_rRNArm", ""))
    return df[df[factor_col].apply(lambda x: organism_part_label(x) == want)]


class GroupFormatting(enum.Enum):
    r_make_names = enum.auto()
    ampersand_join = enum.auto()


def _is_true_flag(val) -> bool:
    return str(val).strip().lower() == "true"


def _has_tech_rep_cols(df_rs: pd.DataFrame) -> bool:
    return "Source Name" in df_rs.columns and "Has Tech Reps" in df_rs.columns


def expected_dge_sample_ids_from_runsheet(df_rs: pd.DataFrame) -> list:
    """Sample IDs expected in SampleTable/DGE after tech-rep collapse or first-rep keep."""
    if "Sample Name" not in df_rs.columns:
        raise ValueError("Runsheet missing required column: Sample Name")

    df = df_rs.reset_index(drop=True)
    sample_names = df["Sample Name"].astype(str).tolist()

    if not _has_tech_rep_cols(df):
        return sample_names

    sources = df["Source Name"].astype(str)
    has_tech = df["Has Tech Reps"].map(_is_true_flag)
    if not has_tech.any():
        return sample_names

    if int(sources.value_counts().min()) > 1:
        collapse_groups = [
            sources.iloc[i] if has_tech.iloc[i] else sample_names[i]
            for i in range(len(df))
        ]
        return list(dict.fromkeys(collapse_groups))

    samples_to_keep = []
    for src in sources.drop_duplicates().tolist():
        src_mask = sources == src
        tech_names = df.loc[src_mask & has_tech, "Sample Name"].astype(str)
        non_tech_names = df.loc[src_mask & ~has_tech, "Sample Name"].astype(str)
        if len(tech_names) > 0:
            samples_to_keep.append(tech_names.iloc[0])
        samples_to_keep.extend(non_tech_names.tolist())
    return samples_to_keep


def resolve_runsheet_row_for_sample_id(df_rs: pd.DataFrame, sample_id: str) -> pd.Series | None:
    """Map SampleTable/DGE ID → runsheet row via Sample Name, else Source Name."""
    sample_id = str(sample_id)
    matches = df_rs.loc[df_rs["Sample Name"].astype(str) == sample_id]
    if len(matches) > 0:
        return matches.iloc[0]
    if "Source Name" in df_rs.columns:
        matches = df_rs.loc[df_rs["Source Name"].astype(str) == sample_id]
        if len(matches) > 0:
            return matches.iloc[0]
    return None


def check_sample_table_against_runsheet(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq", 
                                     stratum_factor="", stratum_value=""):
    """Check if the sample table includes all samples as denoted in the runsheet.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
    
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_sample_table_against_runsheet"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    sample_table_path = os.path.join(outdir, f"SampleTable{side_table_suffix(assay_suffix, stratum_value)}.csv")
    
    # Check if sample table exists
    if not os.path.exists(sample_table_path):
        print(f"WARNING: Sample table not found: {sample_table_path}")
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                        f"Sample table not found", f"Expected at: {sample_table_path}")
        return False
    
    try:
        # Data specific preprocess
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        
        if stratum_factor and stratum_value:
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
            if df_rs.empty:
                print(f"WARNING: No samples found in runsheet for {stratum_factor}={stratum_value}")
                log_check_result(log_path, component_name, "all", check_name, "RED",
                               "No samples found in runsheet for stratum",
                               f"Stratum: {stratum_factor}={stratum_value}")
                return False

        # Ensure Sample Name column is treated as string
        df_rs['Sample Name'] = df_rs['Sample Name'].astype(str)
        
        # Read sample table and convert index to string
        df_sample = pd.read_csv(sample_table_path, index_col=0, dtype=str).sort_index()
        # Convert index to string type to ensure proper comparison
        df_sample.index = df_sample.index.astype(str)
        
        expected_set = set(str(s) for s in expected_dge_sample_ids_from_runsheet(df_rs))
        sample_index_set = set(str(idx) for idx in df_sample.index)
        extra_samples = {
            "missing_from_sampleTable": expected_set - sample_index_set,
            "extra_in_sampleTable": sample_index_set - expected_set,
        }

        if any(extra_samples.values()):
            print(f"WARNING: Sample mismatch between runsheet and sample table")
            for entry, values in extra_samples.items():
                if values:
                    print(f"  - {entry}: {values}")
            
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            f"Samples mismatched", f"Mismatched samples: {[f'{entry}:{v}' for entry, v in extra_samples.items() if v]}")
            return False

        samples_list = sorted(sample_index_set)
        stratum_info = f" for {stratum_factor}={stratum_value}" if stratum_factor and stratum_value else ""
        print(f"All {len(samples_list)} samples accounted for based on runsheet")
        log_check_result(log_path, component_name, "all", check_name, "GREEN", 
                        f"All samples accounted for based on runsheet{stratum_info}", 
                        f"Total samples: {len(samples_list)}. Sample list: {'; '.join(samples_list)}")
        return True
    
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        print(f"ERROR checking sample table against runsheet: {str(e)}\n{error_details}")
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        f"Error checking sample table", f"Error: {str(e)}")
        return False

def check_sample_table_for_correct_group_assignments(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                                  stratum_factor="", stratum_value=""):
    """Check if the sample table is assigned to the correct experimental group.
    An experimental group is defined by the Factor Value columns found in the runsheet.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
    
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_sample_table_for_correct_group_assignments"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    sample_table_path = os.path.join(outdir, f"SampleTable{side_table_suffix(assay_suffix, stratum_value)}.csv")
    
    # Check if sample table exists
    if not os.path.exists(sample_table_path):
        print(f"WARNING: Sample table not found: {sample_table_path}")
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                        f"Sample table not found", f"Expected at: {sample_table_path}")
        return False
    
    try:
        # Data specific preprocess
        df_sample = pd.read_csv(sample_table_path, index_col=0, dtype=str).sort_index()
        # Convert all column names to strings to handle numeric columns
        df_sample.columns = df_sample.columns.astype(str)
        # Convert index to string type to ensure proper comparison
        df_sample.index = df_sample.index.astype(str)
        
        # Get factor values from runsheet
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        # Ensure Sample Name is string
        df_rs['Sample Name'] = df_rs['Sample Name'].astype(str)
        
        if stratum_factor and stratum_value:
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
            if df_rs.empty:
                print(f"WARNING: No samples found in runsheet for {stratum_factor}={stratum_value}")
                log_check_result(log_path, component_name, "all", check_name, "RED",
                               "No samples found in runsheet for stratum",
                               f"Stratum: {stratum_factor}={stratum_value}")
                return False

        # Filter only Factor Value columns (organism part is a split, not a group)
        factor_cols = grouping_factor_columns(df_rs, stratum_factor)
        
        if not factor_value_columns(df_rs):
            print("WARNING: No Factor Value columns found in runsheet")
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No Factor Value columns found in runsheet", "")
            return False
        
        # If we've excluded all factors, add a warning
        if not factor_cols:
            print("WARNING: No remaining Factor Value columns found after excluding stratification factor")
            log_check_result(log_path, component_name, "all", check_name, "YELLOW", 
                           "No remaining factors for condition calculation after excluding stratification factor", 
                           f"Stratification factor '{stratum_factor}' was the only Factor Value column")
            return True
        
        if "condition" not in df_sample.columns:
            print("WARNING: Sample table missing condition column")
            log_check_result(log_path, component_name, "all", check_name, "RED",
                            "Sample table missing condition column", "")
            return False
        
        mismatch_description = {}
        unresolved = []
        for sample_id in df_sample.index:
            sample_id_str = str(sample_id)
            rs_row = resolve_runsheet_row_for_sample_id(df_rs, sample_id_str)
            if rs_row is None:
                unresolved.append(sample_id_str)
                continue
            expected_condition = r_style_make_names(
                "...".join(safe_list_to_str([rs_row[col] for col in factor_cols]))
            )
            actual_condition = str(df_sample.loc[sample_id, "condition"])
            if actual_condition != expected_condition:
                mismatch_description[sample_id_str] = (
                    f"{actual_condition} <--SAMPLETABLE : RUNSHEET--> {expected_condition}"
                )
        
        if unresolved:
            print(f"WARNING: Could not resolve SampleTable IDs in runsheet: {unresolved}")
            log_check_result(log_path, component_name, "all", check_name, "RED",
                            "SampleTable IDs not found in runsheet Sample Name or Source Name",
                            f"Unresolved: {unresolved}")
            return False
        
        if mismatch_description:
            print("WARNING: Mismatch in expected conditions based on runsheet")
            for sample, mismatch in mismatch_description.items():
                print(f"  - {sample}: {mismatch}")
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "Mismatch in expected conditions", f"Mismatched rows: {mismatch_description}")
            return False

        condition_to_samples = {}
        for sample, row in df_sample.iterrows():
            condition_to_samples.setdefault(row["condition"], []).append(str(sample))
        group_details = [
            f"{condition}: {'; '.join(sorted(samples))}"
            for condition, samples in sorted(condition_to_samples.items())
        ]
        stratum_info = f" for {stratum_factor}={stratum_value}" if stratum_factor and stratum_value else ""
        print(f"Conditions are formatted and assigned correctly for all {len(df_sample)} samples{stratum_info}")
        log_check_result(log_path, component_name, "all", check_name, "GREEN", 
                        f"Conditions are formatted and assigned correctly{stratum_info}", 
                        f"Sample to group assignments: {'; '.join(group_details)}")
        return True
    
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        print(f"ERROR checking sample table group assignments: {str(e)}\n{error_details}")
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        f"Error checking group assignments", f"Error: {str(e)}")
        return False

def _part_outputs_present(outdir, safe_val):
    markers = (
        f"Normalized_Counts_{safe_val}",
        f"differential_expression_{safe_val}",
        f"SampleTable_{safe_val}",
    )
    for d in (
        os.path.join(outdir, "04-DESeq2_NormCounts"),
        os.path.join(outdir, "05-DESeq2_DGE"),
    ):
        if not os.path.isdir(d):
            continue
        for fn in os.listdir(d):
            if any(fn.startswith(m) for m in markers):
                return True
    return False


def detect_stratification_factors(outdir, runsheet_path):
    """Auto-detect if the analysis is stratified based on directory structure.
    
    Args:
        outdir: Output directory path
        runsheet_path: Path to the runsheet CSV file
        
    Returns:
        tuple: (factor_name, factor_values) or (None, []) if no stratification detected
    """
    df = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
    
    # Get all Factor Value columns
    factor_cols = [col for col in df.columns if col.startswith("Factor Value[")]
    potential_factors = {}
    
    for col in factor_cols:
        # Extract factor name
        factor_name = col.replace("Factor Value[", "").replace("]", "")
        unique_values = df[col].unique()
        
        for val in unique_values:
            safe_val = organism_part_label(str(val))
            if not _part_outputs_present(outdir, safe_val):
                continue
            if factor_name not in potential_factors:
                potential_factors[factor_name] = []
            potential_factors[factor_name].append(safe_val)
    
    # Return the factor with the most matching directories
    if potential_factors:
        factor, values = max(potential_factors.items(), key=lambda x: len(x[1]))
        return factor, values
    return None, []

def get_factor_stratified_paths(outdir, runsheet_path, target_factor=""):
    """Identify stratification factors and return the corresponding directory paths.
    
    Args:
        outdir: Output directory path
        runsheet_path: Path to the runsheet CSV file
        target_factor: Factor name to stratify by (if empty, auto-detect or use standard paths)
    
    Returns:
        dict: Dictionary mapping factor values to their directory paths.
              If no stratification is needed, returns a single entry with empty key.
    """
    # If no target factor specified, try to auto-detect
    if not target_factor:
        factor, values = detect_stratification_factors(outdir, runsheet_path)
        if factor:
            print(f"Auto-detected stratification by factor: '{factor}' with values: {values}")
            target_factor = factor
    
    # If still no factor or couldn't detect, return standard paths
    if not target_factor:
        return {"": {"norm_counts": os.path.join(outdir, "04-DESeq2_NormCounts"),
                     "dge": os.path.join(outdir, "05-DESeq2_DGE")}}
    
    # Read runsheet to identify values for target factor
    df = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
    factor_col = f"Factor Value[{target_factor}]"
    
    if factor_col not in df.columns:
        print(f"Warning: Stratification factor '{target_factor}' not found in runsheet")
        return {"": {"norm_counts": os.path.join(outdir, "04-DESeq2_NormCounts"),
                     "dge": os.path.join(outdir, "05-DESeq2_DGE")}}
    
    std_norm_path = os.path.join(outdir, "04-DESeq2_NormCounts")
    std_dge_path = os.path.join(outdir, "05-DESeq2_DGE")
    result = {}

    for value in df[factor_col].unique():
        if not str(value).strip():
            continue
        safe_value = organism_part_label(str(value))
        result[safe_value] = {"norm_counts": std_norm_path, "dge": std_dge_path}
        rrna = f"{safe_value}_rRNArm"
        if _part_outputs_present(outdir, rrna):
            result[rrna] = {"norm_counts": std_norm_path, "dge": std_dge_path}

    return result

def print_summary(check_results, vv_log_path, overall_status="GREEN"):
    """Print a summary of the verification and validation checks.
    
    Args:
        check_results: Dictionary of check results
        vv_log_path: Path to the log file
        overall_status: Overall status (GREEN, YELLOW, RED)
        
    Returns:
        bool: True if there are no RED status checks, False otherwise
    """
    print("\n" + "="*80)
    print("VERIFICATION AND VALIDATION SUMMARY")
    print("="*80)

    status_counts = {
        "GREEN": 0,
        "YELLOW": 0,
        "RED": 0
    }
    
    # Read and process the VV log
    try:
        # Allow large fields (default limit is 128KB)
        csv.field_size_limit(max(csv.field_size_limit(), 10_000_000))
        with open(vv_log_path, 'r') as f:
            reader = csv.DictReader(f)
            log_entries = list(reader)
        
        component_status = {}
        check_status = {}
        
        for entry in log_entries:
            component = entry['component']
            check = entry['check_name']
            status = entry['status']
            
            if status in status_counts:
                status_counts[status] += 1
            
            # Track status by component
            if component not in component_status:
                component_status[component] = {
                    "GREEN": 0,
                    "YELLOW": 0,
                    "RED": 0
                }
            component_status[component][status] += 1
            
            # Track status by check
            if check not in check_status:
                check_status[check] = {
                    "GREEN": 0,
                    "YELLOW": 0,
                    "RED": 0
                }
            check_status[check][status] += 1
        
        # Print status counts
        print(f"\nOverall Status: {overall_status}")
        print(f"Total Checks: {sum(status_counts.values())}")
        print(f"GREEN: {status_counts['GREEN']}")
        print(f"YELLOW: {status_counts['YELLOW']}")
        print(f"RED: {status_counts['RED']}")
        
        # Print component status
        print("\nStatus by Component:")
        for component, counts in component_status.items():
            total = sum(counts.values())
            status = "GREEN" if counts["RED"] == 0 else "RED"
            print(f"  {component}: {status} (GREEN: {counts['GREEN']}, YELLOW: {counts['YELLOW']}, RED: {counts['RED']})")
        
        # Print check status
        print("\nStatus by Check:")
        for check, counts in check_status.items():
            total = sum(counts.values())
            status = "GREEN" if counts["RED"] == 0 else "RED"
            print(f"  {check}: {status} (GREEN: {counts['GREEN']}, YELLOW: {counts['YELLOW']}, RED: {counts['RED']})")
        
        # Print specific check results
        print("\nSpecific Check Results:")
        
        check_display_names = {
            "file_existence_check": "DESeq2 NormCounts Existence",
            "dge_existence_check": "DESeq2 DGE Results Existence",
            "sample_table_check": "Sample Table Against Runsheet",
            "group_assignments_check": "Sample Table Group Assignments",
            "annotation_columns_check": "DGE Table Annotation Columns",
            "sample_columns_check": "DGE Table Sample Columns",
            "sample_columns_constraints_check": "DGE Table Sample Columns Constraints",
            "contrasts_headers_check": "Contrasts Table Headers",
            "contrasts_rows_check": "Contrasts Table Rows",
        }
        
        for check, result in check_results.items():
            if check != "overall":  # Skip the overall result
                display_name = check_display_names.get(check, check)
                result_str = "PASS" if result else "FAIL"
                status = "GREEN" if result else "RED"
                print(f"  {display_name}: {result_str} ({status})")
        
    except Exception as e:
        print(f"Error processing VV log: {str(e)}")
    
    print("\n" + "="*80)
    print(f"V&V log written to: {vv_log_path}")
    print("="*80 + "\n")
    
    # Return True if no RED statuses
    return status_counts.get('RED', 0) == 0

def check_contrasts_table_headers(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                               stratum_factor="", stratum_value=""):
    """Check if the contrasts table headers include expected comparisons from the runsheet.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_contrasts_table_headers"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # Look for contrasts table with the correct filename pattern
    contrasts_table_path = os.path.join(outdir, f"contrasts{side_table_suffix(assay_suffix, stratum_value)}.csv")
    
    # Check if contrasts table exists
    if not os.path.exists(contrasts_table_path):
        message = f"Contrasts table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                        message, f"Expected at: {contrasts_table_path}")
        return False
    
    try:
        # Get expected groups from runsheet
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
            
        factor_col_names = factor_value_columns(df_rs)
        df_rs = safe_str_conversion(df_rs, factor_col_names)
        
        # Filter runsheet by stratum if needed
        if stratum_factor and stratum_value:
            factor_col = f"Factor Value[{stratum_factor}]"
            if factor_col not in df_rs.columns:
                log_check_result(log_path, component_name, "all", check_name, "RED", 
                                f"Stratification factor column not found in runsheet", 
                                f"Expected column: {factor_col}")
                return False
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
        
        # Check if we have any samples after filtering
        if df_rs.empty:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No samples found in runsheet after filtering", 
                            f"Stratum factor: {stratum_factor}, Stratum value: {stratum_value}")
            return False
        
        group_cols = grouping_factor_columns(df_rs, stratum_factor)
        unique_factor_combinations = df_rs[group_cols].drop_duplicates()
        
        # Format each combination like dp_tools does
        formatted_groups = []
        for _, row in unique_factor_combinations.iterrows():
            group = f"({' & '.join(row)})"
            formatted_groups.append(group)
        
        # Generate expected comparisons (all pairwise permutations)
        import itertools
        expected_comparisons = [
            f"{g1}v{g2}"
            for g1, g2 in itertools.permutations(formatted_groups, 2)
        ]
        
        # Read the contrasts table
        df_contrasts = pd.read_csv(contrasts_table_path, index_col=0, keep_default_na=False)
        actual_comparisons = list(df_contrasts.columns)
        
        # Check if expected comparisons match actual comparisons
        differences = set(expected_comparisons).symmetric_difference(set(df_contrasts.columns))
        
        if not differences:
            status = "GREEN"
            message = "Contrasts table headers match expected comparisons"
            
            details = f"Found {len(expected_comparisons)} expected comparisons. Expected comparisons: {format_limited_list(expected_comparisons)}. Actual comparisons: {format_limited_list(actual_comparisons)}. All expected comparisons were found in the contrasts table."
            
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return True
        else:
            print(f"WARNING: Contrasts table headers do not match expected comparisons")
            print(f"  - Expected: {expected_comparisons}")
            print(f"  - Actual: {actual_comparisons}")
            print(f"  - Missing: {differences}")
            print(f"  - Extra: {differences}")
            
            missing = sorted(set(expected_comparisons) - set(actual_comparisons))
            extra = sorted(set(actual_comparisons) - set(expected_comparisons))
            details = f"Differences found between expected and actual comparisons. Expected comparisons: {format_limited_list(expected_comparisons)}. Actual comparisons: {format_limited_list(actual_comparisons)}. Missing comparisons: {format_limited_list(missing) if missing else 'None'}. Extra comparisons: {format_limited_list(extra) if extra else 'None'}."
            
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                             "Contrasts table headers do not match expected comparisons", details)
            return False
        
    except Exception as e:
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking contrasts table headers", str(e))
        return False

def check_contrasts_table_rows(outdir, log_path, assay_suffix="_GLbulkRNAseq",
                           stratum_factor="", stratum_value=""):
    """Check if the contrasts table rows match expected formatting.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_contrasts_table_rows"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # Look for contrasts table with the correct filename pattern
    contrasts_table_path = os.path.join(outdir, f"contrasts{side_table_suffix(assay_suffix, stratum_value)}.csv")
    
    # Check if contrasts table exists
    if not os.path.exists(contrasts_table_path):
        message = f"Contrasts table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                        message, f"Expected at: {contrasts_table_path}")
        return False
    
    try:
        # Read the contrasts table
        df_contrasts = pd.read_csv(contrasts_table_path, index_col=0, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_contrasts.columns = df_contrasts.columns.astype(str)
        
        def _get_groups_from_comparisons(s: str) -> set:
            """Extracts group names from a comparison string like 'G1vG2'.
            
            Args:
                s: Comparison string (e.g., '(Group1 & Factor2)v(Group2 & Factor2)')
                
            Returns:
                set: Set of group names
            """
            # Check if the format is '(G1)v(G2)' or just 'G1vG2'
            if '(' in s and ')v(' in s:
                g1, g2 = s.split(")v(")
                g1 = g1[1:]  # Remove leading parenthesis
                g2 = g2[:-1]  # Remove trailing parenthesis
            else:
                parts = s.split('v')
                # If there are multiple 'v's, we need to handle carefully
                if len(parts) != 2:
                    # This is likely malformed, but try to extract meaningful parts
                    g1, g2 = parts[0], parts[-1]
                else:
                    g1, g2 = parts
            
            # Handle special characters used in R formatting
            g1 = r_style_make_names(g1.replace(" & ", "..."))
            g2 = r_style_make_names(g2.replace(" & ", "..."))
            
            return {g1, g2}
        
        bad_columns = {}
        column_details = []
        
        for col_name, col_series in df_contrasts.items():
            try:
                # Get expected groups from the column name
                expected_values = _get_groups_from_comparisons(col_name)
                col_values = set(col_series.astype(str))
                
                # Record details for this column
                column_details.append(f"Column '{col_name}': Expected values: {', '.join(expected_values)}, Actual values: {', '.join(col_values)}")
                
                # Check if the column values match the expected values
                if expected_values != col_values:
                    # Sometimes R makes additional transformations to the names
                    # Let's check if the differences are just formatting issues
                    normalized_expected = {val.lower().replace('.', '') for val in expected_values}
                    normalized_actual = {val.lower().replace('.', '') for val in col_values}
                    
                    if normalized_expected != normalized_actual:
                        bad_columns[col_name] = {
                            "expected": expected_values,
                            "actual": col_values
                        }
            except Exception as e:
                # If parsing fails for a column, log it as a bad column
                column_details.append(f"Column '{col_name}': Error parsing expected values: {str(e)}")
                bad_columns[col_name] = {
                    "expected": f"Could not determine expected values: {str(e)}",
                    "actual": set(col_series)
                }
        
        if not bad_columns:
            print(f"Contrasts table rows match expected formatting")
            details = f"All {len(df_contrasts.columns)} comparisons have correct formatting. " + format_limited_list(column_details, sep="; ")
            log_check_result(log_path, component_name, "all", check_name, "GREEN", 
                           "Contrasts table rows match expected formatting", details)
            return True
        else:
            print(f"WARNING: Contrasts table rows have formatting issues")
            
            # Prepare detailed error message
            error_details = []
            for col in bad_columns:
                info = bad_columns[col]
                error_details.append(
                    f"Column '{col}': Expected values: {'; '.join(str(x) for x in info['expected'])}, "
                    f"Actual values: {'; '.join(str(x) for x in info['actual'])}"
                )
            
            details = f"{len(bad_columns)} of {len(df_contrasts.columns)} columns have formatting issues: " + format_limited_list(error_details, sep="; ") + "; All column details: " + format_limited_list(column_details, sep="; ")
        
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Contrasts table rows do not match expected formatting", details)
        
        return False
        
    except Exception as e:
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking contrasts table rows", str(e))
        return False

def check_dge_table_annotation_columns_exist(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                        stratum_factor="", stratum_value=""):
    """Check if the DGE table includes annotation columns beyond just the gene ID.
    
    This verifies that the annotation module of the pipeline ran successfully by adding
    annotation columns (like SYMBOL, GENENAME, etc.) to the DGE table.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_annotation_columns_exist"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # First get sample names from runsheet to identify which columns are samples
    try:
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        # Ensure Sample Name column is string
        df_rs['Sample Name'] = df_rs['Sample Name'].astype(str)
        
        # Filter runsheet by stratum if needed
        if stratum_factor and stratum_value:
            factor_col = f"Factor Value[{stratum_factor}]"
            if factor_col not in df_rs.columns:
                log_check_result(log_path, component_name, "all", check_name, "RED", 
                                f"Stratification factor column not found in runsheet", 
                                f"Expected column: {factor_col}")
                return False
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
        
        # Check if we have any samples after filtering
        if df_rs.empty:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No samples found in runsheet after filtering", 
                            f"Stratum factor: {stratum_factor}, Stratum value: {stratum_value}")
            return False
        
        # Get sample names as strings
        sample_names = set(str(name) for name in df_rs['Sample Name'])
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error parsing runsheet", f"{str(e)}\n{error_details}")
        return False
    
    # Get DGE table paths with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                        message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # Read the DGE table
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        # Convert all column names to strings to handle numeric columns
        df_dge.columns = df_dge.columns.astype(str)
        
        # Identify columns that are not sample names
        all_columns = list(df_dge.columns)
        
        # The first column is typically the gene ID column
        gene_id_column = all_columns[0]
        
        # Identify sample columns by finding which column names match sample names from runsheet
        # Ensure both are strings for comparison
        sample_columns = [col for col in all_columns if str(col) in sample_names]
        
        # If we can't find any sample columns based on runsheet, fallback to heuristic
        if not sample_columns:
            # Check if we have numeric columns that might be sample IDs
            numeric_columns = [col for col in all_columns 
                              if col.isdigit() or (col and col[0].isdigit())]
            if numeric_columns:
                sample_columns = numeric_columns
                print(f"Using numeric columns as sample IDs: {sample_columns}")
        
        if not sample_columns:
            # Last resort: Look for columns that follow a common pattern for sample names
            sample_columns = [col for col in all_columns if "Rep" in col or "_R" in col]
        
        if not sample_columns:
            status = "RED"
            message = "Could not identify sample columns in DGE table"
            details = f"Available columns: {', '.join(all_columns)}"
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        
        # Find the index of the first sample column
        first_sample_idx = min([all_columns.index(col) for col in sample_columns])
        
        # Get annotation columns (between gene ID and first sample)
        annotation_columns = all_columns[1:first_sample_idx]
        
        if not annotation_columns:
            status = "RED"
            message = "No annotation columns found in DGE table"
            details = f"Gene ID column: {gene_id_column}; No annotation columns were found between gene ID and sample columns."
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        else:
            # Found mandatory annotation columns
            print(f"Found {len(annotation_columns)} annotation columns in DGE table")
            log_check_result(log_path, component_name, "all", check_name, "GREEN", 
                           f"Found {len(annotation_columns)} annotation columns in DGE table", 
                           f"Gene ID column: {gene_id_column}; Annotation columns: {'; '.join(annotation_columns)}")
            return True
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking annotation columns", f"{str(e)}\n{error_details}")
        return False

def check_dge_table_sample_columns_exist(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                          stratum_factor="", stratum_value=""):
    """Check if all sample columns from the runsheet exist in the DGE table.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_sample_columns_exist"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # First get sample names from runsheet
    try:
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        # Ensure Sample Name column is string
        df_rs['Sample Name'] = df_rs['Sample Name'].astype(str)
        
        # Filter runsheet by stratum if needed
        if stratum_factor and stratum_value:
            factor_col = f"Factor Value[{stratum_factor}]"
            if factor_col not in df_rs.columns:
                log_check_result(log_path, component_name, "all", check_name, "RED", 
                                f"Stratification factor column not found in runsheet", 
                                f"Expected column: {factor_col}")
                return False
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
        
        # Check if we have any samples after filtering
        if df_rs.empty:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No samples found in runsheet after filtering", 
                            f"Stratum factor: {stratum_factor}, Stratum value: {stratum_value}")
            return False
        
        expected_samples = set(str(s) for s in expected_dge_sample_ids_from_runsheet(df_rs))
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error parsing runsheet", f"{str(e)}\n{error_details}")
        return False
    
    # Get DGE table path with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                        message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # Read the DGE table
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        # Convert all column names to strings to handle numeric columns
        df_dge.columns = df_dge.columns.astype(str)
        
        existing_samples = set(col for col in df_dge.columns if str(col) in expected_samples)
        
        # If we didn't find any samples, check if we have numeric columns
        if not existing_samples:
            numeric_columns = [col for col in df_dge.columns 
                              if str(col).isdigit() or (col and str(col)[0].isdigit())]
            if numeric_columns and all(sample.isdigit() for sample in expected_samples):
                # If the expected samples are numbers, try numeric comparison
                expected_num = set(int(s) for s in expected_samples if s.isdigit())
                numeric_cols_int = set(int(c) for c in numeric_columns if str(c).isdigit())
                # Add any matches to existing_samples
                for match in expected_num & numeric_cols_int:
                    existing_samples.add(str(match))
        
        # Calculate missing samples
        missing_samples = expected_samples - existing_samples
        
        if not missing_samples:
            status = "GREEN"
            message = "All sample columns present in DGE table"
            details = f"Found all {len(expected_samples)} expected sample names in the DGE table."
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return True
        else:
            status = "RED"
            message = "Some sample columns missing from DGE table"
            details = (
                f"{len(missing_samples)} of {len(expected_samples)} expected sample columns "
                f"are missing from the DGE table. Missing columns: {'; '.join(sorted(missing_samples))}"
            )
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking sample columns", f"{str(e)}\n{error_details}")
        return False

def check_dge_table_sample_columns_constraints(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                          stratum_factor="", stratum_value=""):
    """Check if the sample columns in the DGE table meet value constraints.
    
    Specifically, this checks that all count values in sample columns are >= 0.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_sample_columns_constraints"
    
    # Define the minimum allowed count value
    MINIMUM_COUNT = 0
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # First get sample names from runsheet
    try:
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        # Ensure Sample Name column is string
        df_rs['Sample Name'] = df_rs['Sample Name'].astype(str)
        
        # Filter runsheet by stratum if needed
        if stratum_factor and stratum_value:
            factor_col = f"Factor Value[{stratum_factor}]"
            if factor_col not in df_rs.columns:
                log_check_result(log_path, component_name, "all", check_name, "RED", 
                                f"Stratification factor column not found in runsheet", 
                                f"Expected column: {factor_col}")
                return False
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
        
        # Check if we have any samples after filtering
        if df_rs.empty:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No samples found in runsheet after filtering", 
                            f"Stratum factor: {stratum_factor}, Stratum value: {stratum_value}")
            return False
        
        expected_sample_names = [str(s) for s in expected_dge_sample_ids_from_runsheet(df_rs)]
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error parsing runsheet", f"{str(e)}\n{error_details}")
        return False
    
    # Get DGE table path with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                        message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # Read the DGE table
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        # Convert all column names to strings to handle numeric columns
        df_dge.columns = df_dge.columns.astype(str)
        
        expected_set = set(expected_sample_names)
        sample_columns = [col for col in df_dge.columns if str(col) in expected_set]
        
        # If we didn't find any samples, check if we have numeric columns
        if not sample_columns:
            numeric_samples = [s for s in expected_sample_names if s.isdigit()]
            if numeric_samples:
                sample_columns = [col for col in df_dge.columns 
                                 if str(col).isdigit() and str(col) in numeric_samples]
        
        if not sample_columns:
            status = "RED"
            message = "No sample columns found in DGE table"
            details = f"Could not identify sample columns among: {', '.join(df_dge.columns[:10])}..."
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        
        # Filter to only include sample columns
        df_dge_samples = df_dge[sample_columns]
        
        # Check if all values in each column meet the minimum count constraint
        columns_with_issues = []
        min_values = {}
        
        for col in sample_columns:
            if not (df_dge_samples[col] >= MINIMUM_COUNT).all():
                columns_with_issues.append(col)
                min_val = float(df_dge_samples[col].min())  # Convert numpy type to Python float
                min_values[col] = min_val
        
        constraint_description = f"All counts are greater than or equal to {MINIMUM_COUNT}"
        
        if not columns_with_issues:
            status = "GREEN"
            message = "All sample columns meet the minimum count constraint"
            details = f"All {len(sample_columns)} sample columns satisfy: {constraint_description}"
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return True
        else:
            status = "RED"
            message = "Some sample columns have values below the minimum count constraint"
            details = f"{len(columns_with_issues)} of {len(sample_columns)} sample columns with counts below {MINIMUM_COUNT}: {'; '.join(columns_with_issues)}"
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking sample columns", f"{str(e)}\n{error_details}")
        return False

def check_dge_table_group_columns_exist(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                    stratum_factor="", stratum_value=""):
    """Check if all group summary statistic columns exist in the DGE table.
    
    This includes columns with prefixes 'Group.Mean_' and 'Group.Stdev_' for each experimental group.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_group_columns_exist"
    
    # Define the group column prefixes
    GROUP_PREFIXES = ["Group.Mean_", "Group.Stdev_"]
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # Get DGE table path with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                      message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # First get expected groups from runsheet
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        
        # Filter runsheet by stratum if needed
        if stratum_factor and stratum_value:
            factor_col = f"Factor Value[{stratum_factor}]"
            if factor_col not in df_rs.columns:
                log_check_result(log_path, component_name, "all", check_name, "RED", 
                                f"Stratification factor column not found in runsheet", 
                                f"Expected column: {factor_col}")
                return False
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
        
        # Check if we have any samples after filtering
        if df_rs.empty:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No samples found in runsheet after filtering", 
                            f"Stratum factor: {stratum_factor}, Stratum value: {stratum_value}")
            return False
        
        # Extract factor value columns from runsheet (exclude split factor)
        factor_cols = grouping_factor_columns(df_rs, stratum_factor)
        
        expected_ids = expected_dge_sample_ids_from_runsheet(df_rs)
        groups = {}
        for sample_id in expected_ids:
            row = resolve_runsheet_row_for_sample_id(df_rs, sample_id)
            if row is None:
                continue
            factors = [row[col] for col in factor_cols]
            r_style_group = "...".join(safe_list_to_str(factors))
            paren_style_group = f"({' & '.join(safe_list_to_str(factors))})"
            if r_style_group not in groups:
                groups[r_style_group] = paren_style_group
        
        group_names = sorted(groups.values())
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        dge_columns = set(df_dge.columns)
        
        missing_columns = []
        for prefix in GROUP_PREFIXES:
            for r_style_group, paren_style_group in groups.items():
                paren_col = f"{prefix}{paren_style_group}"
                dot_col = f"{prefix}{r_style_group}"
                if paren_col not in dge_columns and dot_col not in dge_columns:
                    missing_columns.append(paren_col)
        
        if not missing_columns:
            status = "GREEN"
            message = "All group summary statistic columns present in DGE table"
            log_check_result(log_path, component_name, "all", check_name, "GREEN", 
                           "All group summary statistic columns present in DGE table",
                           f"Found {'; '.join(GROUP_PREFIXES)} columns for {len(group_names)} groups: {'; '.join(group_names)}")
            return True
        else:
            status = "RED"
            message = "Missing group summary statistic columns in DGE table"
            
            # Simplified error message
            details = f"Missing columns: {', '.join(missing_columns[:5])}"
            if len(missing_columns) > 5:
                details += f" and {len(missing_columns) - 5} more"
            
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        
    except Exception as e:
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking group columns", str(e))
        return False

def check_dge_table_group_columns_constraints(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                     stratum_factor="", stratum_value=""):
    """Check if the group statistics columns in the DGE table meet value constraints.
    
    Group statistics columns include Group.Mean_* and Group.Stdev_* for each group.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_group_columns_constraints"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # First get sample names from runsheet
    try:
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        # Ensure Sample Name column is string
        df_rs['Sample Name'] = df_rs['Sample Name'].astype(str)
        
        # Filter runsheet by stratum if needed
        if stratum_factor and stratum_value:
            factor_col = f"Factor Value[{stratum_factor}]"
            if factor_col not in df_rs.columns:
                log_check_result(log_path, component_name, "all", check_name, "RED", 
                                f"Stratification factor column not found in runsheet", 
                                f"Expected column: {factor_col}")
                return False
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
        
        # Check if we have any samples after filtering
        if df_rs.empty:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No samples found in runsheet after filtering", 
                            f"Stratum factor: {stratum_factor}, Stratum value: {stratum_value}")
            return False
        
        expected_sample_names = [str(s) for s in expected_dge_sample_ids_from_runsheet(df_rs)]
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error parsing runsheet", f"{str(e)}\n{error_details}")
        return False
    
    # Get group information
    try:
        # Read sample table to get group assignments
        sample_table_path = os.path.join(outdir, f"SampleTable{side_table_suffix(assay_suffix, stratum_value)}.csv")
        if not os.path.exists(sample_table_path):
            log_check_result(log_path, component_name, "all", check_name, "HALT", 
                           "Sample table not found", 
                           f"Expected at: {sample_table_path}")
            return False
            
        df_sample_table = pd.read_csv(sample_table_path, keep_default_na=False)
        # Convert all column names to strings
        df_sample_table.columns = df_sample_table.columns.astype(str)
        
        if "condition" not in df_sample_table.columns:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                           "Condition column missing in sample table", 
                           f"Expected columns: condition")
            return False
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                       "Error processing sample table", f"{str(e)}\n{error_details}")
        return False
    
    # Get DGE table path with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                       message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # Read the DGE table
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        
        missing_samples = [s for s in expected_sample_names if s not in df_dge.columns]
        
        if missing_samples:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                           "Missing samples in DGE table", 
                           f"Cannot check group statistics; the following samples are missing: {'; '.join(missing_samples)}")
            return False
        
        group_mean_cols = [col for col in df_dge.columns if col.startswith("Group.Mean_")]
        group_stdev_cols = [col for col in df_dge.columns if col.startswith("Group.Stdev_")]
        
        if not group_mean_cols:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                           "No Group.Mean_ columns found in DGE table", 
                           f"Expected columns not found")
            return False
        
        # Check that every Group.Mean_ has a corresponding Group.Stdev_
        missing_stdev_cols = []
        for mean_col in group_mean_cols:
            expected_stdev_col = mean_col.replace("Group.Mean_", "Group.Stdev_")
            if expected_stdev_col not in df_dge.columns:
                missing_stdev_cols.append(expected_stdev_col)
        
        if missing_stdev_cols:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                           "Missing Group.Stdev_ columns for existing Group.Mean_ columns", 
                           f"Missing: {', '.join(missing_stdev_cols)}")
            return False
        
        # Check if the mean columns have no null values and are non-negative
        mean_violations = []
        for col in group_mean_cols:
            if df_dge[col].dtype == 'object':
                df_dge[col] = df_dge[col].replace(['NA', 'None', ''], pd.NA)
            df_dge[col] = pd.to_numeric(df_dge[col], errors='coerce')
            if df_dge[col].isnull().any():
                mean_violations.append(f"{col}: {df_dge[col].isnull().sum()} null values")
            elif not pd.api.types.is_numeric_dtype(df_dge[col]):
                mean_violations.append(f"{col}: not numeric (dtype={df_dge[col].dtype})")
            elif (df_dge[col] < 0).any():
                mean_violations.append(f"{col}: {(df_dge[col] < 0).sum()} negative values")
        
        # Check if the stdev columns have no null values and are non-negative
        stdev_violations = []
        for col in group_stdev_cols:
            if df_dge[col].dtype == 'object':
                df_dge[col] = df_dge[col].replace(['NA', 'None', ''], pd.NA)
            df_dge[col] = pd.to_numeric(df_dge[col], errors='coerce')
            if df_dge[col].isnull().all():
                # Still RED; often n=1 groups where R sd returns NA
                stdev_violations.append(f"{col}: entirely NA (often n=1 groups)")
            elif df_dge[col].isnull().any():
                stdev_violations.append(f"{col}: {df_dge[col].isnull().sum()} null values")
            elif not pd.api.types.is_numeric_dtype(df_dge[col]):
                stdev_violations.append(f"{col}: not numeric (dtype={df_dge[col].dtype})")
            elif (df_dge[col] < 0).any():
                stdev_violations.append(f"{col}: {(df_dge[col] < 0).sum()} negative values")
        
        all_violations = mean_violations + stdev_violations
        if all_violations:
            status = "RED"
            msg_type = "mean" if mean_violations and not stdev_violations else "stdev" if stdev_violations and not mean_violations else "mean and stdev"
            message = f"Group {msg_type} column(s) contain null or non-numeric or negative values"
            details = "; ".join(all_violations)
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        
        status = "GREEN"
        message = "All group summary statistic columns meet constraints"
        details = f"Group mean and standard deviation columns for {len(group_mean_cols)} groups have no null or negative values"
        log_check_result(log_path, component_name, "all", check_name, status, message, details)
        return True
        
    except Exception as e:
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                       "Error checking group columns", str(e))
        return False

def check_dge_table_comparison_statistical_columns_exist(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                                stratum_factor="", stratum_value=""):
    """Check if all comparison statistical columns exist in the DGE table.
    
    This includes columns with prefixes 'Log2fc_', 'Stat_', 'P.value_', and 'Adj.p.value_' 
    for each pairwise group comparison.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_comparison_statistical_columns_exist"
    
    # Define the comparison statistical column prefixes
    COMPARISON_PREFIXES = ["Log2fc_", "Stat_", "P.value_", "Adj.p.value_"]
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # Get DGE table path with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                       message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # First get expected groups from runsheet
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        
        # Filter runsheet by stratum if needed
        if stratum_factor and stratum_value:
            factor_col = f"Factor Value[{stratum_factor}]"
            if factor_col not in df_rs.columns:
                log_check_result(log_path, component_name, "all", check_name, "RED", 
                                f"Stratification factor column not found in runsheet", 
                                f"Expected column: {factor_col}")
                return False
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
        
        # Check if we have any samples after filtering
        if df_rs.empty:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No samples found in runsheet after filtering", 
                            f"Stratum factor: {stratum_factor}, Stratum value: {stratum_value}")
            return False
        
        # Extract factor value columns from runsheet (exclude split factor)
        factor_cols = grouping_factor_columns(df_rs, stratum_factor)
        
        # Group samples by their factor combinations
        groups = {}
        for _, row in df_rs.iterrows():
            factors = [row[col] for col in factor_cols]
            
            # Format in two ways: one with dots (for R-style) and one with parentheses and ampersands
            r_style_group = "...".join(safe_list_to_str(factors))
            paren_style_group = f"({' & '.join(safe_list_to_str(factors))})"
            
            if r_style_group not in groups:
                groups[r_style_group] = paren_style_group
        
        # Create a sorted list of group display names for reporting
        group_names = sorted([paren_style for paren_style in groups.values()])
        
        # Generate all pairwise comparisons between groups
        expected_comparisons = []
        for g1, g2 in itertools.permutations(group_names, 2):
            comparison = f"{g1}v{g2}"
            expected_comparisons.append(comparison)
        
        # Generate expected column names
        expected_columns = []
        for prefix in COMPARISON_PREFIXES:
            for comparison in expected_comparisons:
                expected_columns.append(f"{prefix}{comparison}")
        
        # Read DGE table and check for expected columns
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        dge_columns = set(df_dge.columns)
        
        # Find missing columns
        missing_columns = [col for col in expected_columns if col not in dge_columns]
        
        if not missing_columns:
            status = "GREEN"
            message = "All comparison statistical columns present in DGE table"
            log_check_result(log_path, component_name, "all", check_name, status, message, 
                            f"Found all statistical columns with prefixes: {'; '.join(COMPARISON_PREFIXES)} for {len(expected_comparisons)} comparisons: {format_limited_list(expected_comparisons)}")
            return True
        else:
            status = "RED"
            message = "Missing comparison statistical columns in DGE table"
            details = f"Missing these statistical columns: {', '.join(missing_columns[:5])}"
            if len(missing_columns) > 5:
                details += f" and {len(missing_columns) - 5} more"
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        
    except Exception as e:
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking comparison statistical columns", str(e))
        return False

def nonNull(series):
    """Check if a pandas Series has no null values.
    
    Args:
        series: Pandas Series to check
        
    Returns:
        bool: True if no null values, False otherwise
    """
    return not series.isnull().any()

def nonNegative(series):
    """Check if a pandas Series has only non-negative values (ignoring nulls).
    
    Args:
        series: Pandas Series to check
        
    Returns:
        bool: True if all non-null values are non-negative, False otherwise
    """
    return ((series >= 0) | (series.isnull())).all()

def onlyAllowedValues(series, allowed_values):
    """Check if a pandas Series contains only allowed values (ignoring nulls).
    
    Args:
        series: Pandas Series to check
        allowed_values: List of allowed values
        
    Returns:
        bool: True if all non-null values are in allowed_values, False otherwise
    """
    return ((series.isin(allowed_values)) | (series.isnull())).all()

def utils_common_constraints_on_dataframe(df, constraints):
    """Apply common constraints to a dataframe.
    
    Args:
        df: Pandas DataFrame
        constraints: List of tuples (column_set, constraint_dict)
            where column_set is a set of column names and constraint_dict defines the constraints
            
    Returns:
        dict: Dictionary of failed constraints with lists of column names
    """
    issues = {
        "Failed non null constraint": [],
        "Failed non negative constraint": [],
        "Failed allowed values constraint": []
    }
    
    for (col_set, col_constraints) in constraints:
        # Make a copy to avoid modifying the original
        constraints_copy = col_constraints.copy()
        
        # Only include columns that exist in the dataframe
        existing_cols = [col for col in col_set if col in df.columns]
        if not existing_cols:
            continue
            
        # Check each column against constraints
        for colname in existing_cols:
            colseries = df[colname]
            
            # Check non-null constraint
            if constraints_copy.get("nonNull", False) and not nonNull(colseries):
                issues["Failed non null constraint"].append(colname)
                
            # Check non-negative constraint
            if constraints_copy.get("nonNegative", False) and not nonNegative(colseries):
                issues["Failed non negative constraint"].append(colname)
                
            # Check allowed values constraint
            allowed_values = constraints_copy.get("allowedValues", None)
            if allowed_values and not onlyAllowedValues(colseries, allowed_values):
                issues["Failed allowed values constraint"].append(colname)
                
    return issues

def check_dge_table_group_statistical_columns_constraints(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                                 stratum_factor="", stratum_value=""):
    """Check if the comparison statistical columns in the DGE table meet specific constraints.
    
    This validates that Log2fc, Stat, P.value, and Adj.p.value columns meet requirements:
    - Log2fc and Stat should not have any null values
    - P.value and Adj.p.value should not have negative values (but can have nulls)
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        runsheet_path: Path to the runsheet CSV file
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_group_statistical_columns_constraints"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # Get DGE table path with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                       message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # First get expected groups from runsheet
        df_rs = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        df_rs.columns = df_rs.columns.astype(str)
        
        # Filter runsheet by stratum if needed
        if stratum_factor and stratum_value:
            factor_col = f"Factor Value[{stratum_factor}]"
            if factor_col not in df_rs.columns:
                log_check_result(log_path, component_name, "all", check_name, "RED", 
                                f"Stratification factor column not found in runsheet", 
                                f"Expected column: {factor_col}")
                return False
            df_rs = filter_runsheet_to_stratum(df_rs, stratum_factor, stratum_value)
        
        # Check if we have any samples after filtering
        if df_rs.empty:
            log_check_result(log_path, component_name, "all", check_name, "RED", 
                            "No samples found in runsheet after filtering", 
                            f"Stratum factor: {stratum_factor}, Stratum value: {stratum_value}")
            return False
        
        # Extract factor value columns from runsheet (exclude split factor)
        factor_cols = grouping_factor_columns(df_rs, stratum_factor)
        
        # Group samples by their factor combinations
        groups = {}
        for _, row in df_rs.iterrows():
            factors = [row[col] for col in factor_cols]
            
            # Format in two ways: one with dots (for R-style) and one with parentheses and ampersands
            r_style_group = "...".join(safe_list_to_str(factors))
            paren_style_group = f"({' & '.join(safe_list_to_str(factors))})"
            
            if r_style_group not in groups:
                groups[r_style_group] = paren_style_group
        
        # Generate all pairwise comparisons between groups
        group_names = list(groups.values())
        expected_comparisons = []
        for g1, g2 in itertools.permutations(group_names, 2):
            comparison = f"{g1}v{g2}"
            expected_comparisons.append(comparison)
        
        # Define constraints for different types of columns
        constraints = [
            (set([f"Log2fc_{comp}" for comp in expected_comparisons]), {"nonNull": True}),
            (set([f"Stat_{comp}" for comp in expected_comparisons]), {"nonNull": True}),
            # P-values can be NA in DESeq2 for various reasons (low counts, outliers, etc.)
            (set([f"P.value_{comp}" for comp in expected_comparisons]), {"nonNegative": True}),
            (set([f"Adj.p.value_{comp}" for comp in expected_comparisons]), {"nonNegative": True}),
        ]
        
        # Read DGE table
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        # Convert all column names to strings to handle numeric columns
        df_dge.columns = df_dge.columns.astype(str)
        
        # Convert statistical columns to numeric before applying constraints
        # Replace string "NA" with actual NaN first if needed
        for col_set, col_constraints in constraints:
            existing_cols = [col for col in col_set if col in df_dge.columns]
            for col in existing_cols:
                if df_dge[col].dtype == 'object':
                    df_dge[col] = df_dge[col].replace(['NA', 'None', ''], pd.NA)
                df_dge[col] = pd.to_numeric(df_dge[col], errors='coerce')
        
        # Apply constraints
        issues = utils_common_constraints_on_dataframe(df_dge, constraints)
        
        # Check for any issues
        has_issues = any(len(issue_cols) > 0 for issue_cols in issues.values())
        
        if not has_issues:
            status = "GREEN"
            message = "All comparison statistical columns meet constraints"
            details = "Log2fc and Stat columns have no null values; P.value and Adj.p.value columns have no negative values"
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return True
        else:
            status = "RED"
            message = "Comparison statistical columns fail constraints"
            
            # Format the details with issues
            details_parts = []
            for issue_type, columns in issues.items():
                if columns:
                    details_parts.append(f"{issue_type}: {', '.join(columns[:5])}")
                    if len(columns) > 5:
                        details_parts[-1] += f" and {len(columns) - 5} more"
            
            details = "; ".join(details_parts)
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
            
    except Exception as e:
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking comparison statistical columns constraints", str(e))
        return False

def check_dge_table_fixed_statistical_columns_exist(outdir, log_path, assay_suffix="_GLbulkRNAseq",
                                           stratum_factor="", stratum_value=""):
    """Check if the fixed statistical columns exist in the DGE table.
    
    These columns include dataset-level statistics like All.mean, All.stdev, and LRT.p.value.
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_fixed_statistical_columns_exist"
    
    # Define the expected fixed statistical columns
    expected_columns = {"All.mean", "All.stdev", "LRT.p.value"}
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # Get DGE table path with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                       message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # Read DGE table and check for expected columns
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        # Convert all column names to strings to handle numeric columns
        df_dge.columns = df_dge.columns.astype(str)
        
        # Find missing columns
        missing_columns = expected_columns - set(df_dge.columns)
        
        if not missing_columns:
            status = "GREEN"
            message = "All dataset summary statistic columns present in DGE table"
            log_check_result(log_path, component_name, "all", check_name, status, message, 
                            f"Found all dataset summary columns: {'; '.join(sorted(expected_columns))}")
            return True
        else:
            status = "RED"
            message = "Missing dataset summary statistic columns in DGE table"
            details = f"Missing these dataset summary columns: {', '.join(sorted(missing_columns))}"
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
        
    except Exception as e:
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking fixed statistical columns", str(e))
        return False

def check_dge_table_fixed_statistical_columns_constraints(outdir, log_path, assay_suffix="_GLbulkRNAseq",
                                                 stratum_factor="", stratum_value=""):
    """Check if the fixed statistical columns in the DGE table meet specific constraints.
    
    This validates that:
    - All.mean and All.stdev columns have no null values and no negative values
    - LRT.p.value column has no negative values (can have nulls)
    
    Args:
        outdir: Path to the DGE directory (not the parent outdir)
        log_path: Path to the log file
        assay_suffix: Suffix to append to the file name
        stratum_factor: Factor used for stratification (if any)
        stratum_value: Value of the stratum to check (if any)
        
    Returns:
        bool: True if check passes, False otherwise
    """
    component = "dge"
    check_name = "check_dge_table_fixed_statistical_columns_constraints"
    
    # Adjust the suffix and component name if stratified
    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component
    
    # Get DGE table path with the correct pattern
    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    
    # Check if the DGE table exists
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                       message, f"Expected at: {dge_table_path}")
        return False
    
    try:
        # Define constraints for different types of columns
        constraints = [
            ({"All.mean", "All.stdev"}, {"nonNull": True, "nonNegative": True}),
            ({"LRT.p.value"}, {"nonNegative": True}),
        ]
        
        # Read DGE table
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        # Convert all column names to strings to handle numeric columns
        df_dge.columns = df_dge.columns.astype(str)
        
        # Convert statistical columns to numeric before applying constraints
        # Replace string "NA" with actual NaN first if needed
        for col_set, col_constraints in constraints:
            existing_cols = [col for col in col_set if col in df_dge.columns]
            for col in existing_cols:
                if df_dge[col].dtype == 'object':
                    df_dge[col] = df_dge[col].replace(['NA', 'None', ''], pd.NA)
                df_dge[col] = pd.to_numeric(df_dge[col], errors='coerce')
        
        # Apply constraints
        issues = utils_common_constraints_on_dataframe(df_dge, constraints)
        
        # Check for any issues
        has_issues = any(len(issue_cols) > 0 for issue_cols in issues.values())
        
        if not has_issues:
            status = "GREEN"
            message = "All dataset summary statistic columns meet constraints"
            details = "All.mean and All.stdev columns have no null or negative values; LRT.p.value column has no negative values"
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return True
        else:
            status = "RED"
            message = "Dataset summary statistic columns fail constraints"
            
            # Format the details with issues
            details_parts = []
            for issue_type, columns in issues.items():
                if columns:
                    details_parts.append(f"{issue_type}: {', '.join(columns[:5])}")
                    if len(columns) > 5:
                        details_parts[-1] += f" and {len(columns) - 5} more"
            
            details = "; ".join(details_parts)
            log_check_result(log_path, component_name, "all", check_name, status, message, details)
            return False
            
    except Exception as e:
        log_check_result(log_path, component_name, "all", check_name, "RED", 
                        "Error checking fixed statistical columns constraints", str(e))
        return False

def check_dge_table_log2fc_within_reason(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq",
                                       stratum_factor="", stratum_value=""):
    """
    Check if the log2fc values in the DGE table are within reasonable bounds compared to the group means.

    - Only considers genes where sum of all Group.Mean_* columns > SMALL_COUNTS_THRESHOLD.
    - Flags genes where the log2fc sign does not match the expected sign from group means.
    - Reports the number of flagged genes, the number with stdev/mean > 1, and writes a CSV with all flagged gene info.
    """
    component = "dge"
    check_name = "check_dge_table_log2fc_within_reason"

    LOG2FC_CROSS_METHOD_PERCENT_DIFFERENCE_THRESHOLD = 10  # Percent
    LOG2FC_CROSS_METHOD_TOLERANCE_PERCENT = 50  # Percent
    THRESHOLD_PERCENT_MEANS_DIFFERENCE = 50  # percent
    SMALL_COUNTS_THRESHOLD = 20  # Minimum sum of Group.Mean values to consider

    if stratum_value:
        check_suffix = f"_{stratum_value}"
        component_name = f"{component}{check_suffix}"
    else:
        check_suffix = ""
        component_name = component

    dge_table_path = os.path.join(outdir, f"differential_expression{assay_suffix}.csv")
    if not os.path.exists(dge_table_path):
        message = f"DGE table not found"
        log_check_result(log_path, component_name, "all", check_name, "HALT", 
                      message, f"Expected at: {dge_table_path}")
        return False

    try:
        df_dge = pd.read_csv(dge_table_path, keep_default_na=False, low_memory=False)
        df_dge.columns = df_dge.columns.astype(str)

        # keep_default_na=False leaves "NA" as strings; coerce stats cols before arithmetic
        for col in df_dge.columns:
            if col.startswith(("Group.Mean_", "Group.Stdev_", "Log2fc_")):
                df_dge[col] = pd.to_numeric(df_dge[col], errors="coerce")

        group_mean_cols = [col for col in df_dge.columns if col.startswith("Group.Mean_")]
        if not group_mean_cols:
            log_check_result(log_path, component_name, "all", check_name, "RED",
                            "No Group.Mean columns found in DGE table",
                            "")
            return False
        df_dge["Group.Mean_SUM"] = df_dge[group_mean_cols].sum(axis=1, min_count=1)
        df_dge = df_dge[df_dge["Group.Mean_SUM"] > SMALL_COUNTS_THRESHOLD]

        log2fc_columns = [col for col in df_dge.columns if col.startswith("Log2fc_")]
        if not log2fc_columns:
            log_check_result(log_path, component_name, "all", check_name, "RED",
                            "No Log2fc columns found in DGE table",
                            f"Available columns: {', '.join(df_dge.columns[:10])}...")
            return False

        comparisons = [col[len("Log2fc_"):] for col in log2fc_columns]
        wrong_sign_gene_ids = set()
        for comparison in comparisons:
            query_column = f"Log2fc_{comparison}"
            try:
                group1_name = comparison.split(")v(")[0] + ")"
                group2_name = "(" + comparison.split(")v(")[1]
            except Exception:
                try:
                    group1_name = comparison.split("v")[0]
                    group2_name = comparison.split("v")[1]
                except Exception:
                    continue
            group1_mean_col = f"Group.Mean_{group1_name}"
            group2_mean_col = f"Group.Mean_{group2_name}"
            if group1_mean_col not in df_dge.columns or group2_mean_col not in df_dge.columns:
                continue
            safe_denom = df_dge[group2_mean_col].replace(0, np.nan)
            abs_mean_diffs = abs((df_dge[group1_mean_col] - df_dge[group2_mean_col]) / safe_denom) * 100
            mask = (abs_mean_diffs > THRESHOLD_PERCENT_MEANS_DIFFERENCE) & (~abs_mean_diffs.isna()) & df_dge[query_column].notna()
            if mask.sum() > 0:
                positive_sign_expected = (df_dge[group1_mean_col] - df_dge[group2_mean_col])[mask] > 0
                actual_sign_positive = df_dge[query_column][mask] > 0
                matches_expected = (actual_sign_positive & positive_sign_expected) | (~actual_sign_positive & ~positive_sign_expected)
                wrong_sign_mask = ~matches_expected.values
                if wrong_sign_mask.any():
                    gene_id_col = df_dge.columns[0]
                    wrong_sign_gene_ids.update(df_dge[mask][wrong_sign_mask][gene_id_col])
        stdev_flagged = []
        if wrong_sign_gene_ids:
            flagged_df = df_dge[df_dge[df_dge.columns[0]].isin(wrong_sign_gene_ids)].copy()
            group_stdev_cols = [col for col in df_dge.columns if col.startswith('Group.Stdev_')]
            def extract_group(col):
                m = re.match(r'Group\.(Mean|Stdev)_\((.+)\)', col)
                return m.group(2) if m else None
            mean_map = {extract_group(col): col for col in group_mean_cols if extract_group(col)}
            stdev_map = {extract_group(col): col for col in group_stdev_cols if extract_group(col)}
            groups = set(mean_map) & set(stdev_map)
            for _, row in flagged_df.iterrows():
                for group in groups:
                    mean_col = mean_map[group]
                    stdev_col = stdev_map[group]
                    mean_val = row[mean_col]
                    stdev_val = row[stdev_col]
                    if pd.notna(mean_val) and mean_val != 0 and pd.notna(stdev_val):
                        if stdev_val / mean_val > 1:
                            stdev_flagged.append(row[flagged_df.columns[0]])
                            break
            for group in groups:
                mean_col = mean_map[group]
                stdev_col = stdev_map[group]
                ratio_col = f"Stdev_to_Mean_ratio_{group}"
                flagged_df[ratio_col] = flagged_df[stdev_col] / flagged_df[mean_col]
            flagged_df.to_csv(os.path.join(os.path.dirname(log_path), log2fc_flag_csv_name(assay_suffix)), index=False)
            stdev_mean_ratio_gt1_count = len(set(stdev_flagged))
            details = f"Found {len(wrong_sign_gene_ids)} genes with at least {SMALL_COUNTS_THRESHOLD} counts where the Log2fc sign is inconsistent with the relative group mean expression values in the corresponding Group.Mean_ columns. Of these genes, {stdev_mean_ratio_gt1_count} had a group std dev to mean ratio value above 1."
            log_check_result(log_path, component_name, "all", check_name, "YELLOW", "Log2fc signs do not match expected direction based on group means", details)
            return False
        else:
            log_check_result(log_path, component_name, "all", check_name, "GREEN", "All log2fc values are within reasonable bounds", "")
            return True
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component_name, "all", check_name, "RED",
                        "Error checking log2fc reasonableness", f"{str(e)}\n{error_details}")
        return False

def check_ercc_presence(outdir, runsheet_path, log_path, assay_suffix="_GLbulkRNAseq", mode="default", counts_suffix=None):
    """Check for the presence/absence of ERCC spike-ins in count matrices.
    
    If the runsheet indicates has_ercc=True, this function verifies:
    1. ERCC spike-ins are present in the unnormalized counts
    2. Whether they are present/removed in normalized counts
    
    Args:
        outdir: Path to the output directory
        runsheet_path: Path to the runsheet CSV
        log_path: Path to the log file
        assay_suffix: Suffix for the assay files
        mode: Processing mode, either 'default' or 'microbes'
        
    Returns:
        bool: True if check passes, False otherwise
    """
    counts_suffix = assay_suffix if counts_suffix is None else counts_suffix
    component = "dge_NormCounts"
    check_name = "check_ercc_presence"
    
    try:
        # Read runsheet to check for has_ercc flag
        runsheet_df = pd.read_csv(runsheet_path, dtype=str, keep_default_na=False)
        # Convert all column names to strings to handle numeric columns
        runsheet_df.columns = runsheet_df.columns.astype(str)
        
        # Find has_ercc column - could be capitalized in different ways
        ercc_col = None
        for col in runsheet_df.columns:
            if col.lower() == 'has_ercc':
                ercc_col = col
                break
        
        # If no has_ercc column or it's false, this check is not applicable
        # Check if has_ercc is True (case-insensitive, handling string booleans)
        has_ercc_value = None
        if ercc_col:
            has_ercc_value = str(runsheet_df[ercc_col].iloc[0]).strip().lower()
            # Check if it's a truthy value (True, true, 1, etc.)
            if has_ercc_value in ['false', '0', '', 'none', 'nan']:
                has_ercc_value = False
            elif has_ercc_value in ['true', '1']:
                has_ercc_value = True
            else:
                # Try to evaluate as boolean
                has_ercc_value = bool(runsheet_df[ercc_col].iloc[0])
        
        if not ercc_col or not has_ercc_value:
            log_check_result(log_path, component, "all", check_name, "GREEN", 
                           "ERCC spike-in check skipped", "No has_ercc=True found in runsheet")
            return True
        
        # Set the unnormalized counts file based on mode
        if mode == "microbes":
            unnorm_path = os.path.join(os.path.dirname(outdir), "03-FeatureCounts", f"FeatureCounts_Unnormalized_Counts{counts_suffix}.csv")
        else:
            unnorm_path = os.path.join(os.path.dirname(outdir), "03-RSEM_Counts", f"RSEM_Unnormalized_Counts{counts_suffix}.csv")
            
        norm_path = os.path.join(outdir, f"Normalized_Counts{assay_suffix}.csv")
        vst_norm_path = os.path.join(outdir, f"VST_Counts{assay_suffix}.csv")
        
        # Check if files exist
        files_missing = []
        if not os.path.exists(unnorm_path):
            files_missing.append(f"Unnormalized counts file: {unnorm_path}")
        if not os.path.exists(norm_path):
            files_missing.append(f"Normalized counts file: {norm_path}")
        
        if files_missing:
            log_check_result(log_path, component, "all", check_name, "HALT", 
                           "Required count files not found", "; ".join(files_missing))
            return False
        
        # Count ERCC in unnormalized counts
        unnorm_df = pd.read_csv(unnorm_path)
        gene_id_col = unnorm_df.columns[0]  # First column should be gene IDs
        ercc_unnorm = sum(unnorm_df[gene_id_col].str.startswith('ERCC-'))
        
        # Count ERCC in normalized counts
        norm_df = pd.read_csv(norm_path)
        gene_id_col_norm = norm_df.columns[0]
        ercc_norm = sum(norm_df[gene_id_col_norm].str.startswith('ERCC-'))
        
        # Count ERCC in VST normalized counts (if exists)
        ercc_vst = 0
        if os.path.exists(vst_norm_path):
            vst_df = pd.read_csv(vst_norm_path)
            gene_id_col_vst = vst_df.columns[0]
            ercc_vst = sum(vst_df[gene_id_col_vst].str.startswith('ERCC-'))
        
        # Check results and build message
        if ercc_unnorm == 0:
            status = "RED"
            has_ercc_str = str(runsheet_df[ercc_col].iloc[0])
            message = f"ERCC spike-ins missing from unnormalized counts despite has_ercc={has_ercc_str}"
            details = f"Runsheet indicates has_ercc={has_ercc_str}, but no ERCC IDs found in unnormalized counts"
            log_check_result(log_path, component, "all", check_name, status, message, details)
            return False
        
        # Determine if ERCCs were processed as expected
        status = "GREEN"
        message = "ERCC spike-ins found in appropriate files"
        
        details_parts = [
            f"Found {ercc_unnorm} ERCC spike-ins in unnormalized counts",
            f"Found {ercc_norm} ERCC spike-ins in normalized counts"
        ]
        
        if os.path.exists(vst_norm_path):
            details_parts.append(f"Found {ercc_vst} ERCC spike-ins in VST normalized counts")
        
        # Check if ERCCs were removed during normalization
        if ercc_unnorm > 0 and ercc_norm == 0:
            details_parts.append("ERCC spike-ins were correctly removed during normalization")
        elif ercc_unnorm > 0 and ercc_norm > 0:
            details_parts.append("ERCC spike-ins were retained during normalization")
            
        details = "; ".join(details_parts)
        log_check_result(log_path, component, "all", check_name, status, message, details)
        return True
        
    except Exception as e:
        import traceback
        error_details = traceback.format_exc()
        log_check_result(log_path, component, "all", check_name, "RED", 
                       f"Error checking ERCC spike-ins", f"{str(e)}\n{error_details}")
        return False
                       
    
def main():
    parser = argparse.ArgumentParser(description="Verify and validate DESeq2 normalization and DGE outputs")
    parser.add_argument("--outdir", required=True, help="Path to the output directory")
    parser.add_argument("--runsheet", required=True, help="Path to the runsheet CSV file")
    parser.add_argument("--assay_suffix", default="", help="Assay suffix (default: empty)")
    parser.add_argument("--stratify_by", default="", help="Factor that splits DGE (e.g. 'organism part')")
    parser.add_argument("--mode", default="default", choices=["default", "microbes"], 
                       help="Processing mode: 'default' for RSEM or 'microbes' for FeatureCounts")
    parser.add_argument("--dge-skipped", nargs="+", default=[], help="Skip records emitted by the DGE tasks")
    args = parser.parse_args()
    skipped = read_dge_skips(args.dge_skipped)
    
    # Initialize the VV log
    vv_log_path = initialize_vv_log()
    
    # Get stratified paths if needed
    stratified_paths = get_factor_stratified_paths(args.outdir, args.runsheet, args.stratify_by)
    
    # Track overall check results
    all_checks_passed = True
    check_results = {}
    
    for label, record in skipped.items():
        stratum = label.removesuffix("_rRNArm").removeprefix("_")
        if stratum not in stratified_paths:
            raise ValueError(f"DGE skip label does not match the runsheet subsets: {label!r}")
        suffix = label + args.assay_suffix
        stale = [
            Path(args.outdir) / directory / f"{prefix}{suffix}.csv"
            for directory, prefixes in [
                ("04-DESeq2_NormCounts", ("Normalized_Counts", "VST_Counts")),
                ("05-DESeq2_DGE", ("differential_expression", "SampleTable", "contrasts")),
            ]
            for prefix in prefixes
            if (Path(args.outdir) / directory / f"{prefix}{suffix}.csv").exists()
        ]
        if stale:
            all_checks_passed = False
            log_check_result(
                vv_log_path, f"dge{label}", "all", "stale_dge_outputs", "RED",
                "DGE outputs exist for a skipped subset; review leftovers from a previous run.",
                "; ".join(str(path) for path in stale)
            )
        log_check_result(
            vv_log_path, f"dge{label}", "all", "dge_skipped", "YELLOW",
            record["reason"],
            f'Samples: {record["sample_count"]}; groups: {record["group_count"]}'
        )

    # Run checks for each stratum
    for stratum, paths in stratified_paths.items():
        label = f"_{stratum}" if stratum else ""
        if label in skipped:
            continue
        print(f"\n{'=' * 50}")
        if stratum:
            print(f"Running checks for stratum: {stratum}")
            final_suffix = dge_file_suffix(args.assay_suffix, stratum)
            
            # Extract factor name and value from stratum
            factor_name = args.stratify_by
            factor_value = stratum
        else:
            print("Running checks for standard analysis (no stratification)")
            final_suffix = args.assay_suffix
            factor_name = ""
            factor_value = ""
        
        counts_suffix = ("_rRNArm" if is_rrna_stratum(stratum) else "") + args.assay_suffix

        # Adjust paths based on stratum
        norm_counts_dir = paths["norm_counts"]
        dge_dir = paths["dge"]
        
        print(f"Checking norm counts directory: {norm_counts_dir}")
        print(f"Checking DGE directory: {dge_dir}")
        
        # Initialize check results for this stratum
        norm_counts_passed = False
        dge_passed = False
        sample_table_passed = False
        group_assignments_passed = False
        contrasts_headers_passed = False
        contrasts_rows_passed = False
        annotation_columns_passed = False
        sample_columns_passed = False
        sample_columns_constraints_passed = False
        
        # Check DESeq2 normalized counts files
        print("\nChecking DESeq2 normalized counts files...")
        try:
            norm_counts_passed = check_deseq2_normcounts_existence(norm_counts_dir, vv_log_path, final_suffix, args.mode, counts_suffix)
        except Exception as e:
            print(f"Error during normalized counts check: {str(e)}")
            log_check_result(vv_log_path, "dge_NormCounts", "all", "check_deseq2_normcounts_existence", 
                           "RED", f"Exception during check", str(e))
        
        # Check ERCC spike-ins if applicable
        print("\nChecking ERCC spike-ins...")
        try:
            ercc_passed = check_ercc_presence(norm_counts_dir, args.runsheet, vv_log_path, final_suffix, args.mode, counts_suffix)
        except Exception as e:
            print(f"Error during ERCC spike-in check: {str(e)}")
            log_check_result(vv_log_path, "dge_NormCounts", "all", "check_ercc_presence", 
                           "RED", f"Exception during check", str(e))
            ercc_passed = False
        
        # Check DESeq2 DGE files
        print("\nChecking DESeq2 DGE files...")
        try:
            dge_passed = check_deseq2_dge_existence(dge_dir, vv_log_path, final_suffix, stratum)
        except Exception as e:
            print(f"Error during DGE files check: {str(e)}")
            log_check_result(vv_log_path, "dge_DGE", "all", "check_deseq2_dge_existence", 
                           "RED", f"Exception during check", str(e))
        
        # rRNArm publishes the DGE table only
        if is_rrna_stratum(stratum):
            sample_table_passed = True
            group_assignments_passed = True
            contrasts_headers_passed = True
            contrasts_rows_passed = True
        else:
            print("\nChecking sample table against runsheet...")
            try:
                sample_table_passed = check_sample_table_against_runsheet(
                    dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
                )
            except Exception as e:
                print(f"Error during sample table check: {str(e)}")
                log_check_result(vv_log_path, "dge", "all", "check_sample_table_against_runsheet",
                               "RED", f"Exception during check", str(e))

            print("\nChecking sample table for correct group assignments...")
            try:
                group_assignments_passed = check_sample_table_for_correct_group_assignments(
                    dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
                )
            except Exception as e:
                print(f"Error during group assignments check: {str(e)}")
                log_check_result(vv_log_path, "dge", "all", "check_sample_table_for_correct_group_assignments",
                               "RED", f"Exception during check", str(e))

            print("\nChecking contrasts table headers...")
            try:
                contrasts_headers_passed = check_contrasts_table_headers(
                    dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
                )
            except Exception as e:
                print(f"Error during contrasts table headers check: {str(e)}")
                log_check_result(vv_log_path, "dge", "all", "check_contrasts_table_headers",
                               "RED", f"Exception during check", str(e))

            print("\nChecking contrasts table rows...")
            try:
                contrasts_rows_passed = check_contrasts_table_rows(
                    dge_dir, vv_log_path, final_suffix, factor_name, factor_value
                )
            except Exception as e:
                print(f"Error during contrasts table rows check: {str(e)}")
                log_check_result(vv_log_path, "dge", "all", "check_contrasts_table_rows",
                               "RED", f"Exception during check", str(e))
        
        # Check DGE table annotation columns
        print("\nChecking DGE table annotation columns...")
        try:
            annotation_columns_passed = check_dge_table_annotation_columns_exist(
                dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table annotation columns check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_annotation_columns_exist", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table sample columns existence
        print("\nChecking DGE table sample columns existence...")
        try:
            sample_columns_passed = check_dge_table_sample_columns_exist(
                dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table sample columns check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_sample_columns_exist", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table sample columns constraints
        print("\nChecking DGE table sample columns constraints...")
        try:
            sample_columns_constraints_passed = check_dge_table_sample_columns_constraints(
                dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table sample columns constraints check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_sample_columns_constraints", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table group columns existence
        print("\nChecking DGE table group columns existence...")
        try:
            group_columns_passed = check_dge_table_group_columns_exist(
                dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table group columns check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_group_columns_exist", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table group columns constraints
        print("\nChecking DGE table group columns constraints...")
        try:
            group_columns_constraints_passed = check_dge_table_group_columns_constraints(
                dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table group columns constraints check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_group_columns_constraints", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table comparison statistical columns
        print("\nChecking DGE table comparison statistical columns...")
        try:
            comparison_columns_passed = check_dge_table_comparison_statistical_columns_exist(
                dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table comparison statistical columns check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_comparison_statistical_columns_exist", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table group statistical columns constraints
        print("\nChecking DGE table group statistical columns constraints...")
        try:
            group_statistical_constraints_passed = check_dge_table_group_statistical_columns_constraints(
                dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table group statistical columns constraints check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_group_statistical_columns_constraints", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table fixed statistical columns exist
        print("\nChecking DGE table fixed statistical columns...")
        try:
            fixed_statistical_columns_passed = check_dge_table_fixed_statistical_columns_exist(
                dge_dir, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table fixed statistical columns check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_fixed_statistical_columns_exist", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table fixed statistical columns constraints
        print("\nChecking DGE table fixed statistical columns constraints...")
        try:
            fixed_statistical_constraints_passed = check_dge_table_fixed_statistical_columns_constraints(
                dge_dir, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table fixed statistical columns constraints check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_fixed_statistical_columns_constraints", 
                           "RED", f"Exception during check", str(e))
        
        # Check DGE table log2fc within reason
        print("\nChecking DGE table log2fc within reason...")
        try:
            log2fc_within_reason_passed = check_dge_table_log2fc_within_reason(
                dge_dir, args.runsheet, vv_log_path, final_suffix, factor_name, factor_value
            )
        except Exception as e:
            print(f"Error during DGE table log2fc within reason check: {str(e)}")
            log_check_result(vv_log_path, "dge", "all", "check_dge_table_log2fc_within_reason", 
                           "RED", f"Exception during check", str(e))
        
        # Update overall status
        stratum_passed = all([
            norm_counts_passed, 
            ercc_passed,
            dge_passed, 
            sample_table_passed, 
            group_assignments_passed,
            contrasts_headers_passed,
            contrasts_rows_passed,
            annotation_columns_passed,
            sample_columns_passed,
            sample_columns_constraints_passed,
            group_columns_passed,
            group_columns_constraints_passed,
            comparison_columns_passed,
            group_statistical_constraints_passed,
            fixed_statistical_columns_passed,
            fixed_statistical_constraints_passed,
            log2fc_within_reason_passed
        ])
        
        # Store results for each check
        component_id = f"dge_{stratum}" if stratum else "dge"
        check_results[component_id] = {
            "normcounts_check": norm_counts_passed,
            "ercc_check": ercc_passed,
            "dge_check": dge_passed,
            "sample_table_check": sample_table_passed,
            "group_assignments_check": group_assignments_passed,
            "contrasts_headers_check": contrasts_headers_passed,
            "contrasts_rows_check": contrasts_rows_passed,
            "annotation_columns_check": annotation_columns_passed,
            "sample_columns_check": sample_columns_passed,
            "sample_columns_constraints_check": sample_columns_constraints_passed,
            "group_columns_check": group_columns_passed,
            "group_columns_constraints_check": group_columns_constraints_passed,
            "comparison_columns_check": comparison_columns_passed,
            "group_statistical_constraints_check": group_statistical_constraints_passed,
            "fixed_statistical_columns_check": fixed_statistical_columns_passed,
            "fixed_statistical_constraints_check": fixed_statistical_constraints_passed,
            "log2fc_within_reason_check": log2fc_within_reason_passed,
            "overall": stratum_passed
        }
        
        all_checks_passed = all_checks_passed and stratum_passed
        
        print(f"\nStatus for {stratum if stratum else 'standard analysis'}: {'PASSED' if stratum_passed else 'FAILED'}")
    
    # Determine overall status
    overall_status = ("YELLOW" if skipped else "GREEN") if all_checks_passed else "RED"
    
    # Print the summary
    print_summary(check_results, vv_log_path, overall_status)
    
    print(f"\n{'=' * 50}")
    status = ("COMPLETED WITH DGE SKIPS" if skipped else "PASSED") if all_checks_passed else "FAILED"
    print(f"Overall DGE validation status: {status}")
    
    # Always return success (0) regardless of check results
    return 0

if __name__ == "__main__":
    sys.exit(main())
