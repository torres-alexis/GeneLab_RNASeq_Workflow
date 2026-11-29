"""Read module statistics from legacy and module-keyed MultiQC reports."""

_MODULE_FIELDS = {
    "fastqc": {"total_sequences", "percent_gc"},
    "star": {"uniquely_mapped_percent"},
    "bowtie2": {"overall_alignment_rate"},
    "cutadapt": {"r_processed", "r_with_adapters"},
}


def get_general_stats(report, module):
    """Return one module's sample metrics without depending on report order.

    MultiQC 1.26 uses a list; 1.35 uses module IDs as dictionary keys.
    Legacy reports and renamed modules are identified by their metric fields.
    Missing modules return an empty dictionary. Malformed or ambiguous data
    raises ValueError so callers can report an extraction failure.
    """
    required_fields = _MODULE_FIELDS[module]
    sections = report.get("report_general_stats_data", [])
    if isinstance(sections, dict):
        if module in sections:
            sections = [sections[module]]
        else:
            sections = list(sections.values())
    elif not isinstance(sections, list):
        raise ValueError("MultiQC general statistics must be a list or dictionary")

    matches = []
    for section in sections:
        if not isinstance(section, dict) or any(
            not isinstance(metrics, dict) for metrics in section.values()
        ):
            raise ValueError("MultiQC general statistics must map samples to metric dictionaries")
        if any(required_fields.issubset(metrics) for metrics in section.values()):
            matches.append(section)

    if len(matches) > 1:
        raise ValueError(f"Multiple MultiQC general-statistics sections match {module}")
    return matches[0] if matches else {}
