import csv


def read_dge_skips(paths):
    skipped = {}
    for path in paths:
        with open(path, newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        if len(rows) != 1:
            raise ValueError(f"Expected one DGE skip record in {path}")
        row = rows[0]
        label = row["output_label"]
        if label in skipped:
            raise ValueError(f"Duplicate DGE skip record for {label!r}")
        if int(row["sample_count"]) < 1 or int(row["group_count"]) != 1:
            raise ValueError(f"Invalid sample/group counts in DGE skip record: {path}")
        if not row["reason"]:
            raise ValueError(f"Missing reason in DGE skip record: {path}")
        skipped[label] = row
    return skipped
