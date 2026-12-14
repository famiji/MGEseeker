"""--annot-parser for integron_finder: parse prodigal (-f gff style) protein headers."""


def description_parser(description):
    # e.g. "CAXDWX010000001.1_1 # 204 # 1253 # -1 # ID=1_1;partial=00;..."
    parts = description.split(" # ")
    if len(parts) < 4:
        raise ValueError(f"not a prodigal protein header: {description!r}")
    return parts[0], int(parts[1]), int(parts[2]), int(parts[3])
