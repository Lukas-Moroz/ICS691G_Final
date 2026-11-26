# These helpers read the names assigned to references and decide how specific
# an ASV's name can be based on tied hits and alignment identity.

import csv

RANKS = ("kingdom", "phylum", "class", "order", "family", "genus", "species")
DEFAULT_IDENTITY_CUTOFFS = {
    "phylum": 75,
    "class": 80,
    "order": 85,
    "family": 90,
    "genus": 95,
    "species": 98,
}


def read_taxonomy_table(path, *, id_column="ref_id"):
    """Read a seven-rank taxonomy TSV keyed by the given reference or query ID column."""
    taxonomy_by_id = {}
    with open(path, encoding="utf-8", newline="") as taxonomy_file:
        rows = csv.reader(taxonomy_file, delimiter="\t")
        if next(rows, None) != [id_column, *RANKS]:
            raise ValueError(f"{path}: expected {id_column} followed by the seven taxonomy ranks")
        for row in rows:
            if len(row) != 1 + len(RANKS):
                raise ValueError(f"{path}, line {rows.line_num}: expected an ID and seven names")
            reference_id = row[0]
            if reference_id in taxonomy_by_id:
                raise ValueError(f"{path}, line {rows.line_num}: duplicate ID {reference_id!r}")
            taxonomy_by_id[reference_id] = row[1:]
    return taxonomy_by_id


def common_ancestor(list_of_taxonomies):
    """Return the shared named prefix of one or more seven-rank taxonomies."""
    if not list_of_taxonomies:
        raise ValueError("At least one taxonomy is required")
    ancestor = [""] * len(RANKS)
    for rank_index in range(len(RANKS)):
        name = list_of_taxonomies[0][rank_index]
        if not name:
            break
        for taxonomy in list_of_taxonomies:
            if taxonomy[rank_index] != name:
                return ancestor
        ancestor[rank_index] = name
    return ancestor


def trim_by_identity(taxonomy, identity, cutoffs):
    """Copy the taxonomy and blank the first rank below its cutoff and all lower ranks."""
    trimmed = [""] * len(RANKS)
    for rank_index, rank in enumerate(RANKS):
        if rank in cutoffs and identity < cutoffs[rank]:
            break
        trimmed[rank_index] = taxonomy[rank_index]
    return trimmed


def lowest_named_rank(taxonomy):
    """Return the most specific named rank or unassigned when all names are blank."""
    for rank, name in zip(reversed(RANKS), reversed(taxonomy)):
        if name:
            return rank
    return "unassigned"
