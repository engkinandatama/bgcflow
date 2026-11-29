"""
Combine per-genome dbCAN tables into project-level CAZyme tables.

Usage: python summarize_dbcan.py <out_long_csv> <out_matrix_csv> <tsv> [<tsv> ...]

Each input is data/interim/dbcan/{strain}/{strain}_cazyme.tsv. The strain is
taken from the parent directory name, so tables written before the `strain`
column existed are still attributed to the right genome.

Outputs:
  long   - one row per CAZyme domain: strain, gene_id, cazyme_family, ...
  matrix - genes per strain x CAZy family (subfamilies collapsed, e.g.
           GH43_16 -> GH43); a gene with two domains of one family counts once.
"""
import sys
from pathlib import Path

import pandas as pd

LONG_COLUMNS = [
    "strain", "gene_id", "cazyme_family", "cazyme_class", "evalue", "score",
    "coverage", "hmm_from", "hmm_to", "seq_from", "seq_to",
]


def main(out_long, out_matrix, inputs):
    frames = []
    for p in map(Path, inputs):
        if not p.exists() or p.stat().st_size == 0:
            continue
        df = pd.read_csv(p, sep="\t")
        df["strain"] = p.parent.name
        frames.append(df)

    if frames:
        df_all = pd.concat(frames, ignore_index=True)
    else:
        df_all = pd.DataFrame(columns=LONG_COLUMNS)
    df_all = df_all.reindex(columns=LONG_COLUMNS).drop_duplicates()
    df_all.to_csv(out_long, index=False)

    fam = df_all.assign(
        family=df_all["cazyme_family"].astype(str).str.replace(r"_\d+$", "", regex=True)
    )
    matrix = (fam.drop_duplicates(["strain", "gene_id", "family"])
                 .groupby(["strain", "family"]).size()
                 .unstack(fill_value=0))
    matrix.index.name = "strain"
    matrix.columns.name = None
    matrix.to_csv(out_matrix)

    stale = [f["strain"].iloc[0] for f in frames if "seq_from" not in f.columns and len(f)]
    if stale:
        print(f"Warning: {len(stale)} table(s) predate overlap resolution and still "
              f"list every HMM hit; rerun dbcan_annotate for: {', '.join(stale)}",
              file=sys.stderr)
    print(f"{len(frames)} genomes, {df_all['gene_id'].nunique()} CAZyme genes, "
          f"{len(df_all)} domain assignments")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
