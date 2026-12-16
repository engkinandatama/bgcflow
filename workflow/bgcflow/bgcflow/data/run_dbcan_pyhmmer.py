import sys
from pathlib import Path
import pandas as pd
import pyhmmer

OUTPUT_COLUMNS = [
    "strain", "gene_id", "cazyme_family", "cazyme_class", "evalue", "score",
    "coverage", "hmm_from", "hmm_to", "seq_from", "seq_to",
]

CLASS_PREFIXES = [
    ("GH", "Glycoside Hydrolase (GH)"),
    ("GT", "GlycosylTransferase (GT)"),
    ("PL", "Polysaccharide Lyase (PL)"),
    ("CE", "Carbohydrate Esterase (CE)"),
    ("AA", "Auxiliary Activity (AA)"),
    ("CBM", "Carbohydrate-Binding Module (CBM)"),
]


def cazyme_class_of(family):
    for prefix, label in CLASS_PREFIXES:
        if family.startswith(prefix):
            return label
    return "Unknown"


def resolve_overlaps(df, max_overlap=0.5):
    """
    Keep one family per region of each protein, as dbCAN does.

    Related HMMs (e.g. GH43 and its subfamilies GH43_1 ... GH43_37) all match
    the same catalytic domain. Hits are visited in order of increasing E-value;
    a hit is kept unless it overlaps an already kept hit on the protein by more
    than `max_overlap` of the shorter of the two. Non-overlapping domains on a
    multi-domain protein (e.g. GH43_16 + CBM6) are all kept.
    """
    kept_rows = []
    for _, hits in df.sort_values(["gene_id", "evalue"]).groupby("gene_id", sort=False):
        kept = []
        for row in hits.itertuples(index=False):
            length = row.seq_to - row.seq_from + 1
            clash = False
            for k in kept:
                inter = min(row.seq_to, k.seq_to) - max(row.seq_from, k.seq_from) + 1
                shorter = min(length, k.seq_to - k.seq_from + 1)
                if inter > 0 and inter / shorter > max_overlap:
                    clash = True
                    break
            if not clash:
                kept.append(row)
        kept_rows.extend(kept)
    return pd.DataFrame(kept_rows, columns=df.columns)


def run_dbcan_hmm(faa_path, hmm_db_path, output_tsv, strain=None, cpus=1,
                  evalue_cutoff=1e-15, coverage_cutoff=0.35):
    """
    Scan protein sequences in faa_path against dbCAN HMM database using pyhmmer.
    Filters by E-value and HMM coverage (dbCAN defaults), then resolves
    overlapping hits so that each protein region carries a single family.
    `cpus` caps the worker threads; pyhmmer's own default (0) uses every core.
    """
    faa_path = Path(faa_path)
    hmm_db_path = Path(hmm_db_path)
    output_tsv = Path(output_tsv)
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    strain = strain or faa_path.stem

    results = []

    with pyhmmer.easel.SequenceFile(str(faa_path), digital=True) as seq_file:
        sequences = list(seq_file)

    with pyhmmer.plan7.HMMFile(str(hmm_db_path)) as hmm_file:
        hmms = list(hmm_file)

    for hmm, top_hits in zip(hmms, pyhmmer.hmmsearch(hmms, sequences, cpus=cpus)):
        h_name = hmm.name.decode('utf-8') if isinstance(hmm.name, bytes) else str(hmm.name)
        cazyme_family = h_name.replace('.hmm', '')
        hmm_len = hmm.M

        for hit in top_hits:
            if hit.evalue > evalue_cutoff:
                continue
            gene_id = hit.name.decode('utf-8') if isinstance(hit.name, bytes) else str(hit.name)
            for domain in hit.domains:
                if domain.i_evalue > evalue_cutoff:
                    continue
                aln = domain.alignment
                domain_cov = (aln.hmm_to - aln.hmm_from + 1) / hmm_len
                if domain_cov < coverage_cutoff:
                    continue
                results.append({
                    "strain": strain,
                    "gene_id": gene_id,
                    "cazyme_family": cazyme_family,
                    "cazyme_class": cazyme_class_of(cazyme_family),
                    "evalue": domain.i_evalue,
                    "score": domain.score,
                    "coverage": domain_cov,
                    "hmm_from": aln.hmm_from,
                    "hmm_to": aln.hmm_to,
                    "seq_from": aln.target_from,
                    "seq_to": aln.target_to,
                })

    df = pd.DataFrame(results, columns=OUTPUT_COLUMNS)
    n_raw = len(df)
    if not df.empty:
        df = resolve_overlaps(df).sort_values(["gene_id", "seq_from"])

    df.to_csv(output_tsv, sep="\t", index=False)
    print(f"{faa_path.name}: {n_raw} raw domain hits -> {len(df)} after overlap "
          f"resolution on {df['gene_id'].nunique()} genes")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        print("Usage: python run_dbcan_pyhmmer.py <faa_path> <hmm_db_path> <output_tsv> "
              "[strain] [cpus]")
        sys.exit(1)
    run_dbcan_hmm(sys.argv[1], sys.argv[2], sys.argv[3],
                  strain=sys.argv[4] if len(sys.argv) > 4 else None,
                  cpus=int(sys.argv[5]) if len(sys.argv) > 5 else 1)
