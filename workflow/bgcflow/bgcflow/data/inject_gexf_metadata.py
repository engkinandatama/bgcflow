import argparse
import csv
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd
import re


def warn(msg):
    print(f"Warning: {msg}", file=sys.stderr)


def coord(value):
    """Parse a feature coordinate, dropping the partial-gene markers '<' and '>'."""
    return int(float(str(value).strip().strip("<>")))


def parse_bgc_data(bgc_dir, regions_csv=None, gff_dir=None):
    """
    Map CDS locus tags to BGC metadata.

    Primary source: antiSMASH region GenBank files under bgc_dir. If none can
    be read (e.g. symlinks pointing to unreadable locations), fall back to
    region coordinates in regions_csv (df_regions_antismash_<version>.csv)
    intersected with Prokka GFFs in gff_dir/<genome_id>/<genome_id>.gff.
    """
    bgc_map = {}
    bgc_path = Path(bgc_dir) if bgc_dir else None

    # 1. Region GenBank files
    gbk_files = list(bgc_path.rglob("*.region*.gbk")) if bgc_path and bgc_path.is_dir() else []
    gbk_failed = []
    for gbk_file in gbk_files:
        try:
            with open(gbk_file, 'r', encoding='utf-8', errors='ignore') as f:
                content = f.read()
        except OSError as e:
            gbk_failed.append(f"{gbk_file.name} ({e.strerror})")
            continue
        bgc_id = gbk_file.stem
        strain = gbk_file.parent.name
        bgc_type = "Unknown"
        m_region = re.search(r'     region\s+[\d\.<>]+\n(?:      .*\n)*?\s+/product="([^"]+)"', content)
        if m_region:
            bgc_type = m_region.group(1).strip()
        else:
            m_cand = re.search(r'/product="([^"]+)"', content)
            if m_cand:
                bgc_type = m_cand.group(1).strip()

        cds_blocks = re.findall(r'     CDS\s+[\w\(\)\d\.<>,]+\n((?:      .*\n)+)', content)
        for block in cds_blocks:
            m_lt = re.search(r'/locus_tag="([^"]+)"', block)
            if m_lt:
                lt = m_lt.group(1).strip()
                m_gene = re.search(r'/gene="([^"]+)"', block)
                m_prod = re.search(r'/product="([^"]+)"', block)
                bgc_map[lt] = {
                    'bgc_id': bgc_id,
                    'bgc_type': bgc_type,
                    'strain': strain,
                    'gene_name': m_gene.group(1).strip() if m_gene else "",
                    'product': m_prod.group(1).strip() if m_prod else "",
                }
    print(f"BGC GenBank files: {len(gbk_files)} found, {len(gbk_failed)} unreadable", file=sys.stderr)
    if gbk_failed:
        warn("could not read " + ", ".join(gbk_failed[:5]) + (" ..." if len(gbk_failed) > 5 else ""))

    if bgc_map:
        return bgc_map

    # 2. Fallback: region coordinates + Prokka GFF
    if not regions_csv or not gff_dir:
        warn("no BGC CDS read from GenBank files and no regions table/GFF dir given; "
             "no node will be labelled BGC")
        return bgc_map

    print(f"Reading BGC coordinates from {regions_csv} and GFFs in {gff_dir}", file=sys.stderr)
    df_reg = pd.read_csv(regions_csv)
    reg_by_genome = {}
    for _, r in df_reg.iterrows():
        prod = str(r['product']).strip()
        known_desc = str(r.get('most_similar_known_cluster_description', ''))
        if known_desc and known_desc != 'nan':
            prod = f"{prod} ({known_desc})"
        reg_by_genome.setdefault(str(r['genome_id']).strip(), []).append(
            (str(r['accession']).strip(), coord(r['start_pos']), coord(r['end_pos']),
             str(r['bgc_id']).strip(), prod))

    missing_gff = []
    unplaced = []
    for gid, regions in reg_by_genome.items():
        gff_file = Path(gff_dir) / gid / f"{gid}.gff"
        if not gff_file.exists():
            missing_gff.append(gid)
            continue
        cds = []  # (seqid, start, end, locus_tag, gene, product)
        with open(gff_file, 'r', encoding='utf-8', errors='ignore') as f:
            for line in f:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9 or parts[2] != "CDS":
                    continue
                lt = gname = cprod = ""
                for item in parts[8].split(";"):
                    if item.startswith("locus_tag="):
                        lt = item[10:].strip()
                    elif item.startswith("ID=") and not lt:
                        lt = item[3:].strip()
                    elif item.startswith("gene="):
                        gname = item[5:].strip()
                    elif item.startswith("product="):
                        cprod = item[8:].strip()
                if lt:
                    cds.append((parts[0], coord(parts[3]), coord(parts[4]), lt, gname, cprod))

        # Contig names normally match the antiSMASH accessions. If they do not
        # (renamed contigs), coordinates alone are only unambiguous when the
        # genome is a single contig; otherwise the genome is skipped rather
        # than matching CDS on the wrong contig.
        seqids = {c[0] for c in cds}
        if seqids & {r[0] for r in regions}:
            ignore_seqid = False
        elif len(seqids) == 1:
            ignore_seqid = True
        else:
            unplaced.append(gid)
            continue

        for seqid, c_st, c_en, lt, gname, cprod in cds:
            for acc, b_st, b_en, bid, bprod in regions:
                if (ignore_seqid or seqid == acc) and c_st <= b_en and c_en >= b_st:
                    bgc_map[lt] = {
                        'bgc_id': bid,
                        'bgc_type': bprod,
                        'strain': gid,
                        'gene_name': gname,
                        'product': cprod,
                    }
                    break
    if missing_gff:
        warn(f"no GFF for {len(missing_gff)} genome(s) with BGCs: {', '.join(missing_gff)}")
    if unplaced:
        warn(f"contig names in GFF do not match antiSMASH accessions for {len(unplaced)} "
             f"multi-contig genome(s), their BGCs are not mapped: {', '.join(unplaced)}")
    if not bgc_map:
        warn("regions table and GFFs gave no BGC CDS; no node will be labelled BGC")
    return bgc_map

# Roary-format columns in PPanGGOLiN's matrix.csv that are not genomes
MATRIX_META_COLS = {
    "Gene", "Non-unique Gene name", "Annotation", "No. isolates", "No. sequences",
    "Avg sequences per isolate", "Genome Fragment", "Order within Fragment",
    "Accessory Fragment", "Accessory Order with Fragment", "QC",
    "Min group size nuc", "Max group size nuc", "Avg group size nuc",
}


def inject_cazyme_and_bgc_to_gexf(gexf_in, pangenome_csv, cazyme_csv, gexf_out, bgc_dir, overlap_csv_out,
                                  focal_strain=None, regions_csv=None, gff_dir=None,
                                  family_csv_out=None, genes_csv_out=None):
    """
    Injects 4-way classification (BGC_only, CAZyme_only, BGC_and_CAZyme, Other)
    and native Gephi <viz:color>/<viz:size> into a PPanGGOLiN GEXF file.
    If focal_strain (a genome id) is given, families absent from it are faded,
    families unique to it are enlarged, and its edges are drawn darker.
    Also exports an overlap report table and, when the paths are given:
      family_csv_out - one row per gene family: in how many genomes it occurs
                       and in how many of those its genes are CAZymes / in a BGC
      genes_csv_out  - one row per gene: family, genome, and its own annotation
    """
    gexf_in = Path(gexf_in)
    gexf_out = Path(gexf_out)
    gexf_out.parent.mkdir(parents=True, exist_ok=True)
    overlap_csv_out = Path(overlap_csv_out)
    overlap_csv_out.parent.mkdir(parents=True, exist_ok=True)

    # 1. Load CAZyme annotations (an unreadable table must fail the rule,
    #    not silently produce a graph without CAZymes)
    cazyme_map = {}
    df_cazyme = pd.read_csv(cazyme_csv, sep="\t" if str(cazyme_csv).endswith(".tsv") else ",")
    for col in ("gene_id", "cazyme_family"):
        if col not in df_cazyme.columns:
            raise ValueError(f"{cazyme_csv} has no '{col}' column")
    for _, row in df_cazyme.iterrows():
        gid = str(row["gene_id"]).strip()
        caz = str(row["cazyme_family"]).strip()
        cls = str(row.get("cazyme_class", "CAZyme")).strip()
        if gid not in cazyme_map:
            cazyme_map[gid] = {
                'families': [caz],
                'classes': [cls],
                'evalue': str(row.get("evalue", "")),
                'score': str(row.get("score", "")),
            }
        else:
            if caz not in cazyme_map[gid]['families']:
                cazyme_map[gid]['families'].append(caz)
            if cls not in cazyme_map[gid]['classes']:
                cazyme_map[gid]['classes'].append(cls)
    if not cazyme_map:
        warn(f"{cazyme_csv} lists no CAZyme genes; no node will be labelled CAZyme")

    # 2. Parse BGC region GenBanks or table coordinates
    bgc_map = parse_bgc_data(bgc_dir, regions_csv, gff_dir)
    print(f"Loaded {len(cazyme_map)} CAZyme gene annotations and {len(bgc_map)} BGC CDS features.")

    # 3. Map homologous gene families via PPanGGOLiN matrix
    pangenome_path = Path(pangenome_csv)
    pangenome_file = None
    if pangenome_path.is_dir():
        for candidate in ["matrix.csv", "gene_presence_absence.csv"]:
            if (pangenome_path / candidate).exists():
                pangenome_file = pangenome_path / candidate
                break
        if not pangenome_file:
            csv_files = list(pangenome_path.glob("*.csv"))
            if csv_files:
                pangenome_file = csv_files[0]
    elif pangenome_path.is_file():
        pangenome_file = pangenome_path

    family_meta = {}
    gene_to_family = {}
    if pangenome_file and pangenome_file.exists() and pangenome_file.stat().st_size > 0:
        df_pan = pd.read_csv(pangenome_file, dtype=str, low_memory=False)
        gene_col = "Gene" if "Gene" in df_pan.columns else df_pan.columns[0]
        sample_cols = [c for c in df_pan.columns if c not in MATRIX_META_COLS]
        if focal_strain and focal_strain not in sample_cols:
            warn(f"focal strain '{focal_strain}' is not a genome column of {pangenome_file.name}")

        genes_fh = genes_writer = None
        if genes_csv_out:
            Path(genes_csv_out).parent.mkdir(parents=True, exist_ok=True)
            genes_fh = open(genes_csv_out, "w", newline="")
            genes_writer = csv.writer(genes_fh)
            genes_writer.writerow(["gene_family", "genome_id", "gene_id", "cazyme_family", "bgc_id", "bgc_type"])
        family_rows = []

        for _, row in df_pan.iterrows():
            fam = str(row[gene_col]).strip()
            fam_caz_fams = set()
            fam_caz_classes = set()
            fam_bgc_types = set()
            fam_bgc_ids = set()
            # Genomes holding the family, and those where one of its genes
            # itself carries the annotation: the family label is a union over
            # all members, so these counts show how well it is supported.
            genomes, caz_genomes, bgc_genomes = set(), set(), set()
            focal_caz, focal_bgc = set(), set()

            for sc in sample_cols:
                val = str(row.get(sc, ""))
                if val and val != "nan":
                    for token in val.replace("\t", " ").replace(";", " ").split():
                        t = token.strip()
                        gene_to_family[t] = fam
                        genomes.add(sc)
                        caz = bgc = None
                        if t in cazyme_map:
                            caz = cazyme_map[t]
                            fam_caz_fams.update(caz['families'])
                            fam_caz_classes.update(caz['classes'])
                            caz_genomes.add(sc)
                        if t in bgc_map:
                            bgc = bgc_map[t]
                            fam_bgc_types.add(bgc['bgc_type'])
                            fam_bgc_ids.add(bgc['bgc_id'])
                            bgc_genomes.add(sc)
                        if sc == focal_strain:
                            if caz:
                                focal_caz.update(caz['families'])
                            if bgc:
                                focal_bgc.add(bgc['bgc_id'])
                        if genes_writer:
                            genes_writer.writerow([
                                fam, sc, t,
                                ";".join(caz['families']) if caz else "",
                                bgc['bgc_id'] if bgc else "",
                                bgc['bgc_type'] if bgc else "",
                            ])

            is_caz = len(fam_caz_fams) > 0
            is_bgc = len(fam_bgc_types) > 0

            if is_bgc and is_caz:
                status = "BGC_and_CAZyme"
            elif is_bgc:
                status = "BGC_only"
            elif is_caz:
                status = "CAZyme_only"
            else:
                status = "Other"

            family_meta[fam] = {
                'status': status,
                'is_bgc': "True" if is_bgc else "False",
                'bgc_type': ";".join(sorted(fam_bgc_types)) if fam_bgc_types else "None",
                'bgc_id': ";".join(sorted(fam_bgc_ids)) if fam_bgc_ids else "None",
                'is_cazyme': "True" if is_caz else "False",
                'cazyme_family': ";".join(sorted(fam_caz_fams)) if fam_caz_fams else "None",
                'cazyme_class': ";".join(sorted(fam_caz_classes)) if fam_caz_classes else "Non-CAZyme",
                'n_caz_genomes': len(caz_genomes),
                'n_bgc_genomes': len(bgc_genomes),
                'focal_caz': ";".join(sorted(focal_caz)) if focal_caz else "None",
                'focal_bgc': ";".join(sorted(focal_bgc)) if focal_bgc else "None",
            }
            family_rows.append({
                'gene_family': fam,
                'annotation': str(row.get("Annotation", "")),
                'status': status,
                'n_genomes': len(genomes),
                'cazyme_family': family_meta[fam]['cazyme_family'],
                'n_genomes_cazyme': len(caz_genomes),
                'bgc_type': family_meta[fam]['bgc_type'],
                'n_genomes_bgc': len(bgc_genomes),
                'focal_cazyme_family': family_meta[fam]['focal_caz'] if focal_strain else "",
                'focal_bgc_id': family_meta[fam]['focal_bgc'] if focal_strain else "",
                'cazyme_genomes': ";".join(sorted(caz_genomes)),
                'bgc_genomes': ";".join(sorted(bgc_genomes)),
            })

        if genes_fh:
            genes_fh.close()
            print(f"Saved per-gene family membership to {genes_csv_out}")
        if family_csv_out:
            Path(family_csv_out).parent.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(family_rows).to_csv(family_csv_out, index=False)
            print(f"Saved {len(family_rows)} gene families with genome support to {family_csv_out}")

    else:
        warn(f"no pangenome matrix found at {pangenome_csv}; labelling nodes from the "
             f"locus tags stored in the GEXF instead")

    # 4. Generate BGC + CAZyme overlap table
    overlap_rows = []
    for lt, binfo in bgc_map.items():
        if lt in cazyme_map:
            cinfo = cazyme_map[lt]
            fam = gene_to_family.get(lt, "Unclustered")
            overlap_rows.append({
                'strain': binfo['strain'],
                'locus_tag': lt,
                'gene_name': binfo['gene_name'],
                'product': binfo['product'],
                'bgc_id': binfo['bgc_id'],
                'bgc_type': binfo['bgc_type'],
                'cazyme_family': ";".join(cinfo['families']),
                'cazyme_class': ";".join(cinfo['classes']),
                'evalue': cinfo['evalue'],
                'score': cinfo['score'],
                'pangenome_family': fam
            })

    df_overlap = pd.DataFrame(overlap_rows)
    if not df_overlap.empty:
        df_overlap = df_overlap.sort_values(by=['strain', 'bgc_type', 'cazyme_family'])
    df_overlap.to_csv(str(overlap_csv_out), index=False)
    print(f"Saved {len(df_overlap)} overlapping genes (BGC + CAZyme) to {overlap_csv_out}")

    # 5. Parse and Enrich GEXF with <viz:color> and node attributes
    with open(str(gexf_in), 'r', encoding='utf-8') as f:
        gexf_content = f.read()

    # Sanitize unescaped XML characters (< and >) in attribute values
    gexf_content = re.sub(r'value="([^"]*)"', lambda m: 'value="' + m.group(1).replace('<', '&lt;').replace('>', '&gt;') + '"', gexf_content)
    root = ET.fromstring(gexf_content)
    tree = ET.ElementTree(root)

    uri = root.tag.split('}')[0][1:] if root.tag.startswith('{') else ""
    viz_uri = f"{uri}/viz" if uri else "http://www.gexf.net/1.2draft/viz"
    
    if uri:
        ET.register_namespace('', uri)
        ET.register_namespace('viz', viz_uri)
        ns = {'g': uri, 'viz': viz_uri}
        tag_prefix = f"{{{uri}}}"
        viz_prefix = f"{{{viz_uri}}}"
    else:
        ns = {}
        tag_prefix = ""
        viz_prefix = ""

    # Locate attributes container for nodes
    node_attributes = None
    attrs_query = './/g:attributes' if ns else './/attributes'
    for attrs in root.findall(attrs_query, ns):
        if attrs.attrib.get('class') == 'node':
            node_attributes = attrs
            break

    if node_attributes is None:
        graph = root.find('g:graph', ns) if ns else root.find('graph')
        node_attributes = ET.SubElement(graph, f"{tag_prefix}attributes", {'class': 'node', 'mode': 'static'})

    # Find highest attribute id across node and edge classes; PPanGGOLiN numbers
    # them from one sequence, so node-only ids would collide with edge ids
    max_id = 0
    attr_query = 'g:attribute' if ns else 'attribute'
    for attr in root.iter(f"{tag_prefix}attribute"):
        try:
            max_id = max(max_id, int(attr.attrib.get('id', 0)))
        except ValueError:
            pass

    # Define new attribute IDs
    bgc_caz_overlap_attr_id = str(max_id + 1)
    overlap_attr_id = str(max_id + 2)
    is_bgc_attr_id = str(max_id + 3)
    bgc_type_attr_id = str(max_id + 4)
    is_cazyme_attr_id = str(max_id + 5)
    caz_fam_attr_id = str(max_id + 6)
    caz_cls_attr_id = str(max_id + 7)
    bgc_id_attr_id = str(max_id + 10)  # +8/+9 are the focal strain attributes
    caz_n_attr_id = str(max_id + 11)
    bgc_n_attr_id = str(max_id + 12)

    # Define new attribute elements ordered right after 'product'
    new_attrs = [
        ET.Element(f"{tag_prefix}attribute", {'id': bgc_caz_overlap_attr_id, 'title': 'bgc_cazyme_overlap', 'type': 'string'}),
        ET.Element(f"{tag_prefix}attribute", {'id': bgc_type_attr_id, 'title': 'bgc_type', 'type': 'string'}),
        ET.Element(f"{tag_prefix}attribute", {'id': bgc_id_attr_id, 'title': 'bgc_id', 'type': 'string'}),
        ET.Element(f"{tag_prefix}attribute", {'id': caz_fam_attr_id, 'title': 'cazyme_family', 'type': 'string'}),
        ET.Element(f"{tag_prefix}attribute", {'id': caz_cls_attr_id, 'title': 'cazyme_class', 'type': 'string'}),
        ET.Element(f"{tag_prefix}attribute", {'id': caz_n_attr_id, 'title': 'cazyme_n_genomes', 'type': 'integer'}),
        ET.Element(f"{tag_prefix}attribute", {'id': bgc_n_attr_id, 'title': 'bgc_n_genomes', 'type': 'integer'}),
        ET.Element(f"{tag_prefix}attribute", {'id': is_bgc_attr_id, 'title': 'is_bgc', 'type': 'string'}),
        ET.Element(f"{tag_prefix}attribute", {'id': is_cazyme_attr_id, 'title': 'is_cazyme', 'type': 'string'}),
        ET.Element(f"{tag_prefix}attribute", {'id': overlap_attr_id, 'title': 'overlap_status', 'type': 'string'})
    ]

    prod_idx = -1
    for i, child in enumerate(list(node_attributes)):
        if child.attrib.get('title') == 'product':
            prod_idx = i
            break
    if prod_idx != -1:
        for j, new_attr in enumerate(new_attrs):
            node_attributes.insert(prod_idx + 1 + j, new_attr)
    else:
        for new_attr in new_attrs:
            node_attributes.append(new_attr)

    # Okabe-Ito colours, chosen so the three highlighted classes differ in hue
    # (orange / blue / green) and not only in shade. BGC_and_CAZyme used to be
    # reddish purple, which was hard to tell from BGC vermillion at small sizes.
    COLOR_HEX = {
        'BGC_and_CAZyme': '#009E73',  # bluish green
        'BGC_only':       '#D55E00',  # vermillion
        'CAZyme_only':    '#0072B2',  # blue
        'Other':          '#BDBDBD',  # neutral gray
    }
    # Gephi imports viz:size as is. PPanGGOLiN sizes nodes by genome count, which
    # leaves accessory BGC/CAZyme families as dots next to large core nodes, so
    # size by class instead (nb_genomes stays available as an attribute).
    NODE_SIZE = {'BGC_and_CAZyme': 12, 'BGC_only': 7, 'CAZyme_only': 7, 'Other': 3}
    FADE = 0.8  # blend toward white for families absent from the focal strain

    def rgb(hex_color, fade=0.0):
        r, g, b = (int(hex_color[i:i + 2], 16) for i in (1, 3, 5))
        return {k: str(round(v + (255 - v) * fade)) for k, v in zip('rgb', (r, g, b))}

    def set_viz(elem, tag, values):
        v = elem.find(f"{viz_prefix}{tag}")
        if v is None:
            v = ET.SubElement(elem, f"{viz_prefix}{tag}")
        v.attrib.clear()
        v.attrib.update(values)

    def attr_id_by_title(attr_class, title):
        for attrs in root.findall(attrs_query, ns):
            if attrs.attrib.get('class') == attr_class:
                for a in attrs.findall(attr_query, ns):
                    if a.attrib.get('title') == title:
                        return a.attrib.get('id')
        return None

    # Focal strain: PPanGGOLiN writes one node attribute and one edge attribute
    # per genome, titled by genome id, holding that genome's genes/edge count.
    focal_node_attr = focal_edge_attr = None
    if focal_strain:
        focal_node_attr = attr_id_by_title('node', focal_strain)
        focal_edge_attr = attr_id_by_title('edge', focal_strain)
        if focal_node_attr is None:
            print(f"Warning: focal strain '{focal_strain}' is not a genome in {gexf_in.name}; "
                  f"no strain highlighting applied", file=sys.stderr)
            focal_strain = None
    nb_genomes_attr = attr_id_by_title('node', 'nb_genomes')

    if focal_strain:
        focal_attr_id = str(max_id + 8)
        focal_lt_attr_id = str(max_id + 9)
        node_attributes.append(ET.Element(f"{tag_prefix}attribute",
                                          {'id': focal_attr_id, 'title': 'focal_strain', 'type': 'string'}))
        node_attributes.append(ET.Element(f"{tag_prefix}attribute",
                                          {'id': focal_lt_attr_id, 'title': 'focal_locus_tag', 'type': 'string'}))
        focal_caz_attr_id = str(max_id + 13)
        focal_bgc_attr_id = str(max_id + 14)
        node_attributes.append(ET.Element(f"{tag_prefix}attribute",
                                          {'id': focal_caz_attr_id, 'title': 'focal_cazyme_family', 'type': 'string'}))
        node_attributes.append(ET.Element(f"{tag_prefix}attribute",
                                          {'id': focal_bgc_attr_id, 'title': 'focal_bgc_id', 'type': 'string'}))

    nodes_query = './/g:node' if ns else './/node'
    edges_query = './/g:edge' if ns else './/edge'
    attvalues_query = 'g:attvalues' if ns else 'attvalues'
    attvalue_query = 'g:attvalue' if ns else 'attvalue'

    nodes = root.findall(nodes_query, ns)
    status_counts = {'BGC_and_CAZyme': 0, 'BGC_only': 0, 'CAZyme_only': 0, 'Other': 0}
    focal_counts = {'unique': 0, 'shared': 0, 'absent': 0}

    for node in nodes:
        node_id = str(node.attrib.get('id', '')).strip()
        node_label = str(node.attrib.get('label', '')).strip()

        attvalues = node.find(attvalues_query, ns)
        if attvalues is None:
            attvalues = ET.SubElement(node, f"{tag_prefix}attvalues")

        # Resolve cluster metadata
        meta = None
        if node_label in family_meta:
            meta = family_meta[node_label]
        elif node_id in family_meta:
            meta = family_meta[node_id]
        
        # Fallback inspection across existing node attribute values
        if meta is None:
            found_caz = set()
            found_cls = set()
            found_bgc = set()
            found_bgc_ids = set()
            for attval in attvalues.findall(attvalue_query, ns):
                val = str(attval.attrib.get('value', ''))
                for gid in val.replace(";", " ").replace(",", " ").split():
                    t = gid.strip()
                    if t in cazyme_map:
                        found_caz.update(cazyme_map[t]['families'])
                        found_cls.update(cazyme_map[t]['classes'])
                    if t in bgc_map:
                        found_bgc.add(bgc_map[t]['bgc_type'])
                        found_bgc_ids.add(bgc_map[t]['bgc_id'])

            is_c = len(found_caz) > 0
            is_b = len(found_bgc) > 0
            if is_b and is_c:
                st = "BGC_and_CAZyme"
            elif is_b:
                st = "BGC_only"
            elif is_c:
                st = "CAZyme_only"
            else:
                st = "Other"
            meta = {
                'status': st,
                'is_bgc': "True" if is_b else "False",
                'bgc_type': ";".join(sorted(found_bgc)) if found_bgc else "None",
                'bgc_id': ";".join(sorted(found_bgc_ids)) if found_bgc_ids else "None",
                'is_cazyme': "True" if is_c else "False",
                'cazyme_family': ";".join(sorted(found_caz)) if found_caz else "None",
                'cazyme_class': ";".join(sorted(found_cls)) if found_cls else "Non-CAZyme"
            }

        cur_status = meta['status']
        status_counts[cur_status] = status_counts.get(cur_status, 0) + 1

        # Focal strain presence: unique (only in focal), shared, or absent
        fade = 0.0
        size = NODE_SIZE[cur_status]
        if focal_strain:
            values = {a.attrib.get('for'): a.attrib.get('value', '')
                      for a in attvalues.findall(attvalue_query, ns)}
            focal_lt = values.get(focal_node_attr, '').strip()
            if not focal_lt:
                presence = 'absent'
                fade = FADE
            elif values.get(nb_genomes_attr, '').strip() == '1':
                presence = 'unique'
                size = round(size * 1.5)
            else:
                presence = 'shared'
            focal_counts[presence] += 1
            ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': focal_attr_id, 'value': presence})
            ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': focal_lt_attr_id, 'value': focal_lt or 'None'})
            if 'focal_caz' in meta:
                ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': focal_caz_attr_id, 'value': meta['focal_caz']})
                ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': focal_bgc_attr_id, 'value': meta['focal_bgc']})

        # Apply Gephi <viz:color> and <viz:size>; alpha must be 1 (PPanGGOLiN writes 0)
        set_viz(node, 'color', {**rgb(COLOR_HEX[cur_status], fade), 'a': '1.0'})
        set_viz(node, 'size', {'value': str(size)})

        # Append attribute values
        ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': bgc_caz_overlap_attr_id, 'value': cur_status})
        ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': overlap_attr_id, 'value': cur_status})
        ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': is_bgc_attr_id, 'value': meta['is_bgc']})
        ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': bgc_type_attr_id, 'value': meta['bgc_type']})
        ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': bgc_id_attr_id, 'value': meta['bgc_id']})
        ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': is_cazyme_attr_id, 'value': meta['is_cazyme']})
        ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': caz_fam_attr_id, 'value': meta['cazyme_family']})
        ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': caz_cls_attr_id, 'value': meta['cazyme_class']})
        if 'n_caz_genomes' in meta:
            ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': caz_n_attr_id, 'value': str(meta['n_caz_genomes'])})
            ET.SubElement(attvalues, f"{tag_prefix}attvalue", {'for': bgc_n_attr_id, 'value': str(meta['n_bgc_genomes'])})

    # Edges: light gray so they do not drown the node colours. With a focal
    # strain, its own adjacencies are drawn darker, tracing its genome
    # through the graph.
    for edge in root.findall(edges_query, ns):
        on_focal = False
        if focal_edge_attr is not None:
            attvalues = edge.find(attvalues_query, ns)
            if attvalues is not None:
                for a in attvalues.findall(attvalue_query, ns):
                    if a.attrib.get('for') == focal_edge_attr and a.attrib.get('value', '0') not in ('', '0'):
                        on_focal = True
                        break
        set_viz(edge, 'color', {**rgb('#555555' if on_focal else '#DDDDDD'), 'a': '1.0'})

    tree.write(str(gexf_out), encoding='utf-8', xml_declaration=True)
    print(f"Enriched {gexf_out.name}: {len(nodes)} nodes processed.")
    print(f"Status breakdown: {status_counts}")
    if focal_strain:
        print(f"Focal strain {focal_strain}: {focal_counts}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__ or "Annotate a PPanGGOLiN GEXF with BGC and CAZyme classes")
    ap.add_argument("gexf_in")
    ap.add_argument("pangenome_csv", help="gene_pres_abs directory or matrix.csv")
    ap.add_argument("cazyme_csv", help="df_cazyme.csv")
    ap.add_argument("gexf_out")
    ap.add_argument("--bgc-dir", required=True, help="data/interim/bgcs/<name>/<antismash version>")
    ap.add_argument("--overlap-csv", required=True, help="output table of genes in both a BGC and a CAZyme")
    ap.add_argument("--regions-csv", help="df_regions_antismash_<version>.csv, used if region GenBanks are unreadable")
    ap.add_argument("--gff-dir", help="directory with <genome_id>/<genome_id>.gff, used with --regions-csv")
    ap.add_argument("--focal-strain", default="", help="genome_id to highlight")
    ap.add_argument("--family-csv", help="output table: genome support per gene family")
    ap.add_argument("--genes-csv", help="output table: one row per gene with its family and genome")
    a = ap.parse_args()
    inject_cazyme_and_bgc_to_gexf(a.gexf_in, a.pangenome_csv, a.cazyme_csv, a.gexf_out, a.bgc_dir, a.overlap_csv,
                                  focal_strain=a.focal_strain or None, regions_csv=a.regions_csv, gff_dir=a.gff_dir,
                                  family_csv_out=a.family_csv, genes_csv_out=a.genes_csv)
