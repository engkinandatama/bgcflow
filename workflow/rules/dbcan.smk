dbcan_db_dir = Path("resources/dbcan_db")

rule install_dbcan_db:
    output:
        hmm = dbcan_db_dir / "dbCAN-HMMdb.txt",
        pressed = dbcan_db_dir / "dbCAN-HMMdb.txt.h3i"
    conda:
        "../envs/dbcan.yaml"
    log:
        "logs/dbcan/install_dbcan_db.log"
    shell:
        """
        mkdir -p {dbcan_db_dir}
        curl -sSL "https://dbcan.s3.us-west-2.amazonaws.com/db_v5-2-9_5-5-2026/dbCAN.hmm" -o {output.hmm} 2>> {log}
        hmmpress -f {output.hmm} &>> {log}
        """


rule dbcan_annotate:
    input:
        faa = "data/interim/prokka/{strains}/{strains}.faa",
        hmm = rules.install_dbcan_db.output.hmm
    output:
        tsv = "data/interim/dbcan/{strains}/{strains}_cazyme.tsv"
    # pyhmmer would otherwise use every core per job and ignore --cores
    threads: 4
    conda:
        "../envs/dbcan.yaml"
    log:
        "logs/dbcan/dbcan_annotate_{strains}.log"
    shell:
        """
        python workflow/bgcflow/bgcflow/data/run_dbcan_pyhmmer.py {input.faa} {input.hmm} {output.tsv} {wildcards.strains} {threads} 2>> {log}
        """

rule dbcan_summary:
    input:
        tsv = lambda wildcards: [f"data/interim/dbcan/{s}/{s}_cazyme.tsv" for s in PEP_PROJECTS[wildcards.name].sample_table["genome_id"]]
    output:
        csv = "data/processed/{name}/tables/df_cazyme.csv",
        matrix = "data/processed/{name}/tables/df_cazyme_matrix.csv"
    conda:
        "../envs/dbcan.yaml"
    log:
        "logs/dbcan/dbcan_summary_{name}.log"
    shell:
        """
        python workflow/bgcflow/bgcflow/data/summarize_dbcan.py {output.csv} {output.matrix} {input.tsv} 2>> {log}
        """

rule enrich_ppanggolin_gexf:
    input:
        # write_pangenome is a directory output holding pangenomeGraph.gexf and matrix.csv
        pangenome = "data/processed/{name}/ppanggolin/genome/write_pangenome",
        cazyme_csv = "data/processed/{name}/tables/df_cazyme.csv",
        bgc_dir = f"data/interim/bgcs/{{name}}/{dependency_version['antismash']}",
        regions_csv = f"data/processed/{{name}}/tables/df_regions_antismash_{dependency_version['antismash']}.csv"
    output:
        gexf_annotated = "data/processed/{name}/ppanggolin/genome/pangenomeGraph_annotated.gexf",
        overlap_csv = "data/processed/{name}/tables/df_bgc_cazyme_overlap.csv",
        family_csv = "data/processed/{name}/tables/df_pangenome_family_support.csv",
        genes_csv = "data/processed/{name}/tables/df_pangenome_genes.csv"
    params:
        # Optional genome_id to highlight in Gephi, set as `focal_strain` in the project PEP yaml
        focal = lambda wildcards: PEP_PROJECTS[wildcards.name].config.get("focal_strain", "") or "",
        gff_dir = "data/interim/prokka"
    conda:
        "../envs/dbcan.yaml"
    log:
        "logs/ppanggolin/enrich_gexf_{name}.log"
    shell:
        """
        python workflow/bgcflow/bgcflow/data/inject_gexf_metadata.py \
            {input.pangenome}/pangenomeGraph.gexf {input.pangenome} {input.cazyme_csv} {output.gexf_annotated} \
            --bgc-dir {input.bgc_dir} --overlap-csv {output.overlap_csv} \
            --regions-csv {input.regions_csv} --gff-dir {params.gff_dir} \
            --family-csv {output.family_csv} --genes-csv {output.genes_csv} \
            --focal-strain '{params.focal}' &>> {log}
        """

