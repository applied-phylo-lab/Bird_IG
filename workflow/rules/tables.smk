"""Stage 7 -- publication-facing annotation tables.

Both scripts already took INPUT_DIR positionally; the point of wiring them up is
declaring what they read, so the DAG can tell when a table has gone stale. That
was the gap that let D_inversions.tsv sit three months out of date behind a
refreshed IGHD.csv.

assign_haplotype_source rule queries the NCBI Datasets API, so it is a localrule
with retries and is never submitted to the cluster.

The V gene columns come from DE-MIRRORED gene lists, not from gene_list.csv:
the caller writes nearly every IGH V gene twice, once per strand, so the raw
list doubles IGH. Each list is given with the de-mirrored twin that
repeat_alignment/scan_strand_mirroring.py built from it.

There are two of each, in order of precedence. The h3n7 pair is the lineage
every manuscript figure reads and supplies all but one haplotype; the plain
gene_list.csv pair fills the seven haplotypes missing from it, of which one --
Songbirds/RedWinged_Blackbird/bAgePho0_pri -- is in the analysis index and
would otherwise have blank V gene columns. The fallback never overrides a
haplotype the first list covers. Set both pairs to the same raw path to go back
to counting raw calls. See docs/demirrored_reproduction.md.
"""

GENE_LISTS_RAW = config.get("gene_lists_raw", [
    f"{INPUT_DIR}/gene_list-igl_h3_n7.csv",
    f"{INPUT_DIR}/gene_list.csv",
])
GENE_LISTS_DEMIRRORED = config.get("gene_lists_demirrored", [
    f"{INPUT_DIR}/strand_mirroring_h3n7_tables_genes.csv",
    f"{INPUT_DIR}/strand_mirroring_all_tables_genes.csv",
])

localrules: haplotype_sources


rule haplotype_sources:
    """Assembly provenance per haplotype, from the NCBI Datasets API.

    Cached in ncbi_bioproject_cache.json, so a re-run only fetches accessions it
    has not seen. Network-bound and rate-limited: keep it off the cluster.
    """
    input:
        index=_index_path,
    output:
        f"{INPUT_DIR}/haplotype_sources.csv",
    params:
        script=f"{REPO_DIR}/annotation_tables/assign_haplotype_source.py",
    retries: 3
    log:
        f"{INPUT_DIR}/logs/haplotype_sources.log",
    resources:
        mem_mb=2000,
        runtime=120,
    shell:
        "python {params.script} {INPUT_DIR} > {log} 2>&1"


rule summary_tables:
    """main_table / species_summary / source_summary / v_gene_table /
    d_gene_table, each also in a _published variant that drops the unpublished
    Darwin's finches."""
    input:
        index=_index_path,
        sources=f"{INPUT_DIR}/haplotype_sources.csv",
        inv=f"{INPUT_DIR}/inversion_stats.tsv",
        palindromes=f"{INPUT_DIR}/palindromes.tsv",
        vgp=f"{INPUT_DIR}/IGH_VGP_table.tsv",
        traits=f"{INPUT_DIR}/species_traits_avonet.csv",
        species_set=f"{INPUT_DIR}/species_annotation_summary.tsv",
        genes=GENE_LISTS_DEMIRRORED,
        genes_raw=GENE_LISTS_RAW,
        d_genes=f"{INPUT_DIR}/bird_d_genes.csv",
    output:
        SUMMARY_TABLES,
        readme=f"{INPUT_DIR}/summary_tables/README.md",
    params:
        script=f"{REPO_DIR}/annotation_tables/build_summary_tables.py",
    log:
        f"{INPUT_DIR}/logs/summary_tables.log",
    resources:
        mem_mb=16000,
        runtime=120,
    shell:
        "python {params.script} {INPUT_DIR}"
        " --genes {input.genes} --genes-raw {input.genes_raw}"
        " --species-set {input.species_set}"
        " > {log} 2>&1"
