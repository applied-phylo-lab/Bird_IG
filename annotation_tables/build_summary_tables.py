"""
Build the publication-facing summary tables for the manuscript.

Combines summary_features.csv, gene_list.csv, inversion_stats.tsv,
D_inversions.tsv, palindromes.tsv, and haplotype_sources.csv (see
assign_haplotype_source.py) into a small set of clean, documented tables
under {INPUT_DIR}/summary_tables/.

Inversion/D-gene/palindrome analyses are IGH-only in this pipeline (see
README.md), so those columns are populated only for IGH rows.

A haplotype's IGH (or IGL) locus is sometimes split across multiple contigs
in summary_features.csv (one row per contig). This script aggregates to one
row per Order/Species/Haplotype/Locus, summing gene counts across contigs and
recomputing fractions from the summed numerator/denominator (never averaging
fractions directly).

Usage:
    python build_summary_tables.py [INPUT_DIR] [--genes GENE_LIST]

--genes points the V gene columns at a de-mirrored gene list from
repeat_alignment/scan_strand_mirroring.py instead of the raw gene_list.csv.
The raw list carries nearly every IGH V gene twice, once per strand, so NumV
and v_gene_table.csv double-count IGH without it. See
docs/demirrored_reproduction.md.

Writes, each as an "all haplotypes" version and a "_published" version that
drops the unpublished Darwin's finches (EXCLUDE_FROM_PUBLISHED, above):
    {INPUT_DIR}/summary_tables/main_table[_published].csv        -- one row per haplotype x locus
    {INPUT_DIR}/summary_tables/species_summary[_published].csv  -- one row per species (mean/range over haplotypes)
    {INPUT_DIR}/summary_tables/source_summary[_published].csv   -- one row per assembly project
    {INPUT_DIR}/summary_tables/v_gene_table[_published].csv     -- one row per called V gene
    {INPUT_DIR}/summary_tables/d_gene_table[_published].csv     -- one row per called D gene (IGH only)
    {INPUT_DIR}/summary_tables/README.md                        -- column documentation
"""
import argparse, csv, json, os, re, sys
from collections import defaultdict

_ap = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
_ap.add_argument("input_dir", nargs="?",
                 default="/local/storage/kav67/clean_birds",
                 help="root of the per-haplotype tree (INPUT_DIR)")
_ap.add_argument("--genes", nargs="+", default=None, metavar="GENE_LIST",
                 help="de-mirrored V gene table(s) to use instead of "
                      "INPUT_DIR/gene_list.csv. Several are read in order of "
                      "precedence: the first one holding a given "
                      "haplotype x locus supplies it, later ones only fill "
                      "what the earlier ones do not have (see module "
                      "docstring)")
_ap.add_argument("--species-set", default=None, metavar="TSV",
                 help="species_annotation_summary.tsv: the project's own "
                      "species list and Group assignment, used for "
                      "source_summary.csv. Default "
                      "INPUT_DIR/species_annotation_summary.tsv")
_ap.add_argument("--all-species", action="store_true",
                 help="build on every species in summary_features.csv instead "
                      "of the dataset defined by --species-set plus the "
                      "de-mirrored analysis filters (see dataset_species())")
_ap.add_argument("--vgp-table", default=None, metavar="TSV",
                 help="de-mirrored VGP table; its species are those passing "
                      "the NumV > 2 cut. Default "
                      "INPUT_DIR/IGH_VGP_table_v2_demirrored.tsv")
_ap.add_argument("--tree", default=None, metavar="NWK",
                 help="species tree; default "
                      "INPUT_DIR/vgp_birds_v2_demirrored.nwk")
_ap.add_argument("--genes-raw", nargs="+", default=None, metavar="GENE_LIST",
                 help="the un-de-mirrored list(s) --genes was built from, used "
                      "only to tell 'no gene data here' (blank) apart from "
                      "'nothing survived de-mirroring' (0). Defaults to "
                      "--genes, i.e. to not drawing that distinction")
_args = _ap.parse_args()

INPUT_DIR = _args.input_dir
OUT_DIR = os.path.join(INPUT_DIR, "summary_tables")
GENE_LISTS = _args.genes or [os.path.join(INPUT_DIR, "gene_list.csv")]
GENE_LISTS_RAW = _args.genes_raw or GENE_LISTS
ALL_SPECIES = _args.all_species
SPECIES_SET = _args.species_set or os.path.join(
    INPUT_DIR, "species_annotation_summary.tsv")
VGP_TABLE = _args.vgp_table or os.path.join(
    INPUT_DIR, "IGH_VGP_table_v2_demirrored.tsv")
TREE_FILE = _args.tree or os.path.join(INPUT_DIR, "vgp_birds_v2_demirrored.nwk")
INV_MINLEN = "250"  # the only threshold summarize_inversions.py emits; matches D_inversions.tsv default

# Sources excluded from the *_published.csv variants. Only Darwin's finches so
# far (explicitly asked for) -- note the one Red-winged Blackbird assembly is
# also Source-tagged "Unpublished" but is deliberately NOT in this set unless
# asked, since it wasn't part of the request that created this filter.
EXCLUDE_FROM_PUBLISHED = {"Unpublished Darwin finch"}

# Species with no LatinName in IGH_VGP_table.tsv / species_traits_avonet.csv / NCBI cache
# (mainly VGP doves whose local filenames don't embed a GCA accession).
MANUAL_LATIN = {
    "Eurasian_CollaredDove": "Streptopelia decaocto",
    "Pink_Pigeon": "Nesoenas mayeri",
    "Nicobar_Pigeon": "Caloenas nicobarica",
    "BandTailed_Pigeon": "Patagioenas fasciata",
    "Rock_Dove": "Columba livia",
    "European_Turtle_Dove": "Streptopelia turtur",
    # unpublished Darwin's finches, no NCBI accession to pull from
    "Common_cactus_finch": "Geospiza scandens",
    "Large_ground_finch": "Geospiza magnirostris",
    "Medium_ground_finch": "Geospiza fortis",
    "Small_ground_finch": "Geospiza fuliginosa",
}


def path(*p):
    return os.path.join(INPUT_DIR, *p)


def write_table(rows, cols, name, source_field="Source"):
    """Writes {name}.csv (all rows) and {name}_published.csv (rows whose
    Source isn't in EXCLUDE_FROM_PUBLISHED -- for species_summary.csv rows,
    source_field is "Sources" and holds a ";"-joined list instead of one value)."""
    full_path = os.path.join(OUT_DIR, f"{name}.csv")
    with open(full_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, restval="")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {full_path} ({len(rows)} rows)")

    def is_published(row):
        val = row.get(source_field, "")
        srcs = val.split(";") if source_field == "Sources" else [val]
        return not any(s in EXCLUDE_FROM_PUBLISHED for s in srcs)

    pub_rows = [r for r in rows if is_published(r)]
    pub_path = os.path.join(OUT_DIR, f"{name}_published.csv")
    with open(pub_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, restval="")
        w.writeheader()
        w.writerows(pub_rows)
    print(f"wrote {pub_path} ({len(pub_rows)} rows, {len(rows) - len(pub_rows)} excluded)")


def load_latin_names():
    latin = {}
    with open(path("IGH_VGP_table.tsv")) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["LatinName"]:
                latin[row["Species"]] = row["LatinName"]
    with open(path("species_traits_avonet.csv")) as f:
        for row in csv.DictReader(f):
            latin.setdefault(row["Species"], row["LatinName"])

    cache_path = path("ncbi_bioproject_cache.json")
    if os.path.exists(cache_path):
        cache = json.load(open(cache_path))
        with open(path("haplotype_sources.csv")) as f:
            for row in csv.DictReader(f):
                sp = row["Species"]
                if sp in latin:
                    continue
                info = cache.get(row["Accession"])
                if info and info.get("organism"):
                    latin[sp] = info["organism"]

    for sp, name in MANUAL_LATIN.items():
        latin.setdefault(sp, name)
    return latin


def load_sources():
    """(Order,Species,Haplotype) -> (Accession, Source, SourceDetail, HaplotypeType, Published).

    Accession is carried through to the tables so a reader outside the lab can
    resolve a haplotype to an actual INSDC assembly -- the internal shorthand
    (bAquChr2_pri) means nothing to anyone else. Blank for the handful of
    assemblies with no accession on record."""
    src = {}
    with open(path("haplotype_sources.csv")) as f:
        for row in csv.DictReader(f):
            key = (row["Order"], row["Species"], row["Haplotype"])
            src[key] = (row.get("Accession", ""), row["Source"], row["SourceDetail"],
                        row["HaplotypeType"], row["Published"])
    return src


def load_ig_rows(paths):
    """(key, row) for every IGH/IGL V row, plus whether StrandSource is there.

    `paths` is in order of precedence: the first list holding a given
    Order/Species/Haplotype x Locus supplies all of that combination's rows,
    and a later list is consulted only for combinations no earlier one has.
    That is how a haplotype missing from the manuscript gene list still reaches
    the tables instead of silently going blank -- without letting a fallback
    list overwrite anything the manuscript list does cover.
    """
    by_key = {}
    has_src = False
    for rank, src in enumerate(paths):
        with open(src) as f:
            reader = csv.DictReader(f)
            has_src = has_src or "StrandSource" in (reader.fieldnames or [])
            for row in reader:
                if row["Locus"] not in ("IGH", "IGL"):
                    continue
                parts = row["Source"].split("/")
                key = (parts[0], parts[1], "/".join(parts[2:]), row["Locus"])
                slot = by_key.setdefault(key, (rank, []))
                if slot[0] == rank:
                    slot[1].append(row)
    rows = [(key, row) for key, (_, rs) in by_key.items() for row in rs]
    return rows, has_src


def load_gene_counts():
    """(Order/Species/Haplotype, Locus) -> gene-level counts, from gene_list.csv.

    Returns (counts, seen). `counts` holds only combos with at least one gene
    passing filtering; `seen` holds every combo present in the file whatever its
    filtering status. The caller needs both to tell "we have gene data and the
    filtered count is zero" apart from "we have no gene data at all" -- those
    deserve 0 and blank respectively, and conflating them is what made NumV
    disagree with v_gene_table.

    With de-mirrored GENE_LISTS, `seen` has to come from GENE_LISTS_RAW, the
    lists they were built from. A haplotype whose every V position was left
    undecided keeps no row in the de-mirrored file, so taking `seen` from that
    file alone would call it "no gene data" when the truth is "genes were
    called and none survived de-mirroring" -- 0, not blank."""
    seen = {key for key, _ in load_ig_rows(GENE_LISTS_RAW)[0]}

    counts = defaultdict(lambda: {"NumV": 0, "NumV_productive": 0, "NumV_with_RSS": 0})
    for key, row in load_ig_rows(GENE_LISTS)[0]:
        if row["Passes Filtering"] != "True":
            continue
        c = counts[key]
        c["NumV"] += 1
        if row["Productive"] == "True":
            c["NumV_productive"] += 1
        if row["Heptamer"].strip() or row["Nonamer"].strip():
            c["NumV_with_RSS"] += 1
    return counts, seen


def load_inversion_stats():
    """(Order,Species,Haplotype) -> summed IGH inversion stats at INV_MINLEN, across contigs."""
    agg = defaultdict(lambda: {"NumInversions": 0, "NumInversions_diag": 0,
                                "TotalSeqLength_bp": 0, "InvCoverage_bp": 0,
                                "TotalGenes": 0, "GenesOnInv": 0})
    with open(path("inversion_stats.tsv")) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["minlen"] != INV_MINLEN:
                continue
            key = (row["order"], row["species"], row["haplotype"])
            a = agg[key]
            a["NumInversions"] += int(row["num_inversions"])
            a["NumInversions_diag"] += int(row["num_inversions_diag"])
            a["TotalSeqLength_bp"] += int(row["total_seq_length"])
            a["InvCoverage_bp"] += int(row["inv_cov_len"])
            a["TotalGenes"] += int(row["total_genes"])
            a["GenesOnInv"] += int(row["genes_on_inv"])
    return agg


def load_d_inversions():
    """D gene / inversion overlap, if the table is present.

    D_inversions.tsv was retired to {INPUT_DIR}/old_unused/ -- the upstream IGHD.csv
    files became a threshold-swept candidate list and the unfiltered counts are no
    longer meaningful (see that folder's README). Absent means the NumD columns are
    simply left blank rather than the build failing."""
    d = {}
    d_path = path("D_inversions.tsv")
    if not os.path.exists(d_path):
        print("note: D_inversions.tsv not present -- NumD columns left blank")
        return d
    with open(d_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (row["Order"], row["Species"], row["Haplotype"])
            d[key] = {"NumD": int(row["n_d_genes"]), "NumD_on_inv": int(row["n_on_inversion"])}
    return d


def load_palindromes():
    agg = defaultdict(lambda: {"n": 0, "whole": 0.0, "mid20": 0.0, "rand20": 0.0, "delta": 0.0})
    with open(path("palindromes.tsv")) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (row["Order"], row["Species"], row["Haplotype"])
            a = agg[key]
            a["n"] += 1
            a["whole"] += float(row["WholeIdentity"])
            a["mid20"] += float(row["MiddleIdentity20bp"])
            a["rand20"] += float(row["RandomIdentity20bp"])
            a["delta"] += float(row["MiddleMinusWhole"])
    return agg


V_GENE_COLS = ["Order", "Species", "Haplotype", "Locus", "LatinName", "Accession", "Source", "HaplotypeType",
               "Published", "Contig", "Pos", "Strand", "Productive", "PassesFiltering",
               "Heptamer", "Nonamer", "RSS_DownstreamBp", "Sequence"]
D_GENE_COLS = ["Order", "Species", "Haplotype", "Locus", "LatinName", "Accession", "Source", "HaplotypeType",
               "Published", "Contig", "Pos", "Strand", "Productive", "UpstreamHeptamer",
               "UpstreamNonamer", "DownstreamHeptamer", "DownstreamNonamer",
               "LocationRelativeToVCluster", "Sequence"]


def _hap_context(source_field, sources, latin):
    parts = source_field.split("/")
    order, species, hap = parts[0], parts[1], "/".join(parts[2:])
    skey = (order, species, hap)
    accession, source, _detail, hap_type, published = sources.get(skey, ("", "", "", "", ""))
    return {"Order": order, "Species": species, "Haplotype": hap,
            "LatinName": latin.get(species, ""), "Accession": accession, "Source": source,
            "HaplotypeType": hap_type, "Published": published}


def build_v_gene_table(sources, latin, indexed):
    """One row per called V gene from gene_list.csv, with haplotype-level
    context (species, source, haplotype type) joined in so the table is
    usable on its own. TRA/TRB/TRG/TRD rows in gene_list.csv are dropped --
    this project covers IGH/IGL only (see CLAUDE.md); everything else in
    there is leftover annotation from a shared upstream pipeline."""
    rows = []
    skipped = 0
    # A de-mirrored list carries StrandSource, saying how each gene's strand
    # was decided; the raw gene_list.csv has no such column.
    gene_rows, has_src = load_ig_rows(GENE_LISTS)
    for key, row in gene_rows:
        if key[:3] not in indexed:
            skipped += 1
            continue
        out = {
            **_hap_context(row["Source"], sources, latin),
            "Locus": row["Locus"], "Contig": row["Contig"], "Pos": row["Pos"],
            "Strand": row["Strand"], "Productive": row["Productive"],
            "PassesFiltering": row["Passes Filtering"], "Heptamer": row["Heptamer"],
            "Nonamer": row["Nonamer"], "RSS_DownstreamBp": row["Number of bp Downstream (RSS)"],
            "Sequence": row["Sequence"],
        }
        if has_src:
            out["StrandSource"] = row.get("StrandSource", "")
        rows.append(out)
    print(f"v_gene_table: skipped {skipped} genes on haplotypes not in summary_features.csv")
    write_table(rows, V_GENE_COLS + (["StrandSource"] if has_src else []),
                "v_gene_table")


SOURCE_SUMMARY_COLS = ["Group", "UsedInTreeAnalyses", "NumTaxa", "NumHaplotypes",
                       "IGH_OnChromosome", "IGH_PctOnChromosome",
                       "IGL_OnChromosome", "IGL_PctOnChromosome"]

NOT_PLACED = {"", "N/A", "NA", "n/a", "na", "-"}


def norm_latin(name):
    return re.sub(r"[ _]+", "_", (name or "").strip()).lower()


def newick_tips(path):
    """Tip labels of a newick tree. A tip label follows '(' or ',';
    an internal label would follow ')', so this does not pick those up."""
    text = re.sub(r"\[[^\]]*\]", "", open(path).read())
    return {m.group(1).strip().strip("'\"")
            for m in re.finditer(r"[(,]\s*([^(),:;]+)", text)
            if m.group(1).strip()}


def analysis_species():
    """(species in the de-mirrored VGP table, species also on the tree).

    These are the two filters every cross-species figure applies on top of the
    annotation set: NumV > 2 after de-mirroring, which is what the de-mirrored
    VGP table encodes, and then being a tip of the tree. Both are returned as
    normalised LatinNames; a missing file gives an empty set and the matching
    column is left blank rather than guessed at.
    """
    vgp, tips = set(), set()
    if os.path.exists(VGP_TABLE):
        with open(VGP_TABLE) as f:
            vgp = {norm_latin(r["LatinName"])
                   for r in csv.DictReader(f, delimiter="\t")}
    if os.path.exists(TREE_FILE):
        tips = {norm_latin(t) for t in newick_tips(TREE_FILE)}
    return vgp, tips


def build_source_summary(dataset):
    """One row per assembly project, from species_annotation_summary.tsv.

    That file, not haplotype_sources.csv, is the project's own definition of
    the species set and of which project each belongs to: `Group` is VGP (which
    here takes in DToL and the other single-reference consortia), CCGP, or one
    of the two pangenome projects. Deriving a grouping from the NCBI BioProject
    lineage instead would invent a second, disagreeing answer.

    It carries one representative haplotype per locus per row, and that
    haplotype's chromosome, so the chromosome-placement rate comes from the
    same file rather than from a join that could drift.
    """
    rows_in = list(csv.DictReader(open(SPECIES_SET), delimiter="\t"))
    if dataset is not None:
        # The same filter every other table gets, so the counts here describe
        # the dataset the tables are actually built on and not a wider one.
        hap_to_dir = {}
        with open(path("summary_features.csv")) as f:
            for row in csv.DictReader(f):
                hap_to_dir[row["Haplotype"]] = (row["Order"], row["Species"])
        rows_in = [r for r in rows_in
                   if any(hap_to_dir.get(r[f"{L}_Haplotype"].strip()) in dataset
                          for L in ("IGH", "IGL"))]
    groups = defaultdict(list)
    for r in rows_in:
        groups[r["Group"]].append(r)

    def placed(r, locus):
        return r.get(f"{locus}_Chromosome", "").strip() not in NOT_PLACED

    rows = []
    for group, rs in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        names = {norm_latin(r["LatinName"]) for r in rs}
        # Tree-based analyses are VGP only, by decision: the pangenome projects
        # are many haplotypes of few species and would weight the tree, and the
        # CCGP taxa that are on the tree are the two that also have a VGP
        # assembly, so they are already counted under VGP.
        row = {"Group": group,
               "UsedInTreeAnalyses": "yes" if group == "VGP" else "no",
               "NumTaxa": len(names),
               "NumHaplotypes": sum(int(r["NumHaplotypes"] or 0) for r in rs)}
        for locus in ("IGH", "IGL"):
            n = sum(placed(r, locus) for r in rs)
            row[f"{locus}_OnChromosome"] = n
            row[f"{locus}_PctOnChromosome"] = round(100 * n / len(rs), 1)
        rows.append(row)

    all_names = {norm_latin(r["LatinName"]) for r in rows_in}
    n_tree = len({norm_latin(r["LatinName"]) for r in rows_in
                  if r["Group"] == "VGP"})
    print(f"source_summary: {len(rows_in)} rows, {len(all_names)} distinct taxa, "
          f"{len(rows)} groups, from {os.path.basename(SPECIES_SET)}")
    print(f"  tree-based analyses use the VGP group only: {n_tree} taxa")
    for locus in ("IGH", "IGL"):
        n = sum(placed(r, locus) for r in rows_in)
        print(f"  {locus} on a named chromosome: {n}/{len(rows_in)} "
              f"({100 * n / len(rows_in):.1f}%)")
    write_table(rows, SOURCE_SUMMARY_COLS, "source_summary")


def build_d_gene_table(sources, latin, indexed):
    """One row per called D gene from bird_d_genes.csv (IGH only in this
    pipeline). Separate from v_gene_table.csv because V and D genes carry
    different RSS annotation (V: one downstream RSS; D: RSS on both sides)."""
    rows = []
    skipped = 0
    with open(path("bird_d_genes.csv")) as f:
        for row in csv.DictReader(f):
            parts = row["Source"].split("/")
            if (parts[0], parts[1], "/".join(parts[2:])) not in indexed:
                skipped += 1
                continue
            rows.append({
                **_hap_context(row["Source"], sources, latin),
                "Locus": row["Locus"], "Contig": row["Contig"], "Pos": row["Pos"],
                "Strand": row["Strand"], "Productive": row["Productive"],
                "UpstreamHeptamer": row["Upstream Heptamer"], "UpstreamNonamer": row["Upstream Nonamer"],
                "DownstreamHeptamer": row["Downstream Heptamer"], "DownstreamNonamer": row["Downstream Nonamer"],
                "LocationRelativeToVCluster": row["Location Relative to V-Cluster"],
                "Sequence": row["Sequence"],
            })
    print(f"d_gene_table: skipped {skipped} genes on haplotypes not in summary_features.csv")
    write_table(rows, D_GENE_COLS, "d_gene_table")


def dataset_species():
    """The species directories every table is built on, or None for all of them.

    One dataset for every table, defined by species_annotation_summary.tsv and
    the de-mirrored analysis filters:

      * Group VGP      -- only taxa that survive the de-mirrored NumV > 2 cut
                          AND are a tip of the tree. That is the 121, down from
                          123, since de-mirroring dropped Melopsittacus
                          undulatus and Lathamus discolor below the cut.
      * everything else -- CCGP and both pangenome projects in full. These are
                          not tree-based, and most of them are not in the VGP
                          table at all, so the VGP filters do not apply to them.

    147 distinct taxa over 149 species directories (Melospiza melodia and
    Aquila chrysaetos each have a VGP and a CCGP assembly, in separate
    directories). Species annotated but outside this set -- the Darwin's
    finches, IMGT_Chicken and 18 others -- are left out of every table rather
    than some of them.

    The species file keys on LatinName and the pipeline keys on directory, so
    the join runs through the representative haplotype each row names.
    """
    if ALL_SPECIES:
        return None
    vgp, tips = analysis_species()
    hap_to_dir = {}
    with open(path("summary_features.csv")) as f:
        for row in csv.DictReader(f):
            hap_to_dir[row["Haplotype"]] = (row["Order"], row["Species"])

    keep, dropped = set(), []
    with open(SPECIES_SET) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            name = norm_latin(row["LatinName"])
            if row["Group"] == "VGP" and not (name in vgp and name in tips):
                dropped.append(row["LatinName"])
                continue
            for locus in ("IGH", "IGL"):
                d = hap_to_dir.get(row[f"{locus}_Haplotype"].strip())
                if d:
                    keep.add(d)
    if dropped:
        print(f"dataset: {len(dropped)} VGP taxa below the de-mirrored NumV cut "
              f"or off the tree, dropped: {', '.join(sorted(dropped))}")
    return keep


def load_indexed_haplotypes(dataset):
    """(Order, Species, Haplotype) present in summary_features.csv.

    gene_list.csv and bird_d_genes.csv come from the upstream pipeline and cover
    every haplotype ever annotated, including ones deliberately kept out of the
    cross-species analysis (config/excluded_haplotypes.csv). Without this filter
    main_table.csv honours the exclusions while v_gene_table.csv does not, so the
    two disagree about which assemblies exist.

    `dataset` narrows it further to the species set above; None keeps every
    haplotype in the index."""
    haps = set()
    with open(path("summary_features.csv")) as f:
        for row in csv.DictReader(f):
            if dataset is not None and (row["Order"], row["Species"]) not in dataset:
                continue
            haps.add((row["Order"], row["Species"], row["Haplotype"]))
    return haps


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    dataset = dataset_species()
    latin = load_latin_names()
    sources = load_sources()
    gene_counts, genes_seen = load_gene_counts()
    inv_stats = load_inversion_stats()
    d_inv = load_d_inversions()
    palin = load_palindromes()

    # summary_features.csv is one row per contig; aggregate to one row per
    # Order/Species/Haplotype/Locus, summing NumV and collecting contig list.
    hap_locus = defaultdict(lambda: {"NumV_sf": 0, "Contigs": []})
    with open(path("summary_features.csv")) as f:
        for row in csv.DictReader(f):
            if dataset is not None and (row["Order"], row["Species"]) not in dataset:
                continue
            key = (row["Order"], row["Species"], row["Haplotype"], row["Locus"])
            hap_locus[key]["NumV_sf"] += int(row["NumV"])
            hap_locus[key]["Contigs"].append(row["Contig"])

    main_rows = []
    for (order, species, hap, locus), sf in sorted(hap_locus.items()):
        gkey = (order, species, hap, locus)
        if gkey in gene_counts:
            gc = gene_counts[gkey]
        elif gkey in genes_seen:
            # Genes were called here but none passed filtering. NumV is documented
            # as the PassesFiltering == True count, so that count is 0. This used to
            # fall back to summary_features' unfiltered NumV, which reported 1 for
            # two haplotypes whose only gene fails filtering and left main_table
            # two genes ahead of v_gene_table.
            gc = {"NumV": 0, "NumV_productive": 0, "NumV_with_RSS": 0}
        else:
            # No gene-level data at all for this haplotype x locus. Does not occur
            # in the current data (every index row appears in gene_list.csv); left
            # blank rather than 0 so a genuine gap cannot be read as a real zero.
            print(f"note: {order}/{species}/{hap} {locus} absent from gene_list.csv "
                  f"-- gene counts left blank (index NumV={sf['NumV_sf']})")
            gc = {"NumV": "", "NumV_productive": "", "NumV_with_RSS": ""}
        skey = (order, species, hap)
        accession, source, source_detail, hap_type, published = sources.get(skey, ("", "", "", "", ""))

        row = {
            "Order": order, "Species": species, "Haplotype": hap, "Locus": locus,
            "LatinName": latin.get(species, ""), "Accession": accession,
            "Source": source, "SourceDetail": source_detail, "HaplotypeType": hap_type,
            "Published": published,
            "NumContigs": len(sf["Contigs"]), "Contigs": ";".join(sf["Contigs"]),
            "NumV": gc["NumV"],
            "NumV_productive": gc["NumV_productive"],
            "NumV_with_RSS": gc["NumV_with_RSS"],
            "FracV_with_RSS": (round(gc["NumV_with_RSS"] / gc["NumV"], 4)
                               if gc["NumV_with_RSS"] != "" and gc["NumV"] else ""),
        }

        if locus == "IGH":
            inv = inv_stats.get(skey)
            if inv:
                row.update({
                    f"NumInversions_min{INV_MINLEN}bp": inv["NumInversions"],
                    f"NumInversionsDiag_min{INV_MINLEN}bp": inv["NumInversions_diag"],
                    "LocusLength_bp": inv["TotalSeqLength_bp"],
                    "InvCoverage_bp": inv["InvCoverage_bp"],
                    "FracGenesOnInv": (round(inv["GenesOnInv"] / inv["TotalGenes"], 4)
                                       if inv["TotalGenes"] else ""),
                })
            d = d_inv.get(skey)
            if d:
                row.update({
                    "NumD": d["NumD"], "NumD_on_inv": d["NumD_on_inv"],
                    "FracD_on_inv": round(d["NumD_on_inv"] / d["NumD"], 4) if d["NumD"] else "",
                })
            p = palin.get(skey)
            if p and p["n"]:
                row.update({
                    "NumCandidatePalindromes": p["n"],
                    "MeanWholeIdentity": round(p["whole"] / p["n"], 2),
                    "MeanMiddleIdentity20bp": round(p["mid20"] / p["n"], 2),
                    "MeanRandomIdentity20bp": round(p["rand20"] / p["n"], 2),
                    "MeanMiddleMinusWhole": round(p["delta"] / p["n"], 2),
                })

        main_rows.append(row)

    all_cols = ["Order", "Species", "Haplotype", "Locus", "LatinName", "Accession", "Source", "SourceDetail",
                "HaplotypeType", "Published", "NumContigs", "Contigs", "NumV", "NumV_productive", "NumV_with_RSS",
                "FracV_with_RSS", f"NumInversions_min{INV_MINLEN}bp",
                f"NumInversionsDiag_min{INV_MINLEN}bp", "LocusLength_bp", "InvCoverage_bp",
                "FracGenesOnInv", "NumD", "NumD_on_inv", "FracD_on_inv",
                "NumCandidatePalindromes", "MeanWholeIdentity", "MeanMiddleIdentity20bp",
                "MeanRandomIdentity20bp", "MeanMiddleMinusWhole"]

    write_table(main_rows, all_cols, "main_table")

    # --- species-level rollup ---
    by_species = defaultdict(list)
    for row in main_rows:
        by_species[(row["Order"], row["Species"])].append(row)

    def stat(vals):
        vals = [v for v in vals if v != ""]
        if not vals:
            return "", "", ""
        return (round(sum(vals) / len(vals), 3), min(vals), max(vals))

    species_rows = []
    for (order, species), rows in sorted(by_species.items()):
        haps = sorted({r["Haplotype"] for r in rows})
        srcs = sorted({r["Source"] for r in rows if r["Source"]})
        igh = [r for r in rows if r["Locus"] == "IGH"]
        igl = [r for r in rows if r["Locus"] == "IGL"]

        numv_igh_mean, numv_igh_min, numv_igh_max = stat([r["NumV"] for r in igh])
        numv_igl_mean, numv_igl_min, numv_igl_max = stat([r["NumV"] for r in igl])
        frac_inv_mean, frac_inv_min, frac_inv_max = stat([r.get("FracGenesOnInv", "") for r in igh])

        species_rows.append({
            "Order": order, "Species": species, "LatinName": latin.get(species, ""),
            "NumHaplotypes": len(haps), "Sources": ";".join(srcs),
            "AnyUnpublished": any(s.startswith("Unpublished") for s in srcs),
            "NumV_IGH_mean": numv_igh_mean, "NumV_IGH_min": numv_igh_min, "NumV_IGH_max": numv_igh_max,
            "NumV_IGL_mean": numv_igl_mean, "NumV_IGL_min": numv_igl_min, "NumV_IGL_max": numv_igl_max,
            "FracGenesOnInv_IGH_mean": frac_inv_mean, "FracGenesOnInv_IGH_min": frac_inv_min,
            "FracGenesOnInv_IGH_max": frac_inv_max,
        })

    species_cols = ["Order", "Species", "LatinName", "NumHaplotypes", "Sources", "AnyUnpublished",
                     "NumV_IGH_mean", "NumV_IGH_min", "NumV_IGH_max",
                     "NumV_IGL_mean", "NumV_IGL_min", "NumV_IGL_max",
                     "FracGenesOnInv_IGH_mean", "FracGenesOnInv_IGH_min", "FracGenesOnInv_IGH_max"]
    write_table(species_rows, species_cols, "species_summary", source_field="Sources")

    missing_latin = sorted({r["Species"] for r in main_rows if not r["LatinName"]})
    if missing_latin:
        print(f"NOTE: {len(missing_latin)} species have no LatinName:", ", ".join(missing_latin))

    indexed = load_indexed_haplotypes(dataset)
    build_source_summary(dataset)
    build_v_gene_table(sources, latin, indexed)
    build_d_gene_table(sources, latin, indexed)
    write_readme()


def write_readme():
    readme = """# summary_tables

Generated by `annotation_tables/build_summary_tables.py` (run after
`assign_haplotype_source.py`) from the per-haplotype pipeline outputs in the
parent directory. Do not hand-edit -- regenerate instead.

## The dataset

Every table here is built on ONE species set, so a count taken from one agrees
with a count taken from another: **147 distinct taxa over 149 species
directories and 362 haplotypes**. It is `species_annotation_summary.tsv` plus
the de-mirrored analysis filters -- the VGP group restricted to the 121 taxa
that pass the de-mirrored `NumV > 2` cut and are a tip of the tree, and CCGP
and both pangenome projects in full. De-mirroring is what took VGP from 123 to
121, by pushing *Melopsittacus undulatus* and *Lathamus discolor* below the
cut; the tree itself is unchanged at 137 tips.

**Tree-based analyses use the VGP group only (121 taxa).** Everything else uses
all four groups.

22 of the 171 species in `summary_features.csv` fall outside this set --
including the Darwin's finches and `IMGT_Chicken` -- and are in none of these
tables. Every `*_published.csv` is
therefore byte-identical to its plain counterpart: the only unpublished
assemblies were the Darwin's finches, which this set already excludes. Both are
still written so nothing downstream breaks.

V gene source for this build: __GENE_SOURCE__

Every table below comes in two files: the plain name (all haplotypes) and a
`_published` version, which drops any haplotype whose `Source` is an
unpublished one. In the current data that leaves no unpublished assemblies in
the `_published` files at all -- `Published` is TRUE for every row and
`AnyUnpublished` FALSE for every species. The unpublished Red-winged
Blackbird assemblies that used to survive this filter are now kept out of the
analysis entirely by `config/excluded_haplotypes.csv`, so they reach neither
variant. `Published`/`Source` are still carried in every table if you want to
check rather than take this on trust.

## main_table.csv

One row per Order/Species/Haplotype/Locus (IGH and IGL). A haplotype's locus
can span multiple contigs in `summary_features.csv`; those are summed here
(`NumContigs`, `Contigs` list the detail).

| Column | Meaning |
|---|---|
| LatinName | From IGH_VGP_table.tsv / species_traits_avonet.csv / NCBI organism name / manual lookup, in that priority. Blank if unresolved (see build script output). |
| Accession | INSDC assembly accession from `haplotype_sources.csv`, so a haplotype can be resolved outside this project. Blank for a few assemblies with none on record; the `Contigs` column still gives INSDC sequence accessions in that case. |
| Source, SourceDetail, Published | From `haplotype_sources.csv` -- VGP, CCGP, house finch/jay/seedeater pangenome, unpublished, or one of the other sequencing initiatives the VGP master sheet also tracks (Darwin Tree of Life, AmaZoomics, Sanger 25G, etc.), cross-referenced by accession against `/local/storage/kav67/VGP_details.csv`. SourceDetail is blank except for a few one-off assemblies outside all of the above. |
| HaplotypeType | From `haplotype_sources.csv` -- Maternal/Paternal (trio-phased), Hap1/Hap2 (Hi-C-phased, no parent-of-origin call), Primary/Alternate (solo pseudohaplotype, no parent-of-origin call), Single assembly (no haplotype pair released), or Merged. These are not interchangeable -- only Maternal/Paternal reflects an actual parent-of-origin assignment. Resolved from the real assembly filename (cross-checked against `/local/storage/kav67/VGP_details.csv` for a few VGP haplotypes saved locally under a generic name that doesn't preserve the original suffix). |
| NumV, NumV_productive, NumV_with_RSS, FracV_with_RSS | From `gene_list.csv`, filtered to `Passes Filtering == True`. "With RSS" = has a called heptamer and/or nonamer. `NumV = 0` means genes were called here but none passed filtering, so these rows have no counterpart in `v_gene_table.csv`'s passing subset; `FracV_with_RSS` is then blank rather than 0, being undefined. |
| NumInversions_min250bp, NumInversionsDiag_min250bp | From `inversion_stats.tsv` at the 250 bp threshold (the only one emitted; matches the default used in `d_genes_on_inversions.py`). IGH only -- inversion detection in this pipeline is not run on IGL. |
| LocusLength_bp, InvCoverage_bp, FracGenesOnInv | Total self-alignment length, bp covered by inversions, and fraction of V genes falling in an inverted region (summed numerator/denominator across contigs, not averaged). |
| NumD, NumD_on_inv, FracD_on_inv | From `D_inversions.tsv`. IGH only. **Currently blank** -- that table was retired to `old_unused/` because the upstream D gene calls became a threshold-swept candidate list; see that folder's README. |
| NumCandidatePalindromes, MeanWholeIdentity, MeanMiddleIdentity20bp, MeanRandomIdentity20bp, MeanMiddleMinusWhole | From `palindromes.tsv` (`hairpin.py` output). `MeanMiddleMinusWhole` > 0 is the diagnostic for hairpin-like structure: the inversion's center is more self-similar than the whole alignment. IGH only. |

## species_summary.csv

One row per Order/Species, collapsing across haplotypes (mean/min/max --
several species have many individuals from pangenome projects, so a single
"the" value would hide real within-species variation).

`AnyUnpublished = TRUE` flags species with at least one unpublished haplotype
(currently the Darwin's finches only, and they are dropped from
`species_summary_published.csv`) -- check before including in any
figure/table meant for public release.

## source_summary.csv

One row per assembly project. `Group` comes from
`species_annotation_summary.tsv` and is the definition to use: **VGP takes in
DToL and the other single-reference consortia**, as against CCGP and the two
pangenome projects.

| Group | tree analyses | taxa | haplotypes | IGH on chr | IGL on chr |
|---|---|---|---|---|---|
| VGP | yes | 121 | 252 | 60 (49.6%) | 118 (97.5%) |
| CCGP | no | 17 | 34 | 0 | 0 |
| seedeater_pangenome | no | 7 | 32 | 0 | 0 |
| jay_pangenome | no | 4 | 44 | 0 | 0 |
| **total (distinct)** | | **147** | **362** | **60 (40.3%)** | **118 (79.2%)** |

149 rows but **147 distinct taxa**: *Melospiza melodia* and *Aquila chrysaetos*
each have a VGP and a CCGP assembly and appear under both groups, so the taxa
column does not sum down the page.

`UsedInTreeAnalyses` is yes for VGP and no for the rest. Everything else uses
all four groups. See "The dataset" above for why, and for what the VGP 121 is.

`IGH_OnChromosome` / `IGL_OnChromosome` count the taxa whose representative
haplotype has that locus on a named chromosome. Every placement is in the VGP
group; CCGP and both pangenomes are at zero for both loci, which is a property
of those assemblies rather than of the loci. IGH placement is a strict subset
of IGL placement -- no taxon has IGH on a chromosome without IGL. The values
agree with `ig_chromosome_assignment.tsv`, built independently from the
assembly FASTA headers, on every haplotype x locus checked.

## v_gene_table.csv

One row per called V gene from `gene_list.csv`, IGH + IGL only -- TRA/TRB/
TRG/TRD rows in that file are dropped, they're leftover annotation from a
shared upstream pipeline and out of scope for this project. Haplotype-level
context (`LatinName`, `Source`, `HaplotypeType`, `Published`) is joined in
from `haplotype_sources.csv` so the table stands alone. `PassesFiltering` is
included but *not* pre-filtered on -- this table has every called V gene
(real and filtered-out), unlike `NumV` in `main_table.csv` which counts only
`PassesFiltering == True` genes.

## d_gene_table.csv

One row per called D gene from `bird_d_genes.csv` (IGH only in this
pipeline). Kept as a separate file from `v_gene_table.csv` rather than one
combined gene table because V and D genes carry different RSS annotation:
V has a single downstream RSS (`Heptamer`/`Nonamer`/`RSS_DownstreamBp`), D
has RSS on both sides (`UpstreamHeptamer`/`UpstreamNonamer`/
`DownstreamHeptamer`/`DownstreamNonamer`/`LocationRelativeToVCluster`) --
forcing them into one table meant half the RSS columns were always blank
depending on gene type.

## Known gaps

- LatinName is unresolved for a handful of species with no NCBI accession and
  no AVONET match (see script stdout when re-run).
- No phylogenetic-regression-results table yet (e.g. phylolm fits of NumV ~
  n_inversions) -- those live in `plots/phylolm_tree.R` and friends and would
  need a dedicated export step in the `bird_ig` R environment.
- Ecological trait data (`species_traits_avonet.csv`) and pathogen exposure
  data are intentionally not joined in here -- keep genomic/provenance facts
  separate from ecological covariates used in specific analyses.
"""
    srcs = [os.path.basename(g) for g in GENE_LISTS]
    if srcs == ["gene_list.csv"]:
        note = ("`gene_list.csv`, the raw upstream call list. Note this carries "
                "nearly every IGH V gene twice, once per strand.")
    else:
        note = (", then ".join(f"`{x}`" for x in srcs) +
                " -- de-mirrored gene lists, one row per V gene position rather "
                "than one per call. Where several are listed, the first one "
                "holding a haplotype supplies it and the rest only fill gaps.")
    readme = readme.replace("__GENE_SOURCE__", note)
    with open(os.path.join(OUT_DIR, "README.md"), "w") as f:
        f.write(readme)


if __name__ == "__main__":
    main()
