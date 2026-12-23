"""Variant annotations for pages and the API, from the two annotation tables
(``variant_annotation_ensembl_vep105`` and
``variant_annotation_gnomad_v4_1_genomes``, read by
:meth:`QtlRepository.variant_annotations` and
:meth:`QtlRepository.variant_annotations_at`): the region a variant's most
severe Ensembl 105 consequence puts it in (coding, splice site, UTR, intron,
intergenic ...), the GENCODE 39 gene it lies in or is nearest to, its
regulatory features, gnomAD v4.1 frequencies and in silico scores, LOFTEE pLoF
and ClinVar.
"""

from __future__ import annotations

import re
from typing import Any

from locusview.explore.pairdata import compact
from locusview.requestinfo import GeneSpan, QtlRepository, VariantAnnotation

GENE_SEARCH = 1_000_000  # how far to look for a variant's nearest gene

# Where each annotation field comes from, shown beside it on the pages and
# returned by the APIs. Versions as the files record them: Ensembl 105's source
# table (ClinVar 202106, dbSNP 154), the VEP 105 cache's info.txt (GENCODE 39,
# Regulatory Build 1.0) and the gnomAD v4.1 VCF headers (VEP 105, CADD v1.6,
# SpliceAI v1.3, REVEL v1.3, Pangolin v1.3.12,v1.4.4).
SOURCES = {
    "gene": "GENCODE v39",
    "region": "Ensembl VEP 105 (GENCODE 39 transcripts)",
    "consequences": "Ensembl VEP 105 (GENCODE 39 transcripts)",
    "elements": "Ensembl Regulatory Build 1.0, via VEP 105",
    "clinvar": "ClinVar 2021-06, via Ensembl 105",
    "rsid": "dbSNP 154, via Ensembl 105",
    "lof": "LOFTEE, run by gnomAD v4.1 on VEP 105",
    "gnomad_af": "gnomAD v4.1 genomes",
    "cadd_phred": "CADD v1.6, as gnomAD v4.1 ships it",
    "spliceai_ds_max": "SpliceAI v1.3, as gnomAD v4.1 ships it",
    "revel_max": "REVEL v1.3, as gnomAD v4.1 ships it",
    "pangolin_largest_ds": "Pangolin v1.3.12 / v1.4.4, as gnomAD v4.1 ships it",
    "constraint": "gnomAD v4.1 gene constraint (the gene's MANE Select, else "
    "canonical, transcript)",
}

# A coding consequence, short
EFFECTS = {
    "missense_variant": "missense",
    "synonymous_variant": "synonymous",
    "stop_gained": "stop gained",
    "stop_lost": "stop lost",
    "start_lost": "start lost",
    "frameshift_variant": "frameshift",
    "inframe_insertion": "in-frame insertion",
    "inframe_deletion": "in-frame deletion",
    "protein_altering_variant": "protein altering",
    "stop_retained_variant": "stop retained",
    "start_retained_variant": "start retained",
    "incomplete_terminal_codon_variant": "incomplete terminal codon",
    "coding_sequence_variant": "coding sequence",
    "transcript_ablation": "transcript ablation",
    "transcript_amplification": "transcript amplification",
}
# The region a most severe SO term puts a variant in, and a short detail
REGIONS = {
    "splice_acceptor_variant": ("Splice site", "acceptor: last 2 bp of intron"),
    "splice_donor_variant": ("Splice site", "donor: first 2 bp of intron"),
    "splice_donor_5th_base_variant": ("Splice region", "5th bp of intron"),
    "splice_donor_region_variant": ("Splice region", "intron bp 3-6"),
    "splice_polypyrimidine_tract_variant": (
        "Splice region",
        "before an acceptor",
    ),
    "splice_region_variant": ("Splice region", "next to a splice site"),
    "5_prime_UTR_variant": ("5′ UTR", None),
    "3_prime_UTR_variant": ("3′ UTR", None),
    "non_coding_transcript_exon_variant": ("Non-coding RNA exon", None),
    "mature_miRNA_variant": ("Non-coding RNA exon", "mature miRNA"),
    "intron_variant": ("Intron", None),
    "NMD_transcript_variant": ("Non-coding transcript", "NMD target"),
    "non_coding_transcript_variant": ("Non-coding transcript", None),
    "upstream_gene_variant": ("Upstream", "≤5 kb before a gene"),
    "downstream_gene_variant": ("Downstream", "≤5 kb after a gene"),
    # outside transcripts: the regulatory feature shows as a tag
    "TFBS_ablation": ("Intergenic", None),
    "TFBS_amplification": ("Intergenic", None),
    "TF_binding_site_variant": ("Intergenic", None),
    "regulatory_region_ablation": ("Intergenic", None),
    "regulatory_region_amplification": ("Intergenic", None),
    "regulatory_region_variant": ("Intergenic", None),
    "intergenic_variant": ("Intergenic", None),
}
# What a most severe SO term means, in a sentence (Ensembl VEP's definitions)
MEANINGS = {
    "transcript_ablation": "Deletes a whole transcript.",
    "splice_acceptor_variant": "Changes one of the 2 bases at the end of an "
    "intron (the splice acceptor); this usually breaks splicing.",
    "splice_donor_variant": "Changes one of the 2 bases at the start of an "
    "intron (the splice donor); this usually breaks splicing.",
    "stop_gained": "Creates a stop codon, so the protein ends early.",
    "frameshift_variant": "Inserts or deletes a number of bases that is not a "
    "multiple of 3, shifting the reading frame.",
    "stop_lost": "Removes the stop codon, so the protein runs on.",
    "start_lost": "Removes the start codon.",
    "inframe_insertion": "Inserts whole codons, keeping the reading frame.",
    "inframe_deletion": "Deletes whole codons, keeping the reading frame.",
    "missense_variant": "Changes one amino acid of the protein.",
    "protein_altering_variant": "Changes the protein in another way.",
    "splice_donor_5th_base_variant": "Changes the 5th base of an intron, "
    "part of the splice donor motif.",
    "splice_donor_region_variant": "Changes intron bases 3 to 6 after a "
    "splice donor.",
    "splice_polypyrimidine_tract_variant": "Changes the pyrimidine-rich "
    "stretch 3 to 17 bases before a splice acceptor.",
    "splice_region_variant": "Within 1 to 3 bases of an exon or 3 to 8 bases "
    "of an intron next to a splice site; it may affect splicing.",
    "synonymous_variant": "Changes a codon but not its amino acid.",
    "start_retained_variant": "Changes the start codon but keeps a start.",
    "stop_retained_variant": "Changes the stop codon but keeps a stop.",
    "incomplete_terminal_codon_variant": "In the last, incomplete codon of a "
    "transcript.",
    "coding_sequence_variant": "In the coding sequence; the exact change is "
    "unknown.",
    "mature_miRNA_variant": "In a mature microRNA.",
    "5_prime_UTR_variant": "In the 5′ untranslated region, before the coding "
    "sequence.",
    "3_prime_UTR_variant": "In the 3′ untranslated region, after the coding "
    "sequence.",
    "non_coding_transcript_exon_variant": "In an exon of a transcript that "
    "codes no protein, such as a lncRNA.",
    "intron_variant": "In an intron.",
    "NMD_transcript_variant": "In a transcript expected to be degraded by "
    "nonsense-mediated decay.",
    "non_coding_transcript_variant": "In a transcript that codes no protein.",
    "upstream_gene_variant": "Not in a transcript, but within 5 kb before the "
    "start of one.",
    "downstream_gene_variant": "Not in a transcript, but within 5 kb after "
    "the end of one.",
    "TF_binding_site_variant": "Outside transcripts, in a transcription factor "
    "binding motif of the Ensembl Regulatory Build.",
    "regulatory_region_variant": "Outside transcripts, in a regulatory "
    "feature of the Ensembl Regulatory Build.",
    "intergenic_variant": "Not in a transcript or within 5 kb of one.",
}
# Terms that put a variant in an Ensembl Regulatory Build feature
ELEMENTS = {
    "regulatory_region_variant": "regulatory element",
    "regulatory_region_ablation": "regulatory element",
    "regulatory_region_amplification": "regulatory element",
    "TF_binding_site_variant": "TF binding site",
    "TFBS_ablation": "TF binding site",
    "TFBS_amplification": "TF binding site",
}


def region_of(most_severe: str | None) -> tuple[str | None, str | None]:
    """(region, detail) of a most severe term: coding, splice site, UTR,
    intron, intergenic ..."""
    if most_severe is None:
        return None, None
    if most_severe in EFFECTS:
        return "Coding", EFFECTS[most_severe]
    return REGIONS.get(most_severe, (most_severe.replace("_", " "), None))


def unversioned(ensembl_id: str) -> str:
    """ENSG00000141510.16 -> ENSG00000141510"""
    return ensembl_id.split(".", 1)[0]


def add_constraints(
    repo: QtlRepository, genes: list[dict[str, Any] | None]
) -> None:
    """Each gene's gnomAD v4.1 constraint (pLI, LOEUF ...) as its
    ``constraint``, ``None`` where gnomAD has none; in place."""
    found = repo.gene_constraints([g["ensembl_id"] for g in genes if g])
    for g in genes:
        if g is not None:
            g["constraint"] = found.get(g["ensembl_id"])


def gene_of(
    position: int | None, genes: list[GeneSpan]
) -> dict[str, Any] | None:
    """The gene a variant lies in: protein coding first, then lncRNA, other
    genes, pseudogenes last (a variant in an intron of a pseudogene's
    transcript lies in it); else the nearest protein-coding gene body and its
    distance."""
    if position is None:
        return None

    def rank(g: GeneSpan) -> int:
        if g.gene_type == "protein_coding":
            return 0
        if g.gene_type == "lncRNA":
            return 1
        return 3 if g.gene_type.endswith("pseudogene") else 2

    inside = [g for g in genes if g.start <= position <= g.end]
    if inside:
        best = min(rank(g) for g in inside)
        names = sorted({g.symbol for g in inside if rank(g) == best})
        top = next(g for g in inside if g.symbol == names[0])
        return {
            "symbols": names,
            "ensembl_id": unversioned(top.ensembl_id),
            "type": top.gene_type,
            "relation": "in",
        }
    coding = [g for g in genes if g.gene_type == "protein_coding"]
    if not coding:
        return None
    near = min(coding, key=lambda g: max(g.start - position, position - g.end))
    return {
        "symbols": [near.symbol],
        "ensembl_id": unversioned(near.ensembl_id),
        "type": near.gene_type,
        "relation": "near",
        "distance": max(near.start - position, position - near.end),
    }


def describe(note: VariantAnnotation | None) -> dict[str, Any] | None:
    """A variant's annotation for a page or the API; ``None`` when neither
    annotation table has it."""
    if note is None:
        return None
    region, detail = region_of(note.most_severe)
    terms = (note.consequences or "").split(",")
    elements = sorted({ELEMENTS[t] for t in terms if t in ELEMENTS})
    return {
        "region": region,
        "region_detail": detail,
        "region_meaning": MEANINGS.get(note.most_severe or ""),
        "elements": elements,
        "most_severe": note.most_severe,
        "consequences": note.consequences,
        "category": note.category,
        "impact": note.impact,
        "clinvar": note.clinical_significance,
        "in_gnomad": note.in_gnomad,
        "gnomad_filter": note.gnomad_filter,
        "gnomad_af": compact(note.gnomad_af, 4),
        "gnomad_grpmax": note.gnomad_grpmax,
        "gnomad_af_grpmax": compact(note.gnomad_af_grpmax, 4),
        "gnomad_af_groups": (
            {g: compact(af, 4) for g, af in note.gnomad_af_groups}
            if note.gnomad_af_groups
            else None
        ),
        "cadd_phred": note.cadd_phred,
        "spliceai_ds_max": note.spliceai_ds_max,
        "revel_max": note.revel_max,
        "pangolin_largest_ds": note.pangolin_largest_ds,
        "lof": note.lof,
        "lof_genes": note.lof_genes,
        "lof_mane": note.lof_mane,
        "lof_filter": note.lof_filter,
        "lof_flags": note.lof_flags,
    }


def window_summary(
    repo: QtlRepository, chrom: str, start: int, end: int
) -> dict[str, list[Any]]:
    """Every annotated variant in a window, short, for plot hovers:
    ``"<pos>_<ref>_<alt>"`` -> [region, region detail, gene (or "near X"),
    gnomAD AF, pLoF call]."""
    notes = repo.variant_annotations_in(chrom, start, end)
    if not notes:
        return {}
    genes = repo.gene_spans(chrom, start - GENE_SEARCH, end + GENE_SEARCH)
    by_position: dict[int, str | None] = {}
    out: dict[str, list[Any]] = {}
    for (pos, ref, alt), note in notes.items():
        if pos not in by_position:
            g = gene_of(pos, genes)
            by_position[pos] = (
                None
                if g is None
                else ", ".join(g["symbols"])
                if g["relation"] == "in"
                else f"near {g['symbols'][0]}"
            )
        region, detail = region_of(note.most_severe)
        out[f"{pos}_{ref}_{alt}"] = [
            region,
            detail,
            by_position[pos],
            compact(note.gnomad_af, 3) if note.in_gnomad else None,
            note.lof,
        ]
    return out


def of_variant(
    repo: QtlRepository, chrom: str, position: int, ref: str, alt: str
) -> dict[str, Any] | None:
    """One variant's gene and :func:`describe`'s fields, or ``None`` when
    neither table has it (the allele order is tried both ways)."""
    notes = repo.variant_annotations(
        [(chrom, position, ref, alt), (chrom, position, alt, ref)]
    )
    note = notes.get((chrom, position, ref, alt)) or notes.get(
        (chrom, position, alt, ref)
    )
    if note is None:
        return None
    gene = gene_of(
        position,
        repo.gene_spans(chrom, position - GENE_SEARCH, position + GENE_SEARCH),
    )
    add_constraints(repo, [gene])
    return {"gene": gene, **(describe(note) or {})}


def at_position(
    repo: QtlRepository, chrom: str, position: int
) -> list[dict[str, Any]]:
    """Every allele pair annotated at one position: ``ref``, ``alt``, the
    gene and :func:`describe`'s fields."""
    found = repo.variant_annotations_at(chrom, position)
    if not found:
        return []
    gene = gene_of(
        position,
        repo.gene_spans(chrom, position - GENE_SEARCH, position + GENE_SEARCH),
    )
    add_constraints(repo, [gene])
    return [
        {"ref": ref, "alt": alt, "gene": gene, **(describe(note) or {})}
        for ref, alt, note in found
    ]


MAX_QUERIES = 200  # per /api/variant-annotation or /api/gene-constraint call
_VARIANT_ID = re.compile(
    r"^((?:chr)?[0-9XYM]{1,2})_([0-9]+)_([ACGTN]+)_([ACGTN]+)(?:_b38)?$",
    re.IGNORECASE,
)


def variant_lookup(repo: QtlRepository, query: str) -> dict[str, Any]:
    """One variant query's annotation, as /api/variant-annotation returns it:
    an rsID, ``chr:position`` (every allele pair there) or
    ``chr_position_ref_alt`` (that pair, either allele order); an ``error``
    instead when it can't be resolved."""
    from locusview.search import QueryKind, parse_query

    # chr21_42903610_C_T (LC2's variant ids, optionally _b38) as
    # chr21:42903610:C:T, which parse_query reads
    text = _VARIANT_ID.sub(r"\1:\2:\3:\4", query.strip())
    parsed = parse_query(text)
    rsid = None
    if parsed.kind is QueryKind.RSID and parsed.rsid:
        found = repo.resolve_variant(int(parsed.rsid[2:]))
        if found is None:
            return {"query": query, "error": f"{parsed.rsid} was not found"}
        (chrom, position), rsid = found, parsed.rsid
    elif parsed.kind is QueryKind.VARIANT and parsed.chrom and parsed.position:
        chrom, position = parsed.chrom, parsed.position
    else:
        return {
            "query": query,
            "error": "not an rsID, chr:position, chr:position:ref:alt or "
            "chr_position_ref_alt",
        }
    notes = at_position(repo, chrom, position)
    if parsed.kind is QueryKind.VARIANT and parsed.ref and parsed.alt:
        pair = {(parsed.ref, parsed.alt), (parsed.alt, parsed.ref)}
        notes = [n for n in notes if (n["ref"], n["alt"]) in pair]
    return {
        "query": query,
        "variant": {"chrom": chrom, "position": position, "rsid": rsid},
        "annotations": notes,
    }


def gene_lookup(repo: QtlRepository, query: str) -> dict[str, Any]:
    """One gene's gnomAD v4.1 constraint, as /api/gene-constraint returns it:
    a symbol or Ensembl id; an ``error`` when it can't be resolved."""
    gene = repo.resolve_gene(query.strip())
    if gene is None:
        return {"query": query, "error": f"gene {query} was not found"}
    gene_id = unversioned(gene.ensembl_id)
    return {
        "query": query,
        "gene": {
            "symbol": gene.symbol,
            "ensembl_id": gene_id,
            "chrom": gene.chrom,
            "start": gene.start,
            "end": gene.end,
        },
        "constraint": repo.gene_constraints([gene_id]).get(gene_id),
    }


def constraint_of(repo: QtlRepository, ensembl_id: str) -> dict | None:
    """One gene's gnomAD v4.1 constraint (any Ensembl id version), or None;
    None too when it can't be read, as it only adds to an answer."""
    gene_id = unversioned(ensembl_id)
    try:
        return repo.gene_constraints([gene_id]).get(gene_id)
    except Exception:
        return None


def split_queries(values: list[str]) -> list[str]:
    """Repeated and comma-separated query parameters, in order, blanks
    dropped."""
    return [q.strip() for v in values for q in v.split(",") if q.strip()]
