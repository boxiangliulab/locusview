"""Release notes shown on the News page. Static — kept in sync with what's
actually shipped (see docs/process/status.md), not aspirational."""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class NewsEntry:
    """One release-notes entry, newest first."""

    date: str  # "Month YYYY"
    title: str
    body: str
    tags: list[str] = field(default_factory=list)
    upcoming: bool = False


NEWS: list[NewsEntry] = [
    NewsEntry(
        date="December 2026",
        title="Contribute your own GWAS and QTL data",
        body=(
            "The new Contribute tab takes GWAS or QTL summary statistics "
            "(eQTL, sQTL, pQTL, caQTL, haQTL, mQTL and other QTL types). "
            "Choose the data type, upload the file, name the column that "
            "holds each value and describe the study. No account is needed: "
            "each submission gets a submission ID, and we review it before it "
            "joins the LocusCompare2 database."
        ),
        tags=["Contribute", "GWAS", "QTL"],
    ),
    NewsEntry(
        date="December 2026",
        title="Variant annotation and gene constraint",
        body=(
            "Variants now come with their gene and region, Ensembl VEP "
            "consequences, gnomAD v4.1 frequencies by genetic ancestry, "
            "CADD, SpliceAI and Pangolin scores, pLoF calls and ClinVar "
            "terms, and genes with their gnomAD pLI and LOEUF. They appear "
            "in Search data, the fine-mapping credible set table and plot "
            "hovers, and can be requested from the API."
        ),
        tags=["Annotation", "gnomAD", "Search data", "API"],
    ),
    NewsEntry(
        date="December 2026",
        title="Explore: seven ways to view the data",
        body=(
            "The Explore tab draws a LocusCompare plot, a correlation plot, "
            "a Manhattan plot, a QQ plot, gene expression across tissues, "
            "fine-mapping credible sets and the regulatory landscape of a "
            "locus, from the same GWAS and QTL data."
        ),
        tags=["Explore", "Fine-mapping", "Regulatory data"],
    ),
    NewsEntry(
        date="September 2026",
        title="Search data links to LocusZoom plots",
        body=(
            "Search for a gene or variant across QTL contexts and GWAS traits. "
            "Select a QTL "
            "phenotype in the results to open its plot in Data browser with "
            "the matching "
            "dataset and context. Search results are also available through "
            "the API."
        ),
        tags=["Search data", "Data browser", "LocusZoom", "API"],
    ),
    NewsEntry(
        date="September 2026",
        title="Browse tissues and the expanded QTL catalogue",
        body=(
            "The Home page now shows live dataset, QTL type, context, and "
            "association counts. "
            "Select an available tissue on the body map to see its datasets."
        ),
        tags=["Tissue map", "QTL datasets"],
    ),
    NewsEntry(
        date="August 2026",
        title=(
            "Data browser: region and variant search, cross-tissue comparison"
        ),
        body=(
            "Search by genomic region or variant as well as gene symbol. The "
            "Data browser tab "
            "adds a query builder (dataset, tissue, gene/region/variant) and a "
            "cross-dataset mode "
            "that compares a variant's association strength across every "
            "integrated tissue."
        ),
        tags=[
            "Data browser",
            "Region search",
            "Variant search",
            "Cross-tissue comparison",
        ],
    ),
    NewsEntry(
        date="July 2026",
        title="Regional plot with LD coloring",
        body=(
            "The gene page gained a LocusZoom-style regional association plot: "
            "variants by "
            "genomic position vs. -log10(p), colored by LD r-squared to a lead "
            "variant (click any "
            "point to re-color). LD reference: 1000 Genomes phase 3, "
            "selectable population."
        ),
        tags=["Regional plot", "LD coloring", "GTEx v8"],
    ),
    NewsEntry(
        date="July 2026",
        title="LocusHub v1.0 — initial release",
        body=(
            "Search a gene by symbol or Ensembl id and browse its eQTLs across "
            "GTEx v8 tissues, "
            "with CSV/TSV download."
        ),
        tags=["Gene search", "GTEx v8", "CSV/TSV download"],
    ),
]
