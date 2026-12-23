"""The fields of the Contribute page (``routers/contribute.py``), one per
column of LocusCompare2's import manifests, so a submission becomes a manifest
row its loader (``lc2_newfeature_backend/scripts/load_gwas_qtl_catalog.py``)
reads as it is.

Some columns are not asked: the server fills them in (``submissions.py``):
``file_path`` (where the upload is stored), ``qtl_type`` (the data type),
``biocontext`` (the detailed context, else the tissue), ``use_in_lc2``
(FALSE until reviewed), and an empty ``source_project_id`` or GWAS
``accession`` (the dataset name, or the submission ID). A GWAS asks the
sample size of a quantitative trait, and the case and control counts of a
case-control one, as ``scripts/gwas_manifest.tsv`` has them.
"""

from __future__ import annotations

from dataclasses import dataclass, field

# The QTL types the page offers; the value is the manifest's qtl_type, as
# LocusCompare2 stores it.
QTL_TYPES: tuple[tuple[str, str], ...] = (
    ("eQTL", "eQTL (gene expression)"),
    ("sQTL", "sQTL (splicing)"),
    ("pQTL", "pQTL (protein abundance)"),
    ("caQTL", "caQTL (chromatin accessibility)"),
    ("haQTL", "haQTL (histone acetylation)"),
    ("mQTL", "mQTL (DNA methylation)"),
)
DATA_TYPES: tuple[tuple[str, str], ...] = (
    ("GWAS", "GWAS"),
    *QTL_TYPES,
    ("other", "Another QTL type"),
)
# Gene-level QTL types; their phenotype IDs are genes (manifest gene_id_mode).
GENE_MODE_DEFAULTS = {"eQTL": "self", "pQTL": "self",
                      "sQTL": "phenotype_last_segment"}
IN_HOUSE = "In-house"

POPULATIONS: tuple[tuple[str, str], ...] = (
    ("ALL", "ALL (more than one ancestry)"),
    ("EUR", "EUR (European)"),
    ("AFR", "AFR (African)"),
    ("AMR", "AMR (admixed American)"),
    ("EAS", "EAS (East Asian)"),
    ("SAS", "SAS (South Asian)"),
)
# Manifest delimiter values, as the loader's resolve_delimiter reads them.
DELIMITERS: tuple[tuple[str, str], ...] = (
    ("\\t", "Tab"),
    (",", "Comma"),
    (" ", "Space"),
)


@dataclass(frozen=True)
class Field:
    """One manifest column as a form field.

    ``kind``: ``text``, ``number``, ``email``, ``textarea``, ``select`` or
    ``column`` (the name of a column of the uploaded file; the page suggests
    the file's own column names). ``tip`` is the longer explanation shown on
    hovering the ? beside the label; ``default`` fills the field.
    ``show_if`` (field key, value) asks the field only when that field has
    that value; it is then required if ``required``, else left empty.
    """

    key: str
    label: str
    help: str
    kind: str = "text"
    required: bool = False
    options: tuple[tuple[str, str], ...] = ()
    placeholder: str = ""
    default: str = ""
    tip: str = ""
    guesses: tuple[str, ...] = field(default=())
    show_if: tuple[str, str] | None = None

    @property
    def is_column(self) -> bool:
        return self.kind == "column"


def _column(key: str, label: str, help: str, *guesses: str,
            required: bool = False, tip: str = "") -> Field:
    return Field(key, label, help, "column", required, tip=tip,
                 guesses=guesses)


# Column names shared by both manifests, in manifest order.
_CHROM = _column("chrom_col", "Chromosome", "Chromosome, with or without "
                 "the chr prefix.", "chrom", "chr", "chromosome", "#chrom",
                 "#chr", required=True)
_POSITION = _column("position_col", "Position", "Base-pair position on "
                    "GRCh38.", "pos", "position", "bp", "base_pair_location",
                    "variant_pos", required=True)
_REF = _column("ref_col", "Reference allele", "The non-effect allele.",
               "ref", "other_allele", "non_effect_allele", "a2",
               required=True)
_ALT = _column("alt_col", "Effect allele", "The allele that the effect "
               "size describes.", "alt", "effect_allele", "a1",
               required=True)
_BETA = _column("beta_col", "Effect size", "Effect of the effect allele "
                "(beta, slope or log odds ratio).", "beta", "slope", "b",
                "effect", required=True)
_SE = _column("se_col", "Standard error", "Standard error of the effect "
              "size.", "se", "slope_se", "standard_error", "stderr",
              required=True)
_PVAL = _column("pval_col", "P-value", "Nominal p-value of the "
                "association.", "pval", "p", "pvalue", "p_value",
                "pval_nominal", required=True)
_RSID = _column("rsid_col", "rsID", "dbSNP ID of the variant.", "rsid",
                "rs_id", "snp", "rs", "rs_id_dbsnp155_grch38p13",
                required=True)
_MAF = _column("maf_col", "Minor allele frequency", "Frequency of the "
               "rarer allele.", "maf", "minor_allele_frequency")
_VARIANT = _column("variant_id_col", "Variant ID", "The file's own variant "
                   "ID, such as chr1_123456_A_G.", "variant_id", "variant",
                   "snp_id", "id", required=True)
_DELIMITER = Field("delimiter", "Delimiter", "How the file's columns are "
                   "separated; read from the file when you choose it.",
                   "select", True, DELIMITERS)
_URL = Field("url", "Download URL", "Where the summary statistics can be "
             "downloaded, if they are public.", placeholder="https://")
_PUBLICATION = Field("publication", "Publication", "DOI or link of the "
                     "paper, if there is one.",
                     placeholder="https://doi.org/")

QTL_FIELDS: tuple[Field, ...] = (
    Field("dataset", "Dataset", "The study or resource, the same name for "
          "all its files. Keep In-house for your own unpublished data.",
          required=True, default=IN_HOUSE),
    Field("source_project_id", "Project", "A project within the dataset, "
          "such as a cohort or batch. Leave empty to use the dataset name.",
          placeholder="the dataset name"),
    Field("level_1_context", "Tissue", "Tissue level: the tissue or organ "
          "the samples come from, such as Whole_Blood, Heart or "
          "Brain_Cortex.", required=True, placeholder="Heart"),
    Field("level_2_context", "Cell type", "Cell type level: the cell type "
          "the QTLs were mapped in, for single-cell or sorted-cell data, "
          "such as SMC or CD4_T_naive. Leave empty for bulk tissue.",
          placeholder="SMC"),
    Field("population", "Population", "Genetic ancestry of the samples.",
          "select", True, POPULATIONS),
    Field("sample_size", "Sample size", "Number of individuals in the QTL "
          "mapping of this tissue or cell type.", "number", True,
          placeholder="500"),
    _DELIMITER,
    _CHROM, _POSITION, _REF, _ALT, _BETA, _SE, _PVAL, _RSID, _MAF, _VARIANT,
    _column("phenotype_id_col", "Phenotype ID", "Required: the column "
            "naming the molecular trait each test is for.", "phenotype_id",
            "molecular_trait_id", "gene_id", "peak_region", "feature_id",
            "phenotype", "peak", "cpg", required=True,
            tip="Required. A QTL file tests each variant against one or more "
            "molecular traits, and this column says which one each row is "
            "for: the gene for eQTLs and pQTLs (ENSG00000141510), the intron "
            "cluster for sQTLs (chr1:1000:2000:clu_1:ENSG00000141510), the "
            "peak for caQTLs and haQTLs (chr1_1000_1500) or the CpG for "
            "mQTLs. A variant appears once for every trait it was tested "
            "against."),
    _column("gene_id", "Gene ID", "Optional: only if the file has a "
            "separate gene column.", "gene_id", "ensembl_id",
            tip="Optional. Fill it in only when the file has a column with "
            "the gene's Ensembl ID in addition to the phenotype ID, for "
            "example sQTL files with both an intron ID and a gene ID. Leave "
            "it empty when the phenotype ID is the gene itself (most eQTL "
            "and pQTL files) or when the phenotypes are peaks or CpGs."),
    Field("gene_id_mode", "Phenotype is a gene", "How the gene is read from "
          "the phenotype ID.", "select", False,
          (("", "No, phenotypes are genomic regions (peaks, CpGs)"),
           ("self", "Yes, the phenotype ID is the gene ID (ENSG...)"),
           ("phenotype_last_segment", "Yes, the gene ID is the phenotype "
            "ID's last ':' part")),
          tip="Lets LocusHub link each phenotype to its gene. Choose the "
          "first Yes when the phenotype ID is an Ensembl gene ID, as in most "
          "eQTL and pQTL files; the second when the gene ID ends the "
          "phenotype ID after a colon, as in leafcutter sQTLs "
          "(chr1:1000:2000:clu_1:ENSG00000141510). Choose No for peaks, "
          "CpGs and other genomic regions. Set from the data type; change "
          "it if your file differs."),
    _column("median_tpm", "Median TPM", "eQTL only, optional: a column with "
            "the gene's median expression.", "median_tpm", "tpm",
            tip="Optional, for eQTLs. A column with each gene's median "
            "expression in transcripts per million across the samples, "
            "which LocusHub shows next to the gene. Leave empty if the "
            "file has none."),
    _URL,
    _PUBLICATION,
)

GWAS_FIELDS: tuple[Field, ...] = (
    Field("accession", "Accession", "Its GWAS Catalog accession (GCST...), "
          "if it has one. Leave empty for in-house data and we use the "
          "submission ID.", placeholder="GCST90002379"),
    Field("trait", "Trait", "The trait or disease studied.", required=True,
          placeholder="Height"),
    Field("datasource", "Data source", "Where the study comes from: GWAS "
          "Catalog, FinnGen, or In-house for your own data.", required=True,
          default=IN_HOUSE),
    Field("population", "Population", "Genetic ancestry of the study's "
          "samples.", "select", True, POPULATIONS),
    Field("type", "Trait type", "Quantitative, or case-control (binary).",
          "select", True, (("", "Choose the trait type"),
                           ("quant", "Quantitative trait"),
                           ("cc", "Case-control (binary trait)")),
          tip="Quantitative traits, such as height or a blood count, are "
          "measured on a scale; give their sample size. Case-control traits, "
          "such as a disease, compare cases with controls; give the number "
          "of each. Colocalization uses these numbers."),
    Field("sample_size", "Sample size", "Number of individuals in the "
          "study.", "number", True, placeholder="400000",
          show_if=("type", "quant")),
    Field("n_case", "Cases", "Number of cases.", "number", True,
          placeholder="20000", show_if=("type", "cc")),
    Field("n_control", "Controls", "Number of controls.", "number", True,
          placeholder="380000", show_if=("type", "cc")),
    _DELIMITER,
    _CHROM, _POSITION, _REF, _ALT, _BETA, _SE, _PVAL, _RSID, _MAF, _VARIANT,
    _URL,
)

# The column order of each manifest (scripts/qtl_manifest.tsv and
# scripts/gwas_manifest.tsv); a submission's manifest.tsv uses it as is.
QTL_MANIFEST_COLUMNS: tuple[str, ...] = (
    "dataset", "source_project_id", "use_in_lc2", "qtl_type", "biocontext",
    "level_1_context", "level_2_context", "population", "sample_size",
    "file_path", "delimiter", "chrom_col", "position_col", "ref_col",
    "alt_col", "beta_col", "se_col", "pval_col", "rsid_col", "maf_col",
    "variant_id_col", "phenotype_id_col", "gene_id", "gene_id_mode",
    "median_tpm", "url", "publication",
)
GWAS_MANIFEST_COLUMNS: tuple[str, ...] = (
    "accession", "trait", "datasource", "population", "type", "sample_size",
    "n_case", "n_control", "file_path", "delimiter", "chrom_col",
    "position_col", "ref_col", "alt_col", "beta_col", "se_col", "pval_col",
    "rsid_col", "maf_col", "variant_id_col", "url",
)

CONTACT_FIELDS: tuple[Field, ...] = (
    Field("name", "Your name", "So we can credit and contact you.",
          required=True),
    Field("email", "Email", "We write to you when the data is reviewed.",
          "email", True, placeholder="name@institution.org"),
    Field("affiliation", "Affiliation", "Lab or institution.",
          required=True),
    Field("notes", "Notes", "Anything we should know: genome build, "
          "filters, how effect sizes are defined.", "textarea"),
)


def fields_for(data_type: str) -> tuple[Field, ...]:
    """The fields asked for a data type: GWAS, or any QTL type."""
    return GWAS_FIELDS if data_type == "GWAS" else QTL_FIELDS
