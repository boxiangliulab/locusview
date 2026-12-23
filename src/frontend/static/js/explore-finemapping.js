// Fine-mapping (data: /api/explore/finemapping, built by
// locusview/explore/finemapping.py): one fine-mapped QTL dataset's phenotype in
// a window. The LocusZoom panel is the Data Browser's (multi-track-plot.js: LD
// colors, a dashed line at each credible set's top variant, a legend in which a
// click focuses one set); under it, every credible set with each variant and
// its PIP.
(() => {
  const $ = (id) => document.getElementById(id);
  const esc = (v) =>
    String(v ?? "").replace(
      /[&<>"]/g,
      (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c],
    );
  // The Data Browser's credible set colors, in the same order
  // (multi-track-plot.js CS_COLORS).
  const CS_COLORS = [
    "#257de0",
    "#f47230",
    "#00b894",
    "#f2a600",
    "#ee7fac",
    "#008a17",
    "#6a4ce2",
    "#ec4647",
  ];
  const side = Explore.picker(document.querySelector('[data-side="a"]'), {
    kind: "qtl",
    finemapped: true,
    dataset: "GTEx_v10",
    type: "eQTL",
    context: "Whole_Blood",
  });
  let shown = null;

  const pipText = (p) => (p >= 0.001 ? p.toFixed(3) : p.toExponential(1));
  const afText = (af) =>
    af === 0 ? "0" : af >= 0.001 ? af.toFixed(3) : af.toExponential(1);
  const kb = (bp) =>
    bp >= 1e6
      ? `${(bp / 1e6).toFixed(1)} Mb`
      : bp >= 1000
        ? `${Math.round(bp / 1000)} kb`
        : `${bp} bp`;
  const badge = (cls, text, tip) =>
    ` <span class="ex-tag ${cls}" data-tip="${esc(tip)}">${esc(text)}</span>`;
  // a regulatory tag's short label (the column is narrow) and what it means
  const ELEMENT_LABELS = {
    "regulatory element": "regulatory",
    "TF binding site": "TF site",
  };
  const ELEMENT_TIPS = {
    "regulatory element":
      "In a regulatory feature of the Ensembl Regulatory Build 1.0: a " +
      "promoter, enhancer, CTCF binding site or open chromatin region " +
      "(from Ensembl VEP 105).",
    "TF binding site":
      "In a transcription factor binding motif of the Ensembl Regulatory " +
      "Build 1.0 (from Ensembl VEP 105).",
  };
  // gnomAD's genetic ancestry groups
  const GROUPS = {
    afr: "African / African American",
    ami: "Amish",
    amr: "Admixed American",
    asj: "Ashkenazi Jewish",
    eas: "East Asian",
    fin: "Finnish",
    mid: "Middle Eastern",
    nfe: "Non-Finnish European",
    sas: "South Asian",
    remaining: "remaining individuals",
  };
  // The gene's gnomAD v4.1 constraint, a cell each for pLI and LOEUF, the
  // value in bold where it marks a gene intolerant of loss of function
  // What each score means, in plain words (header and value share it)
  const TIPS = {
    af:
      "gnomAD AF: how common this variant's alt allele is among about " +
      "76,000 people's genomes in gnomAD v4.1, as the share of chromosomes " +
      "that carry it (0.048 means 4.8%).",
    cadd:
      "CADD: how likely this change is to be harmful. It combines many " +
      "kinds of evidence (conservation across species, effect on the " +
      "protein, regulatory and splicing signals) into one score, then ranks " +
      "it against every possible single-letter change in the genome. 10 " +
      "means among the most harmful 10%, 20 the most harmful 1%, 30 the " +
      "most harmful 0.1%; 20 and above is often read as possibly harmful. " +
      "It is not a measure of a link to the trait, and variants that act by " +
      "changing gene expression often score low.",
    spliceai:
      "SpliceAI: a prediction, by a deep-learning model, of whether this " +
      "variant changes how the gene's RNA is spliced. The score, from 0 to " +
      "1, is the largest predicted change in how strongly a nearby site is " +
      "used to splice. 0.2 and above: possibly changes splicing; 0.5 and " +
      "above: likely; 0.8 and above: very likely. gnomAD scored it only for " +
      "variants in protein-coding genes, so – means not scored (not 0).",
    pangolin:
      "Pangolin: another deep-learning prediction of whether this variant " +
      "changes splicing. Below 0, a splice site is weakened or lost; above " +
      "0, one is strengthened or created; the size, from 0 to 1, says how " +
      "strongly. 0.2 and above either way: possibly changes splicing; 0.5 " +
      "and above: likely. It covers more genes than SpliceAI, non-coding " +
      "ones too.",
    pli:
      "pLI: how strongly this gene avoids loss-of-function variants in the " +
      "population, as a probability from 0 to 1. 0.9 and above (bold): " +
      "people rarely carry a broken copy of this gene, so a variant that " +
      "breaks it is more likely to matter. Near 0: broken copies are common " +
      "and tolerated.",
    loeuf:
      "LOEUF: of the loss-of-function variants this gene would carry by " +
      "chance, the share actually seen in gnomAD (the upper end of its 90% " +
      "range). Low means the gene keeps them out: below 0.6 (bold) the gene " +
      "is intolerant of loss of function; around 1 or above, tolerant.",
  };
  function constraintCells(c) {
    const cell = (v, strong, tip) =>
      v == null
        ? '<td class="muted">–</td>'
        : `<td class="n"><span data-tip="${esc(tip)}">` +
          `${strong ? `<b>${v.toFixed(2)}</b>` : v.toFixed(2)}</span></td>`;
    return (
      cell(c?.pli, c?.pli >= 0.9, TIPS.pli) +
      cell(c?.loeuf, c?.loeuf != null && c.loeuf < 0.6, TIPS.loeuf)
    );
  }
  // The gene a member lies in, or the nearest protein-coding gene; its type
  // (when not protein coding) or distance under it
  function geneCell(g) {
    if (!g) return '<td class="muted">–</td>';
    const names = g.symbols.join(", ");
    const type = g.type.replace(/_/g, " ");
    const near = g.relation === "near";
    const detail = near
      ? `${kb(g.distance)} from the gene`
      : g.type === "protein_coding"
        ? ""
        : type;
    const tip = near
      ? `Not in any gene. The nearest protein-coding gene, ${names}, is ` +
        `${kb(g.distance)} away (GENCODE v39).`
      : `In ${names}, a ${type} gene (GENCODE v39).`;
    return (
      `<td class="ex-wrap" data-tip="${esc(tip)}">` +
      `${near ? "near " : ""}${esc(names)}` +
      (detail ? `<div class="ex-region-detail">${esc(detail)}</div>` : "") +
      "</td>"
    );
  }
  // Where the annotation columns come from (locusview.annotation.SOURCES),
  // a colour legend above the tables: grey columns from Ensembl / GENCODE,
  // yellow ones from gnomAD
  function sourcesLine(src) {
    if (!src) return "";
    const key = (cls, name, text) =>
      `<span class="ex-src-key"><span class="ex-src-swatch ${cls}" ` +
      `aria-hidden="true"></span><b>${name}</b> ${esc(text)}</span>`;
    // short here; each column header's tooltip has the full source
    const short = (text) => text.replace(/, (via|as|run by) .*$/, "");
    return (
      `<p class="ex-cs-sources">` +
      key(
        "src-ensembl",
        "Ensembl",
        `Gene (${src.gene}), Region and consequences (VEP 105, GENCODE ` +
          `39), regulatory tags (${short(src.elements)}), ` +
          `${short(src.clinvar)}`,
      ) +
      key(
        "src-gnomad",
        "gnomAD v4.1 genomes",
        `AF, ${short(src.cadd_phred)}, ${short(src.spliceai_ds_max)}, ` +
          `${short(src.revel_max)}, ${short(src.pangolin_largest_ds)}, ` +
          "pLoF (LOFTEE), gene constraint (pLI, LOEUF)",
      ) +
      "</p>"
    );
  }
  // What LOFTEE's filters (why a call is only low confidence) and flags
  // (cautions on a call) mean
  const LOFTEE = {
    END_TRUNC: "the truncation falls in the last 5% of the protein",
    INCOMPLETE_CDS: "the transcript's start or stop is not annotated",
    EXON_INTRON_UNDEF: "the exon or intron cannot be located",
    SMALL_INTRON: "the splice variant is in an intron shorter than 15 bp",
    NON_CAN_SPLICE: "the splice site is not the canonical GT-AG",
    NON_DONOR_DISRUPTING: "the change is not expected to break the donor",
    NON_ACCEPTOR_DISRUPTING: "the change is not expected to break the acceptor",
    RESCUE_DONOR: "a nearby donor site may rescue splicing",
    RESCUE_ACCEPTOR: "a nearby acceptor site may rescue splicing",
    GC_TO_GT_DONOR: "it turns a GC donor into a stronger GT one",
    "5UTR_SPLICE": "the splice site is in the 5′ UTR",
    "3UTR_SPLICE": "the splice site is in the 3′ UTR",
    ANC_ALLELE: "the alt allele is the ancestral one",
    SINGLE_EXON:
      "the gene has a single exon, so decay of the transcript is " + "unlikely",
    NAGNAG_SITE: "an acceptor in a NAGNAG motif, which can shift by 3 bp",
    PHYLOCSF_WEAK: "the exon shows weak protein-coding conservation",
    PHYLOCSF_UNLIKELY_ORF: "the exon is unlikely to be protein coding",
  };
  const lofteeText = (codes) =>
    String(codes)
      .split(",")
      .map((c) => LOFTEE[c] || c)
      .join("; ");
  // LOFTEE's predicted loss-of-function call (gnomAD), as a badge after the
  // region: "pLoF" for high confidence, "pLoF (LC)" for low
  function lofBadge(a) {
    if (!a.lof) return "";
    const high = a.lof === "HC";
    const tip =
      `${high ? "High" : "Low"}-confidence predicted loss of function ` +
      `(pLoF) by LOFTEE, as gnomAD v4.1 ran it` +
      (a.lof_genes ? ` in ${a.lof_genes}` : "") +
      ". " +
      (a.lof_mane
        ? `On the gene's MANE Select transcript it is ` +
          `${a.lof_mane === "HC" ? "high" : "low"} confidence too. `
        : "Not a pLoF on the gene's MANE Select transcript. ") +
      (a.lof_filter
        ? `Low confidence because ${lofteeText(a.lof_filter)}. `
        : "") +
      (a.lof_flags ? `Caution: ${lofteeText(a.lof_flags)}.` : "");
    return badge(
      high ? "ex-tag-lof" : "ex-tag-lc",
      high ? "pLoF" : "pLoF (LC)",
      tip.trim(),
    );
  }
  // ClinVar pathogenic / likely pathogenic, as a badge
  function clinvarBadge(a) {
    const terms = (a.clinvar || "").split(",");
    const lp =
      terms.includes("pathogenic") || terms.includes("likely pathogenic");
    return lp
      ? badge(
          "ex-tag-clin",
          "ClinVar P/LP",
          `ClinVar 2021-06 (via Ensembl 105): ${a.clinvar}`,
        )
      : "";
  }
  // A box with an element's explanation (its data-tip: a header, gene,
  // region, tag, score or the ? beside a frequency), shown at once while the
  // pointer or focus is on it. It lives on the page body, fixed in the
  // viewport under the element, so the scrolling table can't clip it.
  let tipBox = null;
  function explainOnHover(root) {
    if (root.dataset.tips) return;
    root.dataset.tips = "1";
    const show = (ev) => {
      const q = ev.target.closest("[data-tip]");
      if (!q || !q.dataset.tip) return;
      tipBox ??= document.body.appendChild(
        Object.assign(document.createElement("div"), {
          className: "ex-q-box",
          role: "tooltip",
        }),
      );
      tipBox.textContent = q.dataset.tip;
      tipBox.hidden = false;
      const r = q.getBoundingClientRect();
      const left = Math.min(r.left, window.innerWidth - 340);
      tipBox.style.left = `${Math.max(8, left)}px`;
      tipBox.style.top = `${r.bottom + 6}px`;
    };
    const hide = (ev) => {
      if (tipBox && ev.target.closest("[data-tip]")) tipBox.hidden = true;
    };
    root.addEventListener("mouseover", show);
    root.addEventListener("focusin", show);
    root.addEventListener("mouseout", hide);
    root.addEventListener("focusout", hide);
    // placed in the viewport: a scroll would leave it behind
    window.addEventListener(
      "scroll",
      () => {
        if (tipBox) tipBox.hidden = true;
      },
      { capture: true, passive: true },
    );
  }
  // What gnomAD's FILTER values mean, for the ? beside a frequency that did
  // not pass them
  const FILTERS = {
    AS_VQSR:
      "AS_VQSR: the site failed gnomAD's variant quality model (VQSR, from " +
      "read depth, mapping quality, strand bias and more), so it looks more " +
      "like a sequencing or alignment artefact than a real variant.",
    AC0:
      "AC0: no sample carries the allele once low-quality genotypes are " +
      "removed (GQ < 20, DP < 10, allele balance < 0.2).",
    InbreedingCoeff:
      "InbreedingCoeff: far fewer heterozygotes than expected (inbreeding " +
      "coefficient < -0.3), common where reads are misaligned.",
  };
  function filterTip(filter) {
    const parts = String(filter || "")
      .split(";")
      .map((f) => FILTERS[f] || `${f}: a gnomAD quality filter.`);
    return (
      "Did not pass gnomAD's quality filters, so treat this frequency with " +
      `caution. ${parts.join(" ")}`
    );
  }
  // The annotation cells of a member (variant_annotation_ensembl_vep105 and
  // variant_annotation_gnomad_v4_1_genomes): region, gnomAD AF, CADD,
  // SpliceAI. The region is that of the most severe Ensembl 105 consequence,
  // its detail under it; badges for pLoF, a regulatory feature and ClinVar.
  function annotationCells(a) {
    const none = '<td class="muted">–</td>';
    if (!a) return none.repeat(5);
    // a regulatory feature the region doesn't already name
    const elements = (a.elements || []).filter((e) => e !== a.region_detail);
    const tip =
      (a.region_meaning ? `${a.region_meaning} ` : "") +
      `Every consequence (Ensembl VEP 105, GENCODE 39): ` +
      `${(a.consequences || "").replace(/,/g, ", ")}; the most severe, ` +
      `${a.most_severe}, has ${a.impact} impact.`;
    const csq = a.region
      ? `<td class="ex-wrap"><span class="ex-region" data-tip="${esc(tip)}">` +
        `${esc(a.region)}</span>${lofBadge(a)}` +
        elements
          .map((e) =>
            badge("ex-tag-reg", ELEMENT_LABELS[e] || e, ELEMENT_TIPS[e] || e),
          )
          .join("") +
        clinvarBadge(a) +
        (a.region_detail
          ? `<div class="ex-region-detail">${esc(a.region_detail)}</div>`
          : "") +
        "</td>"
      : none;
    if (!a.in_gnomad)
      return csq + '<td class="muted" colspan="4">not in gnomAD</td>';
    const pass = a.gnomad_filter === "PASS";
    const grp =
      a.gnomad_af_grpmax != null ? `: ${afText(a.gnomad_af_grpmax)}` : "";
    const afTip =
      TIPS.af +
      (a.gnomad_grpmax
        ? ` Most common in ${GROUPS[a.gnomad_grpmax] || a.gnomad_grpmax}` +
          `${grp}.`
        : "");
    const af =
      `<td class="n${pass ? "" : " muted"}"><span data-tip="${esc(afTip)}">` +
      `${a.gnomad_af != null ? afText(a.gnomad_af) : "–"}</span>` +
      (pass
        ? ""
        : ` <span class="ex-q" tabindex="0" role="img" aria-label="Why ` +
          `this frequency is uncertain" data-tip="${esc(
            filterTip(a.gnomad_filter),
          )}">?</span>`) +
      "</td>";
    const num = (v, digits, tip = "") =>
      v == null
        ? none
        : `<td class="n"><span${tip ? ` data-tip="${esc(tip)}"` : ""}>` +
          `${v.toFixed(digits)}</span></td>`;
    return (
      csq +
      af +
      num(a.cadd_phred, 1, TIPS.cadd) +
      num(
        a.spliceai_ds_max,
        2,
        TIPS.spliceai +
          (a.revel_max != null
            ? ` This missense variant's REVEL score, a prediction of how ` +
              `likely it is to cause disease (0 to 1; 0.5 and above: ` +
              `likely), is ${a.revel_max.toFixed(3)}.`
            : ""),
      ) +
      num(a.pangolin_largest_ds, 2, TIPS.pangolin)
    );
  }

  // Every credible set: its name in its plot color, size, purity and PIP total,
  // then its variants.
  function renderSets(data) {
    const sets = data.credible_sets;
    const head =
      `<div class="ex-sets-head"><strong>` +
      `Credible sets of ${esc(data.phenotype)}</strong>` +
      ` <span class="muted">${sets.length} ` +
      `set${sets.length === 1 ? "" : "s"}, ` +
      `${Explore.fmt(sets.reduce((n, s) => n + s.members.length, 0))} ` +
      `variants</span>` +
      ` <button type="button" class="rec-btn" id="ex-sets-tsv">` +
      `Download TSV</button></div>` +
      sourcesLine(data.annotation_sources);
    const src = data.annotation_sources || {};
    // a gnomAD column header: what it shows, then where it comes from
    const gnomadHeader = (name, tip, source) =>
      `<th class="n src-gnomad" data-tip="${esc(tip)} Source: ` +
      `${esc(source)}.">${name}</th>`;
    const body = sets
      .map((s, i) => {
        const color = CS_COLORS[i % CS_COLORS.length];
        const rows = s.members
          .map(
            (m, j) =>
              `<tr><td class="n">${j + 1}</td>` +
              `<td class="mono ex-wrap">${esc(m.variant_id)}` +
              (m.in_plot
                ? ""
                : '<div class="ex-region-detail" data-tip="This variant has ' +
                  "no association row (usually an indel), so it has no " +
                  'point in the plot">not plotted</div>') +
              "</td>" +
              `<td class="mono">${
                m.rs_id ? esc(m.rs_id) : `<span class="muted">none</span>`
              }</td>` +
              `<td class="n">${pipText(m.pip)}</td>` +
              geneCell(m.gene) +
              annotationCells(m.annotation) +
              constraintCells(m.gene?.constraint) +
              "</tr>",
          )
          .join("");
        const purity =
          s.min_r2 != null ? `, minimum r² between members ${s.min_r2}` : "";
        return (
          `<section class="ex-cs"><h3><span class="ex-cs-swatch" ` +
          `style="border-color:${color}" aria-hidden="true"></span>${s.name}` +
          ` <span class="muted">(source set ${esc(s.source_id)}): ${s.size} ` +
          `variant${s.size === 1 ? "" : "s"}${purity}, PIP ` +
          `total ${Number(s.cumulative_pip).toFixed(3)}</span></h3>` +
          `<div class="ex-table-wrap ex-cs-table"><table><colgroup>` +
          `<col class="c-n"><col class="c-var"><col class="c-rs">` +
          `<col class="c-pip"><col class="c-gene src-ensembl">` +
          `<col class="c-csq src-ensembl"><col class="c-af src-gnomad">` +
          `<col class="c-cadd src-gnomad"><col class="c-sai src-gnomad">` +
          `<col class="c-pang src-gnomad"><col class="c-pli src-gnomad">` +
          `<col class="c-loeuf src-gnomad">` +
          `</colgroup><thead><tr><th>#</th><th>Variant</th><th>rsID</th>` +
          `<th class="n">PIP</th>` +
          `<th class="src-ensembl" data-tip="${esc(src.gene)}">Gene</th>` +
          `<th class="src-ensembl" data-tip="The region of the most severe ` +
          `consequence: ${esc(src.region)}">Region</th>` +
          gnomadHeader(
            "gnomAD AF",
            TIPS.af +
              " A circled ? marks a frequency " +
              "that did not pass gnomAD's quality filters.",
            src.gnomad_af,
          ) +
          gnomadHeader("CADD", TIPS.cadd, src.cadd_phred) +
          gnomadHeader("SpliceAI", TIPS.spliceai, src.spliceai_ds_max) +
          gnomadHeader("Pangolin", TIPS.pangolin, src.pangolin_largest_ds) +
          gnomadHeader(
            "pLI",
            `${TIPS.pli} Of the gene in the Gene column.`,
            src.constraint,
          ) +
          gnomadHeader(
            "LOEUF",
            `${TIPS.loeuf} Of the gene in the Gene column.`,
            src.constraint,
          ) +
          `</tr></thead>` +
          `<tbody>${rows}</tbody></table></div></section>`
        );
      })
      .join("");
    $("ex-sets").innerHTML = head + body;
    explainOnHover($("ex-sets"));
    $("ex-sets-tsv").addEventListener("click", () => {
      const lines = [
        [
          "credible_set",
          "source_set",
          "variant_id",
          "rsid",
          "chrom",
          "position",
          "ref",
          "alt",
          "pip",
          "in_plot",
          "gene",
          "gene_relation",
          "gene_pli",
          "gene_loeuf",
          "region",
          "region_detail",
          "consequences",
          "impact",
          "regulatory_features",
          "clinvar",
          "gnomad_af",
          "gnomad_filter",
          "gnomad_grpmax",
          "gnomad_af_grpmax",
          "cadd_phred",
          "spliceai_ds_max",
          "pangolin_largest_ds",
          "revel_max",
          "lof",
          "lof_genes",
          "lof_mane",
          "lof_filter",
          "lof_flags",
        ].join("\t"),
      ];
      for (const s of sets)
        for (const m of s.members) {
          lines.push(
            [
              s.name,
              s.source_id,
              m.variant_id,
              m.rs_id || "",
              m.chrom,
              m.position ?? "",
              m.ref,
              m.alt,
              m.pip,
              m.in_plot,
              m.gene ? m.gene.symbols.join(",") : "",
              m.gene
                ? m.gene.relation === "in"
                  ? "in"
                  : `near (${m.gene.distance} bp)`
                : "",
              m.gene?.constraint?.pli ?? "",
              m.gene?.constraint?.loeuf ?? "",
              m.annotation?.region ?? "",
              m.annotation?.region_detail ?? "",
              m.annotation?.consequences ?? "",
              m.annotation?.impact ?? "",
              (m.annotation?.elements || []).join(","),
              m.annotation?.clinvar ?? "",
              ...[
                "gnomad_af",
                "gnomad_filter",
                "gnomad_grpmax",
                "gnomad_af_grpmax",
                "cadd_phred",
                "spliceai_ds_max",
                "pangolin_largest_ds",
                "revel_max",
                "lof",
                "lof_genes",
                "lof_mane",
                "lof_filter",
                "lof_flags",
              ].map((k) => m.annotation?.[k] ?? ""),
            ].join("\t"),
          );
        }
      const a = document.createElement("a");
      a.href = URL.createObjectURL(
        new Blob([lines.join("\n") + "\n"], {
          type: "text/tab-separated-values",
        }),
      );
      const d = data.dataset;
      a.download = (
        `credible_sets_${d.dataset}_${d.context}_${d.qtl_type}_` +
        `${data.phenotype}.tsv`
      ).replace(/[^\w.-]+/g, "_");
      a.click();
      URL.revokeObjectURL(a.href);
    });
  }

  function draw(data, el) {
    shown = data;
    const d = data.dataset,
      w = data.window;
    const track = {
      key: d.key,
      kind: "qtl",
      qtl_type: d.qtl_type,
      dataset_id: d.dataset_id,
      dataset: d.dataset,
      source_project_id: d.source_project_id,
      context: d.context,
      variants: [],
    };
    MultiTrackPlot.renderQtlPanels(
      el,
      { chrom: w.chrom, start: w.start, end: w.end },
      [{ track, p: { phenotype_id: data.phenotype, gene_id: data.gene_id } }],
      null,
      $("ex-ld-legend"),
      $("ex-population").value,
      null,
      "region",
    );
    $("ex-note").textContent =
      "Each dashed line marks a credible set's highest-PIP variant; click a " +
      "set in the legend to " +
      "color only its variants by LD with that variant and size them by " +
      "PIP. The tables list every variant of every set.";
    renderSets(data);
  }

  Explore.setup({
    endpoint: "/api/explore/finemapping",
    defaults: { locus: "FCGR3B" }, // six credible sets in GTEx v10 whole blood
    collect() {
      const key = side.key();
      if (!key) return { error: "Choose a fine-mapped dataset." };
      return side.phenotype() ? { key, phenotype: side.phenotype() } : { key };
    },
    onData: (data) =>
      side.showPhenotypes({
        phenotypes: data.phenotypes,
        phenotype: data.phenotype,
      }),
    onLocusChange: () => side.resetPhenotype(),
    ready: side.ready,
    isEmpty: () => false,
    describe(data) {
      const w = data.window,
        d = data.dataset;
      const where =
        `chr${w.chrom}:${Explore.fmt(w.start)}–${Explore.fmt(w.end)}` +
        (w.gene
          ? ` (${w.gene.symbol} start ±${Explore.span(w.half_window)})`
          : "");
      const n = data.phenotypes.length;
      return (
        `Window ${where}. ${d.dataset} ${d.context.replace(/_/g, " ")} ` +
        `${d.qtl_type}: ${n} of ${data.n_phenotypes_tested} ` +
        `phenotype${data.n_phenotypes_tested === 1 ? "" : "s"} tested ` +
        `here ${n === 1 ? "has" : "have"} credible sets; ` +
        `showing ${data.phenotype}.`
      );
    },
    draw,
  });
  $("ex-population").addEventListener("change", () => {
    if (shown) draw(shown, $("ex-plot"));
  });
})();
