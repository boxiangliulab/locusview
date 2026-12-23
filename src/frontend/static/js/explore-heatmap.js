// Heatmap across contexts (data: /api/explore/heatmap, built by
// locusview/explore/heatmap.py): a gene's lead variants (rows) in each chosen
// QTL context (columns). Colour is z = beta / se (red: the alt allele raises
// the phenotype, blue: lowers it); bubble size is -log10(P).
(() => {
  const $ = (id) => document.getElementById(id);
  const MAX = 30; // as locusview/explore/heatmap.py's MAX_CONTEXTS
  const STARTERS = [
    "Whole_Blood",
    "Lung",
    "Liver",
    "Muscle_Skeletal",
    "Brain_Cortex",
    "Adipose_Subcutaneous",
    "Thyroid",
    "Artery_Tibial",
  ];
  const box = document.querySelector('[data-side="pick"]');
  const pick = Explore.picker(box, {
    kind: "qtl",
    dataset: "GTEx_v10",
    type: "eQTL",
    context: "Whole_Blood",
  });
  const q = (cls) => box.querySelector(cls);
  const chosen = new Map(); // key -> label, in the order added
  let phenotype = null;

  const selectedText = (cls) => q(cls).selectedOptions[0]?.textContent || "";
  const labelNow = (contextLabel) =>
    [
      selectedText(".ex-dataset"),
      q(".ex-project").hidden ? "" : selectedText(".ex-project"),
      selectedText(".ex-type"),
      contextLabel,
    ]
      .filter(Boolean)
      .join(" ");

  // `note`: a one-line message under the chips (for example, contexts left out
  // at the limit).
  function renderChips(note = "") {
    $("ex-chips").innerHTML =
      (chosen.size
        ? [...chosen]
            .map(
              ([k, l]) =>
                `<span class="ex-chip">${l}<button type="button" ` +
                `data-key="${k}" aria-label="Remove ${l}">&times;</button>` +
                `</span>`,
            )
            .join("")
        : '<span class="muted">No context chosen yet. Add at least ' +
          "two.</span>") +
      (note ? `<div class="ex-chips-note muted">${note}</div>` : "");
  }
  // Add one context; false when the list is already at the limit (nothing is
  // added then).
  function add(key, label) {
    if (!key || chosen.has(key)) return true;
    if (chosen.size >= MAX) return false;
    chosen.set(key, label);
    phenotype = null;
    return true;
  }
  const limitNote = (n) =>
    `At most ${MAX} contexts can be compared; ${n} ` +
    `more ${n === 1 ? "was" : "were"} not added. Remove some to add others.`;
  async function contextsOfType() {
    const p = q(".ex-project").hidden
      ? ""
      : `&source_project_id=${encodeURIComponent(q(".ex-project").value)}`;
    return Explore.getJSON(
      `/api/browser/qtl/contexts?dataset=` +
        `${encodeURIComponent(q(".ex-dataset").value)}` +
        `&qtl_type=${encodeURIComponent(q(".ex-type").value)}${p}`,
    );
  }
  $("ex-add").addEventListener("click", () => {
    renderChips(
      add(pick.key(), labelNow(selectedText(".ex-context")))
        ? ""
        : limitNote(1),
    );
  });
  $("ex-add-all").addEventListener("click", async () => {
    let left = 0;
    for (const c of await contextsOfType())
      if (!add(`qtl:${c.id}`, labelNow(c.label))) left += 1;
    renderChips(left ? limitNote(left) : "");
  });
  $("ex-clear").addEventListener("click", () => {
    chosen.clear();
    phenotype = null;
    renderChips();
  });
  $("ex-chips").addEventListener("click", (ev) => {
    const k = ev.target.closest("button")?.dataset.key;
    if (k) {
      chosen.delete(k);
      phenotype = null;
      renderChips();
    }
  });
  q(".ex-phenotype").addEventListener("change", (ev) => {
    phenotype = ev.target.value;
  });

  // A first set of GTEx tissues, so the page draws something on arrival.
  const ready = pick.ready.then(async () => {
    const all = await contextsOfType();
    for (const name of STARTERS) {
      const c = all.find((x) => x.label === name);
      if (c) add(`qtl:${c.id}`, labelNow(c.label));
    }
    renderChips();
  });

  Explore.setup({
    endpoint: "/api/explore/heatmap",
    downloadName: (d) =>
      d ? `heatmap_${d.phenotype}_${d.contexts.length}_contexts` : "heatmap",
    ready,
    collect: () =>
      chosen.size < 2
        ? { error: "Add at least two contexts." }
        : {
            keys: [...chosen.keys()].join(","),
            rsids: $("ex-rsids").value.trim(),
            ...(phenotype ? { phenotype } : {}),
          },
    onData: (data) => {
      Explore.fill(q(".ex-phenotype"), data.phenotypes || [], data.phenotype);
      q(".ex-phenotype-row").hidden = (data.phenotypes || []).length < 2;
    },
    onLocusChange: () => {
      phenotype = null;
      q(".ex-phenotype-row").hidden = true;
    },
    isEmpty: (data) => !data.variants.length,
    describe(data) {
      const w = data.window;
      const where =
        `chr${w.chrom}:${Explore.fmt(w.start)}–${Explore.fmt(w.end)}` +
        (w.gene
          ? ` (${w.gene.symbol} start ±${Explore.span(w.half_window)})`
          : "");
      return (
        `Window ${where}. Phenotype ${data.phenotype}. ` +
        `${data.variants.length} variants in ${data.contexts.length} ` +
        `contexts.` +
        (data.left_out.length
          ? ` ${data.left_out.length} left out (see below).`
          : "")
      );
    },
    draw(data, el) {
      const sameSource = new Set(data.contexts.map((c) => c.detail)).size === 1;
      const cols = data.contexts.map((c) =>
        sameSource ? c.label : `${c.detail} ${c.label}`,
      );
      const rows = data.variants.map((v) =>
        v.rs_id ? `rs${v.rs_id}` : v.variant_id,
      );
      const xs = [],
        ys = [],
        zs = [],
        sizes = [],
        text = [];
      let zmax = 0,
        pmax = 0;
      data.z.forEach((row) =>
        row.forEach((v) => {
          if (v != null) zmax = Math.max(zmax, Math.abs(v));
        }),
      );
      data.log_p.forEach((row) =>
        row.forEach((v) => {
          if (v != null) pmax = Math.max(pmax, v);
        }),
      );
      data.variants.forEach((v, i) =>
        cols.forEach((c, j) => {
          if (data.z[i][j] == null) return;
          xs.push(c);
          ys.push(rows[i]);
          zs.push(data.z[i][j]);
          sizes.push(6 + 26 * Math.sqrt((data.log_p[i][j] || 0) / (pmax || 1)));
          text.push(
            `${rows[i]} (${v.ref}>${v.alt})<br>${c}<br>` +
              `beta = ${data.beta[i][j]} (se ${data.se[i][j]})` +
              `<br>z = ${data.z[i][j]}<br>` +
              `p = ${Explore.pText(data.log_p[i][j])}`,
          );
        }),
      );
      const lim = Math.max(zmax, 1);
      el.classList.add("ex-center"); // a fixed-width figure, centred
      Plotly.newPlot(
        el,
        [
          {
            type: "scatter",
            mode: "markers",
            x: xs,
            y: ys,
            text,
            hovertemplate: "%{text}<extra></extra>",
            marker: {
              size: sizes,
              color: zs,
              cmin: -lim,
              cmax: lim,
              line: Explore.POINT_OUTLINE,
              // Diverging: two hues with a neutral gray midpoint at z = 0.
              colorscale: [
                [0, "#2166ac"],
                [0.25, "#92c5de"],
                [0.5, "#f1f1f1"],
                [0.75, "#f4a582"],
                [1, "#b2182b"],
              ],
              colorbar: {
                title: { text: "z = beta / se", side: "right" },
                thickness: 12,
                len: 0.8,
              },
            },
          },
        ],
        {
          height: Math.max(320, 120 + 44 * rows.length),
          width: Math.max(600, 260 + 38 * cols.length),
          margin: { t: 20, r: 20, b: 190, l: 150 },
          hovermode: "closest",
          font: { family: Explore.PLOT_FONT, color: "#334155", size: 11 },
          plot_bgcolor: "#fff",
          paper_bgcolor: "#fff",
          xaxis: {
            type: "category",
            categoryarray: cols,
            tickangle: -45,
            showgrid: true,
            gridcolor: "#f1f5f9",
            automargin: true,
          },
          yaxis: {
            type: "category",
            categoryarray: rows,
            autorange: "reversed",
            showgrid: true,
            gridcolor: "#f1f5f9",
            automargin: true,
          },
        },
        { responsive: false, displayModeBar: false },
      );
      $("ex-legend").innerHTML = "";
      $("ex-note").textContent =
        "Colour: z = beta / se of the alt allele (red raises the phenotype, " +
        "blue lowers it). Bubble size: −log10(P). " +
        "An empty cell means the context did not test that variant. " +
        (data.left_out.length
          ? `Left out: ${data.left_out
              .map((x) => `${x.label || x.key} (${x.reason})`)
              .join("; ")}.`
          : "");
    },
  });
})();
