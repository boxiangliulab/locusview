// LocusCompare plot (data: /api/explore/locuscompare, built by
// locusview/explore/locuscompare.py): -log10(P) of dataset A against dataset B
// per shared variant, LD-colored, with each dataset's LocusZoom panel on the
// right. The data come as one array per field (see build()). coloc beside the
// plots (data: /api/explore/coloc, locusview/explore/coloc.py): coloc.abf on
// the variants both datasets have in the range the LocusZoom panels show (the
// window, or a zoom of it), computed only when "Calculate coloc" is clicked. A
// result keeps the range it was computed on; a zoom after it marks it as no
// longer matching the plots.
const Coloc = (() => {
  const $ = (id) => document.getElementById(id);
  let data = null,
    plot = null,
    computed = null;
  const num = (x) =>
    x == null
      ? "NA"
      : x >= 0.001 || x === 0
        ? x.toFixed(3)
        : x.toExponential(1);
  const rangeText = (r) =>
    `chr${r.chrom}:${Explore.fmt(r.start)}–${Explore.fmt(r.end)} ` +
    `(${Explore.span(r.end - r.start)})`;
  // The LocusZoom panels' x axis (x2 and x3 move together), clipped to the
  // loaded window.
  function shown() {
    const w = data.window,
      ax = plot.layout?.xaxis3;
    if (!ax || ax.autorange !== false || !ax.range)
      return { chrom: w.chrom, start: w.start, end: w.end };
    const start = Math.max(w.start, Math.round(ax.range[0] * 1e6)),
      end = Math.min(w.end, Math.round(ax.range[1] * 1e6));
    return { chrom: w.chrom, start, end: Math.max(start, end) };
  }
  function update() {
    const r = shown();
    $("ex-coloc-range").textContent = rangeText(r);
    const stale = $("ex-coloc-stale");
    if (stale)
      stale.hidden =
        !computed || (computed.start === r.start && computed.end === r.end);
  }
  function attach(d, el) {
    data = d;
    plot = el;
    computed = null;
    $("ex-coloc-result").innerHTML = "";
    update();
    el.on("plotly_relayout", update);
  }
  async function run() {
    if (!data) return;
    const r = shown(),
      btn = $("ex-coloc-run"),
      out = $("ex-coloc-result");
    const params = new URLSearchParams({
      a: data.a.key,
      b: data.b.key,
      chrom: r.chrom,
      start: r.start,
      end: r.end,
      p1: $("ex-coloc-p1").value.trim(),
      p2: $("ex-coloc-p2").value.trim(),
      p12: $("ex-coloc-p12").value.trim(),
    });
    if (data.a.phenotype) params.set("a_phenotype", data.a.phenotype);
    if (data.b.phenotype) params.set("b_phenotype", data.b.phenotype);
    btn.disabled = true;
    btn.textContent = "Calculating…";
    out.innerHTML =
      '<div class="lv-loading" role="status">' +
      '<span class="lv-spinner" aria-hidden="true">' +
      "</span>Computing coloc…</div>";
    try {
      const resp = await fetch(`/api/explore/coloc?${params}`);
      const res = await resp.json();
      if (!resp.ok) throw new Error(res.error || "request failed");
      computed = res.range;
      const pp = res.pp,
        top = res.top_snp;
      out.innerHTML =
        `<p class="ex-coloc-line">Result: H4 = ${num(pp.H4)}, H3 ` +
        `= ${num(pp.H3)}</p>` +
        `<p class="ex-coloc-meta">Range: ${rangeText(res.range)}<br>` +
        `Top variant: ${top.rs_id ? `rs${top.rs_id}` : top.variant_id} ` +
        `(SNP.PP.H4 ${num(top.snp_pp_h4)})` +
        `${topNote(top.annotation, top.annotation_sources)}</p>` +
        `<p class="ex-coloc-stale" id="ex-coloc-stale" hidden>` +
        `The plots now show another range; calculate again for it.</p>`;
      update();
    } catch (e) {
      out.innerHTML = `<p class="muted">coloc failed: ${e.message}</p>`;
    } finally {
      btn.disabled = false;
      btn.textContent = "Calculate coloc";
    }
  }
  $("ex-coloc-run").addEventListener("click", run);
  return { attach };
})();

// "Spearman ρ = 0.512 (95% CI 0.401 to 0.608), n = 1,234"
// The coloc top variant's annotation, a line under it: "Intron, in TP53;
// gnomAD AF 0.120"
function topNote(a, src = {}) {
  if (!a) return "";
  const g = a.gene;
  const gene = !g
    ? ""
    : g.relation === "in"
      ? `, in ${g.symbols.join(", ")}`
      : `, near ${g.symbols[0]}`;
  const f = a.gnomad_af;
  const af = a.in_gnomad
    ? `; gnomAD AF ${f >= 0.001 || f === 0 ? f : f.toExponential(1)}`
    : "; not in gnomAD";
  const lof = a.lof ? (a.lof === "HC" ? ", pLoF" : ", pLoF (LC)") : "";
  const where =
    (a.region || "") + (a.region_detail ? ` (${a.region_detail})` : "");
  const esc = (t) =>
    String(t).replace(/[&<>"]/g, (c) => `&#${c.charCodeAt(0)};`);
  const tip =
    `Region: ${src.region}; gene: ${src.gene}; pLoF: ${src.lof}; ` +
    `frequency: ${src.gnomad_af}`;
  return `<br><span title="${esc(tip)}">${esc(where + gene + lof + af)}</span>`;
}

function rhoText(stats) {
  if (stats.rho == null) return "Too few variants for a correlation.";
  const ci =
    stats.ci_low != null
      ? ` (95% CI ${stats.ci_low.toFixed(3)} to ${stats.ci_high.toFixed(3)})`
      : "";
  const rho = stats.rho.toFixed(3);
  return `Spearman ρ = ${rho}${ci}, n = ${Explore.fmt(stats.n)}`;
}

Explore.setup({
  endpoint: "/api/explore/locuscompare",
  downloadName: (d) =>
    d
      ? `locuscompare_${d.a.label}_vs_${d.b.label}_` +
        `${
          d.window.gene
            ? d.window.gene.symbol
            : `chr${d.window.chrom}_${d.window.start}_${d.window.end}`
        }`
      : "locuscompare",
  defaults: {
    a: { kind: "gwas" },
    b: {
      kind: "qtl",
      dataset: "GTEx_v10",
      type: "eQTL",
      context: "Whole_Blood",
    },
  },
  extraParams: () => ({
    population: document.getElementById("ex-population").value,
  }),
  draw(data, el) {
    const P = data.points,
      n = P.position.length,
      lead = data.lead_index;
    // Low r² first, the lead last, so the interesting points are drawn on top.
    const order = [...Array(n).keys()].sort(
      (i, j) =>
        (i === lead) - (j === lead) || (P.r2[i] ?? -1) - (P.r2[j] ?? -1),
    );
    const col = (arr) => order.map((i) => arr[i]);
    const hover = order.map(
      (i) =>
        `${Explore.pointName(P.name[i])}<br>` +
        `chr${data.window.chrom}:${Explore.fmt(P.position[i])}` +
        `<br>A p=${Explore.pText(P.log_p_a[i])}<br>` +
        `B p=${Explore.pText(P.log_p_b[i])}` +
        (P.r2[i] != null && i !== lead ? `<br>r²=${P.r2[i].toFixed(2)}` : ""),
    );
    const marker = {
      color: order.map((i) => data.palette[P.color[i]]),
      size: order.map((i) => (i === lead ? 15 : 9)),
      symbol: order.map((i) => (i === lead ? "diamond" : "circle")),
      opacity: 0.8,
      line: Explore.POINT_OUTLINE,
    };
    const base = {
      type: n > 4000 ? "scattergl" : "scatter",
      mode: "markers",
      marker,
      text: hover,
      hovertemplate: "%{text}<extra></extra>",
      showlegend: false,
    };
    const mb = col(P.position).map((p) => p / 1e6);
    const traces = [
      { ...base, x: col(P.log_p_a), y: col(P.log_p_b), xaxis: "x", yaxis: "y" },
      { ...base, x: mb, y: col(P.log_p_a), xaxis: "x2", yaxis: "y2" },
      { ...base, x: mb, y: col(P.log_p_b), xaxis: "x3", yaxis: "y3" },
    ];
    const axis = {
      gridcolor: "#f1f5f9",
      zeroline: false,
      title: { font: { size: 11 } },
    };
    const layout = {
      height: 620,
      margin: { t: 40, r: 20, b: 95, l: 105 },
      hovermode: "closest",
      font: { family: Explore.PLOT_FONT, color: "#334155", size: 11 },
      plot_bgcolor: "#fff",
      paper_bgcolor: "#fff",
      xaxis: {
        ...axis,
        domain: [0, 0.4],
        anchor: "y",
        title: { text: Explore.axisTitle(data.a, "−log10(P)") },
      },
      yaxis: {
        ...axis,
        domain: [0, 1],
        anchor: "x",
        title: { text: Explore.axisTitle(data.b, "−log10(P)") },
      },
      xaxis2: {
        ...axis,
        domain: [0.6, 1],
        anchor: "y2",
        matches: "x3",
        showticklabels: false,
      },
      yaxis2: {
        ...axis,
        domain: [0.56, 1],
        anchor: "x2",
        title: { text: Explore.axisTitle(data.a, "−log10(P)") },
      },
      xaxis3: {
        ...axis,
        domain: [0.6, 1],
        anchor: "y3",
        title: { text: `chr${data.window.chrom} (Mb)` },
      },
      yaxis3: {
        ...axis,
        domain: [0, 0.44],
        anchor: "x3",
        title: { text: Explore.axisTitle(data.b, "−log10(P)") },
      },
      annotations: [
        ...(lead == null
          ? []
          : [
              {
                x: P.log_p_a[lead],
                y: P.log_p_b[lead],
                xref: "x",
                yref: "y",
                text: Explore.pointName(P.name[lead]),
                showarrow: true,
                arrowhead: 0,
                ax: 0,
                ay: -22,
                font: { size: 11 },
              },
            ]),
        // Spearman's rho of the two datasets' -log10(P), over the shared
        // variants.
        {
          xref: "paper",
          yref: "paper",
          x: 0,
          y: 1.0,
          xanchor: "left",
          yanchor: "bottom",
          showarrow: false,
          font: { size: 12 },
          text: rhoText(data.stats),
        },
      ],
    };
    Plotly.newPlot(el, traces, layout, {
      responsive: true,
      displayModeBar: false,
    }).then(() => Coloc.attach(data, el));
    // The same two datasets, phenotypes and locus in the correlation plot.
    const locus =
      new URLSearchParams(window.location.search).get("locus") ||
      document.getElementById("ex-locus").value.trim();
    const link = new URLSearchParams({ locus, a: data.a.key, b: data.b.key });
    if (data.a.phenotype) link.set("a_phenotype", data.a.phenotype);
    if (data.b.phenotype) link.set("b_phenotype", data.b.phenotype);
    const links = document.getElementById("ex-links");
    links.innerHTML =
      `<a href="/explore/correlation?${link}">` +
      `Correlate the effect sizes of these two datasets &rarr;</a>`;
    links.hidden = false;
    document.getElementById("ex-legend").innerHTML = data.ld_available
      ? data.legend
          .map(
            (l) =>
              `<span><span class="swatch" style="background:${l.color}">` +
              `</span>${l.label}</span>`,
          )
          .join("")
      : "";
    document.getElementById("ex-note").textContent = data.ld_available
      ? `LD (r²) with the lead variant ${Explore.pointName(P.name[lead])}, ` +
        `from the 1000 Genomes phase 3 ${data.population} panel.`
      : data.ld_note || "";
  },
});
