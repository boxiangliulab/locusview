// Correlation plot (data: /api/explore/correlation, built by
// locusview/explore/correlation.py): beta of dataset A against beta of dataset
// B over shared variants, with Pearson r. The data come as one array per field
// (see build()). A link from the LocusCompare plot names the two datasets (and
// their phenotypes) to compare.
const DEFAULTS = {
  a: { kind: "qtl", dataset: "GTEx_v10", type: "eQTL", context: "Whole_Blood" },
  b: { kind: "qtl", dataset: "GTEx_v10", type: "eQTL", context: "Lung" },
};
Explore.linkedDefaults().then((linked) =>
  Explore.setup({
    endpoint: "/api/explore/correlation",
    downloadName: (d) =>
      d
        ? `correlation_${d.a.label}_vs_${d.b.label}_` +
          `${
            d.window.gene
              ? d.window.gene.symbol
              : `chr${d.window.chrom}_${d.window.start}_${d.window.end}`
          }`
        : "correlation",
    defaults: linked || DEFAULTS,
    extraParams: () => ({
      p_threshold: document.getElementById("ex-threshold").value,
    }),
    draw(data, el) {
      const P = data.points,
        s = data.stats,
        n = P.position.length;
      const traces = [
        {
          type: n > 4000 ? "scattergl" : "scatter",
          mode: "markers",
          x: P.beta_a,
          y: P.beta_b,
          showlegend: false,
          marker: {
            color: "#015a84",
            size: 9,
            opacity: 0.7,
            line: Explore.POINT_OUTLINE,
          },
          text: P.position.map(
            (_, i) =>
              `${Explore.pointName(P.name[i])}<br>` +
              `beta A=${P.beta_a[i]} (p=${Explore.pText(P.log_p_a[i])})` +
              `<br>beta B=${P.beta_b[i]} ` +
              `(p=${Explore.pText(P.log_p_b[i])})${
                P.flipped_b[i] ? "<br>B's alleles were swapped to match A" : ""
              }`,
          ),
          hovertemplate: "%{text}<extra></extra>",
        },
      ];
      if (s.slope != null) {
        let lo = Infinity,
          hi = -Infinity;
        for (const x of P.beta_a) {
          if (x < lo) lo = x;
          if (x > hi) hi = x;
        }
        traces.push({
          type: "scatter",
          mode: "lines",
          x: [lo, hi],
          y: [s.intercept + s.slope * lo, s.intercept + s.slope * hi],
          line: { color: "#f97316", width: 2 },
          hoverinfo: "skip",
          showlegend: false,
        });
      }
      const axis = {
        gridcolor: "#f1f5f9",
        zeroline: true,
        zerolinecolor: "#cbd5e1",
        title: { font: { size: 11 } },
      };
      const stat =
        s.rho == null
          ? "Too few variants for a correlation."
          : `Spearman ρ = ${s.rho.toFixed(3)}${
              s.ci_low != null
                ? ` (95% ` +
                  `CI ${s.ci_low.toFixed(3)} to ${s.ci_high.toFixed(3)})`
                : ""
            }, n = ${Explore.fmt(data.n)}`;
      // A plot area a little wider than tall (ASPECT); the figure is no
      // wider than that and centred in the frame (.ex-center), narrower
      // when the frame is (recomputed when the window is resized).
      const MARGIN = { t: 40, r: 20, b: 95, l: 110 },
        HEIGHT = 600,
        ASPECT = 1.35;
      const figureWidth = () =>
        Math.min(
          Math.round(ASPECT * (HEIGHT - MARGIN.t - MARGIN.b)) +
            MARGIN.l +
            MARGIN.r,
          el.clientWidth,
        );
      el.classList.add("ex-center");
      Plotly.newPlot(
        el,
        traces,
        {
          width: figureWidth(),
          height: HEIGHT,
          margin: MARGIN,
          hovermode: "closest",
          font: { family: Explore.PLOT_FONT, color: "#334155", size: 11 },
          plot_bgcolor: "#fff",
          paper_bgcolor: "#fff",
          xaxis: {
            ...axis,
            title: { text: Explore.axisTitle(data.a, "beta") },
          },
          yaxis: {
            ...axis,
            title: { text: Explore.axisTitle(data.b, "beta") },
          },
          annotations: [
            {
              xref: "x domain",
              yref: "paper",
              x: 0,
              y: 1.06,
              xanchor: "left",
              showarrow: false,
              text: stat,
              font: { size: 13 },
            },
          ],
        },
        { displayModeBar: false },
      );
      if (!el.dataset.fitResize) {
        // once per page: fit the figure to the frame on resize
        el.dataset.fitResize = "1";
        window.addEventListener("resize", () => {
          if (el.data) Plotly.relayout(el, { width: figureWidth() });
        });
      }
      document.getElementById("ex-legend").innerHTML = "";
      document.getElementById("ex-note").textContent =
        "Both betas refer to dataset A's alt allele; where B lists the " +
        "alleles the other way round, its beta was negated. " +
        (data.p_threshold
          ? `Only variants with p < ${data.p_threshold} in at least one ` +
            `dataset are shown.`
          : "All shared variants are shown.");
    },
  }),
);
