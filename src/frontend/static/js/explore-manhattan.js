// Manhattan plot (data: /api/explore/manhattan, built by
// locusview/explore/manhattan.py): one GWAS's -log10(P) along the genome. Every
// variant with p < 5e-8 is drawn; less significant ones as a random share per
// p-value band (see TIERS there). Every point is a real variant.
(() => {
  const COLORS = ["#015a84", "#7fb3cc"]; // alternate chromosomes
  const pick = Explore.picker(document.querySelector('[data-side="a"]'), {
    kind: "gwas",
  });
  const box = document.getElementById("ex-pthreshold");
  // The user's threshold, "" for the default (5e-8, no line), or null when it
  // is not a p-value.
  const userThreshold = () => {
    const t = box.value.trim();
    if (!t) return "";
    const v = Number(t);
    return v > 0 && v < 1 ? v : null;
  };
  Explore.setup({
    endpoint: "/api/explore/manhattan",
    downloadName: (d) => (d ? `manhattan_${d.gwas.label}` : "manhattan"),
    downloadFormat: "png",
    ready: pick.ready,
    collect: () => {
      if (!pick.key()) return { error: "Choose a GWAS." };
      const t = userThreshold();
      if (t === null)
        return {
          error:
            "The threshold must be a p-value between 0 and 1, for example " +
            "5e-8.",
        };
      return t === ""
        ? { gwas: pick.key() }
        : { gwas: pick.key(), threshold: t };
    },
    onData: () => {},
    isEmpty: (data) => !data.points.position.length,
    describe: () => "",
    draw(data, el) {
      const P = data.points;
      const genome = (data.offsets.at(-1) + data.lengths.at(-1)) / 1e6;
      const x = (c, p) => (data.offsets[c] + p) / 1e6;
      const traces = [];
      for (const parity of [0, 1]) {
        const idx = [];
        for (let i = 0; i < P.chrom.length; i++)
          if (P.chrom[i] % 2 === parity) idx.push(i);
        if (!idx.length) continue;
        traces.push({
          type: "scattergl",
          mode: "markers",
          showlegend: false,
          x: idx.map((i) => x(P.chrom[i], P.position[i])),
          y: idx.map((i) => P.log_p[i]),
          marker: { color: COLORS[parity], size: 4 },
          text: idx.map(
            (i) =>
              `chr${data.chroms[P.chrom[i]]}:` +
              `${Explore.fmt(P.position[i])}<br>p=${Explore.pText(P.log_p[i])}`,
          ),
          hovertemplate: "%{text}<extra></extra>",
        });
      }
      const mid = data.chroms.map(
        (_, i) => (data.offsets[i] + data.lengths[i] / 2) / 1e6,
      );
      let ymax = 0;
      for (const v of P.log_p) if (v > ymax) ymax = v;
      Plotly.newPlot(
        el,
        traces,
        {
          height: 500,
          margin: { t: 50, r: 20, b: 50, l: 80 },
          hovermode: "closest",
          font: { family: Explore.PLOT_FONT, color: "#334155", size: 11 },
          plot_bgcolor: "#fff",
          paper_bgcolor: "#fff",
          xaxis: {
            tickvals: mid,
            ticktext: data.chroms,
            showgrid: false,
            zeroline: false,
            range: [0, genome],
            title: { text: "Chromosome", font: { size: 11 } },
          },
          yaxis: {
            showgrid: false,
            zeroline: false,
            range: [0, ymax * 1.05],
            title: {
              text: [data.gwas.label, "GWAS", "−log10(P)"].join("<br>"),
              font: { size: 11 },
            },
          },
          // A red line at the threshold the user set (none for the default).
          shapes: userThreshold()
            ? [
                {
                  type: "line",
                  xref: "paper",
                  x0: 0,
                  x1: 1,
                  y0: -Math.log10(data.threshold),
                  y1: -Math.log10(data.threshold),
                  line: { color: "#dc2626", width: 1.2 },
                },
              ]
            : [],
        },
        { responsive: true, displayModeBar: false },
      );
      document.getElementById("ex-legend").innerHTML = "";
      // Variants whose p was reported as 0 have no place on a -log10 axis: left
      // out, and said so.
      document.getElementById("ex-note").textContent = data.n_zero_p
        ? `${Explore.fmt(data.n_zero_p)} variants with a p-value reported ` +
          `as 0 are not drawn.`
        : "";
    },
  });
})();
