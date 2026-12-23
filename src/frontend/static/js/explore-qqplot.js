// QQ plot (data: /api/explore/qqplot, built by locusview/explore/qqplot.py):
// observed against expected -log10(P) of every variant of one GWAS. Drawn as a
// static image (no zoom or hover).
(() => {
  const pick = Explore.picker(document.querySelector('[data-side="a"]'), {
    kind: "gwas",
  });
  Explore.setup({
    endpoint: "/api/explore/qqplot",
    ready: pick.ready,
    collect: () =>
      pick.key() ? { gwas: pick.key() } : { error: "Choose a GWAS." },
    onData: () => {},
    isEmpty: (data) => !data.n,
    describe: () => "",
    downloadName: (d) => (d ? `qqplot_${d.gwas.label}` : "qqplot"),
    downloadFormat: "png",
    draw(data, el) {
      const top = Math.max(data.max_expected, ...data.observed.slice(0, 1));
      el.classList.add("ex-center"); // a fixed-width figure, centred
      Plotly.newPlot(
        el,
        [
          {
            type: "scatter",
            mode: "lines",
            x: [0, data.max_expected],
            y: [0, data.max_expected],
            line: { color: "#94a3b8", width: 1.5 },
            hoverinfo: "skip",
            showlegend: false,
          },
          {
            type: "scatter",
            mode: "markers",
            x: data.expected,
            y: data.observed,
            showlegend: false,
            marker: { color: "#015a84", size: 5, opacity: 0.85 },
          },
        ],
        {
          width: 620,
          height: 600,
          margin: { t: 40, r: 30, b: 60, l: 90 },
          font: { family: Explore.PLOT_FONT, color: "#334155", size: 11 },
          plot_bgcolor: "#fff",
          paper_bgcolor: "#fff",
          xaxis: {
            range: [0, data.max_expected * 1.03],
            gridcolor: "#f1f5f9",
            zeroline: false,
            title: { text: "Expected −log10(P)", font: { size: 11 } },
          },
          yaxis: {
            range: [0, top * 1.05],
            gridcolor: "#f1f5f9",
            zeroline: false,
            title: {
              text: [data.gwas.label, "GWAS", "Observed −log10(P)"].join(
                "<br>",
              ),
              font: { size: 11 },
            },
          },
        },
        { staticPlot: true },
      );
      document.getElementById("ex-legend").innerHTML = "";
      document.getElementById("ex-note").textContent = "";
    },
  });
})();
