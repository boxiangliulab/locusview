// Gene expression (data: /api/explore/expression, built by
// locusview/explore/expression.py): the gene's median TPM per context, one
// panel per dataset, contexts without a value left out. The "Choose contexts"
// box limits the panels to the contexts of interest.
(() => {
  const $ = (id) => document.getElementById(id);
  const COLORS = [
    "#015a84",
    "#7c3aed",
    "#0f766e",
    "#b45309",
    "#be185d",
    "#4d7c0f",
  ];
  let last = null;
  const hidden = new Set(); // "dataset|label" keys the user unticked

  function drawPanels() {
    const el = $("ex-plot");
    el.querySelectorAll(".js-plotly-plot").forEach((d) => Plotly.purge(d));
    el.innerHTML = "";
    const log = $("ex-log").checked;
    last.groups.forEach((g, gi) => {
      const shown = g.contexts.filter(
        (c) => !hidden.has(`${g.dataset}|${c.label}`),
      );
      if (!shown.length) return;
      const panel = document.createElement("div");
      panel.className = "ex-panel";
      panel.innerHTML =
        `<h3>${g.dataset} <span class="muted">` +
        `(${shown.length} of ${g.contexts.length} contexts)</span></h3><div>` +
        `</div>`;
      el.appendChild(panel);
      const div = panel.querySelector("div");
      PlotDownload.attach(div, `expression_${last.gene.symbol}_${g.dataset}`);
      Plotly.newPlot(
        div,
        [
          {
            type: "bar",
            x: shown.map((c) => c.label),
            y: shown.map((c) => c.value),
            marker: { color: COLORS[gi % COLORS.length] },
            hovertemplate: "%{x}<br>median %{y} TPM<extra></extra>",
          },
        ],
        {
          height: 360,
          width: Math.max(el.clientWidth - 20, 26 * shown.length + 160),
          margin: { t: 10, r: 20, b: 160, l: 70 },
          bargap: 0.25,
          font: { family: Explore.PLOT_FONT, color: "#334155", size: 11 },
          plot_bgcolor: "#fff",
          paper_bgcolor: "#fff",
          xaxis: { tickangle: -60, automargin: true },
          yaxis: {
            type: log ? "log" : "linear",
            gridcolor: "#f1f5f9",
            title: { text: "Median TPM", font: { size: 11 } },
          },
        },
        { responsive: false, displayModeBar: false },
      );
    });
    if (!el.children.length)
      el.innerHTML = "<p class='muted'>No context is chosen.</p>";
  }

  function buildFilter() {
    $("ex-filter").innerHTML = last.groups
      .map(
        (g) =>
          `<div class="ex-filter-group"><div class="ex-filter-head">` +
          `<strong>${g.dataset}</strong>
      <button type="button" class="rec-btn" data-all="${g.dataset}">` +
          `All</button><button type="button" class="rec-btn" ` +
          `data-none="${g.dataset}">None</button></div>
      <div class="ex-filter-list">${g.contexts
        .map(
          (c) =>
            `<label>` +
            `<input type="checkbox" data-key="${g.dataset}|${c.label}" ` +
            `${hidden.has(`${g.dataset}|${c.label}`) ? "" : "checked"}>` +
            ` ${c.label}</label>`,
        )
        .join("")}</div></div>`,
      )
      .join("");
  }

  $("ex-filter").addEventListener("change", (ev) => {
    const key = ev.target.dataset.key;
    if (!key) return;
    if (ev.target.checked) hidden.delete(key);
    else hidden.add(key);
    drawPanels();
  });
  $("ex-filter").addEventListener("click", (ev) => {
    const all = ev.target.dataset.all,
      none = ev.target.dataset.none;
    const name = all || none;
    if (!name) return;
    last.groups
      .find((g) => g.dataset === name)
      .contexts.forEach((c) => {
        const key = `${name}|${c.label}`;
        if (all) hidden.delete(key);
        else hidden.add(key);
      });
    buildFilter();
    drawPanels();
  });
  $("ex-log").addEventListener("change", () => {
    if (last) drawPanels();
  });

  Explore.setup({
    endpoint: "/api/explore/expression",
    collect: () => ({}),
    onData: (data) => {
      if (!last || last.gene.ensembl_id !== data.gene.ensembl_id)
        hidden.clear();
    },
    isEmpty: (data) => !data.groups.length,
    describe(data) {
      const nContexts = data.groups.reduce((n, g) => n + g.contexts.length, 0);
      return (
        `${data.gene.symbol} (${data.gene.ensembl_id}): median expression in ` +
        `${Explore.fmt(nContexts)} contexts from ${data.groups.length} ` +
        "dataset(s). Contexts without a value are not shown."
      );
    },
    draw(data) {
      last = data;
      buildFilter();
      drawPanels();
      $("ex-legend").innerHTML = "";
      $("ex-note").textContent =
        "Medians across each context's samples, as recorded by the dataset " +
        "(GTEx's median TPM matrix, eQTL Catalogue's median_tpm). No " +
        "per-sample distribution is stored, so there are no violins.";
    },
  });
})();
