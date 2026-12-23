// Data Browser page: sidebar dataset dropdowns + Run Query orchestration. Run
// Query fetches /api/locus/multi-track once; GWAS panels render immediately,
// QTL results render as a checkbox table (see multi-track-plot.js) that the
// user drives to plot phenotype- specific locuszoom panels. Click-to-pin on a
// QTL panel point opens that variant's comparison table on the "Search data"
// tab (/search-data, routers/comparison.py).
(() => {
  const $ = (id) => document.getElementById(id);

  const locusToggle = $("db-locus-toggle");
  const runBtn = $("db-run");
  const sidebarEl = $("db-sidebar");
  const resultsPanelEl = $("db-results-panel");
  const showResultsBtn = $("db-show-results");

  const emptyEl = $("db-empty");
  const plotArea = $("db-plot-area");
  const plotTitle = $("db-plot-title");
  const plotSub = $("db-plot-sub");
  const geneLinks = $("db-gene-links");
  const tracksEl = $("db-tracks");
  const qtlTableEl = $("db-qtl-table-area");
  const qtlPanelsEl = $("db-qtl-panels");
  const qtlLdLegendEl = $("db-qtl-ld-legend");
  const qtlLdPopulationEl = $("db-qtl-ld-population");
  const queryLegendEl = $("db-query-legend");
  const populationSel = $("db-population");
  const errorEl = $("db-error");
  const zoomEl = $("db-zoom");
  let linkedPhenotype = new URLSearchParams(window.location.search).get(
    "phenotype",
  );

  let locusMode =
    document.querySelector("#db-locus-toggle .active")?.dataset.locusMode ||
    "gene";
  // Set on every successful query so the population-change handler can
  // re-render GWAS panels (which auto-plot, unlike QTL's checkbox-driven ones)
  // without re-fetching /api/locus/multi-track.
  let lastData = null;
  let lastDatasets = [];
  // Zoom state (see zoomTo): the query's request parameters, the window whose
  // data is loaded, the window shown, the point zoom centers on, and the
  // checked QTL phenotype rows.
  let lastParams = null;
  let loadedRegion = null;
  let shownRegion = null;
  let zoomCenter = 0;
  let checkedRows = [];
  const DEFAULT_HALF_WINDOW = 1_000_000; // 2 Mb, as the API's default window
  const MIN_SPAN = 10_000;
  const MAX_SPAN = 10_000_000; // the API's cap

  const SUPPORTED_CHROMS = new Set(
    [...Array(22)].map((_, i) => String(i + 1)).concat("X"),
  );
  const MAX_REGION_SPAN = 10_000_000;
  const MAX_DATASETS = 12;

  // Click-to-pin handler for a QTL panel point (see multi-track-plot.js) —
  // opens that position's per-context table on the Search data tab
  // (routers/search_data.py), limited to this query's datasets, in a separate
  // browser tab (reused across clicks) so this page's results stay put.
  const onPointClick = (chrom, position) => {
    const params = new URLSearchParams({
      chrom,
      position,
      datasets: lastDatasets.join(","),
    });
    window.open("/search-data?" + params.toString(), "locusview-search-data");
  };

  // Toggle which button in a button-group (here, the Gene/Region/Variant locus
  // tabs) has the "active" class.
  function setActive(group, attr, value) {
    group.querySelectorAll(".db-toggle-btn").forEach((btn) => {
      btn.classList.toggle("active", btn.dataset[attr] === value);
    });
  }

  // Show only the locus-input box (gene/region/variant) matching the current
  // tab.
  function applyLocusModeVisibility() {
    $("db-locus-gene").hidden = locusMode !== "gene";
    $("db-locus-region").hidden = locusMode !== "region";
    $("db-locus-variant").hidden = locusMode !== "variant";
  }

  locusToggle.addEventListener("click", (ev) => {
    const btn = ev.target.closest(".db-toggle-btn");
    if (!btn) return;
    locusMode = btn.dataset.locusMode;
    setActive(locusToggle, "locusMode", locusMode);
    applyLocusModeVisibility();
  });

  // Read the sidebar picker's currently-checked qtl:<id>/gwas:<id> keys.
  function selectedDatasets() {
    return BrowserPicker.selectedDatasets();
  }

  // ── locus-input parsing (mirrors locusview.search's regexes, client-side) ──

  // Uppercase a chromosome label and reject anything outside the backend's
  // 1-22/X contract.
  function normChrom(c) {
    const chrom = c.toUpperCase();
    return SUPPORTED_CHROMS.has(chrom) ? chrom : null;
  }

  // Parse "chr17:7660000-7690000" (or without the "chr" prefix) into {chrom,
  // start, end}.
  function parseRegion(text) {
    const m = /^(?:chr)?([0-9]{1,2}|MT|[XYM]):([0-9]+)-([0-9]+)$/i.exec(
      text.trim(),
    );
    if (!m) return null;
    const chrom = normChrom(m[1]);
    const start = parseInt(m[2], 10),
      end = parseInt(m[3], 10);
    if (!chrom || end < start || end - start > MAX_REGION_SPAN) return null;
    return { chrom, start, end };
  }

  // Parse an rsID ("rs12345") or a "chr17:7670000" position into {rsid} or
  // {chrom, position}.
  function parseVariant(text) {
    const raw = text.trim();
    const rs = /^rs(\d+)$/i.exec(raw);
    if (rs) return { rsid: parseInt(rs[1], 10) };
    const m = /^(?:chr)?([0-9]{1,2}|MT|[XYM]):([0-9]+)$/i.exec(raw);
    if (m) {
      const chrom = normChrom(m[1]);
      if (chrom) return { chrom, position: parseInt(m[2], 10) };
    }
    return null;
  }

  // The left column shows either the picker sidebar or, after a query, the QTL
  // results table in its place; "Back to select context" / "View QTL results"
  // switch between them. Scroll the panel back to the top so the back button is
  // visible on arrival.
  function showResultsPanel(show) {
    sidebarEl.hidden = show;
    resultsPanelEl.hidden = !show;
    (show ? resultsPanelEl : sidebarEl).scrollTop = 0;
  }
  $("db-back").addEventListener("click", () => showResultsPanel(false));
  showResultsBtn.addEventListener("click", () => showResultsPanel(true));

  // Show the sidebar's error message and hide the plot/comparison areas.
  function showError(msg) {
    showResultsBtn.hidden = true;
    showResultsPanel(false);
    errorEl.textContent = msg;
    errorEl.hidden = false;
    emptyEl.hidden = true;
    plotArea.hidden = true;
  }

  // Read the active locus tab's input box and validate it into
  // /api/locus/multi-track's params, or an {error} to show instead.
  function locusParams() {
    if (locusMode === "gene") {
      const gene = $("db-gene").value.trim();
      if (!gene)
        return { error: "Enter an Ensembl gene id, e.g. ENSG00000141510." };
      return { locus_mode: "gene", gene, label: gene };
    }
    if (locusMode === "region") {
      const parsed = parseRegion($("db-region").value);
      if (!parsed)
        return {
          error:
            "Region must use chromosome 1-22 or X, have start <= end, and " +
            "span at most 10 Mb.",
        };
      return {
        locus_mode: "region",
        ...parsed,
        label: `chr${parsed.chrom}:${parsed.start}-${parsed.end}`,
      };
    }
    const parsed = parseVariant($("db-variant").value);
    if (!parsed)
      return {
        error:
          "Variant must be an rsID (rs...) or a chromosome 1-22/X " +
          "coordinate such as chr17:7670000.",
      };
    return {
      locus_mode: "variant",
      ...parsed,
      label:
        parsed.rsid !== undefined
          ? `rs${parsed.rsid}`
          : `chr${parsed.chrom}:${parsed.position}`,
    };
  }

  // Run Query: fetch /api/locus/multi-track for the current locus + selected
  // datasets, then render GWAS panels immediately and the QTL phenotype
  // checkbox table.
  async function runLocusView() {
    // A click landing before the picker's default row finishes its async
    // population would otherwise read an empty selection — see
    // browser-picker.js's docstring.
    await BrowserPicker.ready;
    const p = locusParams();
    if (p.error) return showError(p.error);
    const datasets = [...new Set(selectedDatasets())];
    if (!datasets.length)
      return showError("Check at least one QTL or GWAS dataset.");
    if (datasets.length > MAX_DATASETS)
      return showError(`Select at most ${MAX_DATASETS} datasets.`);

    const params = new URLSearchParams({
      locus_mode: p.locus_mode,
      datasets: datasets.join(","),
    });
    if (p.gene) params.set("gene", p.gene);
    if (p.chrom) params.set("chrom", p.chrom);
    if (p.start !== undefined) params.set("start", p.start);
    if (p.end !== undefined) params.set("end", p.end);
    if (p.rsid !== undefined) params.set("rsid", p.rsid);
    if (p.position !== undefined) params.set("position", p.position);

    errorEl.hidden = true;
    emptyEl.hidden = true;
    plotArea.hidden = false;
    plotTitle.textContent = p.label;
    plotSub.textContent = "";
    geneLinks.hidden = true;
    geneLinks.replaceChildren();
    tracksEl.innerHTML = MultiTrackPlot.loadingMarkup("Loading data…");
    qtlTableEl.innerHTML = "";
    showResultsBtn.hidden = true;
    qtlPanelsEl.innerHTML = "";
    qtlLdLegendEl.hidden = true;
    queryLegendEl.hidden = true;
    try {
      const resp = await fetch("/api/locus/multi-track?" + params.toString());
      if (!resp.ok)
        throw new Error((await resp.json()).error || "request failed");
      const data = await resp.json();
      lastParams = params;
      loadedRegion = data.region;
      shownRegion = data.region;
      zoomCenter = centerOf(data, p.locus_mode);
      MultiTrackPlot.setView(null);
      describeShown(data);
      if (data.gene?.ensembl_id) {
        // External databases use the stable ENSG id without its
        // annotation-version suffix.
        const ensemblId = data.gene.ensembl_id.split(".", 1)[0];
        const ensemblUrl =
          "https://www.ensembl.org/id/" + encodeURIComponent(ensemblId);
        const titleLink = document.createElement("a");
        titleLink.href = ensemblUrl;
        titleLink.target = "_blank";
        titleLink.rel = "noopener noreferrer";
        titleLink.textContent = data.gene.symbol;
        titleLink.title = `View ${ensemblId} in Ensembl`;
        plotTitle.replaceChildren(titleLink);

        const links = [
          ["Ensembl", ensemblUrl],
          [
            "Open Targets",
            `https://platform.opentargets.org/target/` +
              `${encodeURIComponent(ensemblId)}`,
          ],
        ];
        links.forEach(([label, href]) => {
          const link = document.createElement("a");
          link.href = href;
          link.target = "_blank";
          link.rel = "noopener noreferrer";
          link.textContent = `${label} ↗`;
          geneLinks.appendChild(link);
        });
        geneLinks.hidden = false;
      }
      lastData = data;
      lastDatasets = datasets;
      queryLegendEl.hidden = !data.query_variant;
      if (qtlLdPopulationEl)
        qtlLdPopulationEl.textContent = populationSel.value;

      // GWAS plots immediately (LD-colored live via its own lead — see
      // multi-track-plot.js's render()). QTL results only show as a checkbox
      // table (a window can legitimately match many different phenotypes at
      // once — see routers/locus.py's _group_by_phenotype); checking a row
      // plots that phenotype's own locuszoom panel below the table, and the
      // user can freely change their selection afterward.
      renderGwas();
      // Search data links identify one exact context by qtl:<id>. Add its
      // phenotype if the browser's top-50 summary omitted it, then select that
      // row to fetch and draw its plot.
      const linkedKey =
        linkedPhenotype &&
        datasets.length === 1 &&
        datasets[0].startsWith("qtl:")
          ? datasets[0]
          : null;
      const linkedTrack =
        linkedKey &&
        data.tracks.find((t) => t.key === linkedKey && t.kind === "qtl");
      if (
        p.locus_mode !== "region" &&
        linkedTrack &&
        Array.isArray(linkedTrack.phenotypes) &&
        !linkedTrack.phenotypes.some((p) => p.phenotype_id === linkedPhenotype)
      ) {
        linkedTrack.phenotypes.push({
          phenotype_id: linkedPhenotype,
          lead_pvalue: null,
        });
      }
      MultiTrackPlot.renderQtlTable(
        qtlTableEl,
        data.tracks,
        (selected) => {
          checkedRows = selected;
          MultiTrackPlot.renderQtlPanels(
            qtlPanelsEl,
            loadedRegion,
            selected,
            onPointClick,
            qtlLdLegendEl,
            populationSel.value,
            data.query_variant,
            p.locus_mode,
            loadedRegion !== data.region,
          );
        },
        linkedTrack ? { key: linkedKey, phenotype: linkedPhenotype } : null,
      );
      // Only swap the sidebar for the table when QTL datasets were queried
      // (GWAS-only queries have no table to show).
      const hasQtl = data.tracks.some((t) => t.kind === "qtl");
      showResultsBtn.hidden = !hasQtl;
      if (hasQtl) showResultsPanel(true);
      linkedPhenotype = null;
    } catch (e) {
      showError(
        `The locus request failed: ${e.message || "please try again."}`,
      );
    }
  }

  // (Re-)render the GWAS panels from the last fetched data — used both right
  // after Run Query and when the LD population selector changes (GWAS
  // auto-plots, unlike QTL's checkbox-gated panels).
  function renderGwas() {
    if (!lastData) return;
    const gwasTracks = lastData.tracks.filter((t) => t.kind === "gwas");
    if (!gwasTracks.length) {
      tracksEl.innerHTML = "";
      return;
    }
    MultiTrackPlot.render(
      tracksEl,
      { ...lastData, tracks: gwasTracks },
      onPointClick,
      qtlLdLegendEl,
      populationSel.value,
    );
  }

  // Changing population re-renders whatever's currently on screen: GWAS panels
  // re-render in place (they auto-plot, no checkbox gating), and re-dispatching
  // a checked QTL row's checkbox reuses renderQtlTable's own "change" listener
  // (which recomputes the full checked set, not just the one dispatched) rather
  // than duplicating that logic here.
  populationSel.addEventListener("change", () => {
    if (qtlLdPopulationEl) qtlLdPopulationEl.textContent = populationSel.value;
    renderGwas();
    const checked = qtlTableEl.querySelector(".qtl-pheno-checkbox:checked");
    if (checked) checked.dispatchEvent(new Event("change"));
  });

  // One query at a time: the button shows it is busy until the answer is back.
  // ── Zoom (like the UCSC Genome Browser)
  // ───────────────────────────────────────────────── The point the API centers
  // its window on: the gene start, the region midpoint or the variant.
  function centerOf(data, mode) {
    const r = data.region;
    if (r.start > 0) return Math.round((r.start + r.end) / 2);
    if (mode === "region" && data.query_region)
      return Math.round((data.query_region.start + data.query_region.end) / 2);
    return r.end - DEFAULT_HALF_WINDOW;
  }

  // The window of this half width around zoomCenter, placed as the API places
  // it.
  function windowOf(half) {
    const start = Math.max(0, zoomCenter - half);
    const end = lastData.query_region ? start + 2 * half : zoomCenter + half;
    return { chrom: loadedRegion.chrom, start, end };
  }

  function describeShown(data = lastData) {
    const r = shownRegion;
    const mb = ((r.end - r.start) / 1e6).toLocaleString(undefined, {
      maximumFractionDigits: 3,
    });
    const shown =
      `chr${r.chrom}:${r.start.toLocaleString()}–` +
      `${r.end.toLocaleString()} (${mb} Mb)`;
    const q = data.query_region;
    plotSub.textContent = q
      ? `Query: chr${q.chrom}:${q.start.toLocaleString()}–` +
        `${q.end.toLocaleString()}. The plots show ${shown}.`
      : `The plots show ${shown}.`;
    const span = r.end - r.start;
    zoomEl.hidden = false;
    zoomEl.querySelectorAll("button").forEach((b) => {
      const f = b.dataset.zoom;
      b.disabled =
        f === "reset"
          ? span === 2 * DEFAULT_HALF_WINDOW
          : Number(f) < 1
            ? span <= MIN_SPAN
            : span >= MAX_SPAN;
    });
  }

  // Zoom in within the loaded data by moving every panel's axis; zooming out
  // past it fetches the wider window (GWAS panels from /api/locus/multi-track,
  // checked QTL phenotypes per phenotype).
  async function zoomTo(half) {
    if (!lastData) return;
    const span = Math.min(MAX_SPAN, Math.max(MIN_SPAN, 2 * Math.round(half)));
    const next = windowOf(span / 2);
    const previous = shownRegion;
    shownRegion = next;
    if (next.start >= loadedRegion.start && next.end <= loadedRegion.end) {
      MultiTrackPlot.setView(next, [tracksEl, qtlPanelsEl]);
      describeShown();
      return;
    }
    zoomEl.querySelectorAll("button").forEach((b) => {
      b.disabled = true;
    });
    try {
      const gwasKeys = lastDatasets.filter((k) => k.startsWith("gwas:"));
      let region = next;
      let gwasTracks = [];
      if (gwasKeys.length) {
        tracksEl.innerHTML = MultiTrackPlot.loadingMarkup(
          "Loading the wider window…",
        );
        const params = new URLSearchParams(lastParams);
        params.set("datasets", gwasKeys.join(","));
        params.set("half_window", String(span / 2));
        const resp = await fetch("/api/locus/multi-track?" + params.toString());
        if (!resp.ok)
          throw new Error((await resp.json()).error || "request failed");
        const data = await resp.json();
        region = data.region;
        gwasTracks = data.tracks;
      }
      loadedRegion = region;
      shownRegion = region;
      lastData = {
        ...lastData,
        region,
        tracks: [
          ...lastData.tracks.filter((t) => t.kind !== "gwas"),
          ...gwasTracks,
        ],
      };
      MultiTrackPlot.setView(region);
      describeShown();
      renderGwas();
      const checked = qtlTableEl.querySelector(".qtl-pheno-checkbox:checked");
      if (checked && checkedRows.length)
        checked.dispatchEvent(new Event("change"));
    } catch (e) {
      shownRegion = previous;
      MultiTrackPlot.setView(previous);
      renderGwas();
      describeShown();
      plotSub.textContent +=
        ` The wider window could not be loaded ` +
        `(${e.message || "please try again"}).`;
    }
  }

  zoomEl.addEventListener("click", (ev) => {
    const f = ev.target.closest("button")?.dataset.zoom;
    if (!f || !shownRegion) return;
    zoomTo(
      f === "reset"
        ? DEFAULT_HALF_WINDOW
        : ((shownRegion.end - shownRegion.start) * Number(f)) / 2,
    );
  });

  runBtn.addEventListener("click", async () => {
    if (runBtn.disabled) return;
    const label = runBtn.textContent;
    runBtn.disabled = true;
    runBtn.textContent = "Loading…";
    try {
      await runLocusView();
    } finally {
      runBtn.disabled = false;
      runBtn.textContent = label;
    }
  });

  applyLocusModeVisibility();
  if (linkedPhenotype) runLocusView();
})();
