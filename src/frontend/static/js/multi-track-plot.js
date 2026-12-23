// Data Browser: stacked Plotly panels. Region/variant QTL phenotype plots
// extend around the search center, while GWAS and gene-mode panels retain their
// original genomic window.
//
// GWAS panels render via render(), which is async: it fetches LD for each
// track's "pivot" — bestByPvalue(variants, true), the best (lowest-p) point
// that actually HAS an rsID, which isn't always the track's single most
// significant point (that true top hit may itself lack an rsID — common, since
// only a fraction of positions resolve one; falling back to the next-best
// rsID-bearing point means the panel still gets LD-colored instead of silently
// getting none) — before drawing, so GWAS points are LD-colored whenever ANY
// variant nearby has an rsID (GwasAssociation is enriched via
// connectpostgres.py's gwas_associations_in_region — see its docstring for the
// join/perf notes). Points without an rsID remain visible in gray.
//
// QTL results DON'T auto-plot — a genomic window can legitimately match many
// different phenotypes at once (see routers/locus.py's _group_by_phenotype), so
// instead of one blob of every matched variant, renderQtlTable() shows a
// checkbox row per matched phenotype; checking one calls renderQtlPanels(),
// which loads that phenotype's variants on demand for region/variant searches
// (and filters already-fetched variants in gene mode), then plots them as their
// own panel, LD-fetched around the same kind of rsID-bearing pivot point as
// GWAS. It fetches /api/ld (same endpoint the single-track regional plot's
// click-to-recolor uses) and LD-colors every point that also has an rsID,
// mirroring regional-plot.js's r2color scheme exactly — a point whose rsID has
// no r² on record with the pivot still shows, in the "< 0.2 / not in panel"
// color (the 1000G table only stores pairs >= 0.2, see ld_r2's docstring).
// Points without an rsID remain visible in gray. The user can freely
// check/uncheck rows and the panels update to match. gwasUsedLd/qtlUsedLd track
// each source's own last render so the shared LD legend (#db-qtl-ld-legend)
// stays visible if *either* is currently showing LD colors.
//
// Every panel reserves a legend column on its right (so genomic axes stay
// aligned across panels). For a fine-mapped QTL phenotype it lists the credible
// sets, each marked in the plot by a dashed line at its highest-PIP variant —
// and otherwise says why there are none. The points themselves look the same
// either way, until a set is clicked in the legend: then that set alone is
// colored by LD with its highest-PIP variant and sized by PIP, and everything
// else turns gray (see focusCredibleSet). Clicking it again restores the panel.
// Credible sets come from /api/locus/qtl-finemapping, requested in parallel
// with the variants.
//
// Click-to-pin only works on QTL points (GWAS shards have no gene concept to
// resolve a comparison from — see routers/comparison.py) — clicking one calls
// back with {chrom, position} so the caller (browser.js) can fetch the
// variant-comparison partial.
const MultiTrackPlot = (() => {
  const PLOT_FONT = '"Helvetica Neue", Helvetica, Arial, sans-serif';
  // a thin, semi-transparent black ring
  const POINT_OUTLINE = { width: 0.6, color: "rgba(0, 0, 0, 0.3)" };
  // The zoomed window every panel shows ({start, end} in bp), or null for the
  // loaded region.
  let viewRange = null;
  const TRACK_COLOR = { qtl: "#015a84", gwas: "#7c3aed" };
  const LEAD_COLOR = "#f97316";
  // Variant-mode searches mark the searched variant with a pink diamond drawn
  // over the lead/LD colors (see queryVariantMarker()).
  const QUERY_COLOR = "#ec4899";
  // Every locuszoom marker (SNP points, lead diamonds, searched-variant
  // diamond, PIP-sized credible set points) is drawn at 1.58x its base size
  // below, keeping their relative sizes.
  const MARKER_SCALE = 1.58;
  // One line color per credible set, in order (a categorical palette checked
  // for color-vision deficiency). SuSiE reports at most 10 sets; past 8 the
  // colors repeat with finer dashes.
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
  const csLine = (index, color = CS_COLORS[index % CS_COLORS.length]) => ({
    color,
    width: 1.5,
    dash: index < CS_COLORS.length ? "3px,2px" : "1px,2px",
  });
  const INK = "#0f172a";
  // PIP is drawn in steps of 0.2, so that every point matches a marker in the
  // legend: 0 -> 8 px, 1 -> 16 px (the largest legend marker Plotly draws true
  // to size).
  const PIP_STEPS = [0, 0.2, 0.4, 0.6, 0.8, 1];
  const pipSize = (pip) =>
    1.215 * (8 + 8 * (Math.round(Math.max(0, Math.min(1, pip)) * 5) / 5));
  const formatPip = (pip) =>
    pip >= 0.001 ? pip.toFixed(3) : pip.toExponential(1);
  const MUTED_COLOR = "#d5dbe4"; // everything but the focused set
  // the focused set's LD reference, apart from every LD bin
  const CS_LEAD_COLOR = "#a020f0";
  // a focused set with one plotted variant: no LD to show
  const SINGLE_COLOR = "#DB3D11";
  const MAX_LD_LEADS = 4;
  const LEGEND_WIDTH = 150;
  const LD_BINS = [
    [0.2, "#463699"],
    [0.4, "#26BCE1"],
    [0.6, "#6EFE68"],
    [0.8, "#F8C32A"],
    [1.01, "#DB3D11"],
  ];
  const LD_NO_RSID_COLOR = "#AAAAAA";
  const escapeHtml = (value) =>
    String(value).replace(
      /[&<>"']/g,
      (char) =>
        ({
          "&": "&amp;",
          "<": "&lt;",
          ">": "&gt;",
          '"': "&quot;",
          "'": "&#39;",
        })[char],
    );
  let gwasUsedLd = false;
  let qtlUsedLd = false;

  // Show the shared LD legend if either GWAS or QTL is currently displaying LD
  // colors.
  function updateLegend(legendEl) {
    if (legendEl) legendEl.hidden = !(gwasUsedLd || qtlUsedLd);
  }

  // Points without an rsID remain visible in gray because they cannot be looked
  // up in the LD panel.
  function r2Color(r2, isLead, hasRsid = true) {
    if (isLead) return LEAD_COLOR;
    if (!hasRsid) return LD_NO_RSID_COLOR;
    if (r2 === null || r2 === undefined) return LD_BINS[0][1];
    for (const [upper, color] of LD_BINS) {
      if (r2 < upper) return color;
    }
    return LD_BINS[LD_BINS.length - 1][1];
  }
  const r2Label = (r2) =>
    r2 === null || r2 === undefined ? "< 0.2" : r2.toFixed(2);

  // The best (lowest-p) variant in the list, optionally restricted to ones with
  // an rsID. Used to find the true statistical lead (requireRsid: false — the
  // fallback marker when no LD is available at all) and the LD-fetch/coloring
  // pivot (requireRsid: true — see render()'s comment for why this isn't simply
  // "the single most significant point").
  function bestByPvalue(variants, requireRsid) {
    let best = null;
    for (const v of variants) {
      if (requireRsid && (v.rs_id === null || v.rs_id === undefined)) continue;
      if (
        v.pvalue != null &&
        (!best || best.pvalue == null || v.pvalue < best.pvalue)
      )
        best = v;
    }
    return best;
  }

  // Turn a track's key ("qtl:1", "gwas:2:ENSG...") into a DOM-safe element id.
  function panelId(key) {
    return "track-plot-" + key.replace(/[^a-zA-Z0-9_-]/g, "-");
  }

  // scattergl panels each hold their own WebGL context; browsers cap how many a
  // page can have open at once (commonly ~16, sometimes fewer) and silently
  // blank out an existing one past that cap (axes/gridlines are SVG and keep
  // rendering fine — only the WebGL point layer goes empty, which is exactly
  // what a leaked-context panel looks like). Every render()/renderQtlPanels()
  // call below replaces its container's panels wholesale (e.g. each time a
  // phenotype checkbox is toggled) — Plotly.purge() alone is not reliably
  // enough to free a scattergl panel's context (a known Plotly.js limitation:
  // regl, its WebGL layer, doesn't always release the context synchronously),
  // so contexts leaked across repeated toggles until some other panel (often
  // GWAS, created earliest) went blank even though this was already calling
  // Plotly.purge() before every wipe. Force it: after purging, explicitly lose
  // each canvas's WebGL context via the standard WEBGL_lose_context extension,
  // so it's actually released before the DOM node is removed.
  function purgePanels(container) {
    container.querySelectorAll(".track-panel-plot").forEach((el) => {
      const canvases = [...el.querySelectorAll("canvas")];
      try {
        Plotly.purge(el);
      } catch {
        /* not an initialized plot (e.g. still showing "Loading…"): nothing
           to purge */
      }
      for (const canvas of canvases) {
        const gl = canvas.getContext("webgl2") || canvas.getContext("webgl");
        const ext = gl && gl.getExtension("WEBGL_lose_context");
        if (ext) ext.loseContext();
      }
    });
  }

  // The searched variant's plotted point(s) in this panel as an extra
  // pink-diamond trace, or — when this dataset has no association at that
  // position — a pink dotted vertical line at it instead, so the searched
  // position is still visible. An rsID search keeps only the points carrying
  // that rsID when any do (a position can hold several alleles). Returns
  // {traces, shapes}.
  function queryVariantMarker(v, region, queryVariant, customdata) {
    if (!queryVariant) return { traces: [], shapes: [] };
    let hits = v
      .map((d, i) => i)
      .filter((i) => v[i].position === queryVariant.position);
    if (queryVariant.rs_id != null) {
      const sameRsid = hits.filter((i) => v[i].rs_id === queryVariant.rs_id);
      if (sameRsid.length) hits = sameRsid;
    }
    const name =
      queryVariant.rs_id != null
        ? "rs" + queryVariant.rs_id
        : `chr${region.chrom}:${queryVariant.position.toLocaleString()}`;
    if (!hits.length) {
      const x = queryVariant.position / 1e6;
      return {
        traces: [],
        shapes: [
          {
            type: "line",
            yref: "paper",
            x0: x,
            x1: x,
            y0: 0,
            y1: 1,
            line: { color: QUERY_COLOR, width: 1.5, dash: "dot" },
          },
        ],
      };
    }
    return {
      traces: [
        {
          type: "scattergl",
          mode: "markers",
          x: hits.map((i) => v[i].position / 1e6),
          y: hits.map((i) => v[i].log_pvalue),
          customdata: hits.map((i) => customdata[i]),
          marker: {
            color: QUERY_COLOR,
            size: 14 * MARKER_SCALE,
            symbol: "diamond",
            opacity: 1,
            line: { color: "#9d174d", width: 1.5 },
          },
          showlegend: false,
          hovertemplate:
            `<b>Searched variant ${name}</b>` +
            `<br>chr${region.chrom}:%{customdata[0]:,}<br>` +
            `p=%{customdata[1]:.2e}` +
            "<extra></extra>",
        },
      ],
      shapes: [],
    };
  }

  // The variant annotations of a window (/api/locus/annotations: Ensembl 105
  // region and gene, gnomAD v4.1 AF, pLoF), fetched once per window and shared
  // by its panels; {} when unavailable.
  const annotationsByWindow = new Map();
  function windowAnnotations(region) {
    const key = `${region.chrom}:${region.start}-${region.end}`;
    if (!annotationsByWindow.has(key))
      annotationsByWindow.set(
        key,
        fetch(
          `/api/locus/annotations?chrom=${encodeURIComponent(region.chrom)}` +
            `&start=${region.start}&end=${region.end}`,
        )
          .then((r) => (r.ok ? r.json() : null))
          .then((d) => (d && d.variants) || {})
          .catch(() => ({})),
      );
    return annotationsByWindow.get(key);
  }
  // A point's annotation as hover lines: "Intron, in TP53" and "gnomAD AF
  // 0.120"; "" when it has none.
  function annotationLines(note) {
    if (!note) return "";
    const [region, detail, gene, af, lof] = note;
    const where =
      (region || "") +
      (detail ? ` (${detail})` : "") +
      (gene
        ? `${region ? ", " : ""}${gene.startsWith("near ") ? "" : "in "}` + gene
        : "") +
      (lof ? (lof === "HC" ? ", pLoF" : ", pLoF (LC)") : "");
    const freq =
      af == null
        ? "not in gnomAD"
        : `gnomAD AF ${af >= 0.001 || af === 0 ? af : af.toExponential(1)}`;
    return `<br>${escapeHtml(where)}<br>${freq}`;
  }

  // Each variant's credible set(s) as [{index, pip}], or null outside all of
  // them. `finemapping` is the API payload, or null when the lookup failed.
  function credibleSetMembership(variants, finemapping) {
    const byId = new Map();
    (finemapping?.credible_sets || []).forEach((set, index) => {
      for (const [id, pip] of set.members) {
        if (!byId.has(id)) byId.set(id, []);
        byId.get(id).push({ index, pip });
      }
    });
    return variants.map(
      (d) => (d.id !== undefined ? byId.get(d.id) : undefined) || null,
    );
  }

  // What the legend says instead of credible sets; null when there are some.
  function finemappingMessage(finemapping) {
    // GWAS: none in the database
    if (finemapping === undefined) return "No fine-mapping data";
    if (finemapping === null) return "Fine-mapping<br>lookup failed";
    if (!finemapping.available) return "No fine-mapping data";
    return finemapping.credible_sets.length
      ? null
      : "No credible set<br>for this phenotype";
  }

  // Legend-only traces: each credible set's line with its variant count, then
  // the PIP sizes.
  function finemappingLegend(finemapping, membership, variants) {
    const entry = (name, extra) => ({
      type: "scatter",
      x: [null],
      y: [null],
      hoverinfo: "skip",
      showlegend: true,
      name,
      ...extra,
    });
    const groupTitle = (text, hint) => ({
      legendgrouptitle: {
        text: `<b>${text}</b><br><span style="color:#64748b">${hint}</span>`,
        font: { size: 11, color: INK },
      },
    });
    const shown = finemapping.credible_sets.map(() => new Set());
    membership.forEach((sets, i) =>
      (sets || []).forEach(({ index }) => shown[index].add(variants[i].id)),
    );
    const sets = finemapping.credible_sets.map((set, i) => {
      const count =
        shown[i].size === set.size
          ? `${set.size}`
          : `${shown[i].size} of ${set.size}`;
      return entry(`CS${i + 1} (${count})`, {
        mode: "lines",
        line: csLine(i),
        legendgroup: "cs",
        meta: { credibleSet: i },
        ...(i ? {} : groupTitle("Credible sets", "click to focus")),
      });
    });
    const pips = PIP_STEPS.map((pip, i) =>
      entry(`${pip}`, {
        mode: "markers",
        marker: { symbol: "circle", size: pipSize(pip), color: "#94a3b8" },
        legendgroup: "pip",
        ...(i ? {} : groupTitle("PIP", "in the focused set")),
      }),
    );
    return [...sets, ...pips];
  }

  // A dashed background line at each credible set's highest-PIP variant, up to
  // the height of the panel's lead. Each is named "cs<index>".
  function credibleSetLines(finemapping, variants) {
    const lead = variants.find((d) => d.is_lead);
    const top = lead
      ? lead.log_pvalue
      : variants.reduce((max, d) => Math.max(max, d.log_pvalue), 0);
    return (finemapping?.credible_sets || []).flatMap((set, index) => {
      if (set.top_position === null || set.top_position === undefined)
        return [];
      const x = set.top_position / 1e6;
      return [
        {
          type: "line",
          yref: "y",
          x0: x,
          x1: x,
          y0: 0,
          y1: top,
          layer: "below",
          line: csLine(index),
          name: `cs${index}`,
        },
      ];
    });
  }

  // Focus one credible set of a panel (or none: `index` null restores the
  // default look). Every other point and line turns gray; the set's points,
  // redrawn on top in the panel's focus trace, are sized by PIP and colored by
  // LD with the set's highest-PIP variant — the best one that has an rsID and
  // LD data — or plainly red when it plots only one. The panel's lead stays a
  // diamond. `view` is the panel's drawing state, built by renderTrack.
  async function focusCredibleSet(plotDiv, view, index) {
    const serial = ++view.serial;
    view.focus = index;
    const { variants: v, membership } = view;
    const pip = new Map();
    membership.forEach((sets, i) => {
      const hit = sets?.find((m) => m.index === index);
      if (hit) pip.set(i, hit.pip);
    });
    // Smallest PIP last, so a large marker never hides a small one.
    const members = [...pip.keys()].sort((a, b) => pip.get(b) - pip.get(a));
    // Highest PIP first, the more significant on ties; LD needs an rsID.
    const leads = members
      .filter((i) => v[i].rs_id != null)
      .sort(
        (a, b) => pip.get(b) - pip.get(a) || v[b].log_pvalue - v[a].log_pvalue,
      );
    let lead = leads[0];

    // ld: undefined while loading, null when unavailable.
    const draw = (ld) => {
      const r2 = (i) => (i === lead ? 1 : (ld[String(v[i].rs_id)] ?? null));
      const color = (i) => {
        if (members.length === 1) return SINGLE_COLOR;
        if (!ld) return view.fallbackColor;
        return i === lead
          ? CS_LEAD_COLOR
          : r2Color(r2(i), false, v[i].rs_id != null);
      };
      const r2Text = (i) =>
        ld && v[i].rs_id != null
          ? `<br>r<sup>2</sup> with CS${index + 1} lead=${r2Label(r2(i))}`
          : "";
      Plotly.restyle(
        plotDiv,
        {
          // Members are redrawn on top, so hide them here: a small PIP must not
          // show a gray rim.
          "marker.color": [
            index === null
              ? view.baseColor
              : v.map((_, i) => (pip.has(i) ? "rgba(0,0,0,0)" : MUTED_COLOR)),
          ],
        },
        [0],
      );
      // The LD reference goes last, on top of its neighbors.
      const order = ld ? [...members.filter((i) => i !== lead), lead] : members;
      Plotly.restyle(
        plotDiv,
        {
          x: [order.map((i) => v[i].position / 1e6)],
          y: [order.map((i) => v[i].log_pvalue)],
          customdata: [
            order.map((i) => [
              ...view.customdata[i].slice(0, 4),
              r2Text(i),
              view.customdata[i][5],
            ]),
          ],
          "marker.color": [order.map(color)],
          "marker.size": [order.map((i) => pipSize(pip.get(i)))],
          "marker.symbol": [
            order.map((i) => (v[i].is_lead ? "diamond" : "circle")),
          ],
        },
        [view.focusTrace],
      );
      const faded = (i) => index !== null && i !== index;
      Plotly.restyle(
        plotDiv,
        {
          "line.color": view.legend.map((l) =>
            faded(l.set) ? MUTED_COLOR : csLine(l.set).color,
          ),
          name: view.legend.map((l) =>
            l.set === index ? `<b>${l.name}</b>` : l.name,
          ),
        },
        view.legend.map((l) => l.trace),
      );
      // The lines live in the layout GeneTrack redraws from on zoom: update
      // that too.
      const update = {};
      const setOf = (item) => /^cs(\d+)$/.exec(item.name || "")?.[1];
      view.layout.shapes.forEach((shape, k) => {
        if (setOf(shape) === undefined) return;
        const i = Number(setOf(shape));
        shape.line = csLine(i, faded(i) ? MUTED_COLOR : undefined);
        update[`shapes[${k}].line.color`] = shape.line.color;
      });
      if (Object.keys(update).length) Plotly.relayout(plotDiv, update);
    };

    const say = (text) => {
      view.note.textContent = text;
    };
    if (index === null) {
      say("");
      draw(undefined);
      return;
    }
    const name = `CS${index + 1}`;
    if (members.length === 1 || lead === undefined) {
      say(
        members.length === 1
          ? `${name}: single variant`
          : `${name}: no rsID, LD unavailable`,
      );
      draw(null);
      return;
    }
    say(`${name}: loading LD…`);
    draw(undefined);
    // A lead outside the reference panel has no pairs at all — unknown LD, not
    // low LD — so the members with the next highest PIP stand in for it.
    let ld = null;
    for (lead of leads.slice(0, MAX_LD_LEADS)) {
      if (!view.ld.has(lead))
        view.ld.set(lead, fetchLd(view.chrom, v[lead].rs_id, view.population));
      ld = await view.ld.get(lead);
      if (!ld?.available) view.ld.delete(lead); // let the next click retry
      if (serial !== view.serial || !plotDiv.isConnected) return;
      if (!ld?.available || ld.inPanel) break;
    }
    const known = ld?.available && ld.inPanel;
    const top = `rs${v[leads[0]].rs_id}`;
    // The set's true top may have no point here (an indel), or no rsID.
    const isTop =
      pip.get(leads[0]) === pip.get(members[0]) &&
      v[leads[0]].position === view.credibleSets[index].top_position;
    const used = `rs${v[lead].rs_id}`;
    say(
      !ld?.available
        ? `${name}: LD lookup failed`
        : !known
          ? `${name}: ${top} is not in the LD panel`
          : lead !== leads[0]
            ? `${name}: LD with ${used} (${top}, with a higher PIP, is not ` +
              `in the LD panel)`
            : isTop
              ? `${name}: LD with ${used}, its highest-PIP variant`
              : `${name}: LD with ${used}, its highest-PIP SNP with an rsID`,
    );
    draw(known ? ld.r2 : null);
  }

  // Region/variant panels can be wider than the scrolling plot column, which
  // would put their legend off screen. Shift it (CSS: --legend-shift) so it
  // stays at the column's visible right edge.
  function pinLegends(container) {
    const column = container.closest(".db-main");
    if (!column) return;
    const update = () => {
      const edge = column.getBoundingClientRect().right - 24;
      column.querySelectorAll(".track-panel-plot").forEach((el) => {
        const shift = Math.max(0, el.getBoundingClientRect().right - edge);
        el.style.setProperty("--legend-shift", `${-shift}px`);
      });
    };
    if (!column.dataset.legendsPinned) {
      column.dataset.legendsPinned = "1";
      let queued = false;
      const queue = () => {
        if (queued) return;
        queued = true;
        requestAnimationFrame(() => {
          queued = false;
          update();
        });
      };
      column.addEventListener("scroll", queue, { passive: true });
      window.addEventListener("resize", queue);
    }
    update();
  }

  // Draw one Plotly scattergl panel for a single track (GWAS, or one QTL
  // phenotype), appended into `container`, wiring click-to-pin for QTL points.
  // `queryVariant` ({chrom, position, rs_id}, variant-mode searches only) adds
  // the pink searched-variant marker.
  function renderTrack(container, track, region, onPointClick, queryVariant) {
    const panel = document.createElement("div");
    panel.className = "track-panel";
    const status =
      track.status?.message ||
      (!track.variants?.length
        ? "No association variants were returned for this dataset."
        : "");
    const kindName = track.kind === "qtl" ? track.qtl_type || "QTL" : "GWAS";
    const content = status
      ? `<p class="muted track-panel-status">${status}</p>`
      : `<div id="${panelId(track.key)}" class="track-panel-plot"></div>`;
    // A drawn panel names itself on its y axis (axisLines); a panel without a
    // plot keeps a header.
    panel.innerHTML =
      `
      ${
        status
          ? `<div class="track-panel-header">
        <span class="track-panel-kind track-panel-kind-${track.kind}">` +
            `${escapeHtml(kindName)}</span>
        <span class="track-panel-label">${escapeHtml(track.label)}</span>
      </div>`
          : ""
      }
      ` +
      `${
        track.notice
          ? `<p class="muted track-panel-status">${track.notice}</p>`
          : ""
      }
      ` +
      `${content}
    `;
    container.appendChild(panel);
    if (status) return;

    const plotDiv = panel.querySelector(".track-panel-plot");
    // QTL panels: phenotype, "context (dataset)", "<QTL type> -log10(P)". GWAS
    // panels: the trait (population), "GWAS", "-log10(P)". Long lines are cut
    // so they fit along the axis.
    const cut = (t) => (t.length > 46 ? t.slice(0, 45) + "…" : t);
    const axisLines = (track.axis || [track.label, "GWAS", "-log10(P)"])
      .filter(Boolean)
      .map((t) => escapeHtml(cut(t)));
    const fallbackColor = TRACK_COLOR[track.kind] || "#64748b";
    const v = track.variants;
    const hasAnyRsid = v.some((d) => d.rs_id !== null && d.rs_id !== undefined);
    const hasAnyLd = v.some((d) => d.color);
    const customdata = v.map((d) => [
      d.position,
      d.pvalue,
      d.is_lead,
      d.rs_id ? "rs" + d.rs_id : "",
      d.color ? r2Label(d.r2) : "",
    ]);
    const hoverBase =
      "chr" +
      region.chrom +
      ":%{customdata[0]:,}<br>p=%{customdata[1]:.2e}" +
      (hasAnyRsid ? "<br>%{customdata[3]}" : "") +
      (hasAnyLd ? "<br>r<sup>2</sup>=%{customdata[4]}" : "");
    const membership = credibleSetMembership(v, track.finemapping);
    membership.forEach((sets, i) => {
      const lines = (sets || []).map(
        ({ index, pip }) => `CS${index + 1} PIP=${formatPip(pip)}`,
      );
      customdata[i].push(
        lines.length ? `<br><b>${lines.join("<br>")}</b>` : "",
        "", // the variant annotation, filled in when it arrives (below)
      );
    });
    const traces = [
      {
        type: "scattergl",
        mode: "markers",
        x: v.map((d) => d.position / 1e6),
        y: v.map((d) => d.log_pvalue),
        customdata,
        marker: {
          // d.color (set once LD is fetched) wins when present; otherwise the
          // plain fixed-color/ lead scheme, matching today's behaviour when LD
          // isn't available.
          color: v.map(
            (d) => d.color || (d.is_lead ? LEAD_COLOR : fallbackColor),
          ),
          size: v.map((d) => (d.is_lead ? 11 : 6) * MARKER_SCALE),
          symbol: v.map((d) => (d.is_lead ? "diamond" : "circle")),
          opacity: 0.75,
          line: POINT_OUTLINE,
        },
        hovertemplate:
          hoverBase + "%{customdata[6]}%{customdata[5]}<extra></extra>",
        showlegend: false,
      },
    ];
    const message = finemappingMessage(track.finemapping);
    plotDiv.classList.toggle("has-finemapping-message", Boolean(message));
    const focusTrace = traces.length;
    if (!message) {
      // Empty until a credible set is focused.
      traces.push({
        type: "scattergl",
        mode: "markers",
        x: [],
        y: [],
        customdata: [],
        showlegend: false,
        marker: {
          color: [],
          size: [],
          symbol: [],
          opacity: 1,
          line: { width: 0.8, color: INK },
        },
        hovertemplate:
          "chr" +
          region.chrom +
          ":%{customdata[0]:,}<br>p=%{customdata[1]:.2e}<br>%{customdata[3]}" +
          "%{customdata[4]}%{customdata[5]}<extra></extra>",
      });
      traces.push(...finemappingLegend(track.finemapping, membership, v));
    }
    const csLines = credibleSetLines(track.finemapping, v);
    const queryMarker = queryVariantMarker(v, region, queryVariant, customdata);
    const layout = {
      margin: { t: 6, r: LEGEND_WIDTH, b: 40, l: 36 + 14 * axisLines.length },
      hovermode: "closest",
      xaxis: {
        range: [
          (viewRange || region).start / 1e6,
          (viewRange || region).end / 1e6,
        ],
        title: { text: "chr" + region.chrom + " (Mb)", font: { size: 11 } },
        gridcolor: "#f1f5f9",
        zeroline: false,
      },
      yaxis: {
        title: {
          text: axisLines.join("<br>"),
          font: { size: 11 },
          standoff: 6,
        },
        gridcolor: "#f1f5f9",
        zeroline: false,
      },
      plot_bgcolor: "#ffffff",
      paper_bgcolor: "#ffffff",
      font: { color: "#334155", size: 11, family: PLOT_FONT },
      shapes: [...csLines, ...queryMarker.shapes],
      showlegend: !message,
      legend: {
        x: 1.01,
        xanchor: "left",
        y: 1,
        yanchor: "top",
        itemsizing: "trace",
        tracegroupgap: 10,
        font: { size: 12, color: "#334155" },
        bgcolor: "rgba(255,255,255,0.9)",
      },
      annotations: message
        ? [
            {
              xref: "paper",
              yref: "paper",
              x: 1.01,
              y: 1,
              xanchor: "left",
              yanchor: "top",
              align: "left",
              text: message,
              showarrow: false,
              font: { size: 11, color: "#64748b" },
              bgcolor: "rgba(255,255,255,0.9)",
            },
          ]
        : [],
    };
    const plotted = GeneTrack.plot(
      plotDiv,
      [...traces, ...queryMarker.traces],
      layout,
      { responsive: true, displayModeBar: false },
      region,
      track.highlight_gene,
    );
    // The variants' annotations join the hovers once both are ready.
    const prefix = `chr${region.chrom}_`;
    Promise.all([plotted, windowAnnotations(region)]).then(([, notes]) => {
      if (!plotDiv.isConnected || !plotDiv.data) return;
      let found = 0;
      v.forEach((d, i) => {
        const id = d.variant_id?.startsWith(prefix)
          ? d.variant_id.slice(prefix.length)
          : null;
        const note = id ? notes[id] : undefined;
        if (note) found++;
        customdata[i][6] = annotationLines(note);
      });
      if (found) Plotly.restyle(plotDiv, { customdata: [customdata] }, [0]);
    });
    // Bottom-right "↓ SVG" export for this panel (static/js/plot-download.js).
    // Attached after newPlot so the export always sees a plotted div; it wraps
    // plotDiv rather than living inside it, so purgePanels()'s Plotly.purge()
    // can't strip the button.
    PlotDownload.attach(
      plotDiv,
      () => `${track.kind}_chr${region.chrom}_${track.label}`,
    );

    if (!message) {
      const legend = traces
        .map((t, trace) => ({ trace, name: t.name, set: t.meta?.credibleSet }))
        .filter((l) => l.set !== undefined);
      const view = {
        variants: v,
        membership,
        credibleSets: track.finemapping.credible_sets,
        customdata,
        legend,
        layout,
        focusTrace,
        fallbackColor,
        baseColor: traces[0].marker.color,
        chrom: region.chrom,
        population: track.population,
        ld: new Map(),
        focus: null,
        serial: 0,
        note: document.createElement("div"),
      };
      // A line of its own above the plot, always there, so filling it never
      // moves the plot.
      view.note.className = "track-panel-focus muted";
      view.note.setAttribute("aria-live", "polite");
      panel.prepend(view.note);
      // Replaces Plotly's show/hide toggling: a legend click focuses a credible
      // set instead.
      plotDiv.on("plotly_legendclick", (ev) => {
        const set = traces[ev.curveNumber]?.meta?.credibleSet;
        if (set !== undefined) {
          if (membership.some((m) => m?.some(({ index }) => index === set))) {
            focusCredibleSet(plotDiv, view, view.focus === set ? null : set);
          } else {
            view.note.textContent = `CS${set + 1}: no variant in this plot`;
          }
        }
        return false;
      });
      plotDiv.on("plotly_legenddoubleclick", () => false);
    }

    if (track.kind === "qtl" && onPointClick) {
      plotDiv.on("plotly_click", (ev) => {
        if (ev.points[0].data.meta?.geneTrack) return;
        const [position] = ev.points[0].customdata;
        onPointClick(region.chrom, position);
      });
    }
  }

  // Render every GWAS track immediately, LD-colored where possible (see module
  // comment above).
  async function render(container, data, onPointClick, legendEl, population) {
    purgePanels(container);
    container.innerHTML = "";
    gwasUsedLd = false;
    if (!data.tracks.length) {
      updateLegend(legendEl);
      container.innerHTML = "<p class='muted'>No datasets selected.</p>";
      return;
    }
    container.innerHTML = loadingMarkup("Loading GWAS plots…");

    const panels = await Promise.all(
      data.tracks.map(async (track) => {
        // The LD "pivot" is the best (lowest-p) point that actually HAS an rsID
        // — not necessarily the track's single most significant point. If the
        // true top hit lacks an rsID (common — only a fraction of positions
        // resolve one), it cannot be LD-fetched, so we use the next best
        // rsID-bearing point while retaining every point in the plot.
        const pivot = bestByPvalue(track.variants, true);
        const ld = pivot
          ? await fetchLd(data.region.chrom, pivot.rs_id, population)
          : null;
        if (!ld?.available) {
          return {
            ...track,
            notice: pivot
              ? ld?.error ||
                "LD coloring is unavailable; all variants are shown without " +
                  "LD colors."
              : "No variant in this dataset has an rsID; all variants are " +
                "shown in gray.",
          };
        }
        gwasUsedLd = true;
        // Keep every plotted point. Variants without an rsID cannot be looked
        // up and are shown in gray; rsID-bearing points absent from the pair
        // table are below the panel's 0.2 floor.
        const variants = track.variants.map((v) => {
          const isPivot = v === pivot;
          const hasRsid = v.rs_id !== null && v.rs_id !== undefined;
          const key = String(v.rs_id);
          const r2 = isPivot ? 1.0 : key in ld.r2 ? ld.r2[key] : null;
          return {
            ...v,
            is_lead: isPivot,
            r2,
            color: r2Color(r2, isPivot, hasRsid),
          };
        });
        return { ...track, variants };
      }),
    );

    container.innerHTML = "";
    panels.forEach((track) =>
      renderTrack(
        container,
        { ...track, highlight_gene: data.gene?.symbol },
        data.region,
        onPointClick,
        data.query_variant,
      ),
    );
    pinLegends(container);
    updateLegend(legendEl);
  }

  // ── QTL results table: one checkbox row per (track x phenotype)
  // ──────────────────────────── Render the sortable "QTL results by phenotype"
  // checkbox table and wire each row's checkbox to call back with the full
  // currently-checked set.
  function renderQtlTable(
    container,
    tracks,
    onSelectionChange,
    initialSelection = null,
  ) {
    const rows = [];
    for (const track of tracks) {
      if (track.kind !== "qtl") continue;
      for (const p of track.phenotypes || []) rows.push({ track, p });
    }
    const statusRows = tracks
      .filter((track) => track.kind === "qtl" && track.status?.message)
      .map(
        (track) =>
          `<p class="muted track-status-line">` +
          `<strong>${track.label}:</strong> ${track.status.message}</p>`,
      )
      .join("");
    if (!rows.length) {
      container.innerHTML =
        statusRows ||
        "<p class='muted track-status-line'>" +
          "No QTL phenotype was found for the requested locus.</p>";
      onSelectionChange([]);
      return;
    }
    rows.sort((a, b) => {
      if (a.p.lead_pvalue == null) return 1;
      if (b.p.lead_pvalue == null) return -1;
      return a.p.lead_pvalue - b.p.lead_pvalue;
    });

    // Read every currently-checked row's {track, p} pair.
    function collectSelected() {
      return [...container.querySelectorAll(".qtl-pheno-checkbox:checked")].map(
        (el) => rows[Number(el.dataset.index)],
      );
    }

    const body = rows
      .map(
        ({ track, p }, i) =>
          `
        <tr>
          <td class="qtl-tight"><input type="checkbox" ` +
          `class="qtl-pheno-checkbox" data-index="${i}"></td>
          <td class="qtl-tight">${track.dataset}</td>
          <td class="qtl-tight">${track.source_project_id || ""}</td>
          <td class="qtl-tight"><span class="badge ` +
          `badge-blue">${track.qtl_type}</span></td>
          <td class="qtl-tight mono muted">${track.population}</td>
          <td class="qtl-wide"><div>${track.context}</div></td>
          <td class="qtl-wide qtl-pheno mono">` +
          `<div>${escapeHtml(p.phenotype_id || "")}</div></td>
        </tr>`,
      )
      .join("");
    const capped =
      rows.length >= 50 ? "showing the first 50 phenotype IDs — " : "";
    container.innerHTML =
      `
      ${statusRows}
      <div class="card" style="padding:0;overflow:hidden">
        <div style="padding:14px 18px;border-bottom:1px solid ` +
      `var(--line);font-size:13px;font-weight:600;color:var(--ink)">
          QTL results by phenotype
          <span class="muted" style="font-weight:400;font-size:11px">` +
      `${capped}check a row to load and plot its locuszoom</span>
        </div>
        <div class="table-wrap">
          <table class="data-table">
            <thead>
              <tr>
                <th class="qtl-tight"></th>` +
      `<th class="qtl-tight">Dataset</th><th class="qtl-tight">Source ID</th>
                <th class="qtl-tight">QTL type</th>` +
      `<th class="qtl-tight">Population</th><th class="qtl-wide">Context</th>
                <th class="qtl-wide qtl-pheno">Phenotype ID</th>
              </tr>
            </thead>
            <tbody>${body}</tbody>
          </table>
        </div>
      </div>
    `;
    container.querySelectorAll(".qtl-pheno-checkbox").forEach((cb) => {
      cb.addEventListener("change", () => onSelectionChange(collectSelected()));
    });
    const initialIndex =
      initialSelection &&
      rows.findIndex(
        ({ track, p }) =>
          track.key === initialSelection.key &&
          p.phenotype_id === initialSelection.phenotype,
      );
    if (initialIndex !== null && initialIndex >= 0) {
      container.querySelector(
        `.qtl-pheno-checkbox[data-index="${initialIndex}"]`,
      ).checked = true;
    }
    onSelectionChange(collectSelected());
  }

  // ── QTL locuszoom panels for the currently-checked phenotype rows,
  // LD-colored when possible ─
  function qtlPanelLabel(track, phenotype) {
    return [track.source_project_id || track.dataset, track.context, phenotype]
      .filter(Boolean)
      .join(" — ");
  }

  // The y-axis title lines: the phenotype, then "context (dataset)", then "<QTL
  // type> -log10(P)".
  function qtlAxisLines(track, phenotype) {
    const words = (s) =>
      String(s || "")
        .replace(/_/g, " ")
        .trim();
    const dataset = words(track.source_project_id || track.dataset);
    const context = words(track.context);
    return [
      phenotype,
      context ? `${context}${dataset ? ` (${dataset})` : ""}` : dataset,
      `${track.qtl_type || "QTL"} -log10(P)`,
    ];
  }

  // Fetch r² of every variant to one lead rsID from /api/ld, or null when the
  // lookup fails or returns no usable LD pairs.
  async function fetchLd(chrom, leadRsId, population) {
    try {
      const resp = await fetch(
        `/api/ld?chrom=${encodeURIComponent(chrom)}&lead=${leadRsId}&` +
          `population=${encodeURIComponent(population)}`,
      );
      if (!resp.ok) return null;
      const payload = await resp.json();
      return {
        available: true,
        r2: payload.r2 || {},
        inPanel: payload.reference_present_in_1000g !== false,
      };
    } catch {
      return {
        available: false,
        error: "LD lookup failed; all variants are shown without LD colors.",
      };
    }
  }

  // Initial QTL searches return phenotype IDs only. Fetch one selected
  // phenotype's bounded, enriched variant set on demand so large datasets never
  // cross the wire before selection.
  async function fetchPhenotypeVariants(
    datasetId,
    phenotypeId,
    chrom,
    start,
    end,
  ) {
    try {
      const resp = await fetch(
        `/api/locus/qtl-phenotype?dataset_id=${datasetId}&phenotype_id=` +
          `${encodeURIComponent(phenotypeId)}` +
          `&chrom=${encodeURIComponent(chrom)}&start=${start}&end=${end}`,
      );
      const payload = await resp.json();
      if (!resp.ok)
        return {
          variants: [],
          error: payload.error || "Association request failed.",
        };
      return {
        variants: payload.variants || [],
        error: payload.status?.message || null,
      };
    } catch {
      return {
        variants: [],
        error: "Association request failed; please try again.",
      };
    }
  }

  // Credible sets of one phenotype (see routers/locus.py's qtl_finemapping).
  // They don't depend on the window or LD population, so each is requested once
  // per page; failures aren't kept. Resolves to null on failure: the
  // association plot is still worth showing without them.
  const finemappingCache = new Map();
  function fetchFinemapping(datasetId, phenotypeId) {
    const key = `${datasetId}|${phenotypeId}`;
    if (!finemappingCache.has(key)) {
      const request = fetch(
        `/api/locus/qtl-finemapping?dataset_id=${datasetId}&phenotype_id=` +
          `${encodeURIComponent(phenotypeId)}`,
      )
        .then((resp) => (resp.ok ? resp.json() : null))
        .catch(() => null)
        .then((payload) => {
          if (payload === null) finemappingCache.delete(key);
          return payload;
        });
      finemappingCache.set(key, request);
    }
    return finemappingCache.get(key);
  }

  // Render one locuszoom panel per checked phenotype row, LD-colored where
  // possible (see module comment above).
  async function renderQtlPanels(
    container,
    region,
    selections,
    onPointClick,
    legendEl,
    population,
    queryVariant,
    locusMode,
    fetchAll = false,
  ) {
    qtlUsedLd = false;
    purgePanels(container);
    if (!selections.length) {
      container.innerHTML = "";
      updateLegend(legendEl);
      return;
    }
    container.innerHTML = loadingMarkup("Loading QTL plots…");

    // Every mode plots the API's display window (2 Mb by default, or the zoomed
    // one). Region and variant searches return phenotype ids only, so their
    // variants are fetched per phenotype, as are every mode's after a zoom
    // (fetchAll) widened the window beyond what the search returned.
    const expanded =
      locusMode === "region" || locusMode === "variant" || fetchAll;
    const plotRegion = region;

    const panels = await Promise.all(
      selections.map(async ({ track, p }) => {
        let variants = expanded
          ? []
          : track.variants.filter((v) => v.phenotype_id === p.phenotype_id);
        let fetchError = null;
        // Started before the variants are awaited, so the two requests run in
        // parallel.
        const finemappingRequest =
          track.dataset_id != null
            ? fetchFinemapping(track.dataset_id, p.phenotype_id)
            : null;
        const hasAnyRsid = variants.some(
          (v) => v.rs_id !== null && v.rs_id !== undefined,
        );
        if (!hasAnyRsid && track.dataset_id != null) {
          const fetched = await fetchPhenotypeVariants(
            track.dataset_id,
            p.phenotype_id,
            plotRegion.chrom,
            plotRegion.start,
            plotRegion.end,
          );
          variants = fetched.variants;
          fetchError = fetched.error;
        }
        if (!variants.length) {
          return {
            key: `${track.key}:${p.phenotype_id}`,
            kind: "qtl",
            qtl_type: track.qtl_type,
            label: qtlPanelLabel(track, p.phenotype_id),
            axis: qtlAxisLines(track, p.phenotype_id),
            variants: [],
            status: {
              code: "no_data",
              message:
                fetchError ||
                "No association variants were found in the displayed window.",
            },
          };
        }
        // is_lead on the source track is scoped to the WHOLE track's lead
        // (across every matched phenotype), not this one phenotype's —
        // recompute it within just this filtered subset. The LD pivot (best
        // p-value AMONG rsID-havers) may differ from the true statistical lead
        // when that top hit itself lacks an rsID — see render()'s comment for
        // why falling back to it, rather than giving up on LD, matters.
        const pivot = bestByPvalue(variants, true);
        const [ld, finemapping] = await Promise.all([
          pivot ? fetchLd(region.chrom, pivot.rs_id, population) : null,
          finemappingRequest,
        ]);
        if (ld?.available) qtlUsedLd = true;
        const effectiveLead = ld?.available
          ? pivot
          : bestByPvalue(variants, false);
        const scoped = variants.map((v) => {
          const isLead = v === effectiveLead;
          const hasRsid = v.rs_id !== null && v.rs_id !== undefined;
          const key = String(v.rs_id);
          const r2 = ld?.available
            ? isLead
              ? 1.0
              : key in ld.r2
                ? ld.r2[key]
                : null
            : null;
          return {
            ...v,
            is_lead: isLead,
            r2,
            color: ld?.available ? r2Color(r2, isLead, hasRsid) : null,
          };
        });
        const notice = !ld?.available
          ? pivot
            ? ld?.error ||
              "LD coloring is unavailable; all variants are shown without " +
                "LD colors."
            : "No variant in this phenotype has an rsID; all variants are " +
              "shown in gray."
          : null;
        return {
          key: `${track.key}:${p.phenotype_id}`,
          kind: "qtl",
          qtl_type: track.qtl_type,
          label: qtlPanelLabel(track, p.phenotype_id),
          axis: qtlAxisLines(track, p.phenotype_id),
          variants: scoped,
          finemapping,
          population,
          notice,
        };
      }),
    );

    container.innerHTML = "";
    panels.forEach((panel, i) =>
      renderTrack(
        container,
        { ...panel, highlight_gene: selections[i].p.gene_id },
        plotRegion,
        onPointClick,
        queryVariant,
      ),
    );
    pinLegends(container);
    updateLegend(legendEl);
  }

  // A spinner with a short message, shown until the server answers and the
  // plots are drawn.
  function loadingMarkup(text = "Loading data…") {
    return (
      `<div class="lv-loading" role="status" aria-live="polite">` +
      `<span class="lv-spinner" aria-hidden="true"></span>${text}</div>`
    );
  }

  // Show {start, end} (bp) in every panel of these containers, or the loaded
  // region with null. Panels drawn later use it too. The gene track follows the
  // axis by itself (gene-track.js).
  function setView(range, containers = []) {
    viewRange = range;
    containers.forEach((c) =>
      c.querySelectorAll(".js-plotly-plot").forEach((div) => {
        if (range)
          Plotly.relayout(div, {
            "xaxis.range": [range.start / 1e6, range.end / 1e6],
          });
      }),
    );
  }

  return { render, renderQtlTable, renderQtlPanels, loadingMarkup, setView };
})();
