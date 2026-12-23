// Explore displays: the shared controls (two dataset pickers, the locus box,
// phenotype choice), the request to /api/explore/<display> and the loading /
// error states. Each display's own script (explore-<display>.js) calls
// Explore.setup() with its endpoint, defaults and draw().
const Explore = (() => {
  const $ = (id) => document.getElementById(id);
  const PLOT_FONT = '"Helvetica Neue", Helvetica, Arial, sans-serif';
  const POINT_OUTLINE = { width: 0.6, color: "rgba(0, 0, 0, 0.3)" };

  // GET a list; a failed request (network or server) is tried again twice, then
  // gives null.
  async function getList(url) {
    for (let attempt = 0; attempt < 3; attempt++) {
      try {
        const resp = await fetch(url);
        if (resp.ok) return await resp.json();
      } catch {
        /* try again */
      }
      await new Promise((r) => setTimeout(r, 400 * (attempt + 1)));
    }
    return null;
  }
  async function getJSON(url) {
    return (await getList(url)) ?? [];
  }

  // Replace a <select>'s options (plain values or {id, label}); keep
  // `preferred` selected when offered.
  function fill(select, items, preferred) {
    select.innerHTML = "";
    for (const item of items) {
      const opt = document.createElement("option");
      if (item && typeof item === "object") {
        opt.value = item.id;
        opt.textContent = item.label;
      } else {
        opt.value = opt.textContent = item;
      }
      select.appendChild(opt);
    }
    const match = [...select.options].find(
      (o) =>
        o.value === String(preferred) || o.textContent === String(preferred),
    );
    if (match) select.value = match.value;
  }

  // One dataset picker (fieldset[data-side]): QTL dataset, source project, type
  // and context, or a GWAS dataset and trait. key() gives qtl:<id> / gwas:<id>.
  // With defaults.finemapped, every QTL list offers only datasets with
  // fine-mapping results.
  function picker(el, defaults) {
    const fm = defaults.finemapped ? "&finemapped=true" : "";
    const q = (cls) => el.querySelector(cls);
    const kind = q(".ex-kind"),
      dataset = q(".ex-dataset"),
      project = q(".ex-project"),
      type = q(".ex-type");
    const context = q(".ex-context"),
      trait = q(".ex-trait"),
      phenotype = q(".ex-phenotype");
    // a link may name the phenotype to plot
    let chosenPhenotype = defaults.phenotype || null;
    const reset = () => {
      chosenPhenotype = null;
      q(".ex-phenotype-row").hidden = true;
    };
    // A list that could not be loaded (after getList's retries) says so in the
    // fieldset with a Retry button, instead of leaving the dropdowns empty;
    // each change starts a new generation, so a late answer to an earlier
    // choice is dropped.
    let generation = 0;
    const note = document.createElement("p");
    note.className = "ex-picker-error";
    note.hidden = true;
    el.appendChild(note);
    async function load(url, gen) {
      const items = await getList(url);
      if (gen !== generation) return null; // superseded by a later change
      if (items === null) {
        // the lists below the one that failed no longer match the choices
        // above: empty them, so no stale context is drawn ("Choose both
        // datasets" until a retry fills them)
        for (const sel of [project, type, context, trait])
          if (sel && sel !== dataset) fill(sel, []);
        note.innerHTML =
          'A list could not be loaded. <button type="button" ' +
          'class="rec-btn">Retry</button>';
        // again from the first list missing: the datasets, else what follows
        // the chosen dataset
        note
          .querySelector("button")
          .addEventListener("click", () =>
            dataset.options.length ? loadDataset() : loadKind(),
          );
        note.hidden = false;
      }
      return items;
    }
    const begin = () => {
      note.hidden = true;
      return ++generation;
    };

    async function loadContexts(gen = begin()) {
      const p = project.hidden
        ? ""
        : `&source_project_id=${encodeURIComponent(project.value)}`;
      const items = await load(
        `/api/browser/qtl/contexts?dataset=` +
          `${encodeURIComponent(dataset.value)}` +
          `&qtl_type=${encodeURIComponent(type.value)}${p}${fm}`,
        gen,
      );
      if (items) fill(context, items, defaults.context);
    }
    async function loadTypes(gen = begin()) {
      const p = project.hidden
        ? ""
        : `&source_project_id=${encodeURIComponent(project.value)}`;
      const items = await load(
        `/api/browser/qtl/types?dataset=` +
          `${encodeURIComponent(dataset.value)}${p}${fm}`,
        gen,
      );
      if (items === null) return;
      fill(type, items, defaults.type);
      await loadContexts(gen);
    }
    async function loadDataset(gen = begin()) {
      if (kind.value === "gwas") {
        const items = await load(
          `/api/browser/gwas/options?dataset=` +
            `${encodeURIComponent(dataset.value)}`,
          gen,
        );
        if (items) fill(trait, items, defaults.trait);
        return;
      }
      const projects = await load(
        `/api/browser/qtl/source-projects?dataset=` +
          `${encodeURIComponent(dataset.value)}${fm}`,
        gen,
      );
      if (projects === null) return;
      fill(project, projects, defaults.project);
      project.hidden = projects.length < 2;
      await loadTypes(gen);
    }
    async function loadKind(gen = begin()) {
      el.querySelector(".ex-qtl-only").hidden = kind.value !== "qtl";
      el.querySelector(".ex-gwas-only").hidden = kind.value !== "gwas";
      const items = await load(
        `/api/browser/${kind.value}/datasets` +
          `${kind.value === "qtl" && fm ? "?finemapped=true" : ""}`,
        gen,
      );
      if (items === null) return;
      fill(dataset, items, defaults.dataset);
      await loadDataset(gen);
    }
    kind.addEventListener("change", () => {
      reset();
      loadKind();
    });
    dataset.addEventListener("change", () => {
      reset();
      loadDataset();
    });
    project.addEventListener("change", () => {
      reset();
      loadTypes();
    });
    type.addEventListener("change", () => {
      reset();
      loadContexts();
    });

    context.addEventListener("change", reset);
    trait.addEventListener("change", reset);
    phenotype.addEventListener("change", () => {
      chosenPhenotype = phenotype.value;
    });

    kind.value = defaults.kind || "qtl";
    const ready = loadKind();
    return {
      ready,
      key: () =>
        kind.value === "gwas"
          ? trait.value
            ? `gwas:${trait.value}`
            : ""
          : context.value
            ? `qtl:${context.value}`
            : "",
      phenotype: () => chosenPhenotype,
      resetPhenotype: reset,
      // After a response: offer the side's phenotypes when there is a choice.
      showPhenotypes(side) {
        const list = side.phenotypes || [];
        fill(phenotype, list, side.phenotype);
        q(".ex-phenotype-row").hidden = list.length < 2;
      },
    };
  }

  // "TP53" → {gene}; "chr17:7,000,000-8,000,000" → {chrom, start, end}; with
  // `variants`, also "rs1421085", "chr16_53767042_T_C" or "chr16:53767042" →
  // {variant}; else {error}.
  function locusParams(text, variants = false) {
    const t = text.trim().replace(/,/g, "");
    if (!t)
      return {
        error: variants
          ? "Enter a gene or a variant."
          : "Enter a gene or a region.",
      };
    const m = t.match(/^(?:chr)?([0-9]{1,2}|X)[:\s]+(\d+)\s*[-–]\s*(\d+)$/i);
    if (m) return { chrom: m[1].toUpperCase(), start: m[2], end: m[3] };
    // a variant id: chrom_position_ref_alt, optionally with a _b38 suffix
    const variantId =
      /^(?:chr)?([0-9]{1,2}|X)[_:]\d+[_:][ACGTN]+[_:][ACGTN]+(?:_b38)?$/i;
    if (
      variants &&
      (/^rs\d+$/i.test(t) ||
        variantId.test(t) ||
        /^(?:chr)?([0-9]{1,2}|X)[:_ ]\d+$/i.test(t))
    )
      return { variant: t };
    if (variants && /[:\s_]/.test(t))
      return {
        error:
          "A variant looks like rs1421085, chr16_53767042_T_C or " +
          "chr16:53767042.",
      };
    if (/[:\s]/.test(t))
      return { error: "A region looks like chr17:7000000-8000000." };
    return { gene: t };
  }

  const fmt = (n) => Number(n).toLocaleString();
  // 1000000 -> "1 Mb", 500000 -> "500 kb".
  const span = (bp) =>
    bp >= 1e6 ? `${bp / 1e6} Mb` : `${Math.round(bp / 1e3)} kb`;
  // An axis title as the Data Browser's y-axis titles: the dataset's lines,
  // then "<measure> <what>" (for example "ENSG00000141510.18 / Whole Blood
  // (GTEx v10) / eQTL −log10(P)").
  const axisTitle = (side, what) =>
    [
      ...(side.axis || [side.label]),
      `${side.measure ? side.measure + " " : ""}${what}`,
    ].join("<br>");

  function summary(data) {
    const w = data.window;
    const where =
      `chr${w.chrom}:${fmt(w.start)}–${fmt(w.end)}` +
      (w.gene ? ` (${w.gene.symbol} start ±${span(w.half_window)})` : "");
    const side = (tag, s) =>
      `${tag}: ${s.label}${s.phenotype ? ` ${s.phenotype}` : ""}, ` +
      `${fmt(s.n_variants)} variants.`;
    let text =
      `Window ${where}. ${side("A", data.a)} ${side("B", data.b)} ` +
      `Shared by both: ${fmt(data.shared)} variants.`;
    if (data.allele_mismatch)
      text +=
        ` ${fmt(data.allele_mismatch)} variants at the same position ` +
        `but with different alleles were left out.`;
    return text;
  }

  // Wire the page: the inputs, the form, the request and the draw callback. By
  // default the page has two dataset pickers (A and B); a display with other
  // inputs passes collect() (its request parameters, or {error}), onData(data)
  // and ready (a promise for its first draw).
  function setup({
    endpoint,
    defaults = {},
    extraParams = () => ({}),
    draw,
    collect,
    onData,
    ready,
    variants = false,
    describe = summary,
    isEmpty = (data) => !data.points.position.length,
    onLocusChange = () => {},
    downloadName = null,
    downloadFormat = "svg",
  }) {
    let shown = null; // the data last drawn, for the download file name
    if (downloadName)
      PlotDownload.attach(
        $("ex-plot"),
        () => downloadName(shown),
        downloadFormat,
      );
    if (!collect) {
      const sides = {
        a: picker(document.querySelector('[data-side="a"]'), defaults.a || {}),
        b: picker(document.querySelector('[data-side="b"]'), defaults.b || {}),
      };
      collect = () => {
        const a = sides.a.key(),
          b = sides.b.key();
        if (!a || !b) return { error: "Choose both datasets." };
        const out = { a, b };
        if (sides.a.phenotype()) out.a_phenotype = sides.a.phenotype();
        if (sides.b.phenotype()) out.b_phenotype = sides.b.phenotype();
        return out;
      };
      onData = (data) => {
        sides.a.showPhenotypes(data.a);
        sides.b.showPhenotypes(data.b);
      };
      onLocusChange = () => {
        sides.a.resetPhenotype();
        sides.b.resetPhenotype();
      };
      ready = Promise.all([sides.a.ready, sides.b.ready]);
    }
    const locus = $("ex-locus"),
      run = $("ex-run"),
      err = $("ex-error"),
      result = $("ex-result"),
      loading = $("ex-loading");
    const url = new URLSearchParams(window.location.search);
    if (locus) {
      // the Manhattan plot has no locus box
      locus.value = url.get("locus") || defaults.locus || "TP53";
      locus.addEventListener("change", onLocusChange);
    }
    const showError = (msg) => {
      err.textContent = msg;
      err.hidden = false;
      result.hidden = true;
    };

    async function go(retry = false) {
      const where = locus ? locusParams(locus.value, variants) : {};
      if (where.error) return showError(where.error);
      const inputs = collect();
      if (inputs.error) return showError(inputs.error);
      const params = new URLSearchParams({
        ...inputs,
        ...where,
        ...extraParams(),
      });
      for (const [k, v] of [...params])
        if (v === "" || v == null) params.delete(k);
      err.hidden = true;
      run.disabled = true;
      run.textContent = "Loading…";
      loading.hidden = false;
      if (!retry)
        loading.innerHTML =
          '<div class="lv-loading" role="status" aria-live="polite">' +
          '<span class="lv-spinner" aria-hidden="true">' +
          "</span>Loading data…</div>";
      let waiting = false;
      try {
        const resp = await fetch(`${endpoint}?${params}`);
        const data = await resp.json();
        if (resp.status === 202) {
          // the server is still preparing the data: ask again shortly
          waiting = true;
          loading.innerHTML =
            `<div class="lv-loading" role="status" ` +
            `aria-live="polite"><span class="lv-spinner" aria-hidden="true">` +
            `</span>${data.message || "Preparing…"}</div>`;
          setTimeout(() => go(true), 5000);
          return;
        }
        if (!resp.ok) throw new Error(data.error || "request failed");
        onData(data);
        if (locus)
          history.replaceState(
            null,
            "",
            `?locus=${encodeURIComponent(locus.value.trim())}`,
          );
        const text = describe(data);
        $("ex-summary").textContent = text;
        $("ex-summary").hidden = !text;
        shown = data;
        result.hidden = false;
        if (isEmpty(data)) {
          Plotly.purge($("ex-plot"));
          $("ex-plot").innerHTML =
            "<p class='muted'>There is nothing to plot for this window.</p>";
          $("ex-legend").innerHTML = "";
          $("ex-note").textContent = "";
        } else {
          $("ex-plot").innerHTML = "";
          draw(data, $("ex-plot"));
        }
      } catch (e) {
        showError(`The request failed: ${e.message || "please try again."}`);
      } finally {
        if (!waiting) {
          loading.hidden = true;
          run.disabled = false;
          run.textContent = "Visualize";
        }
      }
    }
    $("ex-form").addEventListener("submit", (ev) => {
      ev.preventDefault();
      go();
    });
    (ready || Promise.resolve()).then(() => go());
  }

  // A point's name in the compact plot data: an rs number, else a variant id.
  const pointName = (n) => (typeof n === "number" ? `rs${n}` : n);
  // p-value text from -log10(P).
  const pText = (logp) =>
    logp == null ? "NA" : Math.pow(10, -logp).toExponential(2);

  // Picker defaults for the datasets a link names
  // (?a=qtl:9&b=gwas:1&a_phenotype=...), or null.
  async function linkedDefaults() {
    const url = new URLSearchParams(window.location.search);
    if (!url.get("a") || !url.get("b")) return null;
    const out = {};
    for (const side of ["a", "b"]) {
      const resp = await fetch(
        `/api/explore/dataset?key=${encodeURIComponent(url.get(side))}`,
      );
      if (!resp.ok) return null;
      out[side] = {
        ...(await resp.json()),
        phenotype: url.get(`${side}_phenotype`) || null,
      };
    }
    return out;
  }

  return {
    setup,
    picker,
    fill,
    getJSON,
    getList,
    linkedDefaults,
    PLOT_FONT,
    POINT_OUTLINE,
    fmt,
    span,
    axisTitle,
    pointName,
    pText,
  };
})();
