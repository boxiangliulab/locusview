// Regulatory landscape (data: /api/explore/regulatory, built by
// locusview/explore/regulatory.py). One genomic window. On top, the global
// tracks: genes; each QTL context (variants linked to the gene they act on, and
// the PIP of its fine-mapped credible sets); the GWAS; annotations that belong
// to no single biosample (ENCODE cCREs, CRISPR-tested elements and positives,
// PhyloP); the TF ChIP-seq peaks that cover the focus variant. Below, the
// Roadmap epigenomes and one block per data source (ENCODE signal, cCREs,
// SCREEN, rE2G, ABC, scE2G, PCHi-C, loops) with the sets ticked in its list,
// under the source's own sample names. A dashed line marks a position through
// every track. Where the data come from:
// lc3private/19_regulatory_links/README.md.
(() => {
  const $ = (id) => document.getElementById(id);
  const MAX_QTL = 4,
    MAX_BIOSAMPLES = 8,
    MAX_SETS = 80; // as locusview/explore/regulatory.py
  const esc = (v) =>
    String(v ?? "").replace(
      /[&<>"]/g,
      (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c],
    );
  // ENCODE SCREEN's own colours for the cCRE classes, so the boxes read as they
  // do on SCREEN.
  const CCRE = {
    PLS: "#ff0000",
    pELS: "#ffa700",
    dELS: "#ffcd00",
    "CA-H3K4me3": "#ffaaaa",
    "CA-CTCF": "#00b0f0",
    "CA-TF": "#be28e5",
    TF: "#d876ec",
    CA: "#06da93",
    "DNase-only": "#8be0c0",
    "Low-DNase": "#e1e1e1",
  };
  // A biosample without DNase-seq has no cCRE class, only its high marks
  // ("High-H3K27ac,High-CTCF"): coloured by the first, as SCREEN colours those
  // marks.
  const MARK = [
    [/H3K4me3/, "#ffaaaa"],
    [/H3K27ac/, "#ffcd00"],
    [/CTCF/, "#00b0f0"],
  ];
  const ccreColor = (c) =>
    CCRE[c] || (MARK.find(([re]) => re.test(c)) || [null, "#94a3b8"])[1];
  const SIGNAL = {
    "DNase-seq": "#2bb673",
    "ATAC-seq": "#1f78b4",
    H3K4me3: "#e2474b",
    H3K27ac: "#e6ab02",
    H3K4me1: "#f28e2b",
    CTCF: "#22a7d8",
    phyloP: "#5e4fa2",
  };
  const LINK = [
    [/rE2G/, "#8e44ad"],
    [/scE2G multiome/, "#5b2c6f"],
    [/scE2G ATAC/, "#4a7c9b"],
    [/ABC/, "#d97706"],
    [/PCHi-C/, "#0f766e"],
    [/loops/, "#64748b"],
    [/SCREEN/, "#2563eb"],
    [/CRISPR/, "#b91c1c"],
  ];
  const linkColor = (source) =>
    (LINK.find(([re]) => re.test(source)) || [null, "#2563eb"])[1];
  const QTL_COLOR = "#b2182b";

  // ---- controls ----------------------------------------------------------
  const qbox = document.querySelector('[data-side="pick"]');
  const pick = Explore.picker(qbox, {
    kind: "qtl",
    dataset: "GTEx_v10",
    type: "eQTL",
    context: "Whole_Blood",
  });
  const gbox = document.querySelector('[data-side="gwas"]');
  const gpick = Explore.picker(gbox, { kind: "gwas" });
  const qtls = new Map(),
    chosen = new Map(); // key -> label
  let table = [];
  const selectedText = (el) => el.selectedOptions[0]?.textContent || "";
  const chips = (el, map, empty, note = "") => {
    el.innerHTML =
      (map.size
        ? [...map]
            .map(
              ([k, l]) =>
                `<span class="ex-chip">${l}<button type="button" ` +
                `data-key="${k}" aria-label="Remove ${l}">&times;</button>` +
                `</span>`,
            )
            .join("")
        : `<span class="muted">${empty}</span>`) +
      (note ? `<div class="ex-chips-note muted">${note}</div>` : "");
  };
  const renderQtl = (note) =>
    chips(
      $("ex-qtl-chips"),
      qtls,
      "No QTL context: only the annotations are drawn.",
      note,
    );
  // The biosamples ticked in the table: how many, and a note when a tick was
  // refused.
  const renderBio = (note = "") => {
    $("ex-bio-count").textContent =
      `${chosen.size} selected (at most ${MAX_BIOSAMPLES})` +
      (note ? `. ${note}` : "");
  };
  function addQtl(key, label) {
    if (!key || qtls.has(key)) return renderQtl();
    if (qtls.size >= MAX_QTL)
      return renderQtl(`At most ${MAX_QTL} QTL contexts.`);
    qtls.set(key, label);
    renderQtl();
  }
  function addBiosample(b) {
    if (!b || chosen.has(String(b.id))) return renderBio();
    if (chosen.size >= MAX_BIOSAMPLES)
      return renderBio(`untick one to add another`);
    chosen.set(String(b.id), b.name);
    renderBio();
    tickCell(b.id, true);
  }
  $("ex-add-qtl").addEventListener("click", () =>
    addQtl(
      pick.key(),
      [
        selectedText(qbox.querySelector(".ex-dataset")),
        selectedText(qbox.querySelector(".ex-type")),
        selectedText(qbox.querySelector(".ex-context")),
      ].join(" "),
    ),
  );
  $("ex-qtl-chips").addEventListener("click", (ev) => {
    const k = ev.target.closest("button")?.dataset.key;
    if (k) {
      qtls.delete(k);
      renderQtl();
    }
  });

  // The big table: every biosample and how many data sets of each type it has.
  const COLUMNS = [
    ["DNase-seq", /^DNase-seq$/],
    ["ATAC-seq", /^ATAC-seq$/],
    ["H3K27ac", /^H3K27ac$/],
    ["H3K4me3", /^H3K4me3$/],
    // cCREs: the biosample's own classification only (SCREEN's "cCRE-gene
    // links" are their own column)
    ["H3K4me1", /^H3K4me1$/],
    ["CTCF", /^CTCF$/],
    ["cCREs", /^ENCODE cCRE V4/],
    ["rE2G", /rE2G/],
    ["scE2G", /scE2G/],
    ["ABC", /ABC/],
    ["PCHi-C", /PCHi-C/],
    ["Loops", /loops/],
    ["SCREEN links", /^SCREEN/],
    ["CRISPR", /^CRISPR/],
  ];
  // One row per biosample, a tick to draw its tracks; ticked rows first, then
  // the rest in order.
  function renderTable() {
    const f = $("ex-table-filter").value.trim().toLowerCase();
    const rows = table.filter(
      (b) =>
        !f ||
        chosen.has(String(b.id)) ||
        `${b.name} ${b.classification} ${b.organ} ${b.system}`
          .toLowerCase()
          .includes(f),
    );
    rows.sort((a, b) => chosen.has(String(b.id)) - chosen.has(String(a.id)));
    const count = (b, re) =>
      Object.entries(b.datasets)
        .filter(([k]) => re.test(k))
        .reduce((n, [, v]) => n + v, 0);
    $("ex-table").innerHTML =
      `<table><thead><tr><th></th><th>Biosample</th>` +
      `<th>Type</th>${COLUMNS.map(([c]) => `<th>${c}</th>`).join("")}</tr>` +
      `</thead><tbody>` +
      rows
        .map((b) => {
          const on = chosen.has(String(b.id));
          return (
            `<tr data-id="${b.id}"${on ? ' class="on"' : ""}><td>` +
            `<input type="checkbox" data-id="${b.id}" ` +
            `aria-label="Draw ${esc(b.name)}"${on ? " checked" : ""}></td>` +
            `<td>${esc(b.name)}</td><td>${esc(b.classification)}</td>` +
            COLUMNS.map(([, re]) => {
              const n = count(b, re);
              return `<td class="n">${n || ""}</td>`;
            }).join("") +
            "</tr>"
          );
        })
        .join("") +
      "</tbody></table>";
    $("ex-table-title").textContent =
      `All biosamples and their data (${table.length})`;
    renderBio();
  }
  $("ex-table-filter").addEventListener("input", renderTable);
  // A tick (or a click anywhere on the row) adds or removes the biosample.
  $("ex-table").addEventListener("click", (ev) => {
    const row = ev.target.closest("tr[data-id]");
    if (!row) return;
    const id = row.dataset.id,
      b = table.find((x) => String(x.id) === id);
    if (chosen.has(id)) {
      chosen.delete(id);
      renderBio();
      tickCell(Number(id), false);
    } else addBiosample(b);
    renderTable();
  });

  // ---- data sources
  // -------------------------------------------------------------------------
  // Every set the figure can draw, one list per data source under the source's
  // own sample names (/api/explore/regulatory/sources). The ticked sets are
  // drawn (set_ids). Ticking a biosample above ticks, in every source, its sets
  // of the types ticked on the left, as many per type as asked, the preferred
  // first (rank: the newest signal file, untreated samples ...).
  let sources = [];
  const selected = new Set(); // set ids
  // the tree nodes opened with their +
  const expanded = new Set(["src:genome_wide"]);
  const perSample = () =>
    [...selected].filter(
      (id) => !(sources[0]?.sets || []).some((s) => s.id === id),
    ).length;
  function tickCell(cellId, on) {
    let refused = 0;
    for (const b of sources.slice(1)) {
      for (const s of b.sets) {
        if (s.cell_id !== cellId) continue;
        if (!on) {
          selected.delete(s.id);
          continue;
        }
        const o = typeOpts[s.type];
        // "per biosample" 0: this type is not added
        if (!o || s.rank >= o.sets) continue;
        if (perSample() >= MAX_SETS) {
          refused++;
          continue;
        }
        selected.add(s.id);
      }
    }
    renderBig(refused ? `At most ${MAX_SETS}: ${refused} not ticked` : "");
  }
  // The big table, a tree: source, data type (sources of one type skip this
  // level), sample as the source names it, and its sets when it has several (an
  // ENCODE biosample's files). Every level has a + to open the next and a tick
  // for everything under it (half ticked when only some are); the last level is
  // one set. A data type's row holds its options: how many of a biosample's
  // sets ticking the biosample adds (0: none), and for links the lowest score
  // kept. A filter opens every level holding a matching set.
  const blockCount = (ids) =>
    `${ids.filter((i) => selected.has(i)).length} of ${ids.length} ticked`;
  const nodeSets = new Map(); // node id -> the set ids under it (as last drawn)
  const nodeRm = new Map(); // Roadmap node id -> the epigenome ids under it
  // data type key -> {label, kind, note, category} (from
  // /api/explore/regulatory/types)
  const typeMeta = {};
  function typeOptions(key) {
    const t = typeMeta[key],
      o = typeOpts[key];
    if (!t || !o) return "";
    return (
      ` <label class="ex-big-opt">per biosample <input type="number" ` +
      `class="ex-num" min="0" max="50" value="${o.sets}" data-type="${key}" ` +
      `data-opt="sets"></label>` +
      (t.kind === "link"
        ? ` <label class="ex-big-opt">lowest score <input type="text" ` +
          `class="ex-num" data-type="${key}" data-opt="min" ` +
          `inputmode="decimal" placeholder="any" value="${esc(o.min)}"></label>`
        : "") +
      (t.note ? ` <span class="muted ex-big-note">${esc(t.note)}</span>` : "")
    );
  }
  function renderBig(note = "") {
    const f = $("ex-big-filter").value.trim().toLowerCase();
    const match = (s) =>
      !f ||
      (
        `${s.sample} ${s.source} ${s.type_label} ${s.accession} ` +
        `${s.experiment} ${s.cell} ${s.description}`
      )
        .toLowerCase()
        .includes(f);
    const isOpen = (id) => expanded.has(id) || !!f;
    const out = [],
      // the rows, and each row's category (merged into one cell below)
      cats = [];
    nodeSets.clear();
    // a group's box: ticked when every set under it is, half when some are
    const tickState = (n, total) =>
      (n && n === total ? " checked" : "") +
      (n && n < total ? ' data-some="1"' : "");
    const group = (id, depth, label, sets, extra = "") => {
      const ids = sets.map((s) => s.id),
        n = ids.filter((i) => selected.has(i)).length;
      nodeSets.set(id, ids);
      cats.push(category);
      out.push(
        `<tr class="ex-big-grp ex-d${depth} @@BAND@@" ` +
          `data-node="${esc(id)}">@@CAT@@` +
          `<td><button type="button" class="ex-plus" ` +
          `aria-label="${isOpen(id) ? "Close" : "Open"}">` +
          `${isOpen(id) ? "▾" : "▸"}</button></td>` +
          `<td><input type="checkbox" data-group="${esc(id)}"` +
          tickState(n, ids.length) +
          ` aria-label="Tick all under ${esc(label)}"></td>` +
          `<td class="ex-big-name" colspan="4">${
            depth ? esc(label) : `<b>${esc(label)}</b>`
          } <span class="muted">${blockCount(ids)}</span>${extra}</td></tr>`,
      );
      return isOpen(id);
    };
    const leaf = (s, depth, name) =>
      cats.push(category) &&
      out.push(
        `<tr data-set="${s.id}" class="ex-big-set ` +
          `ex-d${depth}${selected.has(s.id) ? " on" : ""} @@BAND@@">` +
          `@@CAT@@<td></td>` +
          `<td><input type="checkbox"` +
          `${selected.has(s.id) ? " checked" : ""} ` +
          `aria-label="Draw ${esc(name)}"></td>` +
          `<td class="ex-big-name" title="${esc(name)}">${esc(name)}</td>` +
          `<td>${esc(s.accession)}</td><td>${esc(s.experiment)}</td>` +
          `<td>${esc(s.cell)}</td></tr>`,
      );
    const ticked = (list) => list.some((s) => selected.has(s.id));
    // the kind of evidence of the source being drawn (its types' category)
    let category = "";
    const roadmapRows = () => {
      // Roadmap ChromHMM: source, Roadmap's groups, its epigenomes
      category = "Chromatin states";
      const hits = roadmapList.filter(
        (r) =>
          !f ||
          `${r.eid} ${r.name} ${r.group} roadmap chromhmm`
            .toLowerCase()
            .includes(f),
      );
      if (f && !hits.length) return;
      const eids = hits.map((r) => r.eid);
      nodeRm.set("rm:src", eids);
      if (
        !rmGroup(
          "rm:src",
          0,
          "Roadmap Epigenomics: ChromHMM 25-state (imputed)",
          eids,
        )
      )
        return;
      for (const g of [...new Set(hits.map((r) => r.group))]) {
        // Roadmap's own group order
        const own = hits.filter((r) => r.group === g);
        nodeRm.set(
          `rmg:${g}`,
          own.map((r) => r.eid),
        );
        if (
          !rmGroup(
            `rmg:${g}`,
            1,
            g,
            own.map((r) => r.eid),
          )
        )
          continue;
        for (const r of own) {
          const on = roadmapChosen.has(r.eid);
          cats.push(category);
          out.push(
            `<tr data-rm="${esc(r.eid)}" class="ex-big-set ` +
              `ex-d2${on ? " on" : ""} @@BAND@@">@@CAT@@<td></td>` +
              `<td><input type="checkbox"${on ? " checked" : ""} ` +
              `aria-label="Draw ${esc(r.name)}"></td>` +
              `<td class="ex-big-name" title="${esc(r.name)}">` +
              `${esc(r.name)}</td><td>${esc(r.eid)}</td><td></td><td></td>` +
              `</tr>`,
          );
        }
      }
    };
    const rmGroup = (id, depth, label, eids) => {
      const n = eids.filter((e) => roadmapChosen.has(e)).length;
      cats.push(category);
      out.push(
        `<tr class="ex-big-grp ex-d${depth} @@BAND@@" ` +
          `data-node="${esc(id)}">@@CAT@@` +
          `<td><button type="button" class="ex-plus" ` +
          `aria-label="${isOpen(id) ? "Close" : "Open"}">` +
          `${isOpen(id) ? "▾" : "▸"}</button></td>` +
          `<td><input type="checkbox" data-group="${esc(id)}"` +
          tickState(n, eids.length) +
          ` aria-label="Tick all under ${esc(label)}"></td>` +
          `<td class="ex-big-name" colspan="4">${
            depth ? esc(label) : `<b>${esc(label)}</b>`
          } <span class="muted">${n} of ${eids.length} ticked</span></td></tr>`,
      );
      return isOpen(id);
    };
    nodeRm.clear();
    for (const b of sources) {
      if (b.key !== "genome_wide" && b.key !== "encode_signal" && !nodeRm.size)
        roadmapRows();
      category = b.types.length
        ? typeMeta[b.types[0]]?.category || ""
        : "Genome-wide";
      const hits = b.sets.filter(match);
      if (f && !hits.length) continue;
      const single = b.types.length === 1 ? b.types[0] : null;
      if (
        !group(
          `src:${b.key}`,
          0,
          b.title,
          hits,
          single ? typeOptions(single) : "",
        )
      )
        continue;
      if (!b.types.length) {
        // genome-wide tracks: one set each
        for (const s of hits) leaf(s, 1, s.source);
        continue;
      }
      for (const key of single ? [single] : b.types) {
        const own = hits.filter((s) => s.type === key);
        let depth = 1;
        if (!single) {
          if (f && !own.length) continue;
          if (
            !group(
              `typ:${b.key}|${key}`,
              1,
              `${typeMeta[key]?.label || key}`,
              own,
              typeOptions(key),
            )
          )
            continue;
          depth = 2;
        }
        const bySample = new Map();
        for (const s of own)
          (
            bySample.get(s.sample) || bySample.set(s.sample, []).get(s.sample)
          ).push(s);
        const samples = [...bySample].sort(
          (x, y) => ticked(y[1]) - ticked(x[1]),
        ); // samples with ticks first
        for (const [sample, list] of samples) {
          if (list.length === 1) {
            leaf(list[0], depth, sample);
            continue;
          }
          if (!group(`smp:${b.key}|${key}|${sample}`, depth, sample, list))
            continue;
          // one sample, several sets: each named as the source describes it
          // (donor, treatment)
          for (const s of [...list].sort(
            (x, y) => selected.has(y.id) - selected.has(x.id),
          ))
            leaf(s, depth + 1, s.description || s.sample);
        }
      }
    }
    // One category cell per run of rows of that category (as merged cells), the
    // runs on alternating grey and white.
    let band = -1;
    const html = out
      .map((row, i) => {
        const first = i === 0 || cats[i] !== cats[i - 1];
        if (first) band++;
        let n = 1;
        while (first && i + n < cats.length && cats[i + n] === cats[i]) n++;
        return row
          .replace("@@BAND@@", band % 2 ? "ex-band-b" : "ex-band-a")
          .replace(
            "@@CAT@@",
            first
              ? `<td class="ex-big-cat" rowspan="${n}">${esc(cats[i])}</td>`
              : "",
          );
      })
      .join("");
    $("ex-big").innerHTML =
      `<table class="ex-big-fixed"><colgroup><col class="c-cat">` +
      `<col class="c-plus"><col class="c-tick"><col>` +
      `<col class="c-acc"><col class="c-exp"><col class="c-cell"></colgroup>` +
      `<thead><tr><th>Category</th><th></th><th></th>` +
      `<th title="Each sample as its source names it">` +
      `Source, data type, sample</th><th>Accession</th>` +
      `<th>Experiment</th><th>Cell (harmonized)</th></tr></thead>` +
      `<tbody>${html}</tbody></table>`;
    for (const box of $("ex-big").querySelectorAll("input[data-some]"))
      box.indeterminate = true;
    $("ex-sets-count").textContent =
      `${perSample()} sets ticked below the genome-wide tracks (at ` +
      `most ${MAX_SETS}), ` +
      `${roadmapChosen.size} Roadmap epigenomes (at most ${MAX_ROADMAP})` +
      (note ? `. ${note}` : "");
  }
  $("ex-big-filter").addEventListener("input", () => renderBig());
  // Two tabs choose sets: by data source (the tree) and by biosample (ticks a
  // biosample's sets in every source). Both add to one choice; the tree always
  // shows every ticked set.
  for (const tab of document.querySelectorAll(".ex-tab")) {
    tab.addEventListener("click", () => {
      for (const t of document.querySelectorAll(".ex-tab")) {
        const on = t === tab;
        t.classList.toggle("on", on);
        t.setAttribute("aria-selected", on ? "true" : "false");
        $(t.dataset.panel).hidden = !on;
      }
      if (tab.dataset.panel === "ex-panel-sources") renderBig();
    });
  }
  $("ex-big").addEventListener("click", (ev) => {
    // a data type's options: handled on change
    if (ev.target.closest(".ex-big-opt")) return;
    const node = ev.target.closest("tr[data-node]");
    if (node) {
      const id = node.dataset.node;
      if (ev.target.matches("input[data-group]") && nodeRm.has(id)) {
        // Roadmap: its epigenomes
        const eids = nodeRm.get(id),
          all = eids.every((e) => roadmapChosen.has(e));
        if (all) {
          for (const e of eids) roadmapChosen.delete(e);
          return renderBig();
        }
        const adding = eids.filter((e) => !roadmapChosen.has(e)).length;
        if (roadmapChosen.size + adding > MAX_ROADMAP)
          return renderBig(
            `${adding} epigenomes would pass the limit of ${MAX_ROADMAP}: ` +
              `open it and tick fewer`,
          );
        for (const r of roadmapList.filter((x) => eids.includes(x.eid)))
          roadmapChosen.set(r.eid, `${r.eid} ${r.name}`);
        return renderBig();
      }
      if (ev.target.matches("input[data-group]")) {
        // tick or untick everything under it
        const ids = nodeSets.get(id) || [],
          all = ids.every((i) => selected.has(i));
        if (all) {
          for (const i of ids) selected.delete(i);
          return renderBig();
        }
        const genomeWide = new Set((sources[0]?.sets || []).map((s) => s.id));
        const adding = ids.filter(
          (i) => !selected.has(i) && !genomeWide.has(i),
        ).length;
        if (perSample() + adding > MAX_SETS)
          return renderBig(
            `${adding} sets would pass the limit of ${MAX_SETS}: open it ` +
              `and tick fewer`,
          );
        for (const i of ids) selected.add(i);
        return renderBig();
      }
      if (expanded.has(id)) expanded.delete(id);
      else expanded.add(id); // the + or the row: open or close
      return renderBig();
    }
    const rm = ev.target.closest("tr[data-rm]");
    if (rm) {
      const r = roadmapList.find((x) => x.eid === rm.dataset.rm);
      if (roadmapChosen.has(r.eid)) roadmapChosen.delete(r.eid);
      else if (roadmapChosen.size >= MAX_ROADMAP)
        return renderBig(`At most ${MAX_ROADMAP} Roadmap epigenomes`);
      else roadmapChosen.set(r.eid, `${r.eid} ${r.name}`);
      return renderBig();
    }
    const row = ev.target.closest("tr[data-set]");
    if (!row) return;
    const id = Number(row.dataset.set),
      block = sources.find((b) => b.sets.some((s) => s.id === id));
    if (selected.has(id)) selected.delete(id);
    else if (block.key !== "genome_wide" && perSample() >= MAX_SETS)
      return renderBig(`At most ${MAX_SETS}: untick one first`);
    else selected.add(id);
    renderBig();
  });
  $("ex-big").addEventListener("change", (ev) => {
    const el = ev.target,
      o = typeOpts[el.dataset.type];
    if (!o) return;
    if (el.dataset.opt === "sets")
      o.sets = Math.max(0, parseInt(el.value || "0", 10));
    if (el.dataset.opt === "min") o.min = el.value.trim();
  });

  // ---- Roadmap epigenomes
  // ---------------------------------------------------------------------
  // Chosen in the big table (category Chromatin states), by Roadmap id (E116)
  // under Roadmap's names and groups; drawn as one block, never merged with the
  // harmonized biosamples.
  const roadmapChosen = new Map(); // eid -> name
  let roadmapList = [];
  // a whole Roadmap group fits; each epigenome is one thin track
  const MAX_ROADMAP = 60;
  const roadmapReady = Explore.getJSON("/api/explore/regulatory/roadmap").then(
    (rows) => {
      roadmapList = Array.isArray(rows) ? rows : [];
      // GM12878 Lymphoblastoid Cells, beside the default GM12878
      const e116 = roadmapList.find((r) => r.eid === "E116");
      if (e116) roadmapChosen.set(e116.eid, `${e116.eid} ${e116.name}`);
    },
  );

  // Starting view: GTEx whole blood eQTLs and GM12878; more biosamples are
  // added from the list. The data-type table and the source lists are there
  // from the start. Default: every genome-wide track, and GM12878's sets.
  const ready = Promise.all([
    pick.ready,
    gpick.ready,
    Explore.getJSON("/api/explore/regulatory/biosamples"),
    roadmapReady,
    Explore.getJSON("/api/explore/regulatory/types"),
    Explore.getJSON("/api/explore/regulatory/sources"),
  ]).then(([, , rows, , types, blocks]) => {
    table = Array.isArray(rows) ? rows : [];
    buildTypes(Array.isArray(types) ? types : []);
    sources = Array.isArray(blocks) ? blocks : [];
    for (const s of sources[0]?.sets || []) selected.add(s.id);
    if (pick.key())
      addQtl(
        pick.key(),
        `GTEx_v10 eQTL ${selectedText(qbox.querySelector(".ex-context"))}`,
      );
    addBiosample(table.find((b) => b.name === "GM12878"));
    renderTable();
    renderBig();
  });

  // ---- per data type options
  // ------------------------------------------------------------------ From
  // /api/explore/regulatory/types; edited in the big table's data type rows.
  // Sent with each Draw: min_score=type:x (and the ticked sets, set_ids).
  const typeOpts = {}; // key -> {show, sets, min}
  let typesBuilt = false;
  function buildTypes(types) {
    // each type's options (edited in the big table) and its label
    if (typesBuilt) return;
    typesBuilt = true;
    for (const t of types) {
      typeOpts[t.key] = { sets: t.sets, min: "" };
      typeMeta[t.key] = {
        label: t.label,
        kind: t.kind,
        note: t.note,
        category: t.category,
      };
    }
  }
  function typeParams() {
    const e = Object.entries(typeOpts);
    return {
      min_score: e
        .filter(([, o]) => o.min !== "" && !Number.isNaN(Number(o.min)))
        .map(([k, o]) => `${k}:${Number(o.min)}`)
        .join(","),
      set_ids: selected.size ? [...selected].join(",") : "none",
    };
  }
  $("ex-scale").addEventListener("change", () => {
    if (last) render(...last);
  });

  // ---- hiding tracks and zooming
  // -------------------------------------------------------------- Tracks the
  // user closed (×), by id: "genes", "qtl:<key>", "pip:<key>", "gwas", "tf",
  // "set:<regulatory set id>", "blk:<source block key>" (a whole block) or
  // "rm:<Roadmap id>". Closing only redraws.
  const hidden = new Set();
  // The colour keys of the figure on screen, and the floating box that shows
  // one.
  let legends = {};
  function showLegend(key, event) {
    const lg = legends[key];
    let box = $("ex-legend-pop");
    if (!box) {
      box = document.createElement("div");
      box.id = "ex-legend-pop";
      box.className = "ex-legend-pop";
      box.setAttribute("role", "dialog");
      document.body.appendChild(box);
      document.addEventListener("click", (e) => {
        if (
          !box.hidden &&
          !box.contains(e.target) &&
          !e.target.closest?.(".annotation")
        )
          box.hidden = true;
      });
      document.addEventListener("keydown", (e) => {
        if (e.key === "Escape") box.hidden = true;
      });
    }
    if (!lg) return;
    box.innerHTML =
      `<div class="ex-legend-pop-head"><b>${esc(lg.title)}</b>` +
      `<button type="button" aria-label="Close">×</button></div>` +
      `<div class="ex-legend-pop-body">${
        lg.body || `<span class="muted">None in this window.</span>`
      }</div>`;
    box.querySelector("button").addEventListener("click", () => {
      box.hidden = true;
    });
    box.hidden = false;
    const x = (event?.pageX ?? 200) - 330,
      y = (event?.pageY ?? 200) + 12;
    box.style.left = `${Math.max(8, x)}px`;
    box.style.top = `${y}px`;
  }
  let last = null; // [data, element] of the figure on screen
  // the gene a zoomed region came from (kept until the locus is retyped)
  let contextGene = null;
  // The guide line: a dashed line through every track at one position, to line
  // signals up. Default: the gene's TSS, or a region's centre; a click on the
  // figure moves it; it is reset when the locus is retyped, and kept on zoom
  // while it stays inside the window.
  let guide = null;
  $("ex-guide").addEventListener("change", () => {
    if (last) render(...last);
  });
  // Every transcript or only the canonical ones: fetched again for the same
  // window.
  $("ex-all-tx").addEventListener("change", () => {
    if (last) $("ex-form").requestSubmit();
  });
  function defaultGuide(data) {
    const w = data.window,
      g = data.genes;
    if (w.variant) return w.variant.position; // a variant: the line through it
    const i = w.gene ? g.symbol.indexOf(w.gene.symbol) : -1;
    if (i >= 0) return g.strand[i] === "-" ? g.end[i] : g.start[i];
    return Math.round((w.start + w.end) / 2);
  }
  const MAX_SPAN = 10_000_000,
    MIN_SPAN = 1_000; // as locusview/explore/pairdata.py
  // Draw the region start-end of the window's chromosome, keeping the focus
  // variant where it was.
  function drawRegion(start, end) {
    const w = last[0].window;
    if (w.gene) contextGene = w.gene.symbol;
    $("ex-locus").value =
      `chr${w.chrom}:${start.toLocaleString()}-${end.toLocaleString()}`;
    if (!$("ex-focus").value.trim() && last[0].focus)
      $("ex-focus").value = String(last[0].focus);
    $("ex-form").requestSubmit();
  }
  // Zoom around the window's centre by `factor` (< 1 in, > 1 out).
  function zoom(factor) {
    if (!last) return;
    const w = last[0].window,
      centre = (w.start + w.end) / 2;
    const half =
      Math.min(MAX_SPAN, Math.max(MIN_SPAN, (w.end - w.start) * factor)) / 2;
    drawRegion(
      Math.max(0, Math.round(centre - half)),
      Math.round(centre + half),
    );
  }
  // Drag the figure sideways to move along the chromosome: the tracks follow
  // the pointer, and on release the shifted window is drawn (as a zoom is). A
  // press that moves less than 4 px stays a click. Set up once per page; the
  // listeners read the figure as last drawn.
  let panDrag = null,
    panDragged = false;
  // a press on the plot area, not on a × or a link
  function onPlotArea(el, ev) {
    const xa = el._fullLayout && el._fullLayout.xaxis;
    if (!xa || ev.target.closest(".annotation, a")) return false;
    const px = ev.clientX - el.getBoundingClientRect().left - xa._offset;
    return px >= 0 && px <= xa._length;
  }
  function enablePan(el) {
    if (el.dataset.pan) return;
    el.dataset.pan = "1";
    // Capture phase, before Plotly's own drag handling on the plot area,
    // which is kept from starting: it covers the page and takes the moves.
    el.addEventListener(
      "mousedown",
      (ev) => {
        if (ev.button !== 0 || !onPlotArea(el, ev)) return;
        ev.stopPropagation();
        ev.preventDefault(); // no text selection while dragging
      },
      true,
    );
    el.addEventListener(
      "pointerdown",
      (ev) => {
        if (ev.button !== 0 || !onPlotArea(el, ev)) return;
        const xa = el._fullLayout.xaxis,
          range = [...xa.range];
        panDrag = {
          x: ev.clientX,
          lastX: ev.clientX,
          range,
          mbPerPx: (range[1] - range[0]) / xa._length,
          moved: false,
          frame: 0,
        };
      },
      true,
    );
    // on the window: the moves count wherever the pointer goes
    window.addEventListener("pointermove", (ev) => {
      if (!panDrag) return;
      const dx = ev.clientX - panDrag.x;
      panDrag.lastX = ev.clientX;
      if (!panDrag.moved) {
        if (Math.abs(dx) < 4) return;
        panDrag.moved = true;
        el.classList.add("ex-panning");
      }
      const shift = dx * panDrag.mbPerPx,
        [a, b] = panDrag.range;
      cancelAnimationFrame(panDrag.frame);
      panDrag.frame = requestAnimationFrame(() =>
        Plotly.relayout(el, { "xaxis.range": [a - shift, b - shift] }),
      );
    });
    const end = () => {
      if (!panDrag) return;
      const done = panDrag;
      panDrag = null;
      cancelAnimationFrame(done.frame);
      el.classList.remove("ex-panning");
      if (!done.moved) return;
      panDragged = true;
      // the click that ends a drag lands on the figure only if released
      // over it
      setTimeout(() => (panDragged = false), 0);
      pan(-Math.round((done.lastX - done.x) * done.mbPerPx * 1e6));
    };
    window.addEventListener("pointerup", end);
    window.addEventListener("pointercancel", end);
  }
  // Move the window by `shift` bp (> 0: right), keeping its span.
  function pan(shift) {
    if (!last || !shift) return;
    const w = last[0].window;
    const start = Math.max(0, w.start + shift);
    drawRegion(start, start + (w.end - w.start));
  }
  for (const b of document.querySelectorAll("[data-zoom]"))
    b.addEventListener("click", () => zoom(Number(b.dataset.zoom)));
  // Move the guide line to a gene (its TSS), a variant (rsID, variant id) or a
  // position (a number on this chromosome, or chr16:53767042), when it is
  // inside the window drawn.
  $("ex-guide-form").addEventListener("submit", async (ev) => {
    ev.preventDefault();
    const q = $("ex-guide-to").value.trim(),
      msg = $("ex-guide-msg");
    if (!q) return;
    if (!last) {
      msg.textContent = "Visualize a figure first.";
      return;
    }
    const w = last[0].window,
      n = q.replace(/,/g, "");
    let where;
    if (/^\d+$/.test(n))
      where = {
        chrom: w.chrom,
        position: Number(n),
        label: `chr${w.chrom}:${Explore.fmt(n)}`,
      };
    else {
      const resp = await fetch(
        `/api/explore/regulatory/locate?q=${encodeURIComponent(q)}`,
      );
      const d = await resp.json();
      if (!resp.ok) {
        msg.textContent = d.error || "Not found.";
        return;
      }
      where = d;
    }
    if (
      String(where.chrom) !== String(w.chrom) ||
      where.position < w.start ||
      where.position > w.end
    ) {
      msg.textContent =
        `${where.label} ` +
        `(chr${where.chrom}:${Explore.fmt(where.position)}) is outside this ` +
        `window.`;
      return;
    }
    guide = where.position;
    $("ex-guide").checked = true;
    msg.textContent = `at ${where.label}`;
    render(...last);
  });

  // Whose data a track is, in one short line: the project (ENCODE4, Roadmap,
  // GGR, community ...) or, for ABC, the data the model was run on.
  function projectLine(t) {
    const p = t.project || "";
    const m = p.match(/input data: (.+)$/);
    return m ? `input data: ${m[1]}` : p;
  }

  // A link set's second label line: its sample as the source itself names it
  // (left out when that is just the group's name). ABC: the CellType
  // ("GM12878-Roadmap"); PCHi-C: the paper's sample code ("GM", "Mon"); scE2G:
  // the dataset folder and cell type at data.broadinstitute.org ("K562_Xu",
  // "BMMC_22_Cell_Types/CD14_pos_Mono"); SCREEN: the assay and ENCODE
  // experiment; ENCODE files: the file accession. SCREEN gets two lines: its
  // biosample as SCREEN shows it (with donor and treatment), then the assay and
  // experiment.
  function nativeName(t, group) {
    const keep = (name) => (name && name !== group ? name : "");
    if (/^scE2G/.test(t.source))
      return [keep((t.accession || "").replace(/\/$/, ""))];
    if (/loops \(ENCODE portal\)$/.test(t.source))
      return [
        [t.accession, t.experiment && `experiment ${t.experiment}`]
          .filter(Boolean)
          .join(", "),
      ];
    if (/^SCREEN/.test(t.source)) {
      // SCREEN's own Biosample, as written in its file, then the assay and
      // experiment
      return [
        keep(t.biosample || ""),
        [t.assay, t.accession].filter(Boolean).join(" "),
      ];
    }
    return [keep(t.accession || t.biosample || "")];
  }

  // ---- drawing -----------------------------------------------------------
  const mb = (bp) => bp / 1e6;
  // An arc (quadratic Bezier) from x1 to x2 standing on `base`, its apex `h` px
  // above (y grows down).
  function arc(xs, ys, x1, x2, base, h) {
    for (let i = 0; i <= 16; i += 1) {
      const t = i / 16;
      xs.push(
        (1 - t) * (1 - t) * x1 + 2 * t * (1 - t) * ((x1 + x2) / 2) + t * t * x2,
      );
      ys.push(base - 2 * t * (1 - t) * 2 * h);
    }
    xs.push(null);
    ys.push(null);
  }

  // The focus variant's annotation under the figure, one line per allele
  // pair: region, gene, pLoF, regulatory features, gnomAD AF and scores.
  function focusNote(data, w) {
    const notes = data.focus_annotations || [];
    if (!notes.length) return "";
    const af = (f) =>
      f == null ? "–" : f >= 0.001 || f === 0 ? f : f.toExponential(1);
    const line = (a) => {
      const g = a.gene;
      const parts = [
        (a.region || "") + (a.region_detail ? ` (${a.region_detail})` : ""),
        g
          ? g.relation === "in"
            ? `in ${g.symbols.join(", ")}`
            : `nearest protein-coding gene ${g.symbols[0]}, ` +
              `${Explore.fmt(g.distance)} bp away`
          : "",
        a.lof ? (a.lof === "HC" ? "pLoF" : "pLoF (low confidence)") : "",
        (a.elements || []).join(", "),
        a.in_gnomad
          ? `gnomAD AF ${af(a.gnomad_af)}` +
            (a.gnomad_grpmax
              ? ` (highest in ${a.gnomad_grpmax}: ` +
                `${af(a.gnomad_af_grpmax)})`
              : "")
          : "not in gnomAD",
        a.cadd_phred != null ? `CADD ${a.cadd_phred.toFixed(1)}` : "",
        a.clinvar ? `ClinVar ${a.clinvar.replace(/,/g, ", ")}` : "",
      ].filter(Boolean);
      return `<b>${esc(a.ref)}&gt;${esc(a.alt)}</b>: ${esc(parts.join("; "))}`;
    };
    const src = data.annotation_sources || {};
    return (
      `<p class="ex-focus-note">Focus variant ` +
      `chr${w.chrom}:${Explore.fmt(data.focus)}: ` +
      `${notes.map(line).join("<br>")}<br><span class="muted">Sources: ` +
      esc(
        `region: ${src.region}; gene: ${src.gene}; pLoF: ${src.lof}; ` +
          `regulatory features: ${src.elements}; frequency: ` +
          `${src.gnomad_af}; ${src.cadd_phred}; ${src.clinvar}.`,
      ) +
      "</span></p>"
    );
  }

  Explore.setup({
    endpoint: "/api/explore/regulatory",
    downloadName(d) {
      if (!d) return "regulatory";
      const w = d.window;
      const where = w.gene
        ? w.gene.symbol
        : w.variant
          ? w.variant.rsid || `chr${w.chrom}_${w.variant.position}`
          : `chr${w.chrom}_${w.start}_${w.end}`;
      return `regulatory_${where}`;
    },
    // the box takes a gene or a variant (rsID, variant id, chrom:position)
    variants: true,
    ready,
    collect: () => {
      const out = {
        qtl: [...qtls.keys()].join(","),
        roadmap: [...roadmapChosen.keys()].join(","),
        eqtl_p: $("ex-eqtl-p").value.trim(),
        focus: $("ex-focus").value.trim().replace(/,/g, ""),
      };
      if ($("ex-gwas-on").checked && gpick.key()) out.gwas = gpick.key();
      if (!out.qtl && !selected.size && !out.gwas && !out.roadmap)
        return {
          error:
            "Add a QTL context, a GWAS, a data set or a Roadmap epigenome.",
        };
      return out;
    },
    onData: () => {},
    extraParams: () => ({
      ...(contextGene ? { context_gene: contextGene } : {}),
      ...typeParams(),
      ...($("ex-all-tx").checked ? { transcripts: "all" } : {}),
    }),
    onLocusChange: () => {
      contextGene = null;
      guide = null;
    },
    isEmpty: () => false,
    describe(data) {
      const w = data.window;
      const v = w.variant;
      const vname = v
        ? [v.rsid, v.variant_id || `chr${v.chrom}:${Explore.fmt(v.position)}`]
            .filter(Boolean)
            .join(", ")
        : "";
      const around = v
        ? ` (${vname} ±${Explore.span(w.half_window)})`
        : w.gene
          ? w.half_window
            ? ` (${w.gene.symbol} start ±${Explore.span(w.half_window)})`
            : ` (around ${w.gene.symbol})`
          : "";
      const where =
        `chr${w.chrom}:${Explore.fmt(w.start)}–${Explore.fmt(w.end)}` + around;
      const bp = w.end - w.start,
        size =
          bp >= 995_000
            ? `${+(bp / 1e6).toFixed(2)} Mb`
            : `${Math.round(bp / 1e3)} kb`;
      return (
        `Window ${where}, ${size}.` +
        (data.focus
          ? ` Focus variant at chr${w.chrom}:${Explore.fmt(data.focus)}.`
          : "") +
        ` ${data.groups.reduce((n, g) => n + g.tracks.length, 0)} data sets ` +
        `in ${data.groups.length} sources.`
      );
    },
    draw(data, el) {
      last = [data, el];
      buildTypes(data.types || []);
      if (guide == null || guide < data.window.start || guide > data.window.end)
        guide = defaultGuide(data);
      render(data, el);
    },
  });

  // Redraw the figure on screen when the window's width changes (it fills its
  // box).
  let resizeTimer = null,
    lastWidth = window.innerWidth;
  window.addEventListener("resize", () => {
    if (window.innerWidth === lastWidth) return;
    lastWidth = window.innerWidth;
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => {
      if (last) render(...last);
    }, 200);
  });
  function render(data, el) {
    {
      const w = data.window,
        span = w.end - w.start,
        bins = data.bins;
      // As wide as its box (the width of the tables above), redrawn when the
      // window changes. The left margin is a category column, then the sample
      // column and track labels; on a narrow screen both are a little narrower,
      // so the tracks keep their room.
      const plotWidth = Math.max(860, Math.floor(el.clientWidth - 18));
      const wide = plotWidth >= 1300;
      const catCol = wide ? 150 : 130,
        labelCol = wide ? 300 : 240,
        right = wide ? 130 : 110,
        left = catCol + labelCol;
      const pw = plotWidth - left - right,
        X_CAT = -left / pw,
        X_SAMPLE = -labelCol / pw;
      const bpPerPx = span / (plotWidth - left - right);
      const font = { family: Explore.PLOT_FONT, color: "#334155", size: 11 };
      const traces = [],
        annotations = [],
        shapes = [];
      let y = 6; // the next free pixel row, from the top
      // A track's name at its left; long lines are cut (the hover and the
      // version list keep them whole).
      const maxLabel = wide ? 46 : 36;
      const cut = (text) =>
        text.length > maxLabel ? `${text.slice(0, maxLabel - 2)}…` : text;
      const label = (lines, top, h) =>
        annotations.push({
          xref: "paper",
          yref: "y",
          x: 0,
          y: top + h / 2,
          xanchor: "right",
          xshift: -8,
          align: "right",
          showarrow: false,
          text: lines.filter(Boolean).map(cut).join("<br>"),
          font: { ...font, size: 10.5 },
        });
      // A × at a track's right: clicking it hides the track (see hidden above).
      const close = (id, top, h) =>
        annotations.push({
          name: id,
          captureevents: true,
          xref: "paper",
          yref: "y",
          x: 1,
          y: top + h / 2 + (h >= 30 ? 6 : 0),
          xanchor: "left",
          xshift: 8,
          showarrow: false,
          hovertext: "Hide this track",
          font: { ...font, size: 14, color: "#cbd5e1" },
          text: "×",
        });
      const rule = (yy) =>
        shapes.push({
          type: "line",
          xref: "paper",
          x0: 0,
          x1: 1,
          yref: "y",
          y0: yy,
          y1: yy,
          line: { color: "#eef2f7", width: 1 },
        });
      const versions = [];
      const note = (t) => {
        if (t.version)
          versions.push(
            `${t.source}${t.biosample ? ` ${t.biosample}` : ""}: ${t.version}`,
          );
      };
      // Across every biosample drawn: each link type's score range (arc shade)
      // and each assay's signal maximum (the shared scale), so tracks of one
      // type read on one scale.
      const shownTracks = data.groups
        .filter((grp) => !hidden.has(`blk:${grp.block.key}`))
        .flatMap((grp) => grp.tracks)
        .filter((t) => !hidden.has(`set:${t.set_id}`));
      // A link set with no data type (the annotations on top) gets its own
      // range. CRISPR positives score their effect size, negative (knocking the
      // element down lowers the gene): the more negative, the stronger.
      const rangeKey = (t) => t.type || `set:${t.set_id}`;
      const strengthOf = (t, v) => (t.source === "CRISPR positives" ? -v : v);
      const typeRange = {},
        assayMax = {};
      for (const t of [
        ...shownTracks,
        ...data.annotation.filter((x) => !hidden.has(`set:${x.set_id}`)),
      ]) {
        if (t.kind === "links")
          for (const raw of t.score)
            if (raw != null) {
              const v = strengthOf(t, raw),
                r = (typeRange[rangeKey(t)] ||= [v, v]);
              r[0] = Math.min(r[0], v);
              r[1] = Math.max(r[1], v);
            }
        if (t.kind === "signal")
          assayMax[t.type] = Math.max(
            assayMax[t.type] || 0,
            ...t.values.map((v) => v || 0),
          );
      }
      // "26 of 89 in window (score ≥ 0.05: 26)", or "300 strongest of 1,204 in
      // window".
      const linkCount = (t) => {
        const n = t.score.length;
        const base =
          n < (t.min_score != null ? t.n_pass : t.n_window)
            ? `${n} strongest of `
            : `${n} of `;
        return (
          base +
          `${Explore.fmt(t.n_window)} in window` +
          (t.min_score != null
            ? `, ${Explore.fmt(t.n_pass)} with score ≥ ${t.min_score}`
            : "")
        );
      };

      // Gene models (GENCODE v39): each gene's Ensembl canonical transcript, or
      // every transcript. Introns are a thin line, exons boxes (CDS taller than
      // UTR), an arrow at the TSS. GENCODE's 1-based [start, end] is drawn as
      // [start - 1, end) like every other track. Each model and its label go
      // into the first row where they fit; unnamed genes (ENSG ids) are left
      // out, and the label says how many models there are and how many are
      // drawn.
      const tr = data.transcripts || {
        items: [],
        mode: "canonical",
        n_window: 0,
      };
      const allTx = tr.mode === "all";
      let models = tr.items
        .filter((t) => !/^ENSG\d/.test(t.gene))
        .map((t) => ({ ...t, label: allTx ? t.name : t.gene }));
      if (!models.length) {
        // no transcript table: gene bodies as before
        models = data.genes.symbol
          .map((sym, i) => ({
            gene: sym,
            label: sym,
            name: sym,
            id: data.genes.symbol[i],
            type: "",
            start: data.genes.start[i],
            end: data.genes.end[i],
            strand: data.genes.strand[i],
            cds: null,
            exons: [[data.genes.start[i], data.genes.end[i]]],
            body: true,
          }))
          .filter((m) => !/^ENSG\d/.test(m.gene));
      }
      const showGenes = !hidden.has("genes");
      const maxRows = allTx ? 14 : 6;
      const rowEnds = [],
        modelRow = [];
      models.forEach((m) => {
        const s = Math.max(m.start - 1, w.start),
          e = Math.max(
            Math.min(m.end, w.end),
            s + (m.label.length * 7 + 8) * bpPerPx,
          );
        let r = rowEnds.findIndex((end) => end < s);
        if (r < 0) {
          r = rowEnds.length;
          rowEnds.push(0);
        }
        rowEnds[r] = e + 6 * bpPerPx;
        modelRow.push(r);
      });
      const geneRows = Math.max(1, Math.min(rowEnds.length, maxRows));
      const drawn = models.filter((m, i) => modelRow[i] < geneRows).length;
      const focusGene = w.gene ? w.gene.symbol : null;
      const intron = { x: [], y: [] },
        utr = { x: [], y: [] },
        cds = { x: [], y: [] },
        hov = { x: [], y: [], text: [] };
      const tx = [],
        ty = [],
        ts = [],
        lx = [],
        ly = [],
        ls = [];
      const seg = (o, a, b, yy) => {
        o.x.push(mb(a), mb(b), null);
        o.y.push(yy, yy, null);
      };
      models.forEach((m, i) => {
        if (!showGenes || modelRow[i] >= geneRows) return;
        const yy = y + 16 + modelRow[i] * 26,
          s0 = m.start - 1;
        seg(intron, s0, m.end, yy);
        for (const [a, b] of m.exons) {
          const a0 = a - 1;
          if (m.cds) {
            // the exon's coding part, and the UTR on either side of it
            const c0 = Math.max(a0, m.cds[0] - 1),
              c1 = Math.min(b, m.cds[1]);
            if (c1 > c0) {
              seg(cds, c0, c1, yy);
              if (c0 > a0) seg(utr, a0, c0, yy);
              if (b > c1) seg(utr, c1, b, yy);
            } else seg(utr, a0, b, yy);
          } else seg(m.body ? intron : utr, a0, b, yy);
        }
        const flags = [
          m.mane ? "MANE Select" : "",
          m.canonical ? "Ensembl canonical" : "",
        ]
          .filter(Boolean)
          .join(", ");
        const text = m.body
          ? `${m.gene}<br>chr${w.chrom}:${Explore.fmt(m.start)}–` +
            `${Explore.fmt(m.end)} (${m.strand})`
          : `<b>${m.gene}</b> ${m.name} (${m.id})<br>${m.type}${
              flags ? `; ${flags}` : ""
            }<br>` +
            `chr${w.chrom}:${Explore.fmt(m.start)}–${Explore.fmt(m.end)} ` +
            `(${m.strand}), ${m.exons.length} ` +
            `exon${m.exons.length === 1 ? "" : "s"}` +
            (m.cds
              ? `<br>CDS ${Explore.fmt(m.cds[0])}–${Explore.fmt(m.cds[1])}`
              : "");
        hov.x.push(mb(s0), mb((s0 + m.end) / 2), mb(m.end), null);
        hov.y.push(yy, yy, yy, null);
        hov.text.push(text, text, text, null);
        tx.push(mb(m.strand === "-" ? m.end : s0));
        ty.push(yy);
        ts.push(m.strand === "-" ? "triangle-left" : "triangle-right");
        lx.push(
          mb(
            Math.min(
              Math.max(s0, w.start),
              w.end - (m.label.length * 7 + 6) * bpPerPx,
            ),
          ),
        );
        ly.push(yy - 9);
        ls.push(m.gene === focusGene ? `<b>${m.label}</b>` : m.label);
      });
      const ink = "#111827";
      traces.push({
        type: "scatter",
        mode: "lines",
        x: intron.x,
        y: intron.y,
        hoverinfo: "skip",
        line: { color: ink, width: 1.2 },
        showlegend: false,
      });
      traces.push({
        type: "scatter",
        mode: "lines",
        x: utr.x,
        y: utr.y,
        hoverinfo: "skip",
        line: { color: ink, width: 5 },
        showlegend: false,
      });
      traces.push({
        type: "scatter",
        mode: "lines",
        x: cds.x,
        y: cds.y,
        hoverinfo: "skip",
        line: { color: ink, width: 9 },
        showlegend: false,
      });
      traces.push({
        type: "scatter",
        mode: "lines",
        x: hov.x,
        y: hov.y,
        text: hov.text,
        hovertemplate: "%{text}<extra></extra>",
        line: { color: "rgba(0,0,0,0)", width: 10 },
        showlegend: false,
      });
      traces.push({
        type: "scatter",
        mode: "markers",
        x: tx,
        y: ty,
        hoverinfo: "skip",
        marker: { symbol: ts, size: 8, color: ink },
        showlegend: false,
      });
      traces.push({
        type: "scatter",
        mode: "text",
        x: lx,
        y: ly,
        text: ls,
        textposition: "middle right",
        hoverinfo: "skip",
        textfont: { ...font, size: 10.5, color: ink },
        showlegend: false,
        cliponaxis: false,
      });
      if (showGenes) {
        const what = allTx ? "transcripts" : "genes";
        const capped =
          tr.n_window > tr.items.length
            ? ` (first ${Explore.fmt(tr.items.length)} ` +
              `of ${Explore.fmt(tr.n_window)})`
            : "";
        label(
          [
            allTx
              ? "Genes (GENCODE v39), all transcripts"
              : "Genes (GENCODE v39), canonical transcripts",
            drawn < models.length
              ? `${drawn} of ${models.length} ${what} drawn${capped}`
              : `${models.length} ${what}${capped}`,
          ],
          y,
          geneRows * 26 + 8,
        );
        close("genes", y, geneRows * 26 + 8);
        y += geneRows * 26 + 14;
        rule(y - 3);
      }

      // Arcs between the middles of two intervals; heights grow with distance,
      // darker = stronger.
      function arcs(top, h, color, pairs, texts, strength) {
        const LEVELS = 6,
          base = top + h - 4,
          groups3 = Array.from({ length: LEVELS }, () => ({
            x: [],
            y: [],
            text: [],
          })),
          anchors = { x: [], y: [] };
        pairs.forEach(([a1, b1, a2, b2], j) => {
          const m1 = (a1 + b1) / 2,
            m2 = (a2 + b2) / 2;
          const height =
            6 + (h - 14) * Math.sqrt(Math.min(1, Math.abs(m2 - m1) / span));
          const bin =
              groups3[
                Math.min(
                  LEVELS - 1,
                  Math.floor(Math.max(0, strength[j]) * LEVELS),
                )
              ],
            before = bin.x.length;
          arc(bin.x, bin.y, mb(m1), mb(m2), base, height);
          for (let k = before; k < bin.x.length; k += 1)
            bin.text.push(bin.x[k] == null ? null : texts[j]);
          anchors.x.push(mb(a1), mb(b1), null, mb(a2), mb(b2), null);
          anchors.y.push(base, base, null, base, base, null);
        });
        groups3.forEach(
          (b, k) =>
            b.x.length &&
            traces.push({
              type: "scatter",
              mode: "lines",
              x: b.x,
              y: b.y,
              text: b.text,
              hovertemplate: "%{text}<extra></extra>",
              line: { color, width: 0.6 + 0.3 * k },
              opacity: 0.18 + 0.16 * k,
              showlegend: false,
            }),
        );
        traces.push({
          type: "scatter",
          mode: "lines",
          x: anchors.x,
          y: anchors.y,
          hoverinfo: "skip",
          line: { color, width: 4 },
          showlegend: false,
        });
      }
      const empty = (top, h, text) =>
        annotations.push({
          xref: "paper",
          yref: "y",
          x: 0.5,
          y: top + h / 2,
          showarrow: false,
          font: { ...font, color: "#94a3b8" },
          text,
        });
      // Small grey text beside a track (right of the plot): its maximum, or the
      // score range of its shade.
      const corner = (top, text) =>
        annotations.push({
          xref: "paper",
          yref: "y",
          x: 1,
          y: top + 2,
          xanchor: "left",
          yanchor: "top",
          xshift: 22,
          align: "left",
          showarrow: false,
          font: { ...font, size: 9.5, color: "#64748b" },
          text,
        });
      // A "Show legend" link that opens a floating box (cCRE classes, ChromHMM
      // states).
      const legendLink = (key, top, inside) =>
        annotations.push({
          name: `legend:${key}`,
          captureevents: true,
          xref: "paper",
          yref: "y",
          x: 1,
          y: top,
          xanchor: inside ? "right" : "left",
          xshift: inside ? 0 : 22,
          showarrow: false,
          hovertext: "Show what the colours mean",
          font: { ...font, size: 10, color: "#64748b" },
          text: "<u>Show legend</u>",
        });

      function drawLinks(t, top, h, axis) {
        label(axis, top, h);
        if (!t.start1.length) {
          empty(top, h, "No link in this window.");
          return;
        }
        const texts = t.start1.map(
          (s1, j) =>
            `${t.source}${t.biosample ? ` (${t.biosample})` : ""}<br>` +
            `${t.gene[j] ? `${t.gene[j]}<br>` : ""}` +
            `${Explore.fmt(s1)}–${Explore.fmt(t.end1[j])} ` +
            `↔ ${Explore.fmt(t.start2[j])}–${Explore.fmt(t.end2[j])}` +
            (t.score[j] != null
              ? `<br>${t.score_name || "score"} = ${t.score[j]}`
              : ""),
        );
        // Strength: the score within this type's range over every biosample
        // drawn, so a darker arc means a higher score wherever it appears
        // (scores without a value count as the lowest).
        const [lo, hi] = typeRange[rangeKey(t)] || [0, 1];
        const strength = t.score.map((v) =>
          v == null || hi <= lo ? 0.5 : (strengthOf(t, v) - lo) / (hi - lo),
        );
        arcs(
          top,
          h,
          linkColor(t.source),
          t.start1.map((s1, j) => [s1, t.end1[j], t.start2[j], t.end2[j]]),
          texts,
          strength,
        );
        annotations.push({
          xref: "paper",
          yref: "y",
          x: 1,
          y: top + 7,
          xanchor: "right",
          showarrow: false,
          font: { ...font, size: 9.5, color: "#64748b" },
          bgcolor: "rgba(255,255,255,0.75)",
          text: linkCount(t),
        });
        // Beside the track: the score range the shade runs over (this data
        // type, every biosample drawn)
        const raw = t.source === "CRISPR positives" ? [-hi, -lo] : [lo, hi];
        // the score's name in lines of up to 16 characters: the margin is
        // narrow
        const words = String(t.score_name || "score").split(" "),
          lines = [];
        for (const word of words) {
          if (
            lines.length &&
            (lines[lines.length - 1] + " " + word).length <= 16
          )
            lines[lines.length - 1] += " " + word;
          else lines.push(word);
        }
        corner(
          top,
          `${lines.map(esc).join("<br>")}<br>` +
            `${Number(raw[0].toPrecision(3))} ` +
            `to ${Number(raw[1].toPrecision(3))}`,
        );
      }
      function drawElements(t, top, h, axis) {
        label(axis, top, h);
        const byClass = {};
        t.start.forEach((s, j) => {
          const c = t.class[j] || "other",
            b = (byClass[c] ||= { x: [], y: [], text: [] });
          const pad = Math.max(0, (2 * bpPerPx - (t.end[j] - s)) / 2);
          const text =
            `${t.name[j] ? `${t.name[j]} ` : ""}(${c})<br>` +
            `chr${w.chrom}:${Explore.fmt(s)}–${Explore.fmt(t.end[j])}`;
          b.x.push(mb(s - pad), mb(t.end[j] + pad), null);
          b.y.push(top + h / 2, top + h / 2, null);
          b.text.push(text, text, null);
        });
        for (const [c, b] of Object.entries(byClass))
          traces.push({
            type: "scatter",
            mode: "lines",
            x: b.x,
            y: b.y,
            text: b.text,
            hovertemplate: "%{text}<extra></extra>",
            line: {
              color: /CRISPR/.test(t.source) ? "#ef8a8a" : ccreColor(c),
              width: Math.min(h - 6, 12),
            },
            showlegend: false,
          });
        if (!t.start.length) empty(top, h, "None in this window.");
      }
      function drawSignal(t, top, h, axis) {
        const color = SIGNAL[t.assay] || SIGNAL[t.score_name] || "#475569";
        label(axis, top, h);
        const vals = t.values,
          own = Math.max(0, ...vals.map((v) => v || 0));
        if (!own) {
          empty(top, h, "No signal in this window.");
          return;
        }
        const shared =
          $("ex-scale").value === "assay" && t.type && assayMax[t.type];
        const max = shared ? assayMax[t.type] : own;
        const base = top + h - 2,
          xs = [],
          ys = [],
          step = span / bins;
        // PhyloP goes below zero
        const lo = Math.min(0, ...vals.map((v) => v || 0));
        const scale = (h - 6) / (max - lo),
          zero = base + lo * scale;
        vals.forEach((v, i) => {
          xs.push(mb(w.start + i * step), mb(w.start + (i + 1) * step));
          ys.push(zero - (v || 0) * scale, zero - (v || 0) * scale);
        });
        traces.push({
          type: "scatter",
          mode: "lines",
          x: [...xs, xs[xs.length - 1], xs[0]],
          y: [...ys, zero, zero],
          fill: "toself",
          fillcolor: color,
          line: { color, width: 0.5 },
          hoverinfo: "skip",
          showlegend: false,
        });
        corner(
          top,
          `${t.stat === "mean" ? "mean, top" : "max"} ` +
            `${Number(own.toPrecision(3))}` +
            (shared ? ` (scale ${Number(max.toPrecision(3))})` : ""),
        );
      }
      // ChromHMM: one block per segment, in the colour the segmentation gives
      // its state. model -> (state -> colour), for the legend: one line per
      // model
      const seenStates = new Map();
      function drawStates(t, top, h, axis) {
        label(axis, top, h);
        const byColor = {};
        t.start.forEach((s, j) => {
          const c = t.color[j] ? `rgb(${t.color[j]})` : "#cbd5e1",
            b = (byColor[c] ||= { x: [], y: [], text: [] });
          const text =
            `${t.state[j]}<br>` +
            `chr${w.chrom}:${Explore.fmt(s)}–${Explore.fmt(t.end[j])}`;
          b.x.push(
            mb(Math.max(s, w.start)),
            mb(Math.min(t.end[j], w.end)),
            null,
          );
          b.y.push(top + h / 2, top + h / 2, null);
          b.text.push(text, text, null);
          const model =
            t.type === "roadmap" ? `Roadmap ${t.type_label}` : t.type_label;
          if (!seenStates.has(model)) seenStates.set(model, new Map());
          if (!seenStates.get(model).has(t.state[j]))
            seenStates.get(model).set(t.state[j], c);
        });
        for (const [c, b] of Object.entries(byColor))
          traces.push({
            type: "scatter",
            mode: "lines",
            x: b.x,
            y: b.y,
            text: b.text,
            hovertemplate: "%{text}<extra></extra>",
            line: { color: c, width: Math.min(h - 4, 14) },
            showlegend: false,
          });
        if (!t.start.length) empty(top, h, "No segment in this window.");
      }
      const drawTrack = (t, top, h, axis) => {
        (t.kind === "signal"
          ? drawSignal
          : t.kind === "elements"
            ? drawElements
            : t.kind === "states"
              ? drawStates
              : drawLinks)(t, top, h, axis);
        close(`set:${t.set_id}`, top, h);
      };
      // room for three label lines (signal, elements)
      const H = { elements: 38, states: 26, signal: 40, links: 78 };

      // QTL contexts: arcs, then the PIP of the fine-mapped credible sets.
      for (const q of data.qtl) {
        const h = 92,
          base = y + h - 4;
        if (hidden.has(`qtl:${q.key}`)) continue;
        label(
          [q.axis[0], q.axis[1], q.phenotype, `QTL p < ${q.p_threshold}`],
          y,
          h,
        );
        close(`qtl:${q.key}`, y, h);
        const pmax = Math.max(...q.log_p, 1);
        const texts = q.variant.map(
          (v, j) =>
            `variant chr${w.chrom}:${Explore.fmt(v)}<br>` +
            `→ ${q.target_name[j]}<br>p = ${Explore.pText(q.log_p[j])}`,
        );
        arcs(
          y,
          h,
          QTL_COLOR,
          q.variant.map((v, j) => [v, v + 1, q.target[j], q.target[j] + 1]),
          texts,
          q.log_p.map((l) => l / (pmax + 1e-9)),
        );
        traces.push({
          type: "scatter",
          mode: "markers",
          x: q.variant.map(mb),
          y: q.variant.map(() => base),
          text: texts,
          hovertemplate: "%{text}<extra></extra>",
          marker: { size: 6, color: QTL_COLOR, line: Explore.POINT_OUTLINE },
          showlegend: false,
        });
        if (!q.variant.length)
          empty(y, h, `No variant with p < ${q.p_threshold} here.`);
        else corner(y, `−log10 P<br>max ${Number(pmax.toPrecision(3))}`);
        y += h;
        rule(y);
        if (q.fine_mapped && !hidden.has(`pip:${q.key}`)) {
          const ph = 44,
            pb = y + ph - 4;
          label(["Credible sets (PIP)"], y, ph);
          close(`pip:${q.key}`, y, ph);
          shapes.push({
            type: "line",
            xref: "paper",
            x0: 0,
            x1: 1,
            yref: "y",
            y0: pb,
            y1: pb,
            line: { color: "#cbd5e1", width: 1 },
          });
          traces.push({
            type: "scatter",
            mode: "markers",
            x: q.pip.position.map(mb),
            y: q.pip.pip.map((p) => pb - p * (ph - 10)),
            text: q.pip.position.map(
              (p, j) =>
                `chr${w.chrom}:${Explore.fmt(p)}<br>` +
                `PIP = ${q.pip.pip[j]} (${q.pip.set[j]})`,
            ),
            hovertemplate: "%{text}<extra></extra>",
            marker: { size: 7, color: "#0e7c86", line: Explore.POINT_OUTLINE },
            showlegend: false,
          });
          if (!q.pip.position.length)
            empty(y, ph, "No credible set for this phenotype.");
          y += ph;
          rule(y);
        }
      }
      // GWAS: -log10(P) points.
      if (data.gwas && !hidden.has("gwas")) {
        const t = data.gwas,
          h = 70,
          base = y + h - 4,
          pmax = Math.max(...t.log_p, 1);
        label([...t.axis, "GWAS −log10(P)"], y, h);
        close("gwas", y, h);
        traces.push({
          type: "scatter",
          mode: "markers",
          x: t.position.map(mb),
          y: t.log_p.map((l) => base - (l / pmax) * (h - 10)),
          text: t.position.map(
            (p, j) =>
              `chr${w.chrom}:${Explore.fmt(p)}<br>` +
              `p = ${Explore.pText(t.log_p[j])}`,
          ),
          hovertemplate: "%{text}<extra></extra>",
          marker: { size: 4, color: "#475569" },
          showlegend: false,
        });
        corner(y, `max ${Number(pmax.toPrecision(3))}`);
        y += h;
        rule(y);
      }
      // Below genes, QTL and GWAS: one section per category, in the order of
      // the data source table, each a band (alternating grey and white) with
      // its name in the category column; inside it, each source under its
      // title, and each sample (as the source names it) named in the sample
      // column.
      let catBand = 0;
      const section = (name, body) => {
        const top = y;
        body();
        if (y === top) return;
        const bottom = y + 4;
        shapes.push({
          type: "rect",
          xref: "paper",
          x0: X_CAT,
          x1: 1 + right / pw,
          yref: "y",
          y0: top,
          y1: bottom,
          layer: "below",
          fillcolor: catBand++ % 2 ? "#ffffff" : "#f1f4f8",
          line: { width: 0 },
        });
        const words = name.split(" "),
          lines = [];
        for (const word of words) {
          if (
            lines.length &&
            (lines[lines.length - 1] + " " + word).length <= 13
          )
            lines[lines.length - 1] += " " + word;
          else lines.push(word);
        }
        annotations.push({
          xref: "paper",
          yref: "y",
          x: X_CAT,
          xshift: 6,
          y: (top + bottom) / 2,
          xanchor: "left",
          align: "left",
          showarrow: false,
          font: { ...font, size: 12, color: "#111827" },
          text: `<b>${lines.map(esc).join("<br>")}</b>`,
        });
        y = bottom;
      };
      const sourceTitle = (title, key) => {
        if (key) close(key, y, 18);
        annotations.push({
          xref: "paper",
          yref: "y",
          x: 0,
          y: y + 11,
          xanchor: "left",
          showarrow: false,
          text: title,
          font: { ...font, size: 12, color: "#111827" },
        });
        y += 24;
      };
      // `mid`: the text's centre below `top`; `size`: its font size
      const sampleName = (text, top, first, mid = 8, size = 10.5) => {
        if (!first)
          shapes.push({
            type: "line",
            xref: "paper",
            x0: X_SAMPLE,
            x1: 1,
            yref: "y",
            y0: top - 2,
            y1: top - 2,
            line: { color: "#dbe2ea", width: 1 },
          });
        annotations.push({
          xref: "paper",
          yref: "y",
          x: X_SAMPLE,
          y: top + mid,
          xanchor: "left",
          showarrow: false,
          font: { ...font, size, color: "#334155" },
          text:
            `<b>` +
            `${esc(text.length > 34 ? `${text.slice(0, 33)}…` : text)}</b>`,
        });
      };

      // Genome-wide: the annotations shown for every biosample, and the TFs at
      // the focus variant.
      section("Genome-wide", () => {
        y += 4;
        for (const t of data.annotation) {
          if (hidden.has(`set:${t.set_id}`)) continue;
          const h = t.kind === "signal" ? 34 : H[t.kind];
          drawTrack(t, y, h, [
            t.source,
            t.kind === "elements" && t.biosample ? t.biosample : "",
          ]);
          if (t.kind === "elements" && !/CRISPR|ReMap/.test(t.source))
            legendLink("ccre", y + h - 6, false);
          note(t);
          y += h + 4;
          rule(y - 2);
        }
        // TF ChIP-seq peaks covering the focus variant (ReMap), as text: the
        // first 8 lines and how many more there are; the full list is under the
        // figure.
        if (data.focus && !hidden.has("tf")) {
          const names = [...new Set(data.tfs.map((t) => t.tf))];
          const lines = [];
          for (let i = 0; i < names.length; i += 12)
            lines.push(names.slice(i, i + 12).join("  "));
          if (lines.length > 8) {
            const more = names.length - 8 * 12;
            lines.splice(
              8,
              lines.length,
              `and ${more} more (all ${names.length} are listed under the ` +
                `figure)`,
            );
          }
          const h = Math.max(20, 14 * lines.length + 6);
          label(
            [
              "TF ChIP-seq (ReMap 2022)",
              `at chr${w.chrom}:${Explore.fmt(data.focus)} (${names.length} ` +
                `TFs)`,
            ],
            y,
            h,
          );
          close("tf", y, h);
          annotations.push({
            xref: "paper",
            yref: "y",
            x: 0,
            y: y + h / 2,
            xanchor: "left",
            xshift: 4,
            align: "left",
            showarrow: false,
            font: { ...font, size: 10.5 },
            text: lines.length
              ? lines.join("<br>")
              : "No TF peak covers the focus variant.",
          });
          y += h + 4;
        }
      });

      // A source's sets, sample by sample.
      const groups = data.groups.filter(
        (grp) => !hidden.has(`blk:${grp.block.key}`),
      );
      const drawSource = (grp) => {
        const tracks = grp.tracks.filter((t) => !hidden.has(`set:${t.set_id}`));
        if (!tracks.length) return;
        if (grp.block.key === "encode_ccre") legendLink("ccre", y + 11, false);
        sourceTitle(`<b>${esc(grp.block.title)}</b>`, `blk:${grp.block.key}`);
        let first = true;
        for (const sample of [...new Set(tracks.map((t) => t.band))]) {
          sampleName(sample, y, first);
          first = false;
          for (const t of tracks.filter((x) => x.band === sample)) {
            const h = H[t.kind];
            // Data type, then whose data it is (project, or the data an ABC
            // model was run on), then the source's own identifiers (accession,
            // experiment, assay).
            const axis = [
              t.type_label,
              projectLine(t),
              ...(t.kind === "links" ? nativeName(t, sample) : [t.accession]),
            ];
            drawTrack(t, y, h, axis);
            note(t);
            y += h + 4;
          }
        }
        y += 4;
      };
      const categoryOf = (grp) => grp.tracks[0]?.category || "";
      const drawCategory = (name) =>
        section(name, () => {
          for (const grp of groups.filter((g) => categoryOf(g) === name))
            drawSource(grp);
        });

      drawCategory("Chromatin signal");
      // Chromatin states: the Roadmap epigenomes, one 25-state track each under
      // its Roadmap name and id, a bar in its Roadmap group's colour, the group
      // named in the sample column.
      section("Chromatin states", () => {
        const blocks = (data.roadmap || []).filter(
          (b) => !hidden.has(`rm:${b.eid}`),
        );
        if (!blocks.length) return;
        legendLink("roadmap", y + 11, false);
        sourceTitle(
          '<b>Roadmap Epigenomics</b>  <span style="color:#64748b">' +
            "25-state ChromHMM (imputed)</span>",
        );
        const RH = 14;
        let prevGroup = null;
        for (const b of blocks) {
          // the group on a short line of its own, above its epigenomes
          // (their names need the whole width)
          if (b.group !== prevGroup) {
            sampleName(b.group || "", y, prevGroup === null, 5.5, 10);
            prevGroup = b.group;
            y += 11;
          }
          for (const t of b.tracks.filter(
            (x) => !hidden.has(`set:${x.set_id}`),
          )) {
            shapes.push({
              type: "rect",
              xref: "paper",
              x0: -0.012,
              x1: -0.003,
              yref: "y",
              y0: y,
              y1: y + RH,
              fillcolor: b.color || "#94a3b8",
              line: { width: 0 },
            });
            const short =
              // the full name is in the table below
              b.name.length > 30 ? `${b.name.slice(0, 29)}…` : b.name;
            drawStates(t, y, RH, [`${short} (${b.eid})`]);
            close(`rm:${b.eid}`, y, RH);
            note(t);
            y += RH + 2;
          }
        }
        y += 6;
      });
      // The other categories, in the order of the data source table; then any
      // category it lacks.
      const ORDER = [
        "Chromatin signal",
        "SCREEN",
        "Enhancer-gene predictions",
        "3D chromatin contacts",
      ];
      for (const name of ORDER.slice(1)) drawCategory(name);
      for (const name of [...new Set(groups.map(categoryOf))].filter(
        (c) => !ORDER.includes(c),
      ))
        drawCategory(name);
      // The guide line through every track (see guide above).
      const showGuide = $("ex-guide").checked && guide != null;
      if (showGuide)
        shapes.push({
          type: "line",
          x0: mb(guide),
          x1: mb(guide),
          yref: "y",
          y0: 0,
          y1: y,
          layer: "above",
          line: { color: "#111827", width: 1, dash: "dash" },
        });
      $("ex-guide-pos").textContent = showGuide
        ? `chr${w.chrom}:${Explore.fmt(guide)}`
        : "";
      $("ex-guide-pos").title = showGuide ? "Click the figure to move it" : "";

      Plotly.newPlot(
        el,
        traces,
        {
          width: plotWidth,
          height: y + 60,
          margin: { t: 6, r: right, b: 50, l: left },
          hovermode: "closest",
          font,
          plot_bgcolor: "#fff",
          paper_bgcolor: "#fff",
          xaxis: {
            range: [mb(w.start), mb(w.end)],
            title: { text: `chr${w.chrom} position (Mb)` },
            showgrid: false,
            zeroline: false,
            showline: true,
            linecolor: "#cbd5e1",
            ticks: "outside",
          },
          yaxis: { range: [y, 0], visible: false, fixedrange: true },
          // a drag moves along the chromosome (below), not Plotly's zoom
          dragmode: false,
          annotations,
          shapes,
        },
        { responsive: false, displayModeBar: false },
      );
      el.classList.add("ex-pan");

      const classes = Object.entries(CCRE).filter(([c]) => c !== "Low-DNase");
      // ChromHMM states in the window, in state order ("1_TssA", "2_TssFlnk",
      // ...).
      const byState = (a, b) =>
        parseInt(a[0], 10) - parseInt(b[0], 10) || a[0].localeCompare(b[0]);
      // The colour keys, shown in a floating box by the "Show legend" links in
      // the figure.
      const swatches = (pairs) =>
        pairs
          .map(
            ([name, col]) =>
              `<span><i class="swatch" style="background:${col}">` +
              `</i>${esc(name)}</span>`,
          )
          .join("");
      legends = {
        ccre: {
          title: "ENCODE cCRE classes",
          body: swatches(classes.map(([c, col]) => [c, col])),
        },
        roadmap: {
          title: "Roadmap ChromHMM 25-state (states in this window)",
          body: [...seenStates]
            .filter(([model]) => /^Roadmap/.test(model))
            .map(([, states]) =>
              swatches(
                [...states]
                  .sort(byState)
                  .map(([st, col]) => [st.replace(/^\d+_/, ""), col]),
              ),
            )
            .join(""),
        },
      };
      $("ex-legend").hidden = true;
      const screen = w.gene
        ? ` <a href="https://screen.wenglab.org/GRCh38/gene/` +
          `${encodeURIComponent(w.gene.symbol)}" target="_blank" ` +
          `rel="noopener">Open ${w.gene.symbol} in SCREEN</a>.`
        : "";
      $("ex-note").innerHTML =
        "Arc height grows with the distance spanned. Arc shade is the " +
        "score: QTL −log10 P; links, the source's own score placed within " +
        "the range of that data type over every biosample drawn (the range " +
        "is written beside each track), so the same shade means the same " +
        "score across biosamples. " +
        ($("ex-scale").value === "assay"
          ? "Signals share one scale per assay across biosamples (values " +
            "come from each experiment's own processing, so differences in " +
            "depth or normalisation show as well). "
          : "Signals are scaled per track to their maximum in the window. ") +
        "Coordinates are GRCh38; hg19 sources were lifted over." +
        screen +
        (data.left_out.length
          ? ` Left out: ` +
            `${data.left_out.map((x) => `${x.key} (${x.reason})`).join("; ")}.`
          : "") +
        (versions.length
          ? `<details><summary>Data versions ` +
            `(${versions.length})</summary>` +
            `${[...new Set(versions)].join("<br>")}</details>`
          : "") +
        focusNote(data, w) +
        (data.focus && data.tfs.length
          ? `<details><summary>TFs with a ReMap 2022 peak at ` +
            `chr${w.chrom}:${Explore.fmt(data.focus)} ` +
            `(${new Set(data.tfs.map((t) => t.tf)).size})</summary>` +
            `${[...new Set(data.tfs.map((t) => t.tf))].join(", ")}</details>`
          : "");
      // Every track in the figure, with where it comes from and what is drawn
      // of it.
      // what the figure draws of a track: links, elements in the window, or
      // the statistic per bin
      const drawnText = (t) =>
        t.kind === "links"
          ? esc(linkCount(t))
          : t.kind === "elements" || t.kind === "states"
            ? `${Explore.fmt(t.start.length)} in window`
            : t.kind === "signal"
              ? `${t.stat || "max"} per bin`
              : "";
      const rowsOf = (grpName, list) =>
        list
          .map(
            (t) =>
              `<tr><td>${esc(grpName)}</td><td>${esc(t.category || "")}</td>` +
              `<td>${esc(t.type_label || t.source)}</td>` +
              `<td>${esc(t.producer)}</td><td>${esc(t.project)}</td>` +
              `<td>${esc(t.distributor)}</td>` +
              `<td>${esc(t.sample)}</td><td>${esc(t.life_stage)}</td>` +
              `<td>${esc(t.accession)}</td><td>${esc(t.experiment)}</td>` +
              `<td>${esc(t.version)}</td><td>${esc(t.score_name)}</td>` +
              `<td>${drawnText(t)}</td>` +
              `<td>${
                t.page
                  ? `<a href="${esc(t.page)}" target="_blank" ` +
                    `rel="noopener">source</a>`
                  : ""
              }</td></tr>`,
          )
          .join("");
      const groupRows = groups
        .map((grp) =>
          grp.tracks
            .filter((t) => !hidden.has(`set:${t.set_id}`))
            .map((t) => rowsOf(`${grp.block.title}: ${t.band}`, [t]))
            .join(""),
        )
        .join("");
      const roadmapRows = (data.roadmap || [])
        .filter((b) => !hidden.has(`rm:${b.eid}`))
        .map((b) =>
          rowsOf(
            `Roadmap ${b.eid}`,
            b.tracks
              .filter((t) => !hidden.has(`set:${t.set_id}`))
              .map((t) => ({
                ...t,
                category: "Roadmap (regulatory elements)",
              })),
          ),
        )
        .join("");
      const allRows =
        rowsOf(
          "all biosamples",
          data.annotation.filter((t) => !hidden.has(`set:${t.set_id}`)),
        ) +
        roadmapRows +
        groupRows;
      $("ex-tracks").innerHTML =
        `<details open><summary>Tracks in this figure</summary>` +
        `<div class="ex-table-wrap"><table><thead><tr>` +
        "<th>Block and sample</th><th>Category</th><th>Data type</th>" +
        "<th>Produced by</th><th>Project</th><th>Downloaded from</th>" +
        "<th>Sample, as the source describes it</th><th>Life stage</th>" +
        "<th>Accession</th><th>ENCODE experiment</th><th>Version</th>" +
        "<th>Score</th><th>Drawn</th><th>Page</th>" +
        `</tr></thead><tbody>${allRows}</tbody></table></div></details>`;
      $("ex-hidden").innerHTML = hidden.size
        ? `${hidden.size} ${hidden.size === 1 ? "track is" : "tracks are"} ` +
          `hidden. <button type="button" class="rec-btn" id="ex-unhide">` +
          `Show all</button>`
        : "";
      $("ex-unhide")?.addEventListener("click", () => {
        hidden.clear();
        render(data, el);
      });
      enablePan(el);
      // A click anywhere else on the figure moves the guide line there (the
      // plot's own pixel to genomic position conversion), unless it was a click
      // on a × or a link.
      el.onclick = (ev) => {
        if (panDragged) {
          panDragged = false; // the end of a drag, not a click
          return;
        }
        if (!$("ex-guide").checked || ev.target.closest(".annotation, a"))
          return;
        const xa = el._fullLayout && el._fullLayout.xaxis;
        if (!xa) return;
        const px = ev.clientX - el.getBoundingClientRect().left - xa._offset;
        if (px < 0 || px > xa._length) return;
        guide = Math.round(xa.p2l(px) * 1e6);
        render(data, el);
      };
      // A click on a × hides its track; the listener is set again after each
      // redraw.
      el.removeAllListeners?.("plotly_clickannotation");
      el.on("plotly_clickannotation", (ev) => {
        const id = ev.annotation && ev.annotation.name;
        if (id && id.startsWith("legend:"))
          return showLegend(id.slice(7), ev.event);
        if (id) {
          hidden.add(id);
          render(data, el);
        }
      });
    }
  }
})();
