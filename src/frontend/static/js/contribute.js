// Contribute page (routers/contribute.py). The data type picks the manifest
// fields to show (GWAS or QTL); choosing a file reads its header here, in the
// browser (gunzipping the start of a .gz file): its names are offered as one
// types each column field, and the fields we recognize are filled in.
// Submitting saves the fields (POST /api/submissions) and then streams the
// file (PUT /api/submissions/{id}/file) with a progress bar; if the server
// refuses the file, the half-made submission is withdrawn (DELETE).
(function () {
  "use strict";

  const form = document.getElementById("ct-form");
  if (!form) return;
  const typeSelect = document.getElementById("ct-data-type");
  const otherInput = document.getElementById("ct-other-type");
  const upload = document.getElementById("ct-upload");
  const fileNote = document.getElementById("ct-file-note");
  const status = document.getElementById("ct-status");
  const progress = document.getElementById("ct-progress");
  const submit = document.getElementById("ct-submit");
  const geneModes = JSON.parse(form.dataset.geneModes || "{}");
  const cards = [
    "ct-about",
    "ct-file",
    "ct-links",
    "ct-contact",
    "ct-actions",
  ].map((id) => document.getElementById(id));
  const manifestFields = Array.from(
    form.querySelectorAll(".ct-field[data-gwas], .ct-field[data-qtl]"),
  ).filter((el) => el.dataset.gwas || el.dataset.qtl);
  const contactFields = Array.from(
    form.querySelectorAll(".ct-field[data-contact]"),
  );
  const columnInputs = Array.from(form.querySelectorAll("input[data-column]"));
  const columnList = document.getElementById("ct-columns");
  const delimiterSelect = form.querySelector("select[name=delimiter]");
  let headerLine = "";
  let headerColumns = [];

  function control(fieldEl) {
    return fieldEl.querySelector("input, select, textarea");
  }

  function mode() {
    const type = typeSelect.value;
    if (!type) return "";
    return type === "GWAS" ? "gwas" : "qtl";
  }

  function showFields() {
    const m = mode();
    cards.forEach((el) => {
      el.hidden = !m;
    });
    otherInput.closest(".ct-field").hidden = typeSelect.value !== "other";
    manifestFields.forEach((el) => {
      el.hidden = !m || !el.dataset[m];
    });
    // A field asked only for one value of another (a GWAS's sample size,
    // or its case and control counts, by trait type)
    manifestFields.forEach((el) => {
      if (el.hidden || !el.dataset.showKey) return;
      const on = visible(manifestFields).find(
        (f) => f.dataset.key === el.dataset.showKey,
      );
      el.hidden = !on || control(on).value !== el.dataset.showValue;
    });
    const geneMode = form.querySelector("select[name=gene_id_mode]");
    if (geneMode && m === "qtl") {
      geneMode.value = geneModes[typeSelect.value] || "";
    }
  }

  // ── Reading the file's header ─────────────────────────────────────

  async function isGzip(file) {
    const bytes = new Uint8Array(await file.slice(0, 2).arrayBuffer());
    return bytes[0] === 0x1f && bytes[1] === 0x8b;
  }

  async function firstLine(file) {
    let stream = file.slice(0, 1 << 20).stream();
    if (await isGzip(file)) {
      if (typeof DecompressionStream === "undefined") {
        throw new Error("this browser cannot read gzipped files");
      }
      stream = stream.pipeThrough(new DecompressionStream("gzip"));
    }
    const reader = stream.getReader();
    const decoder = new TextDecoder();
    let text = "";
    try {
      for (;;) {
        const { value, done } = await reader.read();
        if (done) break;
        text += decoder.decode(value, { stream: true });
        if (/\S[^\n]*\n/.test(text)) break;
      }
    } catch (err) {
      // The 1 MB slice ends mid-file, so a gzip stream errors at its end;
      // the header has been read by then.
      if (!text) throw err;
    }
    reader.cancel().catch(() => {});
    const line = text.split(/\r?\n/).find((l) => l.trim());
    return line ? line.replace(/^#+/, "") : "";
  }

  function detectDelimiter(line) {
    if (line.includes("\t")) return "\\t";
    if (line.includes(",")) return ",";
    return " ";
  }

  function splitHeader(line, delimiter) {
    const parts =
      delimiter === " "
        ? line.trim().split(/\s+/)
        : line.split(delimiter === "\\t" ? "\t" : delimiter);
    return parts.map((p) => p.trim().replace(/^"|"$/g, "")).filter(Boolean);
  }

  // Offer the file's column names, and fill in each column field we
  // recognize that the user has not typed into.
  function fillColumns(columns) {
    headerColumns = columns;
    columnList.replaceChildren(
      ...columns.map((name) => Object.assign(new Option(), { value: name })),
    );
    const lower = columns.map((c) => c.toLowerCase());
    columnInputs.forEach((input) => {
      if (input.value && input.dataset.guessed !== "yes") return;
      const guesses = (input.dataset.guesses || "").split(",");
      const hit = guesses.map((g) => lower.indexOf(g)).find((i) => i >= 0);
      input.value = hit === undefined ? "" : columns[hit];
      input.dataset.guessed = "yes";
    });
  }

  function applyHeader() {
    const columns = splitHeader(headerLine, delimiterSelect.value);
    fillColumns(columns);
    fileNote.innerHTML = "";
    const lead = document.createElement("span");
    lead.textContent =
      `${columns.length} columns read from the header` +
      " (we filled in the fields we recognized; please check them): ";
    fileNote.append(lead);
    columns.forEach((name, i) => {
      const code = document.createElement("code");
      code.textContent = name;
      fileNote.append(code, i < columns.length - 1 ? " " : "");
    });
  }

  upload.addEventListener("change", async () => {
    const file = upload.files[0];
    setError(upload.closest(".ct-field"), "");
    if (!file) return;
    fileNote.textContent = "Reading the header...";
    try {
      headerLine = await firstLine(file);
    } catch (err) {
      headerLine = "";
      fileNote.textContent = "";
      setError(
        upload.closest(".ct-field"),
        `Could not read it: ${err.message}`,
      );
      return;
    }
    if (!headerLine) {
      fileNote.textContent = "";
      setError(upload.closest(".ct-field"), "The file has no header line.");
      return;
    }
    delimiterSelect.value = detectDelimiter(headerLine);
    applyHeader();
  });

  delimiterSelect.addEventListener("change", () => {
    if (headerLine) applyHeader();
  });
  columnInputs.forEach((input) =>
    input.addEventListener("input", () => {
      delete input.dataset.guessed;
    }),
  );
  typeSelect.addEventListener("change", showFields);
  const switches = new Set(manifestFields.map((el) => el.dataset.showKey));
  form.addEventListener("change", (ev) => {
    if (ev.target !== typeSelect && switches.has(ev.target.name)) showFields();
  });
  otherInput.addEventListener("input", showFields);

  // ── Checking and submitting ───────────────────────────────────────

  function setError(fieldEl, message) {
    const err = fieldEl.querySelector(".ct-err");
    if (err) err.textContent = message;
    fieldEl.classList.toggle("ct-invalid", Boolean(message));
  }

  function visible(fieldEls) {
    return fieldEls.filter((el) => !el.hidden);
  }

  function check() {
    let first = null;
    const all = [
      typeSelect.closest(".ct-field"),
      otherInput.closest(".ct-field"),
      upload.closest(".ct-field"),
      ...visible(manifestFields),
      ...contactFields,
    ];
    all.forEach((el) => {
      if (el.hidden) return;
      let message = "";
      const input = el === upload.closest(".ct-field") ? upload : control(el);
      const value =
        input.type === "file" ? input.files.length : input.value.trim();
      if (el.dataset.required === "yes" && !value && !input.readOnly) {
        message = "Required.";
      } else if (input.type === "email" && value && !input.checkValidity()) {
        message = "Not an email address.";
      } else if (input.type === "number" && value && !(Number(value) >= 1)) {
        message = "A whole number of 1 or more.";
      } else if (
        input.dataset.column !== undefined &&
        value &&
        headerColumns.length &&
        !headerColumns.includes(value)
      ) {
        message = "Not a column of your file.";
      } else if (
        input.name === "other_type" &&
        !/^[A-Za-z][A-Za-z0-9]{0,15}QTL$/.test(value)
      ) {
        message = "A name ending in QTL, such as hQTL.";
      }
      setError(el, message);
      if (message && !first) first = el;
    });
    if (first) first.scrollIntoView({ behavior: "smooth", block: "center" });
    return !first;
  }

  function payload() {
    const fields = {};
    visible(manifestFields).forEach((el) => {
      const input = control(el);
      fields[input.name] = input.value.trim();
    });
    const contact = {};
    contactFields.forEach((el) => {
      const input = control(el);
      contact[input.name] = input.value.trim();
    });
    return {
      data_type: typeSelect.value,
      other_type: otherInput.value.trim(),
      file_name: upload.files[0] ? upload.files[0].name : "",
      fields,
      contact,
    };
  }

  function showServerErrors(errors) {
    let shown = false;
    Object.entries(errors || {}).forEach(([key, message]) => {
      const el =
        Array.from(form.querySelectorAll(`.ct-field[data-key="${key}"]`)).find(
          (f) => !f.hidden,
        ) ||
        (key === "file_path" || key === "file_name"
          ? upload.closest(".ct-field")
          : null);
      if (el && !el.hidden) {
        setError(el, message.charAt(0).toUpperCase() + message.slice(1) + ".");
        shown = true;
      }
    });
    setStatus(
      shown
        ? "Please correct the fields marked in red."
        : Object.values(errors || {}).join("; ") || "The submission failed.",
      true,
    );
  }

  function setStatus(text, bad) {
    status.textContent = text;
    status.classList.toggle("ct-bad", Boolean(bad));
  }

  function sendFile(id, token, file) {
    return new Promise((resolve, reject) => {
      const xhr = new XMLHttpRequest();
      xhr.open("PUT", `/api/submissions/${encodeURIComponent(id)}/file`);
      xhr.setRequestHeader("X-Upload-Token", token);
      xhr.setRequestHeader("Content-Type", "application/octet-stream");
      xhr.upload.onprogress = (e) => {
        if (!e.lengthComputable) return;
        progress.value = e.loaded / e.total;
        setStatus(`Uploading ${Math.floor((100 * e.loaded) / e.total)}%`);
      };
      xhr.onload = () => {
        let body = {};
        try {
          body = JSON.parse(xhr.responseText);
        } catch (err) {
          body = {};
        }
        resolve({ ok: xhr.status === 200, body });
      };
      xhr.onerror = () => reject(new Error("the connection was lost"));
      xhr.send(file);
    });
  }

  function formatBytes(n) {
    const units = ["bytes", "KB", "MB", "GB"];
    let i = 0;
    while (n >= 1000 && i < units.length - 1) {
      n /= 1000;
      i += 1;
    }
    return `${i ? n.toFixed(1) : n} ${units[i]}`;
  }

  form.addEventListener("submit", async (event) => {
    event.preventDefault();
    setStatus("");
    if (!check()) {
      setStatus("Please correct the fields marked in red.", true);
      return;
    }
    submit.disabled = true;
    setStatus("Saving the details...");
    try {
      const created = await fetch("/api/submissions", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(payload()),
      });
      const body = await created.json();
      if (!created.ok) {
        showServerErrors(body.errors);
        return;
      }
      progress.hidden = false;
      const file = upload.files[0];
      const sent = await sendFile(body.id, body.token, file);
      progress.hidden = true;
      if (!sent.ok) {
        // Withdraw the half-made submission, so the corrected one is the
        // only one kept.
        fetch(`/api/submissions/${encodeURIComponent(body.id)}`, {
          method: "DELETE",
          headers: { "X-Upload-Token": body.token },
        }).catch(() => {});
        showServerErrors(sent.body.errors);
        return;
      }
      form.hidden = true;
      const r = sent.body;
      const put = (id, text) => {
        document.getElementById(id).textContent = text;
      };
      put("ct-done-id", r.id);
      put("ct-done-email", r.email);
      put("ct-done-type", r.data_type);
      put("ct-done-file", `${file.name} (${formatBytes(r.bytes)})`);
      put("ct-done-sha", r.sha256);
      put("ct-done-who", `${r.name}, ${r.affiliation}`);
      put("ct-done-time", new Date(r.received).toLocaleString());
      document.getElementById("ct-done").hidden = false;
      window.scrollTo({ top: 0, behavior: "smooth" });
    } catch (err) {
      setStatus(`The submission failed: ${err.message}.`, true);
    } finally {
      submit.disabled = false;
      progress.hidden = true;
    }
  });

  // ── The ? beside a label: its explanation on hover or focus ──────────

  let tipBox = null;
  const showTip = (ev) => {
    const q = ev.target.closest("[data-tip]");
    if (!q) return;
    tipBox ??= document.body.appendChild(
      Object.assign(document.createElement("div"), {
        className: "ex-q-box",
        role: "tooltip",
      }),
    );
    tipBox.textContent = q.dataset.tip;
    tipBox.hidden = false;
    const r = q.getBoundingClientRect();
    tipBox.style.left = `${Math.max(8, Math.min(r.left, innerWidth - 340))}px`;
    tipBox.style.top = `${r.bottom + 6}px`;
  };
  const hideTip = (ev) => {
    if (tipBox && ev.target.closest("[data-tip]")) tipBox.hidden = true;
  };
  form.addEventListener("mouseover", showTip);
  form.addEventListener("focusin", showTip);
  form.addEventListener("mouseout", hideTip);
  form.addEventListener("focusout", hideTip);
  // The box is placed in the viewport, so a scroll would leave it behind.
  addEventListener(
    "scroll",
    () => {
      if (tipBox) tipBox.hidden = true;
    },
    { capture: true, passive: true },
  );

  showFields();
})();
