(() => {
  const methodToggle = document.querySelector(".method-toggle");
  const methodText = document.getElementById("method-text");
  if (methodToggle && methodText) {
    methodToggle.addEventListener("click", () => {
      const open = methodToggle.getAttribute("aria-expanded") === "true";
      methodToggle.setAttribute("aria-expanded", open ? "false" : "true");
      methodToggle.textContent = open ? "Show" : "Hide";
      methodText.hidden = open;
    });
  }

  const form = document.getElementById("job-form");
  if (!form) return;
  const errorBox = document.getElementById("form-error");
  const runPanel = document.getElementById("run-panel");
  const runState = document.getElementById("run-state");
  const logBox = document.getElementById("log");
  const result = document.getElementById("result");
  const figure = document.getElementById("figure");
  const viewer = document.getElementById("viewer");
  const viewerStatus = document.getElementById("viewer-status");
  const viewerReset = document.getElementById("viewer-reset");
  const viewerSave = document.getElementById("viewer-save");
  const viewerPymol = document.getElementById("viewer-pymol");
  const viewerOrientation = document.getElementById("viewer-orientation");
  const editBond = document.getElementById("edit-bond");
  const editDistance = document.getElementById("edit-distance");
  const editDelete = document.getElementById("edit-delete");
  const editLabel = document.getElementById("edit-label");
  const editDistanceLabels = document.getElementById("edit-distance-labels");
  const surfaceSolid = document.getElementById("surface-solid");
  const surfaceMesh = document.getElementById("surface-mesh");
  const surfaceTransparency = document.getElementById("surface-transparency");
  const surfaceTransparencyValue = document.getElementById("surface-transparency-value");
  const surfaceSigma = document.getElementById("surface-sigma");
  const surfaceSigmaValue = document.getElementById("surface-sigma-value");
  const surfaceSigmaMin = document.getElementById("surface-sigma-min");
  const surfaceSigmaMax = document.getElementById("surface-sigma-max");
  const surfaceSigmaLabel = document.getElementById("surface-sigma-label");
  const surfaceSigmaUnit = document.getElementById("surface-sigma-unit");
  const surfaceSigmaScale = document.getElementById("surface-sigma-scale");
  const surfaceSigmaSwatch = document.getElementById("surface-sigma-swatch");
  const surfaceSigmaNote = document.getElementById("viewer-sigma-note");
  const contourUnitSigma = document.getElementById("contour-unit-sigma");
  const contourUnitAbsolute = document.getElementById("contour-unit-absolute");
  const colorSigned = document.getElementById("color-signed");
  const colorTemperature = document.getElementById("color-temperature");
  const viewerLight = document.getElementById("viewer-light");
  const lightSiteButton = document.getElementById("light-site");
  const lightColorButtons = Array.from(document.querySelectorAll("[data-light-color]"));
  const lightTransparencyInput = document.getElementById("light-transparency");
  const lightTransparencyValue = document.getElementById("light-transparency-value");
  const viewerTitle = document.getElementById("viewer-title");
  const viewerTitleDefault = viewerTitle ? viewerTitle.textContent : "Interactive 3D scene";
  const caption = document.getElementById("caption");
  const fileList = document.getElementById("file-list");
  const runButton = document.getElementById("run-btn");
  const stopButton = document.getElementById("stop-btn");
  const continueButton = document.getElementById("continue-btn");
  const lightHint = document.getElementById("light-hint");
  const lightHintDefault = lightHint ? lightHint.textContent : "";
  const scanButton = document.getElementById("scan-btn");
  const scanPanel = document.getElementById("scan-panel");
  const scanBody = document.getElementById("scan-body");
  const scanSummary = document.getElementById("scan-summary");
  let stage = null;
  let jobId = null;
  let pollGeneration = 0;
  let stopRequested = false;
  let viewerToken = 0;
  let resultShown = false;
  let shownView = null;
  let lightSiteName = "";
  let structureComponent = null;
  let volumeComponent = null;
  let lightComponent = null;
  let lightRepresentation = null;
  let lightAtomCount = 0;
  let lightSiteDescription = "";
  let showLightSite = false;
  let lightColor = "yellow";
  let lightTransparency = 40;
  let surfaceSelection = "";
  let carveRadius = 0;
  let surfaceStyle = "solid";
  let surfaceOpacity = 0.55;
  let sigmaMin = -5;
  let sigmaMax = 5;
  let surfaceSigmaLevel = 3;
  let colorScale = "signed";
  let contourIsSigma = true;
  // null follows the scene. true is sigma of the clip, false is e/Å³.
  let contourUnitChosen = null;
  let clipMean = NaN;
  let clipRms = NaN;
  let sigmaTimer = 0;
  let surfaceGeneration = 0;
  const SigmaColor = window.XFELSigma;
  let distanceComponent = null;
  let markerComponent = null;
  let voxelComponent = null;
  const voxelNote = document.getElementById("viewer-voxel-note");
  let distancePairs = [];
  let lightDistancePairs = [];
  let labeledAtoms = [];
  let lightLabeledAtoms = [];
  let labelRepresentation = null;
  let lightLabelRepresentation = null;
  let distanceLabelRepresentation = null;
  let lightDistanceLabelRepresentation = null;
  let lightExtraBonds = [];
  let lightRemovedBonds = [];
  let lightBondScene = null;
  let showDistanceLabels = false;
  let siteResidue = null;
  let neighbourResidues = [];
  let modelStick = null;
  let editMode = null;
  let pendingPick = null;
  let sceneNote = "";
  let baseScene = null;
  let activeSiteId = "main";

  const LABEL_COLOR = "#ff7a18";
  const LABEL_EDGE = "#2a160c";

  const mapCenter = document.getElementById("map-center");
  const mapCenterXyz = document.getElementById("map-center-xyz");

  function syncMapCenter() {
    if (!mapCenter || !mapCenterXyz) return;
    const cartesian = mapCenter.value === "cartesian";
    mapCenterXyz.hidden = !cartesian;
    mapCenterXyz.querySelectorAll("input").forEach((input) => {
      input.required = cartesian;
      input.disabled = !cartesian;
    });
  }

  if (mapCenter) {
    mapCenter.addEventListener("change", syncMapCenter);
    syncMapCenter();
  }

  const altMapCenter = document.getElementById("alt-map-center");
  if (altMapCenter) {
    altMapCenter.addEventListener("change", syncAltMapCenter);
    syncAltMapCenter();
  }

  const viewerSiteMain = document.getElementById("viewer-site-main");
  const viewerSiteAlt = document.getElementById("viewer-site-alt");
  if (viewerSiteMain) viewerSiteMain.addEventListener("click", () => chooseSite("main"));
  if (viewerSiteAlt) viewerSiteAlt.addEventListener("click", () => chooseSite("additional"));

  const resolutionSource = document.getElementById("resolution-source");
  const explicitCutoffs = document.getElementById("explicit-cutoffs");

  function syncResolution() {
    if (!resolutionSource || !explicitCutoffs) return;
    const explicit = resolutionSource.value === "explicit";
    explicitCutoffs.hidden = !explicit;
    explicitCutoffs.querySelectorAll("input").forEach((input) => {
      input.disabled = !explicit;
    });
  }

  if (resolutionSource) {
    resolutionSource.addEventListener("change", syncResolution);
    syncResolution();
  }

  function showError(message) {
    errorBox.hidden = false;
    errorBox.textContent = message;
  }

  function applyFileSource(group, mode, focus) {
    const fileLabel = group.querySelector("label.file-btn");
    const file = group.querySelector('input[type="file"]');
    const pathButton = group.querySelector(".path-toggle");
    const pathEntry = group.querySelector(".path-entry");
    const path = pathEntry.querySelector("input");
    const span = fileLabel.querySelector("span");
    const usePath = mode === "path";
    pathEntry.hidden = !usePath;
    path.disabled = !usePath;
    pathButton.setAttribute("aria-pressed", usePath ? "true" : "false");
    if (usePath) {
      file.value = "";
      span.textContent = "Choose file";
      fileLabel.setAttribute("aria-pressed", "false");
      if (focus) path.focus();
      return;
    }
    const chosen = file.files[0];
    span.textContent = chosen ? chosen.name : "Choose file";
    fileLabel.setAttribute("aria-pressed", chosen ? "true" : "false");
  }

  document.querySelectorAll("fieldset").forEach((group) => {
    const pathButton = group.querySelector(".path-toggle");
    const file = group.querySelector('input[type="file"]');
    if (!pathButton || !file) return;
    const path = group.querySelector(".path-entry input");
    applyFileSource(group, path && !path.disabled && path.value.trim() ? "path" : "file");
    pathButton.addEventListener("click", () => {
      applyFileSource(group, "path", true);
      path.dispatchEvent(new Event("change"));
    });
    file.addEventListener("change", () => {
      if (file.files[0]) applyFileSource(group, "file");
    });
  });

  function ancestorHidden(el) {
    let node = el.parentElement;
    while (node) {
      if (node.hidden) return true;
      node = node.parentElement;
    }
    return false;
  }

  function syncPanel(box) {
    const panel = document.getElementById(box.getAttribute("aria-controls"));
    if (!panel) return;
    const on = box.checked && !ancestorHidden(box);
    panel.hidden = !on;
    panel.querySelectorAll(".panel-switch").forEach((nested) => syncPanel(nested));
    panel.querySelectorAll("input, textarea, select").forEach((el) => {
      const pathEntry = el.closest(".path-entry");
      el.disabled = ancestorHidden(el) || (pathEntry ? pathEntry.hidden : false);
    });
    syncAdditionalSiteFields();
  }

  function syncAltMapCenter() {
    const select = document.getElementById("alt-map-center");
    const xyz = document.getElementById("alt-map-center-xyz");
    if (!select || !xyz) return;
    const panel = document.getElementById("additional-site-fields");
    const available = panel && !panel.hidden && !ancestorHidden(select);
    const cartesian = select.value === "cartesian";
    xyz.hidden = !cartesian;
    xyz.querySelectorAll("input").forEach((input) => {
      input.required = available && cartesian;
      input.disabled = !available || !cartesian;
    });
  }

  function syncAdditionalSiteFields() {
    const box = form.querySelector('[name="use_additional_site"]');
    const panel = document.getElementById("additional-site-fields");
    if (!box || !panel) return;
    const on = box.checked && !panel.hidden && !ancestorHidden(box);
    panel.querySelectorAll("[data-site-field]").forEach((input) => {
      input.required = on && !input.disabled;
    });
    syncAltMapCenter();
  }

  document.querySelectorAll(".panel-switch").forEach((box) => {
    box.addEventListener("change", () => syncPanel(box));
  });
  document.querySelectorAll(".panel-switch").forEach((box) => syncPanel(box));

  function syncRefinementType() {
    const type = form.querySelector('[name="refmac_type"]');
    const restraints = document.getElementById("restraint-fields");
    if (!type || !restraints) return;
    restraints.hidden = type.value === "UNRE";
    const refmac = form.querySelector('[name="use_refmac"]');
    if (refmac) syncPanel(refmac);
  }

  const refmacType = form.querySelector('[name="refmac_type"]');
  if (refmacType) {
    refmacType.addEventListener("change", syncRefinementType);
    syncRefinementType();
  }

  form.addEventListener("click", (event) => {
    const add = event.target.closest(".restraint-add");
    if (add) {
      const list = document.getElementById(add.getAttribute("data-rows"));
      const rows = list.querySelectorAll(".restraint-row");
      const row = rows[rows.length - 1].cloneNode(true);
      row.querySelectorAll("input").forEach((input) => {
        input.value = "";
        input.disabled = ancestorHidden(input);
      });
      list.appendChild(row);
      return;
    }
    const remove = event.target.closest(".restraint-remove");
    if (!remove) return;
    const row = remove.closest(".restraint-row");
    const list = row.parentElement;
    if (list.querySelectorAll(".restraint-row").length > 1) {
      row.remove();
      return;
    }
    row.querySelectorAll("input").forEach((input) => { input.value = ""; });
  });

  const modelNameInput = form.querySelector('[name="dark_id"], [name="pdb_id"]');
  const referenceNameInput = form.querySelector('[name="light_id"]');
  const outputDirInput = form.querySelector('[name="output_dir"]');

  function coordinateBasename(filename) {
    const base = String(filename || "").split(/[/\\]/).pop();
    if (!base) return "";
    return base.replace(/\.gz$/i, "").replace(/\.(pdb|ent|cif|mmcif)$/i, "");
  }

  const initialOutput = outputDirInput ? outputDirInput.value.replace(/\/+$/, "") : "";
  const initialModelName = modelNameInput ? modelNameInput.value.trim() : "";
  const outputRoot = initialModelName && initialOutput.endsWith(`/${initialModelName}`)
    ? initialOutput.slice(0, -(initialModelName.length + 1))
    : initialOutput;
  let outputAuto = initialOutput;
  let outputTouched = false;

  function syncOutputDir() {
    if (!outputDirInput || !modelNameInput || outputTouched) return;
    const name = modelNameInput.value.trim().replace(/[\\/]/g, "");
    const next = name ? `${outputRoot}/${name}` : outputRoot;
    outputDirInput.value = next;
    outputAuto = next;
  }

  function useCoordinateName(filename, input) {
    const name = coordinateBasename(filename);
    if (!name || !input) return;
    input.value = name;
    if (input === modelNameInput) syncOutputDir();
  }

  function bindCoordinateName(fileKey, input) {
    if (!input) return;
    const file = form.querySelector(`[name="file_${fileKey}"]`);
    const path = form.querySelector(`[name="path_${fileKey}"]`);
    const update = () => {
      const fromFile = file && file.files[0] ? file.files[0].name : "";
      const fromPath = path && !path.disabled && path.value.trim() ? path.value.trim() : "";
      if (fromFile || fromPath) useCoordinateName(fromFile || fromPath, input);
    };
    if (file) file.addEventListener("change", update);
    if (path) path.addEventListener("change", update);
  }

  bindCoordinateName(form.querySelector('[name="pdb_id"]') ? "pdb" : "dark_pdb", modelNameInput);
  bindCoordinateName("light_pdb", referenceNameInput);
  if (modelNameInput) modelNameInput.addEventListener("input", syncOutputDir);
  if (outputDirInput) {
    outputDirInput.addEventListener("input", () => {
      if (outputDirInput.value !== outputAuto) outputTouched = true;
    });
    syncOutputDir();
  }

  scanButton.addEventListener("click", async () => {
    const key = window.XFEL_SCAN_KEY;
    const data = new FormData();
    const file = form.querySelector(`[name="file_${key}"]`);
    const path = form.querySelector(`[name="path_${key}"]`);
    if (file && file.files[0]) data.append("file", file.files[0]);
    else if (path && !path.disabled) data.append("path", path.value);
    scanButton.disabled = true;
    try {
      const response = await fetch("/api/scan", { method: "POST", body: data });
      const payload = await response.json();
      if (!response.ok) {
        showError(payload.error || "Could not read that coordinate file.");
        return;
      }
      errorBox.hidden = true;
      scanSummary.textContent = `${payload.shown} residues listed from ${payload.file} (${payload.total} non-water hetero residues in the file; lipids and pigments are hidden).`;
      scanBody.replaceChildren();
      payload.rows.forEach((row) => {
        const tr = document.createElement("tr");
        [row.chain, row.resi, row.resname, row.natoms, row.occ, row.atoms].forEach((value) => {
          const td = document.createElement("td");
          td.textContent = value;
          tr.append(td);
        });
        tr.addEventListener("click", () => {
          form.querySelector('[name="site_chain"]').value = row.chain.trim();
          form.querySelector('[name="site_resi"]').value = row.resi;
          form.querySelector('[name="site_chain"]').focus();
        });
        scanBody.append(tr);
      });
      scanPanel.hidden = false;
      scanPanel.scrollIntoView({ behavior: "smooth", block: "start" });
    } catch (err) {
      showError("Could not reach the scan service.");
    } finally {
      scanButton.disabled = false;
    }
  });

  function syncStopButton(status) {
    if (!stopButton) return;
    const active = status === "queued" || status === "running" || status === "paused" || status === "stopping";
    if (status === "succeeded") {
      stopRequested = false;
      stopButton.hidden = false;
      stopButton.disabled = true;
      stopButton.classList.remove("stop");
      stopButton.classList.add("finished");
      stopButton.textContent = "Calculation Finished";
      stopButton.title = "";
      return;
    }
    stopButton.classList.add("stop");
    stopButton.classList.remove("finished");
    stopButton.title = "Interrupt this calculation. Inputs stay as they are, and files already written stay in the output directory.";
    stopButton.hidden = !active;
    if (!active) {
      stopRequested = false;
      stopButton.disabled = false;
      stopButton.textContent = "Stop calculation";
      return;
    }
    if (status === "stopping" || stopRequested) {
      stopButton.disabled = true;
      stopButton.textContent = "Stopping";
      return;
    }
    stopButton.disabled = false;
    stopButton.textContent = "Stop calculation";
  }

  // Tags CCP4 and similar logs actually use. Anything else, including
  // residue names such as <ALA>, stays visible as text.
  const LOG_TAGS = new Set([
    "a", "b", "big", "body", "br", "center", "code", "div", "em", "font",
    "h1", "h2", "h3", "h4", "head", "hr", "html", "i", "li", "ol", "p", "pre",
    "small", "span", "strong", "sub", "sup", "table", "tbody", "td", "tfoot",
    "th", "thead", "title", "tr", "tt", "u", "ul",
  ]);
  const LOG_VOID = new Set(["br", "hr"]);
  const LOG_ENTITIES = { amp: "&", lt: "<", gt: ">", quot: '"', apos: "'", nbsp: "\u00a0" };
  let logPending = "";
  let logParents = [logBox];

  function resetLog() {
    logPending = "";
    logParents = [logBox];
    logBox.textContent = "";
  }

  function appendLog(chunk) {
    if (!chunk) return;
    const text = logPending + chunk;
    logPending = "";
    let index = 0;
    while (index < text.length) {
      const start = text.indexOf("<", index);
      if (start === -1) {
        writeLogText(text.slice(index), true);
        return;
      }
      if (start > index) writeLogText(text.slice(index, start), false);
      const markup = readLogMarkup(text, start);
      if (markup.kind === "pending") {
        logPending = text.slice(start);
        return;
      }
      if (markup.kind === "skip") {
        index = markup.end;
        continue;
      }
      if (markup.kind === "literal") {
        writeLogText(text.slice(start, markup.end), false);
        index = markup.end;
        continue;
      }
      openOrCloseLogTag(markup);
      index = markup.end;
      if ((markup.name === "br" || markup.name === "hr") && text[index] === "\r") index += 1;
      if ((markup.name === "br" || markup.name === "hr") && text[index] === "\n") index += 1;
    }
  }

  function flushLog() {
    if (!logPending) return;
    const tail = logPending;
    logPending = "";
    appendLogText(tail);
  }

  function writeLogText(slice, atEnd) {
    if (!slice) return;
    let value = slice;
    if (atEnd && logParents.length > 1) {
      const hold = incompleteEntityLength(value);
      if (hold) {
        logPending = value.slice(value.length - hold);
        value = value.slice(0, -hold);
      }
    }
    if (value) appendLogText(value);
  }

  function appendLogText(value) {
    const shown = logParents.length > 1 ? decodeLogEntities(value) : value;
    const parent = logParents[logParents.length - 1];
    const last = parent.lastChild;
    if (last && last.nodeType === Node.TEXT_NODE) last.appendData(shown);
    else parent.appendChild(document.createTextNode(shown));
  }

  function readLogMarkup(text, index) {
    const rest = text.slice(index);
    if (rest.startsWith("<!--")) {
      const close = rest.indexOf("-->");
      if (close !== -1 && close <= 500) return { kind: "skip", end: index + close + 3 };
      if (close === -1 && !rest.includes("\n") && rest.length <= 500) return { kind: "pending" };
      return { kind: "literal", end: index + 1 };
    }
    if (/^<!doctype\b/i.test(rest)) {
      const close = rest.indexOf(">");
      if (close === -1) return rest.includes("\n") || rest.length > 500 ? { kind: "literal", end: index + 1 } : { kind: "pending" };
      return { kind: "skip", end: index + close + 1 };
    }
    const match = /^<\s*(\/?)\s*([a-zA-Z][a-zA-Z0-9]*)\b([^<>]*)>/.exec(rest);
    if (!match) {
      return couldBePartialTag(rest) ? { kind: "pending" } : { kind: "literal", end: index + 1 };
    }
    const name = match[2].toLowerCase();
    const end = index + match[0].length;
    if (!LOG_TAGS.has(name)) return { kind: "literal", end };
    return {
      kind: "tag",
      name,
      closing: match[1] === "/",
      selfClosing: match[1] !== "/" && /\/\s*$/.test(match[3]),
      attrs: match[3],
      raw: match[0],
      end,
    };
  }

  function couldBePartialTag(rest) {
    if (rest.includes("\n") || rest.includes(">") || rest.length > 500) return false;
    return /^<\s*(?:\/\s*)?(?:[a-zA-Z][a-zA-Z0-9]*)?$/.test(rest)
      || /^<\s*(?:\/\s*)?[a-zA-Z][a-zA-Z0-9]*\b[^<>]*$/.test(rest);
  }

  function openOrCloseLogTag(markup) {
    if (markup.closing) {
      closeLogTag(markup);
      return;
    }
    const el = document.createElement(markup.name);
    applyLogAttributes(el, markup.name, markup.attrs);
    logParents[logParents.length - 1].appendChild(el);
    if (!markup.selfClosing && !LOG_VOID.has(markup.name)) logParents.push(el);
  }

  function closeLogTag(markup) {
    if (LOG_VOID.has(markup.name)) return;
    for (let depth = logParents.length - 1; depth > 0; depth -= 1) {
      if (logParents[depth].tagName.toLowerCase() === markup.name) {
        logParents.length = depth;
        return;
      }
    }
    appendLogText(markup.raw);
  }

  function applyLogAttributes(el, name, source) {
    const attrs = parseLogAttributes(source);
    if (name === "a") {
      const href = safeLogHref(attrs.href);
      if (href) {
        el.setAttribute("href", href);
        el.setAttribute("target", "_blank");
        el.setAttribute("rel", "noopener noreferrer");
      }
    }
    if (name === "font") {
      const color = safeLogColor(attrs.color);
      if (color) el.style.color = color;
      const size = logFontSize(attrs.size);
      if (size) el.style.fontSize = size;
      const face = safeLogFace(attrs.face);
      if (face) el.style.fontFamily = face;
    }
    if (name === "td" || name === "th") {
      if (/^\d{1,3}$/.test(attrs.colspan || "")) el.colSpan = Number(attrs.colspan);
      if (/^\d{1,3}$/.test(attrs.rowspan || "")) el.rowSpan = Number(attrs.rowspan);
    }
    if (/^(left|right|center|justify)$/i.test(attrs.align || "")) {
      el.style.textAlign = attrs.align.toLowerCase();
    }
  }

  function parseLogAttributes(source) {
    const attrs = {};
    const pattern = /([a-zA-Z_:][-a-zA-Z0-9_:.]*)(?:\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"'=<>`]+)))?/g;
    let match = pattern.exec(source);
    while (match) {
      const key = match[1].toLowerCase();
      if (!key.startsWith("on")) attrs[key] = match[2] ?? match[3] ?? match[4] ?? "";
      match = pattern.exec(source);
    }
    return attrs;
  }

  function safeLogHref(value) {
    const href = (value || "").trim();
    if (!href || /[\u0000-\u001F\u007F]/.test(href)) return "";
    if (/^[a-z][a-z0-9+.-]*:/i.test(href)) return /^(https?:|mailto:)/i.test(href) ? href : "";
    if (href.startsWith("//")) return "";
    return "";
  }

  function safeLogColor(value) {
    const color = (value || "").trim();
    if (/^#(?:[0-9a-f]{3}|[0-9a-f]{6})$/i.test(color)) return color;
    if (!/^[a-z]{3,20}$/i.test(color)) return "";
    if (/^(inherit|initial|unset|revert|none|currentcolor|transparent)$/i.test(color)) return "";
    return color;
  }

  function logFontSize(value) {
    const size = (value || "").trim();
    const absolute = { 1: "0.75em", 2: "0.85em", 3: "1em", 4: "1.15em", 5: "1.35em", 6: "1.6em", 7: "2em" };
    if (absolute[size]) return absolute[size];
    const relative = /^([+-])([1-7])$/.exec(size);
    if (!relative) return "";
    const step = Number(relative[2]) * (relative[1] === "+" ? 1 : -1);
    return `${Math.max(0.7, 1 + step * 0.15).toFixed(2)}em`;
  }

  function safeLogFace(value) {
    const face = (value || "").trim();
    if (!/^[-a-zA-Z0-9 ,']{1,80}$/.test(face)) return "";
    return face;
  }

  function decodeLogEntities(text) {
    return text.replace(/&(#x[0-9a-fA-F]+|#\d+|[a-zA-Z]+);/g, (all, body) => {
      if (body[0] !== "#") return Object.prototype.hasOwnProperty.call(LOG_ENTITIES, body) ? LOG_ENTITIES[body] : all;
      const hex = body[1] === "x" || body[1] === "X";
      const code = hex ? Number.parseInt(body.slice(2), 16) : Number.parseInt(body.slice(1), 10);
      if (!Number.isInteger(code) || code < 0 || code > 0x10ffff) return all;
      if (code >= 0xd800 && code <= 0xdfff) return all;
      if (code < 32 && code !== 9 && code !== 10 && code !== 13) return all;
      return String.fromCodePoint(code);
    });
  }

  function incompleteEntityLength(text) {
    const amp = text.lastIndexOf("&");
    if (amp < 0) return 0;
    const tail = text.slice(amp);
    if (tail.length > 16) return 0;
    return /^&(?:#x[0-9a-fA-F]{0,6}|#\d{0,7}|[a-zA-Z]{0,8})$/.test(tail) ? tail.length : 0;
  }

  form.addEventListener("submit", async (event) => {
    event.preventDefault();
    const generation = ++pollGeneration;
    stopRequested = false;
    errorBox.hidden = true;
    result.hidden = true;
    jobId = null;
    resultShown = false;
    shownView = null;
    contourUnitChosen = null;
    setViewerTitle(null);
    if (continueButton) continueButton.hidden = true;
    if (stopButton) stopButton.hidden = true;
    disposeViewer();
    showReconstructionSteps([]);
    resetSummaryAction();
    resetLog();
    runPanel.hidden = false;
    runState.textContent = "Starting";
    runButton.disabled = true;
    runPanel.scrollIntoView({ behavior: "smooth", block: "start" });
    try {
      const response = await fetch(form.action, { method: "POST", body: new FormData(form) });
      const payload = await response.json();
      if (generation !== pollGeneration) return;
      if (!response.ok) {
        runState.textContent = "Not started";
        showError(payload.error || "The form could not be submitted.");
        runButton.disabled = false;
        return;
      }
      jobId = payload.id;
      syncStopButton("queued");
      poll(payload.id, 0, generation);
    } catch (err) {
      if (generation !== pollGeneration) return;
      runState.textContent = "Not started";
      showError("Could not reach the calculation service.");
      runButton.disabled = false;
    }
  });

  if (continueButton) {
    continueButton.addEventListener("click", async () => {
      if (!jobId) return;
      continueButton.disabled = true;
      try {
        const response = await fetch(`/api/jobs/${jobId}/continue`, { method: "POST" });
        const payload = await response.json();
        if (!response.ok) {
          showError(payload.error || "The calculation could not be continued.");
          continueButton.disabled = false;
        }
      } catch (err) {
        showError("Could not reach the calculation service.");
        continueButton.disabled = false;
      }
    });
  }

  if (stopButton) {
    stopButton.addEventListener("click", async () => {
      if (!jobId || stopButton.disabled) return;
      stopRequested = true;
      stopButton.disabled = true;
      stopButton.textContent = "Stopping";
      if (continueButton) continueButton.hidden = true;
      try {
        const response = await fetch(`/api/jobs/${jobId}/stop`, { method: "POST" });
        const payload = await response.json().catch(() => ({}));
        if (!response.ok) {
          stopRequested = false;
          showError(payload.error || "The calculation could not be stopped.");
          stopButton.disabled = false;
          stopButton.textContent = "Stop calculation";
        }
      } catch (err) {
        stopRequested = false;
        showError("Could not reach the calculation service.");
        stopButton.disabled = false;
        stopButton.textContent = "Stop calculation";
      }
    });
  }

  async function poll(id, offset, generation) {
    let response;
    try {
      response = await fetch(`/api/jobs/${id}?offset=${offset}`);
    } catch (err) {
      if (generation !== pollGeneration) return;
      runState.textContent = "Lost contact with the job";
      runButton.disabled = false;
      return;
    }
    if (generation !== pollGeneration) return;
    if (!response.ok) {
      runState.textContent = "Lost contact with the job";
      runButton.disabled = false;
      return;
    }
    const payload = await response.json();
    if (generation !== pollGeneration) return;
    if (payload.log) {
      const nearBottom = logBox.scrollHeight - logBox.scrollTop - logBox.clientHeight < 40;
      appendLog(payload.log);
      if (nearBottom) logBox.scrollTop = logBox.scrollHeight;
    }
    runState.textContent = statusLabel(payload);
    syncStopButton(payload.status);
    if (continueButton) {
      const waiting = payload.status === "paused";
      continueButton.hidden = !waiting;
      continueButton.disabled = !waiting;
    }
    if (Array.isArray(payload.steps) && payload.steps.length) {
      showReconstructionSteps(payload.steps);
    }
    syncSummaryButton(payload.status);
    const viewId = payload.result && payload.result.view_id;
    if (payload.result && viewId && viewId !== shownView) {
      shownView = viewId;
      resultShown = true;
      showResult(payload.result);
      if (payload.result.checkpoint) result.scrollIntoView({ behavior: "smooth", block: "start" });
    }
    const finished = payload.status === "succeeded" || payload.status === "failed" || payload.status === "stopped";
    if (finished) {
      runButton.disabled = false;
      if (payload.status === "failed") showError(payload.error || "The calculation failed. The log above has the last CCP4 or PyMOL output.");
      if (payload.result && !resultShown) {
        resultShown = true;
        showResult(payload.result);
      }
      if (payload.log && payload.log.length >= 120000) {
        poll(id, payload.offset, generation);
        return;
      }
      flushLog();
      return;
    }
    window.setTimeout(() => poll(id, payload.offset, generation), 1500);
  }

  function stepText(step, site) {
    if (step === "final") return "final";
    const number = Number(step);
    if (!Number.isInteger(number) || number < 1) return "";
    if (site === null || site === undefined || site === "") return String(number);
    const siteNumber = Number(site);
    if (!Number.isInteger(siteNumber) || siteNumber < 0) return String(number);
    return `${siteNumber}-${String(number).padStart(2, "0")}`;
  }

  function statusLabel(payload) {
    const withElapsed = (text) => (
      payload.elapsed && (payload.status === "succeeded" || payload.status === "failed" || payload.status === "stopped")
        ? `${text} in ${payload.elapsed}`
        : text
    );
    if (payload.step === "final") {
      if (payload.status === "running") return "Running the final refinement";
      if (payload.status === "paused") return "Paused for inspection after the final refinement";
      if (payload.status === "stopping") return "Stopping during the final refinement";
      if (payload.status === "stopped") return withElapsed("Stopped during the final refinement");
    }
    const label = stepText(payload.step, payload.site);
    if (payload.status === "running" && label) return `Running step ${label}`;
    if (payload.status === "paused" && label) return `Paused for inspection after step ${label}`;
    if (payload.status === "stopping" && label) return `Stopping during step ${label}`;
    if (payload.status === "stopped" && label) return withElapsed(`Stopped during step ${label}`);
    const labels = {
      queued: "Queued",
      running: "Running",
      paused: "Paused for inspection",
      stopping: "Stopping",
      stopped: "Stopped",
      succeeded: "Finished",
      failed: "Failed",
    };
    return withElapsed(labels[payload.status] || payload.status);
  }

  function appendFile(role, path) {
    const wrap = document.createElement("div");
    const dt = document.createElement("dt");
    const dd = document.createElement("dd");
    dt.textContent = role;
    dd.textContent = path;
    wrap.append(dt, dd);
    fileList.append(wrap);
  }

  function setViewerTitle(data) {
    if (!viewerTitle) return;
    if (data && data.final_refinement) {
      viewerTitle.textContent = "Final refinement";
      return;
    }
    const label = stepText(data && data.iteration, data && data.site);
    viewerTitle.textContent = label ? `Reconstruction Step: ${label}` : viewerTitleDefault;
  }

  let shownStepCount = 0;

  function resetSummaryAction() {
    const actions = document.getElementById("summary-actions");
    const summaryError = document.getElementById("summary-error");
    const summaryResult = document.getElementById("summary-result");
    const summaryResid = document.getElementById("summary-resid");
    const summaryResid1 = document.getElementById("summary-resid1");
    if (actions) actions.hidden = true;
    if (summaryError) summaryError.hidden = true;
    if (summaryResult) summaryResult.hidden = true;
    if (summaryResid) summaryResid.value = "";
    if (summaryResid1) summaryResid1.value = "";
  }

  function syncSummaryButton(status) {
    const actions = document.getElementById("summary-actions");
    if (!actions) return;
    actions.hidden = status !== "succeeded";
  }

  const summaryButton = document.getElementById("summary-btn");
  if (summaryButton) {
    summaryButton.addEventListener("click", async () => {
      if (!jobId || summaryButton.disabled) return;
      const summaryError = document.getElementById("summary-error");
      const summaryResult = document.getElementById("summary-result");
      const summaryResid = document.getElementById("summary-resid");
      const summaryResid1 = document.getElementById("summary-resid1");
      const resid = summaryResid ? summaryResid.value.trim() : "";
      const resid1 = summaryResid1 ? summaryResid1.value.trim() : "";
      summaryButton.disabled = true;
      if (summaryResid) summaryResid.disabled = true;
      if (summaryResid1) summaryResid1.disabled = true;
      summaryButton.textContent = "Preparing summary";
      if (summaryError) summaryError.hidden = true;
      if (summaryResult) summaryResult.hidden = true;
      try {
        const response = await fetch(`/api/jobs/${jobId}/summary`, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(
            Object.assign({}, resid ? { resid } : {}, resid1 ? { resid1 } : {})
          ),
        });
        const payload = await response.json().catch(() => ({}));
        if (!response.ok) {
          if (summaryError) {
            summaryError.textContent = payload.error || "The summary could not be written.";
            summaryError.hidden = false;
          }
          return;
        }
        if (summaryResult) {
          summaryResult.textContent = `Summary written in ${payload.summary}`;
          summaryResult.hidden = false;
        }
        const listed = Array.from(fileList.querySelectorAll("dt")).some(
          (node) => node.textContent === "Reconstruction summary" || node.textContent === "Omit summary"
        );
        if (!listed) appendFile(payload.role || "Summary", payload.summary);
      } catch (err) {
        if (summaryError) {
          summaryError.textContent = "Could not reach the calculation service.";
          summaryError.hidden = false;
        }
      } finally {
        summaryButton.disabled = false;
        if (summaryResid) summaryResid.disabled = false;
        if (summaryResid1) summaryResid1.disabled = false;
        summaryButton.textContent = "Prepare summary";
      }
    });
  }

  function showReconstructionSteps(steps) {
    const box = document.getElementById("reconstruction-steps");
    const host = document.getElementById("reconstruction-steps-table");
    if (!box || !host) return;
    if (!Array.isArray(steps) || !steps.length) {
      shownStepCount = 0;
      box.hidden = true;
      host.replaceChildren();
      return;
    }
    if (steps.length === shownStepCount && host.childElementCount) return;
    shownStepCount = steps.length;
    host.replaceChildren();
    const dash = "—";
    const fixed = (value, digits) => (
      typeof value === "number" && Number.isFinite(value) ? value.toFixed(digits) : dash
    );
    const coordinates = (value) => (
      Array.isArray(value) && value.length === 3
        ? value.map((item) => fixed(item, 3)).join(", ")
        : dash
    );
    const columns = [
      ["Step", ""],
      ["Time", ""],
      ["R-factor", "num"],
      ["R-free", "num"],
      ["Added atom", ""],
      ["Coordinates (Å)", "num"],
      ["Distance to reference (Å)", "num"],
      ["Voxel density", "num"],
      ["Note", "note"],
    ];
    const table = document.createElement("table");
    const header = document.createElement("tr");
    columns.forEach(([label, kind]) => {
      const cell = document.createElement("th");
      cell.textContent = label;
      if (kind) cell.className = kind;
      cell.scope = "col";
      header.append(cell);
    });
    const thead = document.createElement("thead");
    thead.append(header);
    const tbody = document.createElement("tbody");
    steps.forEach((step) => {
      const values = [
        [step.step_label || stepText(step.step, step.site) || String(step.step), ""],
        [step.time ? String(step.time) : dash, ""],
        [fixed(step.r_factor, 4), "num"],
        [fixed(step.r_free, 4), "num"],
        [step.atom ? String(step.atom) : dash, ""],
        [coordinates(step.coordinates), "num"],
        [fixed(step.distance, 2), "num"],
        [fixed(step.density, 3), "num"],
        [step.note ? String(step.note) : "", "note"],
      ];
      const row = document.createElement("tr");
      values.forEach(([value, kind]) => {
        const cell = document.createElement("td");
        cell.textContent = value;
        if (kind) cell.className = kind;
        row.append(cell);
      });
      tbody.append(row);
    });
    table.append(thead, tbody);
    host.append(table);
    box.hidden = false;
  }

  function formatStat(value, digits) {
    return typeof value === "number" && Number.isFinite(value) ? value.toFixed(digits) : null;
  }

  function formatRPair(initial, final) {
    const left = formatStat(initial, 4);
    const right = formatStat(final, 4);
    if (left && right) return `initial ${left}, final ${right}`;
    if (right) return `final ${right}`;
    if (left) return `initial ${left}`;
    return "—";
  }

  function formatRmsd(summary) {
    const rmsd = summary.rmsd;
    if (typeof rmsd !== "number" || !Number.isFinite(rmsd)) return "—";
    const digits = rmsd < 0.01 ? 4 : 3;
    const atoms = Number(summary.rmsd_atoms);
    const count = Number.isInteger(atoms) && atoms > 0
      ? ` (${atoms.toLocaleString("en-US")} atoms)`
      : "";
    return `${rmsd.toFixed(digits)} Å${count}`;
  }

  function appendStat(list, label, value) {
    const row = document.createElement("div");
    const term = document.createElement("dt");
    const detail = document.createElement("dd");
    term.textContent = label;
    detail.textContent = value;
    row.append(term, detail);
    list.append(row);
  }

  function niceStep(span, count) {
    if (!(span > 0)) return 1;
    const raw = span / Math.max(count, 1);
    const power = 10 ** Math.floor(Math.log10(raw));
    const scaled = raw / power;
    const nice = scaled <= 1.5 ? 1 : scaled <= 3 ? 2 : scaled <= 7 ? 5 : 10;
    return nice * power;
  }

  function cycleStep(span) {
    if (span <= 10) return 1;
    if (span <= 20) return 2;
    if (span <= 50) return 5;
    return Math.max(1, Math.round(niceStep(span, 6)));
  }

  function axisTicks(min, max, step) {
    const values = [];
    const start = Math.ceil((min - step * 1e-6) / step) * step;
    for (let value = start; value <= max + step * 1e-6; value += step) {
      values.push(Number(value.toPrecision(12)));
      if (values.length > 12) break;
    }
    return values;
  }

  function svgEl(name, attrs) {
    const node = document.createElementNS("http://www.w3.org/2000/svg", name);
    Object.entries(attrs).forEach(([key, value]) => node.setAttribute(key, String(value)));
    return node;
  }

  function formatAxisTick(value, step) {
    const abs = Math.abs(step);
    if (abs > 0 && abs < 0.001) return value.toExponential(1);
    const digits = abs >= 0.1 ? 2 : abs >= 0.01 ? 3 : 4;
    return value.toFixed(digits);
  }

  function formatPoint(value) {
    if (typeof value !== "number" || !Number.isFinite(value)) return "—";
    const abs = Math.abs(value);
    if (abs !== 0 && abs < 0.0001) return value.toExponential(2);
    if (abs < 0.01) return value.toFixed(4);
    return value.toFixed(3);
  }

  function yRange(values) {
    let yMin = Math.min(...values);
    let yMax = Math.max(...values);
    if (!(yMax - yMin > 1e-8)) {
      const pad = Math.max(Math.abs(yMax) * 0.2, 1e-4);
      return [yMin - pad, yMax + pad];
    }
    const room = (yMax - yMin) * 0.12;
    return [yMin - room, yMax + room];
  }

  function finiteRows(rows) {
    return (rows || [])
      .filter((row) => Number.isFinite(row.cycle) && Number.isFinite(row.value))
      .slice()
      .sort((left, right) => left.cycle - right.cycle);
  }

  function cyclePlot({ ariaLabel, left, right }) {
    const sides = [left, right].filter((group) => Array.isArray(group) && group.length);
    sides.forEach((group) => {
      group.forEach((series) => {
        series.rows = finiteRows(series.rows);
      });
    });
    const used = sides
      .map((group) => group.filter((series) => series.rows.length))
      .filter((group) => group.length);
    if (!used.length) return null;
    const [leftSeries, rightSeries] = used;
    const width = 720;
    const height = 280;
    const pad = { left: 72, right: rightSeries ? 78 : 18, top: 16, bottom: 46 };
    const plotW = width - pad.left - pad.right;
    const plotH = height - pad.top - pad.bottom;
    const cycles = used.flatMap((group) => group.flatMap((series) => series.rows.map((row) => row.cycle)));
    let xMin = Math.min(...cycles);
    let xMax = Math.max(...cycles);
    const xPad = Math.max((xMax - xMin) * 0.06, 0.35);
    xMin -= xPad;
    xMax += xPad;
    const xOf = (cycle) => pad.left + ((cycle - xMin) / (xMax - xMin)) * plotW;
    const yScale = (values) => {
      const [yMin, yMax] = yRange(values);
      const step = niceStep(yMax - yMin, 5);
      return {
        yMin,
        yMax,
        step,
        yOf: (value) => pad.top + (1 - (value - yMin) / (yMax - yMin)) * plotH,
      };
    };
    const leftAxis = yScale(leftSeries.flatMap((series) => series.rows.map((row) => row.value)));
    const rightAxis = rightSeries
      ? yScale(rightSeries.flatMap((series) => series.rows.map((row) => row.value)))
      : null;
    const svg = svgEl("svg", { viewBox: `0 0 ${width} ${height}`, role: "img", "aria-label": ariaLabel });
    const title = svgEl("title", {});
    title.textContent = ariaLabel;
    svg.append(title);
    axisTicks(leftAxis.yMin, leftAxis.yMax, leftAxis.step).forEach((tick) => {
      const y = leftAxis.yOf(tick);
      svg.append(svgEl("line", { class: "grid", x1: pad.left, y1: y, x2: pad.left + plotW, y2: y }));
      const label = svgEl("text", { class: "tick", x: pad.left - 8, y: y + 4, "text-anchor": "end" });
      label.textContent = formatAxisTick(tick, leftAxis.step);
      svg.append(label);
    });
    if (rightAxis) {
      axisTicks(rightAxis.yMin, rightAxis.yMax, rightAxis.step).forEach((tick) => {
        const label = svgEl("text", {
          class: "tick",
          x: pad.left + plotW + 8,
          y: rightAxis.yOf(tick) + 4,
          "text-anchor": "start",
        });
        label.textContent = formatAxisTick(tick, rightAxis.step);
        svg.append(label);
      });
    }
    svg.append(svgEl("line", {
      class: "axis",
      x1: pad.left,
      y1: pad.top,
      x2: pad.left,
      y2: pad.top + plotH,
    }));
    svg.append(svgEl("line", {
      class: "axis",
      x1: pad.left + plotW,
      y1: pad.top,
      x2: pad.left + plotW,
      y2: pad.top + plotH,
    }));
    svg.append(svgEl("line", {
      class: "axis",
      x1: pad.left,
      y1: pad.top + plotH,
      x2: pad.left + plotW,
      y2: pad.top + plotH,
    }));
    axisTicks(xMin, xMax, cycleStep(xMax - xMin)).forEach((tick) => {
      const x = xOf(tick);
      if (x < pad.left - 1 || x > pad.left + plotW + 1) return;
      const label = svgEl("text", { class: "tick", x, y: pad.top + plotH + 18, "text-anchor": "middle" });
      label.textContent = String(Math.round(tick));
      svg.append(label);
    });
    const xLabel = svgEl("text", {
      class: "tick",
      x: pad.left + plotW / 2,
      y: height - 6,
      "text-anchor": "middle",
    });
    xLabel.textContent = "Cycle";
    svg.append(xLabel);
    const draw = (series, axis) => {
      if (series.rows.length >= 2) {
        const path = series.rows.map((row) => `${xOf(row.cycle)},${axis.yOf(row.value)}`).join(" ");
        svg.append(svgEl("polyline", { class: series.lineClass, points: path }));
      }
      series.rows.forEach((row) => {
        const dot = svgEl("circle", {
          class: series.dotClass,
          cx: xOf(row.cycle),
          cy: axis.yOf(row.value),
          r: 3.5,
        });
        const tip = svgEl("title", {});
        tip.textContent = `Cycle ${row.cycle}: ${series.name} ${formatPoint(row.value)}`;
        dot.append(tip);
        svg.append(dot);
      });
    };
    leftSeries.forEach((series) => draw(series, leftAxis));
    if (rightAxis) rightSeries.forEach((series) => draw(series, rightAxis));
    return { svg, split: Boolean(rightSeries) };
  }

  function rFactorFigure(series) {
    const points = series
      .filter((row) => Number.isFinite(row.cycle) && Number.isFinite(row.r_factor))
      .slice()
      .sort((left, right) => left.cycle - right.cycle);
    if (points.length < 1) return null;
    const left = [{
      name: "R factor",
      swatch: "r-factor",
      lineClass: "r-factor",
      dotClass: "dot-r",
      rows: points.map((row) => ({ cycle: row.cycle, value: row.r_factor })),
    }];
    const free = points.filter((row) => Number.isFinite(row.r_free));
    if (free.length) {
      left.push({
        name: "Free R factor",
        swatch: "r-free",
        lineClass: "r-free",
        dotClass: "dot-free",
        rows: free.map((row) => ({ cycle: row.cycle, value: row.r_free })),
      });
    }
    const figure = cyclePlot({ ariaLabel: "R factor versus refinement cycle", left });
    return figure ? { ...figure, legend: left } : null;
  }

  function shiftRows(shifts, key) {
    return shifts
      .filter((row) => Number.isFinite(row.cycle) && Number.isFinite(row[key]))
      .map((row) => ({ cycle: row.cycle, value: row[key] }));
  }

  function shiftFigure(shifts) {
    const maximum = shiftRows(shifts, "maximum");
    const average = shiftRows(shifts, "average");
    const rms = shiftRows(shifts, "rms");
    const series = [
      {
        name: "Maximum",
        swatch: "shift-maximum",
        lineClass: "shift-maximum",
        dotClass: "dot-shift-maximum",
        rows: maximum,
      },
      {
        name: "Average",
        swatch: "shift-average",
        lineClass: "shift-average",
        dotClass: "dot-shift-average",
        rows: average,
      },
      {
        name: "RMS",
        swatch: "shift-rms",
        lineClass: "shift-rms",
        dotClass: "dot-shift-rms",
        rows: rms,
      },
    ].filter((item) => item.rows.length);
    if (!series.length) return null;
    const maxAbs = Math.max(0, ...maximum.map((row) => Math.abs(row.value)));
    const smallAbs = Math.max(0, ...average.concat(rms).map((row) => Math.abs(row.value)));
    const split = maximum.length > 0 && smallAbs > 0 && maxAbs / smallAbs > 8;
    const figure = cyclePlot({
      ariaLabel: "Positional shift versus refinement cycle",
      left: split ? [series[0]] : series,
      right: split ? series.slice(1) : null,
    });
    return figure ? { ...figure, legend: series } : null;
  }

  function appendPlot(host, heading, figure, note) {
    const title = document.createElement("h4");
    title.textContent = heading;
    host.append(title, figure.svg);
    if (note) {
      const line = document.createElement("p");
      line.className = "hint";
      line.textContent = note;
      host.append(line);
    }
    const legend = document.createElement("p");
    legend.className = "refinement-legend";
    figure.legend.forEach((item) => {
      const entry = document.createElement("span");
      const swatch = document.createElement("i");
      swatch.className = item.swatch;
      entry.append(swatch, document.createTextNode(item.name));
      legend.append(entry);
    });
    host.append(legend);
  }

  function showRefinementSummary(summary) {
    const box = document.getElementById("refinement-summary");
    if (!box) return;
    const cycles = summary && Number(summary.cycles);
    const stats = document.getElementById("refinement-stats");
    const plot = document.getElementById("refinement-plot");
    if (!summary || !Number.isFinite(cycles) || cycles <= 0) {
      box.hidden = true;
      if (stats) stats.replaceChildren();
      if (plot) {
        plot.hidden = true;
        plot.replaceChildren();
      }
      return;
    }
    if (stats) {
      stats.replaceChildren();
      appendStat(stats, "Refinement cycles", String(cycles));
      appendStat(stats, "R factor", formatRPair(summary.r_initial, summary.r_final));
      appendStat(stats, "Free R factor", formatRPair(summary.rfree_initial, summary.rfree_final));
      appendStat(stats, "Coordinate RMSD", formatRmsd(summary));
    }
    if (plot) {
      plot.replaceChildren();
      const series = Array.isArray(summary.series) ? summary.series : [];
      const rFigure = rFactorFigure(series);
      if (rFigure) {
        appendPlot(plot, "R factor vs. refinement cycle", rFigure);
      } else {
        const note = document.createElement("p");
        note.className = "hint";
        note.textContent = "The REFMAC log did not list R factor at each cycle, so there is no plot.";
        plot.append(note);
      }
      const shifts = Array.isArray(summary.shifts) ? summary.shifts : [];
      const shift = shiftFigure(shifts);
      if (shift) {
        appendPlot(
          plot,
          "Positional shift vs. refinement cycle",
          shift,
          shift.split
            ? "The left axis is the maximum shift, in Å. The right axis is the average and the RMS, also in Å."
            : "Average, maximum, and RMS positional shift reported by REFMAC, in Å."
        );
      } else {
        const note = document.createElement("p");
        note.className = "hint";
        note.textContent = "The REFMAC log did not list positional shifts at each cycle, so there is no shift plot.";
        plot.append(note);
      }
      plot.hidden = false;
    }
    box.hidden = false;
  }

  function showResult(data) {
    setViewerTitle(data);
    const savedFigure = figure.closest(".static-figure");
    if (data.figure_url) {
      figure.src = `${data.figure_url}?t=${Date.now()}`;
      if (savedFigure) savedFigure.hidden = false;
    } else if (savedFigure) {
      figure.removeAttribute("src");
      savedFigure.hidden = true;
    }
    caption.textContent = data.caption;
    showRefinementSummary(data.refinement);
    if (Array.isArray(data.steps) && data.steps.length) showReconstructionSteps(data.steps);
    if (data.viewer && data.viewer.voxel && data.iteration != null) {
      data.viewer.voxel.step = data.iteration;
      if (data.site !== null && data.site !== undefined) data.viewer.voxel.site = data.site;
    }
    baseScene = data.viewer;
    activeSiteId = Number(data.site) === 1 && baseScene && baseScene.additional ? "additional" : "main";
    syncSiteSwitch();
    loadViewer(sceneForSite(activeSiteId));
    fileList.replaceChildren();
    const rows = [
      ["Output directory", data.output_dir],
      ["Extended map", data.final_map],
      ["Site fragment", data.fragment],
      ["PyMOL script", data.pymol_script],
    ];
    if (data.additional_fragment) rows.splice(3, 0, ["Additional site map", data.additional_fragment]);
    rows.forEach(([role, path]) => appendFile(role, path));
    result.hidden = false;
  }

  function atomSelection(spec) {
    let sele = `.${spec.atom} and ${spec.resi}:${spec.chain}`;
    if (spec.alt) sele += ` and %${spec.alt}`;
    return sele;
  }

  function atomIndices(structure, spec) {
    const indices = structure.getAtomIndices(new NGL.Selection(atomSelection(spec)));
    return indices || [];
  }

  function applyScriptBonds(component, scene) {
    const bonds = scene.bonds || [];
    if (!bonds.length || !scene.site) return;
    const structure = component.structure;
    const store = structure.bondStore;
    const site = new Set(structure.getAtomIndices(new NGL.Selection(`${scene.site.resi}:${scene.site.chain}`)) || []);
    const kept = [];
    for (let index = 0; index < store.count; index += 1) {
      const left = store.atomIndex1[index];
      const right = store.atomIndex2[index];
      if (site.has(left) || site.has(right)) continue;
      kept.push([left, right, store.bondOrder[index] || 1]);
    }
    store.count = 0;
    const leftAtom = structure.getAtomProxy();
    const rightAtom = structure.getAtomProxy();
    kept.forEach(([left, right, order]) => {
      leftAtom.index = left;
      rightAtom.index = right;
      store.addBond(leftAtom, rightAtom, order);
    });
    bonds.forEach((bond) => {
      atomIndices(structure, bond.a).forEach((left) => {
        atomIndices(structure, bond.b).forEach((right) => {
          if (left === right) return;
          leftAtom.index = left;
          rightAtom.index = right;
          store.addBond(leftAtom, rightAtom, 1);
        });
      });
    });
    structure.finalizeBonds();
  }

  function pairKey(left, right) {
    return left < right ? [left, right] : [right, left];
  }

  function componentFor(source) {
    return source === "light" ? lightComponent : structureComponent;
  }

  function structureFor(source) {
    const component = componentFor(source);
    return component ? component.structure : null;
  }

  function describePick(pick) {
    const structure = structureFor(pick.source);
    const atom = structure.getAtomProxy();
    atom.index = pick.index;
    const alt = atom.altloc && atom.altloc.trim() ? ` alt ${atom.altloc.trim()}` : "";
    const chain = (atom.chainname || "").trim();
    const where = pick.source === "light" ? " light" : "";
    return `${atom.atomname.trim()} ${chain}/${atom.resno}${alt}${where}`;
  }

  function samePick(left, right) {
    return !!left && !!right && left.source === right.source && left.index === right.index;
  }

  function bondSlotIn(structure, left, right) {
    const [first, second] = pairKey(left, right);
    const store = structure.bondStore;
    for (let index = 0; index < store.count; index += 1) {
      if (store.atomIndex1[index] === first && store.atomIndex2[index] === second) return index;
    }
    return -1;
  }

  function bondSlot(left, right) {
    return bondSlotIn(structureComponent.structure, left, right);
  }

  function addBondIn(structure, left, right) {
    const first = structure.getAtomProxy();
    const second = structure.getAtomProxy();
    first.index = left;
    second.index = right;
    structure.bondStore.addBond(first, second, 1);
  }

  function removeBondIn(structure, left, right) {
    const slot = bondSlotIn(structure, left, right);
    if (slot < 0) return false;
    const store = structure.bondStore;
    const last = store.count - 1;
    if (slot !== last) {
      store.atomIndex1[slot] = store.atomIndex1[last];
      store.atomIndex2[slot] = store.atomIndex2[last];
      store.bondOrder[slot] = store.bondOrder[last];
    }
    store.count = last;
    return true;
  }

  function distanceSlot(left, right) {
    const [first, second] = pairKey(left, right);
    return distancePairs.findIndex((pair) => pair[0] === first && pair[1] === second);
  }

  function refreshComponentSticks(component) {
    if (!component) return;
    const structure = component.structure;
    structure.finalizeBonds();
    // The stick view keeps the bond list it had when it was built. A new bond
    // is stored on the structure, but it stays invisible until that list is rebuilt.
    const views = [];
    if (component.structureView) views.push(component.structureView);
    (component.reprList || []).forEach((entry) => {
      const repr = entry.repr || entry;
      if (repr.structureView) views.push(repr.structureView);
    });
    views.forEach((view) => view.refresh());
    component.rebuildRepresentations();
  }

  function refreshSticks() {
    refreshComponentSticks(structureComponent);
    syncLightBonds();
  }

  function atomIdentity(atom) {
    return {
      chain: (atom.chainname || "").trim(),
      resi: atom.resno,
      name: atom.atomname.trim(),
      alt: (atom.altloc || "").trim(),
    };
  }

  function selectedAtomSet(structure, selection) {
    return new Set(structure.getAtomIndices(new NGL.Selection(selection)) || []);
  }

  function atomsMatching(structure, selected, spec) {
    const atom = structure.getAtomProxy();
    const found = [];
    selected.forEach((index) => {
      atom.index = index;
      const identity = atomIdentity(atom);
      if (identity.chain !== spec.chain || identity.resi !== spec.resi || identity.name !== spec.name) return;
      if (spec.alt && identity.alt !== spec.alt) return;
      found.push(identity.alt ? { index, alt: identity.alt } : { index, alt: "" });
    });
    return found;
  }

  // Same-altloc copies stay paired. An atom with no altloc bonds to each
  // conformer of the other atom, which is how a single metal meets split ligands.
  function pairConformers(left, right, order, into) {
    left.forEach((first) => {
      right.forEach((second) => {
        if (first.alt && second.alt && first.alt !== second.alt) return;
        if (first.index === second.index) return;
        const low = Math.min(first.index, second.index);
        const high = Math.max(first.index, second.index);
        const key = `${low}:${high}`;
        if (into.seen.has(key)) return;
        into.seen.add(key);
        into.pairs.push([low, high, order]);
      });
    });
  }

  function selectionBondSpecs(structure, selected) {
    const store = structure.bondStore;
    const atom = structure.getAtomProxy();
    const specs = [];
    for (let index = 0; index < store.count; index += 1) {
      const left = store.atomIndex1[index];
      const right = store.atomIndex2[index];
      if (!selected.has(left) || !selected.has(right)) continue;
      atom.index = left;
      const a = atomIdentity(atom);
      atom.index = right;
      const b = atomIdentity(atom);
      specs.push({ a, b, order: store.bondOrder[index] || 1 });
    }
    return specs;
  }

  function replaceSelectionBonds(structure, selected, pairs) {
    const store = structure.bondStore;
    const kept = [];
    for (let index = 0; index < store.count; index += 1) {
      const left = store.atomIndex1[index];
      const right = store.atomIndex2[index];
      if (selected.has(left) && selected.has(right)) continue;
      kept.push([left, right, store.bondOrder[index] || 1]);
    }
    store.count = 0;
    const leftAtom = structure.getAtomProxy();
    const rightAtom = structure.getAtomProxy();
    kept.concat(pairs).forEach(([left, right, order]) => {
      leftAtom.index = left;
      rightAtom.index = right;
      store.addBond(leftAtom, rightAtom, order);
    });
    structure.finalizeBonds();
  }

  function copySelectionBonds(source, target, selection) {
    if (!selection) return;
    const sourceSelected = selectedAtomSet(source, selection);
    const targetSelected = selectedAtomSet(target, selection);
    const specs = selectionBondSpecs(source, sourceSelected);
    const into = { seen: new Set(), pairs: [] };
    specs.forEach((spec) => {
      const left = atomsMatching(target, targetSelected, spec.a);
      const right = atomsMatching(target, targetSelected, spec.b);
      pairConformers(left, right, spec.order, into);
    });
    replaceSelectionBonds(target, targetSelected, into.pairs);
  }

  function identityKey(identity) {
    return `${identity.chain}|${identity.resi}|${identity.name}|${identity.alt}`;
  }

  function pairIdentityKey(left, right) {
    const a = identityKey(left);
    const b = identityKey(right);
    return a < b ? `${a}~${b}` : `${b}~${a}`;
  }

  function identityAt(source, index) {
    const atom = structureFor(source).getAtomProxy();
    atom.index = index;
    return atomIdentity(atom);
  }

  function findAtom(source, identity) {
    const structure = structureFor(source);
    if (!structure || !surfaceSelection) return null;
    const selected = selectedAtomSet(structure, surfaceSelection);
    const atom = structure.getAtomProxy();
    let found = null;
    selected.forEach((index) => {
      if (found != null) return;
      atom.index = index;
      const id = atomIdentity(atom);
      if (id.chain === identity.chain && id.resi === identity.resi && id.name === identity.name && id.alt === identity.alt) {
        found = index;
      }
    });
    return found;
  }

  function omitIndexFor(pick) {
    if (pick.source === "model") return pick.index;
    return findAtom("model", identityAt("light", pick.index));
  }

  function applyLightExtraBonds() {
    if (!lightComponent) return;
    const structure = lightComponent.structure;
    lightExtraBonds.forEach((bond) => {
      const left = findAtom("light", bond.a);
      const right = findAtom("light", bond.b);
      if (left == null || right == null || left === right) return;
      if (bondSlotIn(structure, left, right) >= 0) return;
      addBondIn(structure, left, right);
    });
  }

  function forgetLightRemoval(left, right) {
    const key = pairIdentityKey(identityAt("light", left), identityAt("light", right));
    lightRemovedBonds = lightRemovedBonds.filter((bond) => pairIdentityKey(bond.a, bond.b) !== key);
  }

  function rememberLightRemoval(left, right) {
    forgetLightRemoval(left, right);
    lightRemovedBonds.push({ a: identityAt("light", left), b: identityAt("light", right) });
  }

  function applyLightRemovals() {
    lightRemovedBonds.forEach((bond) => {
      const left = findAtom("light", bond.a);
      const right = findAtom("light", bond.b);
      if (left == null || right == null || left === right) return;
      removeBondIn(lightComponent.structure, left, right);
    });
  }

  function syncLightBonds() {
    if (!lightComponent || !surfaceSelection) return;
    if (lightBondScene) {
      applyScriptBonds(lightComponent, lightBondScene);
      applyLightRemovals();
      applyLightExtraBonds();
      refreshComponentSticks(lightComponent);
      return;
    }
    if (!structureComponent) return;
    copySelectionBonds(structureComponent.structure, lightComponent.structure, surfaceSelection);
    applyLightExtraBonds();
    refreshComponentSticks(lightComponent);
  }

  function dropLightExtra(left, right) {
    const key = pairIdentityKey(identityAt("light", left), identityAt("light", right));
    const before = lightExtraBonds.length;
    lightExtraBonds = lightExtraBonds.filter((bond) => pairIdentityKey(bond.a, bond.b) !== key);
    return lightExtraBonds.length !== before;
  }

  function addBondBetween(left, right) {
    if (bondSlot(left, right) >= 0) return false;
    addBondIn(structureComponent.structure, left, right);
    refreshSticks();
    return true;
  }

  function removeBondBetween(left, right) {
    if (!removeBondIn(structureComponent.structure, left, right)) return false;
    refreshSticks();
    return true;
  }

  function addBondFromPicks(left, right) {
    if (lightBondScene && left.source === "light" && right.source === "light") {
      if (bondSlotIn(lightComponent.structure, left.index, right.index) >= 0) return false;
      forgetLightRemoval(left.index, right.index);
      lightExtraBonds.push({ a: identityAt("light", left.index), b: identityAt("light", right.index) });
      const omitLeft = omitIndexFor(left);
      const omitRight = omitIndexFor(right);
      if (omitLeft != null && omitRight != null) return addBondBetween(omitLeft, omitRight);
      syncLightBonds();
      return true;
    }
    const omitLeft = omitIndexFor(left);
    const omitRight = omitIndexFor(right);
    if (omitLeft != null && omitRight != null) return addBondBetween(omitLeft, omitRight);
    if (left.source !== "light" || right.source !== "light") return null;
    if (bondSlotIn(lightComponent.structure, left.index, right.index) >= 0) return false;
    lightExtraBonds.push({ a: identityAt("light", left.index), b: identityAt("light", right.index) });
    syncLightBonds();
    return true;
  }

  function removeBondFromPicks(left, right) {
    let removed = false;
    if (left.source === "light" && right.source === "light") {
      if (lightBondScene) rememberLightRemoval(left.index, right.index);
      if (dropLightExtra(left.index, right.index)) removed = true;
    }
    const omitLeft = omitIndexFor(left);
    const omitRight = omitIndexFor(right);
    if (omitLeft != null && omitRight != null && bondSlot(omitLeft, omitRight) >= 0) {
      return removeBondBetween(omitLeft, omitRight) || removed;
    }
    if (left.source === "light" && right.source === "light") {
      if (removeBondIn(lightComponent.structure, left.index, right.index)) removed = true;
      if (removed) syncLightBonds();
    }
    return removed;
  }

  function addDashed(shape, start, end, name) {
    const delta = [end[0] - start[0], end[1] - start[1], end[2] - start[2]];
    const length = Math.hypot(delta[0], delta[1], delta[2]);
    if (!length) return;
    const color = [1, 0.92, 0.1];
    const radius = 0.06;
    const dash = 0.18;
    const gap = 0.12;
    if (length <= dash + gap) {
      shape.addCylinder(start, end, color, radius, name);
      return;
    }
    const step = [delta[0] / length, delta[1] / length, delta[2] / length];
    for (let traveled = 0; traveled + dash <= length; traveled += dash + gap) {
      shape.addCylinder(
        [start[0] + step[0] * traveled, start[1] + step[1] * traveled, start[2] + step[2] * traveled],
        [start[0] + step[0] * (traveled + dash), start[1] + step[1] * (traveled + dash), start[2] + step[2] * (traveled + dash)],
        color,
        radius,
        name
      );
    }
  }

  function captureView() {
    if (!stage) return null;
    const viewer = stage.viewer;
    return {
      position: viewer.translationGroup.position.clone(),
      distance: viewer.cameraDistance,
      quaternion: viewer.rotationGroup.quaternion.clone(),
    };
  }

  function restoreView(saved) {
    if (!saved || !stage) return;
    const viewer = stage.viewer;
    viewer.translationGroup.position.copy(saved.position);
    viewer.rotationGroup.quaternion.copy(saved.quaternion);
    viewer.cameraDistance = saved.distance;
    if (viewer.updateZoom) viewer.updateZoom();
  }

  function appendDistances(shape, structure, pairs, source) {
    if (!structure || !pairs.length) return;
    const atom = structure.getAtomProxy();
    pairs.forEach(([left, right]) => {
      if (!pairResidueShown(source, [left, right])) return;
      atom.index = left;
      const start = [atom.x, atom.y, atom.z];
      atom.index = right;
      const end = [atom.x, atom.y, atom.z];
      addDashed(shape, start, end, `dist:${source}:${left}:${right}`);
    });
  }

  function redrawDistances() {
    const saved = captureView();
    if (distanceComponent) {
      stage.removeComponent(distanceComponent);
      distanceComponent = null;
    }
    const any = (distancePairs.length && structureComponent) || (lightDistancePairs.length && lightComponent);
    if (any) {
      const shape = new NGL.Shape("script-distances");
      appendDistances(shape, structureFor("model"), distancePairs, "model");
      appendDistances(shape, structureFor("light"), lightDistancePairs, "light");
      distanceComponent = stage.addComponentFromObject(shape);
      distanceComponent.addRepresentation("buffer", { disablePicking: true });
    }
    restoreView(saved);
    syncDistanceLabels();
  }

  function mountDistanceLabels(component, pairs) {
    const source = component === lightComponent ? "light" : "model";
    const visible = pairs.filter((pair) => pairResidueShown(source, pair));
    if (!component || !showDistanceLabels || !visible.length) return null;
    const representation = component.addRepresentation("distance", {
      atomPair: visible.map((pair) => pair.slice()),
      labelUnit: "",
      labelColor: LABEL_COLOR,
      labelBorder: true,
      labelBorderColor: LABEL_EDGE,
      labelBorderWidth: 0.18,
      labelSize: 1.35,
      labelFontWeight: "normal",
      color: "yellow",
      lineVisible: false,
      disablePicking: true,
    });
    const distanceLabels = representation.repr || representation;
    distanceLabels.lineVisible = false;
    if (distanceLabels.distanceBuffer) distanceLabels.distanceBuffer.setVisibility(false);
    return representation;
  }

  function syncDistanceLabels() {
    const saved = captureView();
    if (distanceLabelRepresentation && structureComponent) {
      structureComponent.removeRepresentation(distanceLabelRepresentation);
    }
    distanceLabelRepresentation = null;
    if (lightDistanceLabelRepresentation && lightComponent) {
      lightComponent.removeRepresentation(lightDistanceLabelRepresentation);
    }
    lightDistanceLabelRepresentation = null;
    distanceLabelRepresentation = mountDistanceLabels(structureComponent, distancePairs);
    lightDistanceLabelRepresentation = mountDistanceLabels(lightComponent, lightDistancePairs);
    restoreView(saved);
  }

  function atomName(source, index) {
    const atom = structureFor(source).getAtomProxy();
    atom.index = index;
    return atom.atomname.trim();
  }

  function labelParameters(indices, names) {
    return {
      sele: `@${indices.join(",")}`,
      labelType: "text",
      labelText: names,
      labelGrouping: "atom",
      color: LABEL_COLOR,
      showBorder: true,
      borderColor: LABEL_EDGE,
      borderWidth: 0.18,
      fontWeight: "normal",
      radiusType: "size",
      radiusSize: 1.125,
      xOffset: 0.15,
      yOffset: 0.3,
      zOffset: 0.7,
      attachment: "bottom-left",
    };
  }

  function redrawLabels(source) {
    const saved = captureView();
    const component = componentFor(source);
    const indices = (source === "light" ? lightLabeledAtoms : labeledAtoms)
      .filter((index) => atomResidueShown(source, index));
    const current = source === "light" ? lightLabelRepresentation : labelRepresentation;
    if (current && component) component.removeRepresentation(current);
    let next = null;
    if (indices.length && component) {
      const names = {};
      indices.forEach((index) => {
        names[index] = atomName(source, index);
      });
      next = component.addRepresentation("label", labelParameters(indices, names));
    }
    if (source === "light") lightLabelRepresentation = next;
    else labelRepresentation = next;
    restoreView(saved);
  }

  function redrawAtomLabels() {
    redrawLabels("model");
  }

  function toggleAtomLabel(pick) {
    const list = pick.source === "light" ? lightLabeledAtoms : labeledAtoms;
    const slot = list.indexOf(pick.index);
    const name = describePick(pick);
    if (slot >= 0) {
      list.splice(slot, 1);
      redrawLabels(pick.source);
      viewerStatus.textContent = `Removed the ${name} label. ${nextPrompt()}`;
      return;
    }
    list.push(pick.index);
    redrawLabels(pick.source);
    viewerStatus.textContent = `Labeled ${name}. ${nextPrompt()}`;
  }

  function addDistanceBetween(left, right) {
    if (distanceSlot(left, right) >= 0) return false;
    distancePairs.push(pairKey(left, right));
    redrawDistances();
    return true;
  }

  function removeDistanceBetween(left, right) {
    const slot = distanceSlot(left, right);
    if (slot < 0) return false;
    distancePairs.splice(slot, 1);
    redrawDistances();
    return true;
  }

  function clearMarker() {
    if (markerComponent && stage) stage.removeComponent(markerComponent);
    markerComponent = null;
  }

  function clearVoxelMarker() {
    if (voxelComponent && stage) stage.removeComponent(voxelComponent);
    voxelComponent = null;
    if (voxelNote) {
      voxelNote.hidden = true;
      voxelNote.textContent = "";
    }
  }

  function addOctahedron(shape, center, radius, color) {
    const [x, y, z] = center;
    const vertices = [
      [x + radius, y, z],
      [x - radius, y, z],
      [x, y + radius, z],
      [x, y - radius, z],
      [x, y, z + radius],
      [x, y, z - radius],
    ];
    const position = [];
    const colors = [];
    vertices.forEach((vertex) => {
      position.push(vertex[0], vertex[1], vertex[2]);
      colors.push(color[0], color[1], color[2]);
    });
    const index = [
      0, 2, 4,
      0, 4, 3,
      0, 3, 5,
      0, 5, 2,
      1, 4, 2,
      1, 2, 5,
      1, 5, 3,
      1, 3, 4,
    ];
    shape.addMesh(position, colors, index, undefined, "voxel-octahedron");
    const edge = [0.35, 0.02, 0.22];
    const edgeRadius = radius * 0.06;
    [
      [0, 2], [0, 3], [0, 4], [0, 5],
      [1, 2], [1, 3], [1, 4], [1, 5],
      [2, 4], [4, 3], [3, 5], [5, 2],
    ].forEach(([left, right]) => {
      shape.addCylinder(vertices[left], vertices[right], edge, edgeRadius, "voxel-edge");
    });
  }

  function showVoxelMarker(voxel) {
    clearVoxelMarker();
    if (!stage || !voxel) return;
    const xyz = voxel.xyz;
    if (!Array.isArray(xyz) || xyz.length !== 3) return;
    const center = xyz.map(Number);
    if (center.some((value) => !Number.isFinite(value))) return;
    const shape = new NGL.Shape("voxel-marker");
    addOctahedron(shape, center, 0.25, [0.93, 0.08, 0.55]);
    voxelComponent = stage.addComponentFromObject(shape);
    voxelComponent.addRepresentation("buffer");
    const distance = Number(voxel.distance);
    if (!voxelNote || !voxel.atom || !voxel.residue || !Number.isFinite(distance)) return;
    const label = stepText(voxel.step, voxel.site);
    const prefix = label ? `Step ${label}: ` : "";
    voxelNote.textContent = `${prefix}The closest reference atom (${voxel.atom}, ${voxel.residue}) is ${distance.toFixed(2)} Å from the voxel`;
    voxelNote.hidden = false;
  }

  function lightDistanceSlot(left, right) {
    const [first, second] = pairKey(left, right);
    return lightDistancePairs.findIndex((pair) => pair[0] === first && pair[1] === second);
  }

  function addDistanceFromPicks(left, right) {
    if (left.source !== right.source) return null;
    if (left.source === "light") {
      if (lightDistanceSlot(left.index, right.index) >= 0) return false;
      lightDistancePairs.push(pairKey(left.index, right.index));
      redrawDistances();
      return true;
    }
    return addDistanceBetween(left.index, right.index);
  }

  function removeDistanceFromPicks(left, right) {
    if (left.source !== right.source) return false;
    if (left.source === "light") {
      const slot = lightDistanceSlot(left.index, right.index);
      if (slot < 0) return false;
      lightDistancePairs.splice(slot, 1);
      redrawDistances();
      return true;
    }
    return removeDistanceBetween(left.index, right.index);
  }

  function showMarker(pick) {
    clearMarker();
    const atom = structureFor(pick.source).getAtomProxy();
    atom.index = pick.index;
    const shape = new NGL.Shape("pending-atom");
    const point = [atom.x, atom.y, atom.z];
    const arm = 1.15;
    const color = [0.2, 0.85, 1];
    const name = `pick:${pick.source}:${pick.index}`;
    shape.addCylinder([point[0] - arm, point[1], point[2]], [point[0] + arm, point[1], point[2]], color, 0.05, name);
    shape.addCylinder([point[0], point[1] - arm, point[2]], [point[0], point[1] + arm, point[2]], color, 0.05, name);
    shape.addCylinder([point[0], point[1], point[2] - arm], [point[0], point[1], point[2] + arm], color, 0.05, name);
    markerComponent = stage.addComponentFromObject(shape);
    markerComponent.addRepresentation("buffer");
  }

  function collectScriptDistances(component, scene) {
    const structure = component.structure;
    (scene.distances || []).forEach((distance) => {
      atomIndices(structure, distance.a).forEach((left) => {
        atomIndices(structure, distance.b).forEach((right) => {
          if (left === right || distanceSlot(left, right) >= 0) return;
          distancePairs.push(pairKey(left, right));
        });
      });
    });
    redrawDistances();
  }

  function nextPrompt() {
    if (editMode === "bond") return "Click the first atom of another bond.";
    if (editMode === "distance") return "Click the first atom of another distance.";
    if (editMode === "delete") return "Click a stick, or the first of two atoms.";
    if (editMode === "label") return "Click an atom to add or remove its name.";
    return "";
  }

  function setEditMode(mode) {
    editMode = editMode === mode ? null : mode;
    pendingPick = null;
    clearMarker();
    if (editBond) editBond.setAttribute("aria-pressed", editMode === "bond" ? "true" : "false");
    if (editDistance) editDistance.setAttribute("aria-pressed", editMode === "distance" ? "true" : "false");
    if (editDelete) editDelete.setAttribute("aria-pressed", editMode === "delete" ? "true" : "false");
    if (editLabel) editLabel.setAttribute("aria-pressed", editMode === "label" ? "true" : "false");
    if (!editMode) {
      viewerStatus.textContent = sceneNote;
      return;
    }
    if (editMode === "bond") viewerStatus.textContent = "Click the first atom of the bond.";
    else if (editMode === "distance") viewerStatus.textContent = "Click the first atom of the distance.";
    else if (editMode === "label") viewerStatus.textContent = "Click an atom to show its name. Click a labeled atom again to remove the label.";
    else viewerStatus.textContent = "Click a stick, or click the two atoms that define the bond or distance.";
  }

  function resetEditControls() {
    editMode = null;
    pendingPick = null;
    distancePairs = [];
    lightDistancePairs = [];
    labeledAtoms = [];
    lightLabeledAtoms = [];
    lightExtraBonds = [];
    lightRemovedBonds = [];
    lightBondScene = null;
    labelRepresentation = null;
    lightLabelRepresentation = null;
    distanceLabelRepresentation = null;
    lightDistanceLabelRepresentation = null;
    showDistanceLabels = false;
    distanceComponent = null;
    markerComponent = null;
    voxelComponent = null;
    structureComponent = null;
    volumeComponent = null;
    [editBond, editDistance, editDelete, editLabel, editDistanceLabels, surfaceSolid, surfaceMesh].forEach((button) => {
      if (!button) return;
      button.disabled = true;
      button.setAttribute("aria-pressed", "false");
    });
    if (surfaceTransparency) surfaceTransparency.disabled = true;
  }

  function repickWithoutDistances(proxy) {
    if (!distanceComponent || !proxy || !proxy.canvasPosition) return null;
    distanceComponent.setVisibility(false);
    const again = stage.pickingControls.pick(proxy.canvasPosition.x, proxy.canvasPosition.y);
    distanceComponent.setVisibility(true);
    return again || null;
  }

  function pickFromProxy(proxy) {
    if (!proxy) return null;
    const named = proxy.cylinder || proxy.sphere;
    if (named && typeof named.name === "string" && named.name.startsWith("pick:")) {
      const parts = named.name.split(":");
      if (parts.length === 3 && (parts[1] === "model" || parts[1] === "light")) {
        const index = Number(parts[2]);
        if (!Number.isNaN(index)) return { source: parts[1], index };
      }
    }
    if (proxy.atom && proxy.component) {
      return { source: proxy.component === lightComponent ? "light" : "model", index: proxy.atom.index };
    }
    if ((editMode === "bond" || editMode === "distance" || editMode === "label") && proxy.bond && proxy.component) {
      const index = proxy.closestBondAtom ? proxy.closestBondAtom.index : proxy.bond.atomIndex1;
      return { source: proxy.component === lightComponent ? "light" : "model", index };
    }
    return null;
  }

  function nearestLabeled(proxy, component, indices) {
    if (!component || !indices.length || !proxy.canvasPosition) return null;
    const controls = stage.viewerControls;
    const atom = component.structure.getAtomProxy();
    let best = null;
    let bestDistance = 36;
    indices.forEach((index) => {
      atom.index = index;
      const point = atom.positionToVector3();
      point.applyMatrix4(component.matrix);
      const place = controls.getPositionOnCanvas(point);
      const distance = Math.hypot(place.x - proxy.canvasPosition.x, place.y - proxy.canvasPosition.y);
      if (distance < bestDistance) {
        bestDistance = distance;
        best = { index, distance };
      }
    });
    return best;
  }

  function labeledAtomNear(proxy) {
    if (!proxy || !proxy.canvasPosition) return null;
    const model = nearestLabeled(proxy, structureComponent, labeledAtoms);
    const light = showLightSite ? nearestLabeled(proxy, lightComponent, lightLabeledAtoms) : null;
    if (model && light) {
      return model.distance <= light.distance
        ? { source: "model", index: model.index }
        : { source: "light", index: light.index };
    }
    if (model) return { source: "model", index: model.index };
    if (light) return { source: "light", index: light.index };
    return null;
  }

  function differentModelsMessage() {
    return "Choose both atoms from the light site, or both from the omit model.";
  }

  function finishPair(left, right) {
    pendingPick = null;
    clearMarker();
    const first = describePick(left);
    const second = describePick(right);
    if (editMode === "bond") {
      const added = addBondFromPicks(left, right);
      if (added === null) viewerStatus.textContent = `${differentModelsMessage()} ${nextPrompt()}`;
      else if (added) viewerStatus.textContent = `Added a bond between ${first} and ${second}. ${nextPrompt()}`;
      else viewerStatus.textContent = `${first} and ${second} already have a bond. ${nextPrompt()}`;
      return;
    }
    if (editMode === "distance") {
      const added = addDistanceFromPicks(left, right);
      if (added === null) viewerStatus.textContent = `${differentModelsMessage()} ${nextPrompt()}`;
      else if (added) viewerStatus.textContent = `Added a distance between ${first} and ${second}. ${nextPrompt()}`;
      else viewerStatus.textContent = `Those atoms already have a distance. ${nextPrompt()}`;
      return;
    }
    const removedBond = removeBondFromPicks(left, right);
    const removedDistance = removeDistanceFromPicks(left, right);
    if (removedBond && removedDistance) viewerStatus.textContent = `Removed the bond and the distance between ${first} and ${second}. ${nextPrompt()}`;
    else if (removedBond) viewerStatus.textContent = `Removed the bond between ${first} and ${second}. ${nextPrompt()}`;
    else if (removedDistance) viewerStatus.textContent = `Removed the distance between ${first} and ${second}. ${nextPrompt()}`;
    else viewerStatus.textContent = `Those atoms have no bond or distance to remove. ${nextPrompt()}`;
  }

  function onStageClick(proxy) {
    if (!editMode || !structureComponent || !proxy) return;
    if (editMode === "delete" && proxy.cylinder && typeof proxy.cylinder.name === "string") {
      const match = /^dist:(model|light):(\d+):(\d+)$/.exec(proxy.cylinder.name);
      if (match) {
        const left = { source: match[1], index: Number(match[2]) };
        const right = { source: match[1], index: Number(match[3]) };
        pendingPick = null;
        clearMarker();
        removeDistanceFromPicks(left, right);
        viewerStatus.textContent = `Removed the distance between ${describePick(left)} and ${describePick(right)}. ${nextPrompt()}`;
        return;
      }
    }
    if (editMode === "delete" && proxy.bond && proxy.component) {
      const source = proxy.component === lightComponent ? "light" : "model";
      const left = { source, index: proxy.bond.atomIndex1 };
      const right = { source, index: proxy.bond.atomIndex2 };
      pendingPick = null;
      clearMarker();
      removeBondFromPicks(left, right);
      viewerStatus.textContent = `Removed the bond between ${describePick(left)} and ${describePick(right)}. ${nextPrompt()}`;
      return;
    }
    let picked = proxy;
    if ((editMode === "bond" || editMode === "distance" || editMode === "label") && proxy.cylinder && /^dist:/.test(proxy.cylinder.name || "")) {
      picked = repickWithoutDistances(proxy) || proxy;
    }
    const pick = pickFromProxy(picked);
    if (editMode === "label") {
      const labeled = pick || labeledAtomNear(proxy);
      if (!labeled || Number.isNaN(labeled.index)) return;
      toggleAtomLabel(labeled);
      return;
    }
    if (!pick || Number.isNaN(pick.index)) return;
    if (pendingPick == null) {
      pendingPick = pick;
      showMarker(pick);
      viewerStatus.textContent = `${describePick(pick)} selected. Click the second atom.`;
      return;
    }
    if (samePick(pendingPick, pick)) {
      viewerStatus.textContent = `${describePick(pick)} is already selected. Click a different atom.`;
      return;
    }
    finishPair(pendingPick, pick);
  }

  function residueSele(residue) {
    return `${residue.resi}:${residue.chain}`;
  }

  function structureSelection(includeHidden) {
    const residues = [];
    if (siteResidue) residues.push(residueSele(siteResidue));
    neighbourResidues.forEach((residue) => {
      if (includeHidden || residue.shown) residues.push(residueSele(residue));
    });
    return residues.join(" or ");
  }

  function atomResidueShown(source, index) {
    const structure = structureFor(source);
    if (!structure || !neighbourResidues.length) return true;
    const atom = structure.getAtomProxy();
    atom.index = index;
    const chain = String(atom.chainname || "").trim();
    const resi = Number(atom.resno);
    const match = neighbourResidues.find((residue) => residue.chain === chain && residue.resi === resi);
    return !match || match.shown;
  }

  function pairResidueShown(source, pair) {
    return atomResidueShown(source, pair[0]) && atomResidueShown(source, pair[1]);
  }

  function neighbourButtonLabel(residue) {
    const resname = residue.resname || residue.label || "";
    return [resname, residue.chain, residue.resi].filter((part) => part !== "" && part != null).join(" ");
  }

  function residueNameIn(structure, residue) {
    if (!structure) return "";
    const indices = structure.getAtomIndices(new NGL.Selection(residueSele(residue)));
    if (!indices || !indices.length) return "";
    const atom = structure.getAtomProxy();
    atom.index = indices[0];
    return String(atom.resname || "").trim();
  }

  function assignNeighbourNames() {
    let changed = false;
    neighbourResidues.forEach((residue) => {
      const name = residueNameIn(structureComponent && structureComponent.structure, residue)
        || residueNameIn(lightComponent && lightComponent.structure, residue);
      if (name && name !== residue.resname) {
        residue.resname = name;
        changed = true;
      }
    });
    if (changed) syncNeighbourControls();
  }

  function syncNeighbourControls() {
    const box = document.getElementById("viewer-neighbours");
    const host = document.getElementById("neighbour-toggles");
    if (!box || !host) return;
    host.replaceChildren();
    if (!neighbourResidues.length) {
      box.hidden = true;
      return;
    }
    box.hidden = false;
    neighbourResidues.forEach((residue) => {
      const button = document.createElement("button");
      button.type = "button";
      button.className = "pill";
      const name = neighbourButtonLabel(residue);
      button.textContent = name;
      const describe = () => `${residue.shown ? "Hide" : "Show"} ${name}`;
      button.setAttribute("aria-pressed", residue.shown ? "true" : "false");
      button.setAttribute("aria-label", describe());
      button.addEventListener("click", () => {
        if (!structureComponent) return;
        residue.shown = !residue.shown;
        button.setAttribute("aria-pressed", residue.shown ? "true" : "false");
        button.setAttribute("aria-label", describe());
        applyNeighbourVisibility();
        viewerStatus.textContent = residue.shown ? `${name} is shown.` : `${name} is hidden.`;
      });
      host.append(button);
    });
  }

  function applyNeighbourVisibility() {
    const sele = structureSelection(false);
    const saved = captureView();
    if (modelStick) modelStick.setSelection(sele);
    if (lightRepresentation) lightRepresentation.setSelection(sele);
    if (pendingPick && !atomResidueShown(pendingPick.source, pendingPick.index)) {
      pendingPick = null;
      clearMarker();
    }
    redrawDistances();
    redrawLabels("model");
    redrawLabels("light");
    whenStageIdle(viewerToken, () => restoreView(saved));
  }

  function lightStatusText() {
    const color = lightColor === "element" ? "by element name" : lightColor;
    if (lightSiteName) {
      if (!lightAtomCount) return `${lightSiteName} has no atoms in ${lightSiteDescription}.`;
      if (showLightSite) return `${lightSiteName} is ball and stick, colored ${color}.`;
      return `${lightSiteName} is hidden. Its color is ${color}.`;
    }
    if (!lightAtomCount) return `The light coordinates have no atoms in ${lightSiteDescription}.`;
    if (showLightSite) return `Light site is ball and stick, colored ${color}.`;
    return `Light site is hidden. Its color is ${color}.`;
  }

  function lightOpacityValue() {
    return 1 - lightTransparency / 100;
  }

  function syncLightControls(available) {
    if (!viewerLight) return;
    viewerLight.hidden = !available;
    if (lightSiteButton) {
      lightSiteButton.disabled = !available;
      lightSiteButton.setAttribute("aria-pressed", showLightSite ? "true" : "false");
    }
    lightColorButtons.forEach((button) => {
      button.disabled = !available;
      button.setAttribute("aria-pressed", button.dataset.lightColor === lightColor ? "true" : "false");
    });
    if (lightTransparencyInput) {
      lightTransparencyInput.disabled = !available;
      lightTransparencyInput.value = String(lightTransparency);
    }
    if (lightTransparencyValue) lightTransparencyValue.textContent = `${lightTransparency}%`;
  }

  function applyLightAppearance() {
    if (!lightRepresentation) return;
    const show = showLightSite && lightAtomCount > 0;
    const opacity = lightOpacityValue();
    // Hide the whole component while it is off. A deposited model is much
    // larger than the site, and a visible component would pull the camera out.
    if (lightComponent) lightComponent.setVisibility(show);
    lightRepresentation.setColor(lightColor);
    lightRepresentation.setParameters({ opacity, depthWrite: opacity >= 0.999 });
    lightRepresentation.setVisibility(show);
    if (stage) stage.viewer.requestRender();
  }

  function modelPoints(structureComponent, selection) {
    const points = [];
    structureComponent.structure.eachAtom((atom) => {
      points.push(atom.positionToVector3().applyMatrix4(structureComponent.matrix));
    }, new NGL.Selection(selection));
    return points;
  }

  function pointsInVolume(points, volumeComponent) {
    const inverse = volumeComponent.matrix.clone().invert();
    return points.map((point) => point.clone().applyMatrix4(inverse));
  }

  // PyMOL `carve` keeps isosurface vertices within this radius of the model.
  // The index is groups of 3 for a solid surface and groups of 2 for a mesh.
  function carvedIndex(position, indexArray, atoms, radius, stride, count) {
    const radius2 = radius * radius;
    const near = new Uint8Array(position.length / 3);
    for (let vertex = 0; vertex < near.length; vertex += 1) {
      const x = position[vertex * 3];
      const y = position[vertex * 3 + 1];
      const z = position[vertex * 3 + 2];
      for (let a = 0; a < atoms.length; a += 1) {
        const atom = atoms[a];
        const dx = x - atom.x;
        const dy = y - atom.y;
        const dz = z - atom.z;
        if (dx * dx + dy * dy + dz * dz <= radius2) {
          near[vertex] = 1;
          break;
        }
      }
    }
    const limit = count == null ? indexArray.length : count;
    const kept = [];
    for (let i = 0; i + stride <= limit; i += stride) {
      let inside = true;
      for (let k = 0; k < stride; k += 1) {
        if (!near[indexArray[i + k]]) {
          inside = false;
          break;
        }
      }
      if (!inside) continue;
      for (let k = 0; k < stride; k += 1) kept.push(indexArray[i + k]);
    }
    return kept;
  }

  function carveBuffer(buffer, atoms, radius, stride) {
    const geometry = buffer && buffer.geometry;
    if (!geometry || typeof geometry.getAttribute !== "function" || typeof geometry.getIndex !== "function") {
      return null;
    }
    const position = geometry.getAttribute("position");
    const index = geometry.getIndex();
    if (!position || !index || !index.array.length) return null;
    const drawCount = geometry.drawRange && Number.isFinite(geometry.drawRange.count)
      ? geometry.drawRange.count
      : index.array.length;
    const visible = Math.min(index.array.length, Math.max(0, drawCount));
    const kept = carvedIndex(position.array, index.array, atoms, radius, stride, visible);
    // Replace the index outright. Copying into the old buffer leaves the previous
    // contour in the unused tail, and the next carve draws those triangles again.
    const install = (values) => {
      geometry.setIndex(new index.constructor(values, 1));
      if (typeof geometry.clearGroups === "function") geometry.clearGroups();
      geometry.setDrawRange(0, values.length);
    };
    if (!kept.length) {
      install(new index.array.constructor(0));
      return { kept: 0, total: index.array.length };
    }
    if (kept.length === visible && visible === index.array.length) return { kept: kept.length, total: index.array.length };
    install(new index.array.constructor(kept));
    return { kept: kept.length, total: index.array.length };
  }

  function limitDensityToModel(volumeComponent, structureComponent, selection, radius) {
    const world = modelPoints(structureComponent, selection);
    if (!world.length) return false;
    const local = pointsInVolume(world, volumeComponent);
    const seen = new Set();
    let carved = false;
    volumeComponent.reprList.forEach((entry) => {
      const repr = entry.repr || entry;
      const stride = repr.contour ? 2 : 3;
      (repr.bufferList || []).forEach((buffer) => {
        const geometry = buffer.geometry;
        if (!geometry || seen.has(geometry)) return;
        seen.add(geometry);
        let result = carveBuffer(buffer, local, radius, stride);
        if (result && result.kept === 0) result = carveBuffer(buffer, world, radius, stride);
        if (result && result.kept > 0) carved = true;
      });
    });
    return carved;
  }

  function surfaceRepresentations() {
    if (!volumeComponent) return [];
    return volumeComponent.reprList.filter((entry) => (entry.repr || entry).type === "surface");
  }

  function sigmaSetup(scene) {
    let min = Number(scene && scene.sigma_min);
    let max = Number(scene && scene.sigma_max);
    let sigma = Number(scene && scene.sigma);
    const levels = []
      .concat(scene && scene.positive_levels || [])
      .map(Number)
      .filter(Number.isFinite);
    if (!(Number.isFinite(min) && Number.isFinite(max) && min < max)) {
      const peak = levels.length ? Math.max(...levels.map((level) => Math.abs(level))) : 5;
      const hasNegative = ((scene && scene.negative_levels) || []).length > 0 || levels.some((level) => level < 0);
      min = hasNegative ? -peak : Math.min(...levels.filter((level) => level > 0).concat([peak]));
      max = Math.max(peak, ...levels);
      if (!(min < max)) {
        min = -Math.abs(peak || 5);
        max = Math.abs(peak || 5) || 5;
      }
    }
    if (!Number.isFinite(sigma) || sigma < min || sigma > max) {
      const inside = levels.filter((level) => level >= min && level <= max);
      sigma = inside.length
        ? inside.slice().sort((a, b) => Math.abs(a) - Math.abs(b) || Number(a < 0) - Number(b < 0) || a - b)[0]
        : (min + max) / 2;
    }
    return { min, max, sigma: Math.min(max, Math.max(min, sigma)) };
  }

  function colorForSigma(sigma) {
    if (!SigmaColor) return sigma < 0 ? "#ff2a2a" : "#0033ff";
    return SigmaColor.colorForSigma(sigma, sigmaMin, sigmaMax, colorScale);
  }

  function formatSigma(value) {
    return SigmaColor ? SigmaColor.formatSigma(value) : String(value);
  }

  // NGL draws a sigma contour of this clip at mean + sigma * rms, where rms is
  // the root-mean-square of the clip voxels. Absolute density is that map value.
  function readClipScale(component) {
    clipMean = NaN;
    clipRms = NaN;
    const volume = component && component.volume;
    if (!volume) return;
    const mean = Number(volume.mean);
    const rms = Number(volume.rms);
    if (Number.isFinite(mean)) clipMean = mean;
    if (Number.isFinite(rms) && rms > 0) clipRms = rms;
  }

  function clipScaleReady() {
    return Number.isFinite(clipMean) && clipRms > 0;
  }

  function sigmaToAbsolute(sigma) {
    return Number((clipMean + sigma * clipRms).toPrecision(12));
  }

  function absoluteToSigma(value) {
    return Number(((value - clipMean) / clipRms).toPrecision(12));
  }

  function contourStep() {
    if (contourIsSigma || !clipScaleReady()) return 0.1;
    const target = clipRms * 0.1;
    if (!(target > 0)) return 0.01;
    const exp = Math.floor(Math.log10(target));
    const magnitude = 10 ** exp;
    const base = target / magnitude;
    const nice = base < 1.5 ? 1 : base < 3.5 ? 2 : base < 7.5 ? 5 : 10;
    return nice * magnitude;
  }

  function stepDecimals(step) {
    if (!(step > 0) || !Number.isFinite(step)) return 1;
    let scaled = step;
    let decimals = 0;
    while (decimals < 8 && Math.abs(scaled - Math.round(scaled)) > 1e-6) {
      scaled *= 10;
      decimals += 1;
    }
    return decimals;
  }

  function snapToStep(value, step) {
    const decimals = stepDecimals(step);
    const scale = 10 ** decimals;
    const scaledStep = Math.round(step * scale);
    if (!scaledStep) return value;
    const units = Math.round(Math.round(value * scale) / scaledStep);
    return (units * scaledStep) / scale;
  }

  function formatContour(value) {
    if (!Number.isFinite(value)) return "";
    if (contourIsSigma) return formatSigma(value);
    const decimals = Math.max(4, stepDecimals(contourStep()));
    const scale = 10 ** decimals;
    return String(Math.round(value * scale) / scale);
  }

  function contourUnitName() {
    return contourIsSigma ? "sigma" : "electrons per cubic angstrom";
  }

  function sigmaScaleGradient() {
    const steps = 16;
    const stops = [];
    for (let i = 0; i <= steps; i += 1) {
      const t = i / steps;
      const sigma = sigmaMin + (sigmaMax - sigmaMin) * t;
      stops.push(`${colorForSigma(sigma)} ${(t * 100).toFixed(2)}%`);
    }
    return `linear-gradient(to top, ${stops.join(", ")})`;
  }

  function sigmaNoteText() {
    const color = colorScale === "temperature"
      ? "Temperature scale: cold blue at the low end of the range, hot red at the high end."
      : "Blue is positive density and red is negative density. Darker shades are farther from zero.";
    const unit = contourIsSigma
      ? "The level is sigma of this map clip."
      : "The level is absolute density of this map clip, in electrons per Å³.";
    return `${color} ${unit}`;
  }

  function parseSigmaText(text) {
    const trimmed = String(text).trim();
    if (!/^[+-]?(?:\d+(?:\.\d+)?|\.\d+)$/.test(trimmed)) return null;
    const value = Number(trimmed);
    return Number.isFinite(value) ? value : null;
  }

  function sigmaInRange(value) {
    return value >= sigmaMin - 1e-6 && value <= sigmaMax + 1e-6;
  }

  function syncContourUnitButtons(enabled) {
    const convertible = enabled && clipScaleReady();
    if (contourUnitSigma) {
      contourUnitSigma.disabled = !enabled || (!contourIsSigma && !convertible);
      contourUnitSigma.setAttribute("aria-pressed", contourIsSigma ? "true" : "false");
    }
    if (contourUnitAbsolute) {
      contourUnitAbsolute.disabled = !enabled || (contourIsSigma && !convertible);
      contourUnitAbsolute.setAttribute("aria-pressed", contourIsSigma ? "false" : "true");
    }
  }

  function paintSigmaReadout(source) {
    const color = colorForSigma(surfaceSigmaLevel);
    const step = String(contourStep());
    const shown = formatContour(surfaceSigmaLevel);
    const unit = contourUnitName();
    if (surfaceSigmaMin) surfaceSigmaMin.textContent = formatContour(sigmaMin);
    if (surfaceSigmaMax) surfaceSigmaMax.textContent = formatContour(sigmaMax);
    if (surfaceSigma) {
      surfaceSigma.min = String(sigmaMin);
      surfaceSigma.max = String(sigmaMax);
      surfaceSigma.step = step;
      if (source !== "slider") surfaceSigma.value = String(surfaceSigmaLevel);
      surfaceSigma.style.accentColor = color;
      surfaceSigma.setAttribute("aria-valuetext", `${shown} ${unit}`);
    }
    if (surfaceSigmaValue) {
      surfaceSigmaValue.min = String(sigmaMin);
      surfaceSigmaValue.max = String(sigmaMax);
      surfaceSigmaValue.step = step;
      if (source !== "number" && document.activeElement !== surfaceSigmaValue) {
        surfaceSigmaValue.value = shown;
      }
      surfaceSigmaValue.setAttribute(
        "aria-label",
        contourIsSigma ? "Exact sigma" : "Exact density in electrons per cubic angstrom",
      );
    }
    if (surfaceSigmaLabel) surfaceSigmaLabel.textContent = contourIsSigma ? "Sigma" : "Density";
    if (surfaceSigmaUnit) surfaceSigmaUnit.textContent = contourIsSigma ? "σ" : "e/Å³";
    if (surfaceSigmaSwatch) {
      surfaceSigmaSwatch.style.background = color;
      surfaceSigmaSwatch.title = contourIsSigma ? `${shown} σ` : `${shown} e/Å³`;
    }
    if (surfaceSigmaScale) surfaceSigmaScale.style.background = sigmaScaleGradient();
    if (surfaceSigmaNote) surfaceSigmaNote.textContent = sigmaNoteText();
    syncContourUnitButtons(Boolean(surfaceSigma) && !surfaceSigma.disabled);
  }

  function syncSigmaControls(enabled) {
    [surfaceSigma, surfaceSigmaValue, colorSigned, colorTemperature].forEach((control) => {
      if (control) control.disabled = !enabled;
    });
    if (colorSigned) colorSigned.setAttribute("aria-pressed", colorScale === "signed" ? "true" : "false");
    if (colorTemperature) colorTemperature.setAttribute("aria-pressed", colorScale === "temperature" ? "true" : "false");
    paintSigmaReadout();
  }

  function mountSigmaSurface() {
    if (!volumeComponent) return null;
    const generation = ++surfaceGeneration;
    const token = viewerToken;
    // Drop the previous mesh completely. Updating a carved surface in place
    // keeps the old contour in the index buffer, so both stay on screen.
    surfaceRepresentations().slice().forEach((entry) => {
      const tasks = entry.repr && entry.repr.tasks;
      if (tasks && tasks.count) tasks.change(-tasks.count);
      volumeComponent.removeRepresentation(entry);
    });
    const created = volumeComponent.addRepresentation("surface", {
      isolevelType: contourIsSigma ? "sigma" : "value",
      contour: surfaceStyle === "mesh",
      opacity: surfaceOpacity,
      useWorker: true,
      isolevel: surfaceSigmaLevel,
      negateIsolevel: false,
      color: colorForSigma(surfaceSigmaLevel),
    });
    return { created, generation, token };
  }

  function whenSurfaceReady(mounted, callback) {
    if (!mounted) return;
    const tasks = mounted.created && mounted.created.repr && mounted.created.repr.tasks;
    const run = () => {
      if (mounted.token !== viewerToken || mounted.generation !== surfaceGeneration) return;
      callback();
    };
    if (!tasks || !tasks.count) {
      run();
      return;
    }
    const onCount = (_delta, count) => {
      if (mounted.token !== viewerToken || mounted.generation !== surfaceGeneration) {
        tasks.signals.countChanged.remove(onCount);
        return;
      }
      if (count === 0) {
        tasks.signals.countChanged.remove(onCount);
        run();
      }
    };
    tasks.signals.countChanged.add(onCount);
  }

  function finishSigmaSurface(mounted) {
    whenSurfaceReady(mounted, () => {
      if (carveRadius > 0 && volumeComponent && structureComponent) {
        limitDensityToModel(volumeComponent, structureComponent, surfaceSelection, carveRadius);
      }
      if (stage) stage.viewer.requestRender();
    });
  }

  function rebuildSigmaSurface() {
    finishSigmaSurface(mountSigmaSurface());
  }

  function quantizeSigma(value) {
    const stepped = snapToStep(value, contourStep());
    return Math.min(sigmaMax, Math.max(sigmaMin, stepped));
  }

  function previewSigma(value, source) {
    surfaceSigmaLevel = source === "slider"
      ? quantizeSigma(value)
      : Math.min(sigmaMax, Math.max(sigmaMin, value));
    paintSigmaReadout(source);
    window.clearTimeout(sigmaTimer);
    sigmaTimer = window.setTimeout(() => rebuildSigmaSurface(), 150);
  }

  function commitSigma(value, source) {
    surfaceSigmaLevel = source === "slider"
      ? quantizeSigma(value)
      : Math.min(sigmaMax, Math.max(sigmaMin, value));
    paintSigmaReadout(source);
    window.clearTimeout(sigmaTimer);
    rebuildSigmaSurface();
    if (viewerStatus.textContent && viewerStatus.textContent.includes("must be between")) {
      viewerStatus.textContent = sceneNote;
    }
  }

  function rejectSigmaText() {
    if (surfaceSigmaValue) surfaceSigmaValue.value = formatContour(surfaceSigmaLevel);
    const name = contourIsSigma ? "Sigma" : "Density";
    const unit = contourIsSigma ? "σ" : "e/Å³";
    viewerStatus.textContent = `${name} must be between ${formatContour(sigmaMin)} and ${formatContour(sigmaMax)} ${unit}.`;
  }

  function commitSigmaText() {
    const parsed = surfaceSigmaValue ? parseSigmaText(surfaceSigmaValue.value) : null;
    if (parsed == null || !sigmaInRange(parsed)) {
      rejectSigmaText();
      return;
    }
    commitSigma(parsed, "number");
    if (surfaceSigmaValue) surfaceSigmaValue.value = formatContour(surfaceSigmaLevel);
  }

  function applySceneContour(scene) {
    const sigma = sigmaSetup(scene);
    const sceneIsSigma = !scene || scene.contour_mode !== "absolute";
    const wantSigma = contourUnitChosen == null ? sceneIsSigma : contourUnitChosen;
    let min = sigma.min;
    let max = sigma.max;
    let level = sigma.sigma;
    if (wantSigma !== sceneIsSigma && clipScaleReady()) {
      const convert = wantSigma ? absoluteToSigma : sigmaToAbsolute;
      min = convert(min);
      max = convert(max);
      level = convert(level);
      contourIsSigma = wantSigma;
    } else {
      contourIsSigma = sceneIsSigma;
    }
    if (!(min < max)) {
      const swap = min;
      min = max;
      max = swap;
    }
    sigmaMin = min;
    sigmaMax = max;
    surfaceSigmaLevel = Math.min(sigmaMax, Math.max(sigmaMin, level));
  }

  function setContourUnit(useSigma) {
    if (useSigma === contourIsSigma) return;
    if (!clipScaleReady()) {
      viewerStatus.textContent = contourIsSigma
        ? "This map clip has no density scale, so the contour stays in sigma."
        : "This map clip has no density scale, so the contour stays in absolute units.";
      return;
    }
    const convert = useSigma ? absoluteToSigma : sigmaToAbsolute;
    let min = convert(sigmaMin);
    let max = convert(sigmaMax);
    let level = convert(surfaceSigmaLevel);
    if (!(min < max)) {
      const swap = min;
      min = max;
      max = swap;
    }
    sigmaMin = min;
    sigmaMax = max;
    surfaceSigmaLevel = Math.min(max, Math.max(min, level));
    contourIsSigma = useSigma;
    contourUnitChosen = useSigma;
    paintSigmaReadout();
    viewerStatus.textContent = useSigma
      ? "Contour level is sigma of this map clip."
      : "Contour level is absolute density of this map clip, in e/Å³.";
  }

  function setColorScale(scale) {
    if (colorScale === scale) return;
    colorScale = scale;
    if (colorSigned) colorSigned.setAttribute("aria-pressed", scale === "signed" ? "true" : "false");
    if (colorTemperature) colorTemperature.setAttribute("aria-pressed", scale === "temperature" ? "true" : "false");
    paintSigmaReadout();
    if (!volumeComponent) return;
    surfaceRepresentations().forEach((entry) => entry.setColor(colorForSigma(surfaceSigmaLevel)));
    if (stage) stage.viewer.requestRender();
  }

  function syncSurfaceControls(enabled) {
    if (surfaceSolid) {
      surfaceSolid.disabled = !enabled;
      surfaceSolid.setAttribute("aria-pressed", surfaceStyle === "solid" ? "true" : "false");
    }
    if (surfaceMesh) {
      surfaceMesh.disabled = !enabled;
      surfaceMesh.setAttribute("aria-pressed", surfaceStyle === "mesh" ? "true" : "false");
    }
    if (surfaceTransparency) {
      surfaceTransparency.disabled = !enabled;
      const percent = Math.round((1 - surfaceOpacity) * 100);
      surfaceTransparency.value = String(percent);
      if (surfaceTransparencyValue) surfaceTransparencyValue.textContent = `${percent}%`;
    }
  }

  // Switching contour rebuilds the isosurface, which drops the carve until the
  // new mesh is ready. Opacity updates the existing buffers in place.
  function applySurfaceStyle() {
    finishSigmaSurface(mountSigmaSurface());
  }

  function applySurfaceOpacity(opacity) {
    surfaceOpacity = opacity;
    surfaceRepresentations().forEach((entry) => entry.setParameters({ opacity }));
    if (stage) stage.viewer.requestRender();
  }

  function whenStageIdle(token, callback) {
    const current = stage;
    const run = () => {
      if (token !== viewerToken || stage !== current) return;
      callback();
    };
    if (!current.tasks.count) {
      run();
      return;
    }
    const onCount = (_delta, count) => {
      if (token !== viewerToken || stage !== current) {
        current.tasks.signals.countChanged.remove(onCount);
        return;
      }
      if (count === 0) {
        current.tasks.signals.countChanged.remove(onCount);
        run();
      }
    };
    current.tasks.signals.countChanged.add(onCount);
  }

  function disposeViewer() {
    viewerToken += 1;
    window.clearTimeout(sigmaTimer);
    surfaceGeneration += 1;
    clearVoxelMarker();
    resetEditControls();
    if (stage) stage.dispose();
    stage = null;
    structureComponent = null;
    volumeComponent = null;
    lightComponent = null;
    lightRepresentation = null;
    lightAtomCount = 0;
    lightSiteDescription = "";
    lightSiteName = "";
    showLightSite = false;
    lightColor = "yellow";
    lightTransparency = 40;
    siteResidue = null;
    neighbourResidues = [];
    modelStick = null;
    syncNeighbourControls();
    viewer.replaceChildren();
    if (viewerSave) viewerSave.disabled = true;
    if (viewerPymol) viewerPymol.disabled = true;
    if (viewerOrientation) viewerOrientation.disabled = true;
    clipMean = NaN;
    clipRms = NaN;
    syncSurfaceControls(false);
    syncSigmaControls(false);
    syncLightControls(false);
  }

  function sceneForSite(id) {
    if (!baseScene || id !== "additional" || !baseScene.additional) return baseScene;
    const alt = baseScene.additional;
    return {
      ...baseScene,
      map_url: alt.map_url,
      map_file: alt.map_file,
      site: alt.site,
      extra_residues: alt.extra_residues || [],
      bonds: [],
      distances: [],
      light_bonds: alt.light_bonds || null,
      voxel: baseScene.voxel || null,
    };
  }

  function syncSiteSwitch() {
    const box = document.getElementById("viewer-site-switch");
    const mainButton = document.getElementById("viewer-site-main");
    const altButton = document.getElementById("viewer-site-alt");
    if (!box || !mainButton || !altButton) return;
    const alt = baseScene && baseScene.additional;
    box.hidden = !alt;
    if (!alt) return;
    mainButton.textContent = baseScene.site_label ? `Main site · ${baseScene.site_label}` : "Main site";
    altButton.textContent = alt.label ? `Additional site · ${alt.label}` : "Additional site";
    mainButton.setAttribute("aria-pressed", activeSiteId === "main" ? "true" : "false");
    altButton.setAttribute("aria-pressed", activeSiteId === "additional" ? "true" : "false");
  }

  function chooseSite(id) {
    if (!baseScene || id === activeSiteId) return;
    if (id === "additional" && !baseScene.additional) return;
    activeSiteId = id;
    syncSiteSwitch();
    loadViewer(sceneForSite(id));
  }

  // NGL anchors this label with position:fixed and viewport coordinates. The
  // surrounding panel uses backdrop-filter, so the browser resolves that
  // position against the panel instead. The label lands to the right of the
  // atom or bond and is clipped by the viewer. Place it inside the viewer frame.
  function placeHoverLabel(stage, pick) {
    const tip = stage && stage.tooltip;
    if (!tip) return;
    const frame = stage.viewer && stage.viewer.container;
    if (!frame || !stage.getParameters().tooltip || !pick) {
      tip.style.display = "none";
      return;
    }
    const margin = 12;
    const gap = 14;
    const innerWidth = frame.clientWidth;
    const innerHeight = frame.clientHeight;
    tip.innerText = pick.getLabel();
    tip.style.position = "absolute";
    tip.style.boxSizing = "border-box";
    tip.style.overflowWrap = "anywhere";
    tip.style.overflow = "hidden";
    tip.style.width = "auto";
    tip.style.maxWidth = `${Math.max(48, innerWidth - margin * 2)}px`;
    tip.style.maxHeight = `${Math.max(48, innerHeight - margin * 2)}px`;
    // Measure against the full frame. A leftover left/bottom from NGL's
    // viewport coordinates would wrap the text into a narrow column.
    tip.style.left = "0px";
    tip.style.top = "0px";
    tip.style.right = "auto";
    tip.style.bottom = "auto";
    tip.style.visibility = "hidden";
    tip.style.display = "block";
    const width = tip.offsetWidth;
    const height = tip.offsetHeight;
    const rect = frame.getBoundingClientRect();
    const pointerX = stage.mouseObserver.position.x - rect.left - frame.clientLeft;
    const pointerY = stage.mouseObserver.position.y - rect.top - frame.clientTop;
    const maxX = Math.max(margin, innerWidth - width - margin);
    const maxY = Math.max(margin, innerHeight - height - margin);
    let x = pointerX + gap;
    let y = pointerY - height - gap;
    if (x > maxX) x = pointerX - width - gap;
    if (y < margin) y = pointerY + gap;
    x = Math.min(Math.max(margin, x), maxX);
    y = Math.min(Math.max(margin, y), maxY);
    tip.style.left = `${Math.round(x)}px`;
    tip.style.top = `${Math.round(y)}px`;
    tip.style.visibility = "visible";
  }

  async function loadViewer(scene) {
    disposeViewer();
    lightSiteName = (scene && scene.light_label) || "";
    if (lightSiteButton) lightSiteButton.textContent = lightSiteName || "Light site";
    if (lightHint) {
      lightHint.textContent = lightSiteName
        ? "Ball and stick of this site, including neighbouring residues, from the reference model. Add bond, Add distance, and Add label work on these atoms. Hide this site to click an atom of the model being reconstructed."
        : lightHintDefault;
    }
    const token = viewerToken;
    viewerStatus.textContent = "Loading 3D coordinates and density map…";
    if (!scene || !window.NGL) {
      viewerStatus.textContent = "The interactive viewer could not be loaded. The saved PNG is available below.";
      return;
    }
    try {
      stage = new NGL.Stage(viewer, { backgroundColor: "white" });
      // A left click otherwise recenters the camera on the pick after this
      // handler runs. Deleting a stick or dash invalidates that pick, and the
      // camera leaves the site.
      stage.mouseControls.remove("clickPick-*");
      stage.mouseControls.remove("hoverPick");
      stage.mouseControls.add("hoverPick", placeHoverLabel);
      siteResidue = scene.site
        ? { chain: String(scene.site.chain || "").trim(), resi: Number(scene.site.resi) }
        : null;
      neighbourResidues = (scene.extra_residues || []).map((residue) => {
        const chain = String(residue.chain || "").trim();
        const resi = Number(residue.resi);
        const label = residue.label || `${chain}${resi}`;
        const tail = String(resi);
        const head = label.endsWith(tail) ? label.slice(0, label.length - tail.length) : "";
        const resname = /^[A-Za-z]+$/.test(head) ? head : "";
        return { chain, resi, label, resname, shown: true };
      });
      const shownSelection = structureSelection(true);
      syncNeighbourControls();
      const [structure, volume] = await Promise.all([
        stage.loadFile(scene.model_url, { ext: scene.model_ext || "pdb", defaultRepresentation: false }),
        stage.loadFile(scene.map_url, { ext: "ccp4", defaultRepresentation: false }),
      ]);
      if (token !== viewerToken) return;
      structureComponent = structure;
      volumeComponent = volume;
      surfaceSelection = shownSelection;
      carveRadius = Number(scene.carve) > 0 ? Number(scene.carve) : 0;
      surfaceStyle = scene.surface === "mesh" ? "mesh" : "solid";
      surfaceOpacity = surfaceStyle === "solid" ? 0.55 : 1;
      readClipScale(volume);
      applySceneContour(scene);
      colorScale = "signed";
      applyScriptBonds(structure, scene);
      assignNeighbourNames();
      modelStick = structure.addRepresentation("ball+stick", {
        sele: shownSelection,
        colorScheme: "element",
        multipleBond: false,
        aspectRatio: 2,
        scale: 2,
      });
      if (scene.light_model_url) {
        try {
          lightComponent = await stage.loadFile(scene.light_model_url, {
            ext: scene.light_model_ext || "pdb",
            defaultRepresentation: false,
          });
        } catch (err) {
          lightComponent = null;
        }
        if (token !== viewerToken) return;
        if (lightComponent) {
          const lightAtoms = lightComponent.structure.getAtomIndices(new NGL.Selection(shownSelection));
          lightAtomCount = lightAtoms ? lightAtoms.length : 0;
          const neighbours = (scene.extra_residues || []).map((residue) => `${residue.chain}/${residue.resi}`);
          lightSiteDescription = `chain ${scene.site.chain} residue ${scene.site.resi}`;
          if (neighbours.length) lightSiteDescription += ` and ${neighbours.join(", ")}`;
          lightBondScene = Array.isArray(scene.light_bonds)
            ? { bonds: scene.light_bonds, site: scene.site }
            : null;
          if (lightBondScene) applyScriptBonds(lightComponent, lightBondScene);
          else copySelectionBonds(structure.structure, lightComponent.structure, shownSelection);
          lightComponent.setVisibility(false);
          lightRepresentation = lightComponent.addRepresentation("ball+stick", {
            sele: shownSelection,
            color: lightColor,
            opacity: lightOpacityValue(),
            depthWrite: lightOpacityValue() >= 0.999,
            multipleBond: "off",
            aspectRatio: 2,
            scale: 2,
            visible: false,
          });
          syncLightControls(true);
          assignNeighbourNames();
        }
      }
      collectScriptDistances(structure, scene);
      showVoxelMarker(scene.voxel);
      stage.signals.clicked.add(onStageClick);
      const mounted = mountSigmaSurface();
      if (token !== viewerToken) return;
      stage.autoView(0);
      stage.handleResize();
      viewerSave.disabled = false;
      if (viewerPymol) viewerPymol.disabled = false;
      if (viewerOrientation) viewerOrientation.disabled = false;
      [editBond, editDistance, editDelete, editLabel, editDistanceLabels].forEach((button) => {
        if (button) button.disabled = false;
      });
      syncSurfaceControls(true);
      syncSigmaControls(true);
      const notes = [];
      if (scene.map_file) notes.push(`Density is the Coot site fragment ${scene.map_file}.`);
      if ((scene.bonds || []).length || (scene.distances || []).length) {
        notes.push("Sticks and dashed distances follow the PyMOL script.");
      }
      if (scene.light_model_url && !lightComponent) {
        notes.push("The light coordinates could not be loaded.");
      } else if (lightComponent) {
        notes.push("Light site draws that file in ball and stick.");
      }
      notes.push("Drag to rotate, scroll to zoom, and right-drag to pan. Save PNG keeps this orientation. PyMOL script writes a .pml file. When Current orientation is on, that script uses this view.");
      sceneNote = notes.join(" ");
      viewerStatus.textContent = sceneNote;
      if (carveRadius > 0) {
        whenSurfaceReady(mounted, () => {
          const carved = limitDensityToModel(volume, structure, shownSelection, carveRadius);
          if (!carved || token !== viewerToken) return;
          const radiusText = Number.isInteger(carveRadius) ? String(carveRadius) : String(carveRadius);
          sceneNote = `${sceneNote} Density is kept within ${radiusText} Å of the model atoms, as in the PyMOL figure.`;
          viewerStatus.textContent = sceneNote;
          stage.viewer.requestRender();
        });
      }
    } catch (err) {
      if (token !== viewerToken) return;
      disposeViewer();
      viewerStatus.textContent = "The interactive scene could not be drawn. The saved PNG is available below.";
    }
  }

  function downloadBlob(blob, filename) {
    const link = document.createElement("a");
    const url = URL.createObjectURL(blob);
    link.href = url;
    link.download = filename;
    document.body.append(link);
    link.click();
    link.remove();
    window.setTimeout(() => URL.revokeObjectURL(url), 2000);
  }

  function orientationIsOn() {
    return viewerOrientation && viewerOrientation.getAttribute("aria-pressed") === "true";
  }

  function captureViewerOrientation() {
    const camera = stage.viewer;
    camera.rotationGroup.updateMatrix();
    const elements = camera.rotationGroup.matrix.elements;
    const pan = camera.translationGroup.position;
    return {
      use_orientation: true,
      rotation: [
        elements[0], elements[4], elements[8],
        elements[1], elements[5], elements[9],
        elements[2], elements[6], elements[10],
      ],
      translation: [pan.x, pan.y, pan.z],
      distance: camera.cameraDistance,
      fov: camera.perspectiveCamera.fov,
      near: camera.camera.near,
      far: camera.camera.far,
      width: Math.round(camera.width),
      height: Math.round(camera.height),
    };
  }

  if (viewerOrientation) {
    viewerOrientation.addEventListener("click", () => {
      const turnOn = !orientationIsOn();
      viewerOrientation.setAttribute("aria-pressed", turnOn ? "true" : "false");
      viewerStatus.textContent = turnOn
        ? "Current orientation is on. PyMOL script will use the rotation, zoom, and pan of the 3D viewer."
        : "Current orientation is off. PyMOL script will keep the framing from the calculation.";
    });
  }

  if (viewerPymol) {
    viewerPymol.addEventListener("click", async () => {
      if (!stage || !jobId) {
        viewerStatus.textContent = "The scene is not ready to save.";
        return;
      }
      const useOrientation = orientationIsOn();
      viewerPymol.disabled = true;
      viewerStatus.textContent = useOrientation
        ? "Writing a PyMOL script from the current view…"
        : "Writing a PyMOL script with the calculated framing…";
      try {
        const payload = useOrientation ? captureViewerOrientation() : { use_orientation: false };
        const response = await fetch(`/api/jobs/${jobId}/pymol-script`, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(payload),
        });
        const data = await response.json().catch(() => ({}));
        if (!response.ok) {
          viewerStatus.textContent = data.error || "The PyMOL script could not be written.";
          return;
        }
        downloadBlob(new Blob([data.script || ""], { type: "text/plain" }), data.name || "scene.pml");
        appendFile(data.role || "PyMOL script", data.path);
        viewerStatus.textContent = useOrientation
          ? `Saved ${data.name} using the orientation in the 3D viewer. A copy was also downloaded.`
          : `Saved ${data.name} with the framing from the calculation. A copy was also downloaded.`;
      } catch (err) {
        viewerStatus.textContent = "The PyMOL script could not be written.";
      } finally {
        viewerPymol.disabled = !stage;
      }
    });
  }

  viewerSave.addEventListener("click", async () => {
    if (!stage || !jobId) {
      viewerStatus.textContent = "The scene is not ready to save.";
      return;
    }
    viewerSave.disabled = true;
    viewerStatus.textContent = "Saving the current view…";
    try {
      const blob = await stage.makeImage({ factor: 2, antialias: true, transparent: false });
      const body = new FormData();
      body.append("image", blob, "viewer.png");
      const response = await fetch(`/api/jobs/${jobId}/snapshot`, { method: "POST", body });
      const payload = await response.json().catch(() => ({}));
      if (!response.ok) {
        viewerStatus.textContent = payload.error || "The view could not be saved.";
        return;
      }
      downloadBlob(blob, payload.name || "viewer.png");
      appendFile("Viewer snapshot", payload.path);
      viewerStatus.textContent = `Saved ${payload.name} in the output directory. A copy was also downloaded.`;
    } catch (err) {
      viewerStatus.textContent = "The view could not be saved.";
    } finally {
      viewerSave.disabled = !stage;
    }
  });

  viewerReset.addEventListener("click", () => {
    if (stage) stage.autoView(250);
  });

  function bindEditButton(button, mode) {
    if (!button) return;
    button.addEventListener("click", () => {
      if (!structureComponent) return;
      setEditMode(mode);
    });
  }
  bindEditButton(editBond, "bond");
  bindEditButton(editDistance, "distance");
  bindEditButton(editDelete, "delete");
  bindEditButton(editLabel, "label");
  if (editDistanceLabels) {
    editDistanceLabels.addEventListener("click", () => {
      if (!structureComponent) return;
      showDistanceLabels = !showDistanceLabels;
      editDistanceLabels.setAttribute("aria-pressed", showDistanceLabels ? "true" : "false");
      syncDistanceLabels();
      viewerStatus.textContent = showDistanceLabels
        ? "Distance labels show the length of each dashed line in angstroms."
        : "Distance labels are hidden.";
    });
  }
  if (surfaceSolid) {
    surfaceSolid.addEventListener("click", () => {
      if (!volumeComponent || surfaceStyle === "solid") return;
      surfaceStyle = "solid";
      syncSurfaceControls(true);
      applySurfaceStyle();
      viewerStatus.textContent = "The isosurface is solid.";
    });
  }
  if (surfaceMesh) {
    surfaceMesh.addEventListener("click", () => {
      if (!volumeComponent || surfaceStyle === "mesh") return;
      surfaceStyle = "mesh";
      syncSurfaceControls(true);
      applySurfaceStyle();
      viewerStatus.textContent = "The isosurface is mesh.";
    });
  }
  if (surfaceTransparency) {
    surfaceTransparency.addEventListener("input", () => {
      if (!volumeComponent) return;
      const percent = Number(surfaceTransparency.value);
      if (surfaceTransparencyValue) surfaceTransparencyValue.textContent = `${percent}%`;
      applySurfaceOpacity(1 - percent / 100);
    });
  }
  if (surfaceSigma) {
    surfaceSigma.addEventListener("input", () => {
      previewSigma(Number(surfaceSigma.value), "slider");
    });
    surfaceSigma.addEventListener("change", () => {
      commitSigma(Number(surfaceSigma.value), "slider");
    });
  }
  if (surfaceSigmaValue) {
    surfaceSigmaValue.addEventListener("input", () => {
      const parsed = parseSigmaText(surfaceSigmaValue.value);
      if (parsed == null || !sigmaInRange(parsed)) return;
      previewSigma(parsed, "number");
    });
    surfaceSigmaValue.addEventListener("change", () => {
      commitSigmaText();
    });
  }
  if (contourUnitSigma) {
    contourUnitSigma.addEventListener("click", () => {
      if (!volumeComponent) return;
      setContourUnit(true);
    });
  }
  if (contourUnitAbsolute) {
    contourUnitAbsolute.addEventListener("click", () => {
      if (!volumeComponent) return;
      setContourUnit(false);
    });
  }
  if (colorSigned) {
    colorSigned.addEventListener("click", () => setColorScale("signed"));
  }
  if (colorTemperature) {
    colorTemperature.addEventListener("click", () => setColorScale("temperature"));
  }
  if (lightSiteButton) {
    lightSiteButton.addEventListener("click", () => {
      if (!lightRepresentation) return;
      showLightSite = !showLightSite;
      syncLightControls(true);
      applyLightAppearance();
      viewerStatus.textContent = lightStatusText();
    });
  }
  lightColorButtons.forEach((button) => {
    button.addEventListener("click", () => {
      if (!lightRepresentation) return;
      lightColor = button.dataset.lightColor;
      syncLightControls(true);
      applyLightAppearance();
      viewerStatus.textContent = lightStatusText();
    });
  });
  if (lightTransparencyInput) {
    lightTransparencyInput.addEventListener("input", () => {
      if (!lightRepresentation) return;
      lightTransparency = Number(lightTransparencyInput.value);
      if (lightTransparencyValue) lightTransparencyValue.textContent = `${lightTransparency}%`;
      applyLightAppearance();
    });
  }

  window.addEventListener("resize", () => {
    if (stage) stage.handleResize();
  });
})();
