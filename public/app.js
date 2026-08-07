const state = {
  config: null,
  busy: false,
  currentJobId: null,
  demoInput: null,
};

const els = {
  dbStatus: document.querySelector("#dbStatus"),
  referenceStrip: document.querySelector("#referenceStrip"),
  form: document.querySelector("#analysisForm"),
  tissue: document.querySelector("#tissue"),
  condition: document.querySelector("#condition"),
  inputType: document.querySelector("#inputType"),
  matchingMode: document.querySelector("#matchingMode"),
  maxMirna: document.querySelector("#maxMirna"),
  activeMirnaFraction: document.querySelector("#activeMirnaFraction"),
  maxMrna: document.querySelector("#maxMrna"),
  randomSeed: document.querySelector("#randomSeed"),
  fileInput: document.querySelector("#fileInput"),
  serverPathRow: document.querySelector("#serverPathRow"),
  serverFilePath: document.querySelector("#serverFilePath"),
  pastedText: document.querySelector("#pastedText"),
  dataUseAcknowledged: document.querySelector("#dataUseAcknowledged"),
  availability: document.querySelector("#availability"),
  messages: document.querySelector("#messages"),
  metrics: document.querySelector("#metrics"),
  downloads: document.querySelector("#downloads"),
  analysisStamp: document.querySelector("#analysisStamp"),
  geneTable: document.querySelector("#geneTable"),
  jobMeta: document.querySelector("#jobMeta"),
  demoButton: document.querySelector("#demoButton"),
  optionPanel: document.querySelector("#optionPanel"),
  optionMeta: document.querySelector("#optionMeta"),
  mirnaOptionForm: document.querySelector("#mirnaOptionForm"),
  optionMirna: document.querySelector("#optionMirna"),
  optionEffect: document.querySelector("#optionEffect"),
  isomirOptionForm: document.querySelector("#isomirOptionForm"),
  originalMirna: document.querySelector("#originalMirna"),
  isomirA: document.querySelector("#isomirA"),
  isomirAPercent: document.querySelector("#isomirAPercent"),
  isomirB: document.querySelector("#isomirB"),
  isomirBPercent: document.querySelector("#isomirBPercent"),
  optionMessages: document.querySelector("#optionMessages"),
  optionDownloads: document.querySelector("#optionDownloads"),
};

function analysisButton() {
  return els.form.querySelector("button[type='submit']");
}

function currentProfileAvailable() {
  const tissue = state.config?.tissues.find((item) => item.code === els.tissue.value);
  if (!tissue) return false;
  return els.condition.value === "normal" ? tissue.hasNormal : tissue.hasCancer;
}

function syncSubmitState() {
  const button = analysisButton();
  button.disabled = state.busy || !currentProfileAvailable();
}

function setMessage(text, type = "warn") {
  els.messages.innerHTML = "";
  if (!text) return;
  const item = document.createElement("div");
  item.className = `message ${type}`;
  item.textContent = text;
  els.messages.append(item);
}

function clearDemoInput() {
  if (state.demoInput) setMessage("");
  state.demoInput = null;
}

async function readApiResponse(response) {
  const text = await response.text();
  try {
    return JSON.parse(text);
  } catch {
    const detail = text.trim().slice(0, 160);
    throw new Error(
      response.ok
        ? "Server returned an unreadable response."
        : `Server returned HTTP ${response.status}${detail ? `: ${detail}` : "."}`,
    );
  }
}

function appendWarnings(warnings) {
  for (const warning of warnings || []) {
    const item = document.createElement("div");
    item.className = "message warn";
    item.textContent = warning;
    els.messages.append(item);
  }
}

function metric(label, value) {
  const node = document.createElement("div");
  node.className = "metric";
  node.setAttribute("aria-label", `${label}: ${value}`);
  const strong = document.createElement("strong");
  strong.textContent = value;
  const span = document.createElement("span");
  span.textContent = label;
  node.append(strong, span);
  return node;
}

function chip(className, label, value) {
  const node = document.createElement("span");
  node.className = className;
  node.setAttribute("aria-label", `${label}: ${value}`);
  const strong = document.createElement("strong");
  strong.textContent = `${label}:`;
  const span = document.createElement("span");
  span.textContent = value;
  node.append(strong, span);
  return node;
}

function fillSelect(select, values, preferredValue = "") {
  select.innerHTML = "";
  for (const value of values || []) {
    const option = document.createElement("option");
    option.value = value;
    option.textContent = value;
    select.append(option);
  }
  if (preferredValue && values?.includes(preferredValue)) {
    select.value = preferredValue;
  }
}

function fillPercentSelect(select, preferredValue) {
  select.innerHTML = "";
  for (const value of [0, 10, 20, 30, 40, 50]) {
    const option = document.createElement("option");
    option.value = String(value);
    option.textContent = `${value}%`;
    select.append(option);
  }
  select.value = String(preferredValue);
}

function updateAvailability() {
  const tissue = state.config?.tissues.find((item) => item.code === els.tissue.value);
  if (!tissue) {
    els.availability.textContent = "";
    els.availability.className = "availability-badge warn";
    syncSubmitState();
    return;
  }
  const hasProfile = els.condition.value === "normal" ? tissue.hasNormal : tissue.hasCancer;
  els.availability.textContent = hasProfile ? "Reference ready" : "Reference missing";
  els.availability.className = `availability-badge ${hasProfile ? "ready" : "warn"}`;
  syncSubmitState();
}

function renderReferenceStrip(config) {
  els.referenceStrip.innerHTML = "";
  const stats = config.stats || {};
  if (!config.dbReady) {
    els.referenceStrip.append(chip("reference-chip", "Reference", "DB not built"));
    return;
  }
  els.referenceStrip.append(
    chip("reference-chip ok", "mRNA profiles", String(stats.expressionProfiles ?? 0)),
    chip("reference-chip", "miRBase names", String(stats.mirnaNames ?? 0)),
    chip("reference-chip", "TargetScan pairs", String(stats.targetPredictions ?? 0)),
    chip("reference-chip", "TargetScan-matchable miRNAs", String(stats.targetscanMirnas ?? 0)),
  );
}

function renderConfig(config) {
  const previousTissue = els.tissue.value;
  const previousOptionMirna = els.optionMirna.value;
  const previousOriginalMirna = els.originalMirna.value;
  const previousIsomirA = els.isomirA.value;
  const previousIsomirB = els.isomirB.value;
  state.config = config;
  els.tissue.innerHTML = "";
  for (const tissue of config.tissues) {
    const option = document.createElement("option");
    option.value = tissue.code;
    const availability = [
      tissue.hasNormal ? "N" : "",
      tissue.hasCancer ? "C" : "",
    ].filter(Boolean).join("/");
    option.textContent = availability ? `${tissue.name} (${availability})` : tissue.name;
    els.tissue.append(option);
  }
  if (config.tissues.some((tissue) => tissue.code === previousTissue)) {
    els.tissue.value = previousTissue;
  }
  const stats = config.stats;
  const profileText = `${stats.expressionProfiles} profiles`;
  els.dbStatus.textContent = config.dbReady ? profileText : "DB未作成";
  els.dbStatus.className = `status-pill ${stats.expressionProfiles ? "ready" : "warn"}`;
  els.serverPathRow.hidden = !config.serverPathInputEnabled;
  renderReferenceStrip(config);
  fillSelect(els.optionMirna, config.mirnas, previousOptionMirna || config.mirnas?.[0]);
  fillSelect(els.originalMirna, config.mirnas, previousOriginalMirna || config.mirnas?.[0]);
  fillSelect(els.isomirA, config.targetscanMirnas, previousIsomirA || config.targetscanMirnas?.[0]);
  fillSelect(
    els.isomirB,
    config.targetscanMirnas,
    previousIsomirB || config.targetscanMirnas?.[1] || config.targetscanMirnas?.[0],
  );
  fillPercentSelect(els.isomirAPercent, 10);
  fillPercentSelect(els.isomirBPercent, 10);
  updateAvailability();
}

async function loadConfig() {
  const response = await fetch("/api/config");
  if (!response.ok) throw new Error("DB configuration could not be loaded.");
  renderConfig(await response.json());
}

function setBusy(busy) {
  state.busy = busy;
  const button = analysisButton();
  button.setAttribute("aria-busy", busy ? "true" : "false");
  button.innerHTML = busy
    ? `<span aria-hidden="true">●</span><span>解析中</span>`
    : `<span aria-hidden="true">▶</span><span>解析開始</span>`;
  syncSubmitState();
}

function renderAnalysisStamp(result) {
  els.analysisStamp.innerHTML = "";
  const summary = result.summary || {};
  const tissueLabel = els.tissue.selectedOptions[0]?.textContent || els.tissue.value;
  const conditionLabel = els.condition.selectedOptions[0]?.textContent || els.condition.value;
  const matchingLabel = summary.matchingMode === "stable_da" ? "Stable DA" : "Greedy";
  const activePercent = Math.round((summary.activeMirnaFraction ?? Number(els.activeMirnaFraction.value)) * 100);
  els.analysisStamp.append(
    chip("stamp-chip", "Sample", `${tissueLabel} / ${conditionLabel}`),
    chip("stamp-chip", "RISC-active", `${activePercent}%`),
    chip("stamp-chip", "Matching", matchingLabel),
    chip("stamp-chip", "Profile", result.profileSource || "-"),
  );
}

function renderResult(result) {
  els.messages.innerHTML = "";
  els.optionMessages.innerHTML = "";
  appendWarnings(result.warnings);
  state.currentJobId = result.jobId;
  els.optionPanel.hidden = false;
  els.optionMeta.textContent = `${result.jobId} deltaData#1`;
  els.jobMeta.textContent = `${result.jobId} / ${result.profileSource}`;
  renderAnalysisStamp(result);
  const summary = result.summary;
  els.metrics.innerHTML = "";
  els.metrics.append(
    metric("Input miRNAs", summary.inputMirnas),
    metric("Matching", summary.matchingMode === "stable_da" ? "Stable DA" : "Greedy"),
    metric("Active miRNA pool", `${summary.activeMirnaMolecules ?? "-"} (${Math.round((summary.activeMirnaFraction ?? 0) * 100)}%)`),
    metric("Matched pairs", summary.matchedPairs),
    metric("Genes with matches", summary.genesWithMatches),
    metric("Matched-state mRNA pool", summary.correctedVirtualMrnaMolecules ?? "-"),
    metric("deltaData#1 max |ΔTPM|", summary.deltaData1MaxAbsTpmDifference ?? "-"),
  );

  els.downloads.innerHTML = "";
  const labels = {
    "corrected_expression.csv": "Matched-state expression",
    "delta_data_1.csv": "deltaData#1",
    "match_pairs.csv": "Matched pairs",
    "normalized_mirna.csv": "Normalized miRNA",
    "matching_diagnostics.csv": "Matching diagnostics",
    "data_attribution.csv": "Data attribution",
  };
  for (const [name, url] of Object.entries(result.files)) {
    const link = document.createElement("a");
    link.href = url;
    link.textContent = labels[name] || name;
    link.download = name;
    els.downloads.append(link);
  }

  els.geneTable.innerHTML = "";
  const rows = result.topMatchedGenes || [];
  if (!rows.length) {
    const row = document.createElement("tr");
    const cell = document.createElement("td");
    cell.colSpan = 5;
    cell.className = "empty";
    cell.textContent = "マッチした遺伝子はありません";
    row.append(cell);
    els.geneTable.append(row);
    return;
  }
  for (const item of rows) {
    const row = document.createElement("tr");
    for (const value of [
      item.Gene_Symbol,
      item.matched_state_tpm,
      item.matched_molecules,
      item.virtual_count,
      item.matched_fraction,
    ]) {
      const cell = document.createElement("td");
      cell.textContent = value;
      row.append(cell);
    }
    els.geneTable.append(row);
  }
}

function renderOptionResult(result) {
  els.optionMessages.innerHTML = "";
  for (const warning of result.warnings || []) {
    const item = document.createElement("div");
    item.className = "message warn";
    item.textContent = warning;
    els.optionMessages.append(item);
  }
  const link = document.createElement("a");
  link.href = result.file;
  link.download = result.file.split("/").at(-1);
  link.textContent = result.option === "isomir" ? "5' isomiR integrated CSV" : "miRNA perturbation CSV";
  els.optionDownloads.prepend(link);
  const summary = document.createElement("div");
  summary.className = "message";
  if (result.option === "isomir") {
    summary.textContent = `5' isomiR: ${result.summary.totalRows} rows exported`;
  } else {
    summary.textContent = `deltaData#2 vs deltaData#1: ${result.summary.changed1_5x} genes at 1.5x, ${result.summary.changed2x} genes at 2x`;
  }
  els.optionMessages.prepend(summary);
}

async function postOption(url, payload) {
  if (!state.currentJobId) {
    throw new Error("Run the basic analysis first.");
  }
  const response = await fetch(url, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(payload),
  });
  const data = await readApiResponse(response);
  if (!response.ok) throw new Error(data.error || "Option analysis failed.");
  renderOptionResult(data);
}

async function submitAnalysis(event) {
  event.preventDefault();
  if (state.busy) return;
  setBusy(true);
  setMessage("");
  try {
    const file = els.fileInput.files?.[0];
    const serverFilePath = els.serverFilePath.value.trim();
    const filePayload = {};
    if (state.demoInput) {
      filePayload.demoInput = state.demoInput;
    } else if (serverFilePath) {
      filePayload.serverFilePath = serverFilePath;
    } else if (file) {
      filePayload.fileName = file.name;
    } else {
      filePayload.fileText = els.pastedText.value;
    }
    const payload = {
      tissue: els.tissue.value,
      condition: els.condition.value,
      inputType: els.inputType.value,
      dataUseAcknowledged: els.dataUseAcknowledged.checked,
      ...filePayload,
      options: {
        matchingMode: els.matchingMode.value,
        maxMirnaMolecules: Number(els.maxMirna.value || 10000),
        activeMirnaFraction: Number(els.activeMirnaFraction.value || 0.5),
        maxMrnaMolecules: Number(els.maxMrna.value || 100000),
        randomSeed: els.randomSeed.value ? Number(els.randomSeed.value) : undefined,
      },
    };
    const response = file && !state.demoInput && !serverFilePath
      ? await fetch("/api/analyze-upload", {
          method: "POST",
          headers: {
            "Content-Type": "application/octet-stream",
            "X-Mir-File-Name": encodeURIComponent(file.name),
            "X-Mir-Analysis": encodeURIComponent(JSON.stringify(payload)),
          },
          body: file,
        })
      : await fetch("/api/analyze", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(payload),
        });
    const data = await readApiResponse(response);
    if (!response.ok) throw new Error(data.error || "Analysis failed.");
    renderResult(data);
    await loadConfig();
  } catch (error) {
    setMessage(error.message || String(error), "error");
  } finally {
    setBusy(false);
  }
}

async function submitMirnaOption(event) {
  event.preventDefault();
  setMessage("");
  try {
    await postOption("/api/options/mirna-amplification", {
      jobId: state.currentJobId,
      mirna: els.optionMirna.value,
      effect: els.optionEffect.value,
    });
  } catch (error) {
    setMessage(error.message || String(error), "error");
  }
}

async function submitIsomirOption(event) {
  event.preventDefault();
  setMessage("");
  try {
    await postOption("/api/options/isomir", {
      jobId: state.currentJobId,
      originalMirna: els.originalMirna.value,
      isomirA: els.isomirA.value,
      isomirAPercent: Number(els.isomirAPercent.value),
      isomirB: els.isomirB.value,
      isomirBPercent: Number(els.isomirBPercent.value),
    });
  } catch (error) {
    setMessage(error.message || String(error), "error");
  }
}

async function loadDemoInput() {
  const demo = state.config?.demoInputs?.find((item) => item.id === "HCT116_miRNA.fastq");
  if (!demo) {
    state.demoInput = null;
    els.tissue.value = "liver";
    els.condition.value = "normal";
    els.inputType.value = "ngs";
    els.matchingMode.value = "stable_da";
    els.activeMirnaFraction.value = "0.5";
    els.fileInput.value = "";
    els.serverFilePath.value = "";
    els.pastedText.value = [
      "miRNA,expression",
      "hsa-miR-demo-a-5p,42",
      "hsa-miR-demo-b-5p,31",
      "hsa-miR-demo-c-3p,18",
      "hsa-miR-demo-d-5p,9",
    ].join("\n");
    els.dataUseAcknowledged.checked = true;
    setMessage("Synthetic demo ready: liver / normal (no third-party records)", "ok");
    updateAvailability();
    return;
  }
  state.demoInput = demo.id;
  els.tissue.value = demo.tissue;
  els.condition.value = demo.condition;
  els.inputType.value = "ngs";
  els.matchingMode.value = "stable_da";
  els.activeMirnaFraction.value = "0.5";
  if (state.config?.mirnas?.includes("hsa-let-7a-5p")) {
    els.optionMirna.value = "hsa-let-7a-5p";
    els.originalMirna.value = "hsa-let-7a-5p";
  }
  if (state.config?.targetscanMirnas?.length >= 3) {
    els.isomirA.value = state.config.targetscanMirnas[1];
    els.isomirB.value = state.config.targetscanMirnas[2];
  }
  els.fileInput.value = "";
  els.serverFilePath.value = "";
  els.pastedText.value = "";
  els.dataUseAcknowledged.checked = true;
  setMessage(`${demo.label} demo ready: colon / cancer`, "ok");
  updateAvailability();
}

els.form.addEventListener("submit", submitAnalysis);
els.tissue.addEventListener("change", () => {
  clearDemoInput();
  updateAvailability();
});
els.condition.addEventListener("change", () => {
  clearDemoInput();
  updateAvailability();
});
els.fileInput.addEventListener("change", clearDemoInput);
els.serverFilePath.addEventListener("input", clearDemoInput);
els.pastedText.addEventListener("input", clearDemoInput);
els.demoButton.addEventListener("click", loadDemoInput);
els.mirnaOptionForm.addEventListener("submit", submitMirnaOption);
els.isomirOptionForm.addEventListener("submit", submitIsomirOption);

loadConfig().catch((error) => {
  els.dbStatus.textContent = "DBエラー";
  els.dbStatus.className = "status-pill warn";
  els.referenceStrip.innerHTML = "";
  els.referenceStrip.append(chip("reference-chip", "Reference", "DB error"));
  syncSubmitState();
  setMessage(error.message, "error");
});

syncSubmitState();
