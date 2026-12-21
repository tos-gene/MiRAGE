const SVG_NS = "http://www.w3.org/2000/svg";

const state = {
  config: null,
  busy: false,
  optionBusy: false,
  currentJobId: null,
  lastResult: null,
  lastPerturbationResult: null,
  jobBlobUrls: [],
  designerBlobUrls: [],
  showcaseBaselineRnaText: "",
  demoInput: null,
  inputMirnaSet: new Set(),
  complexity: "simple",
  workflow: "forward",
  reverseInputMode: "expression_table",
  selectedPresetId: "paper_benchmark_v1_25_6",
  candidateTab: "all",
  lastStep1Payload: null,
  lastStep2Payload: null,
};

const els = {
  versionPill: document.querySelector("#versionPill"),
  dbStatus: document.querySelector("#dbStatus"),
  referenceStrip: document.querySelector("#referenceStrip"),
  simpleModeBtn: document.querySelector("#simpleModeBtn"),
  expertModeBtn: document.querySelector("#expertModeBtn"),
  openExpertInlineBtn: document.querySelector("#openExpertInlineBtn"),
  workflowLead: document.querySelector("#workflowLead"),
  activeWorkflowHeading: document.querySelector("#activeWorkflowHeading"),
  calculationSummaryText: document.querySelector("#calculationSummaryText"),
  presetProfileSelect: document.querySelector("#presetProfileSelect"),
  presetTaskGuidanceNote: document.querySelector("#presetTaskGuidanceNote"),
  form: document.querySelector("#analysisForm"),
  tissue: document.querySelector("#tissue"),
  condition: document.querySelector("#condition"),
  inputType: document.querySelector("#inputType"),
  matchingMode: document.querySelector("#matchingMode"),
  continuousModelNote: document.querySelector("#continuousModelNote"),
  siteOverlapWrap: document.querySelector("#siteOverlapWrap"),
  siteOverlapMode: document.querySelector("#siteOverlapMode"),
  continuousSurvivalFormulaWrap: document.querySelector("#continuousSurvivalFormulaWrap"),
  continuousSurvivalFormula: document.querySelector("#continuousSurvivalFormula"),
  postBindingEfficacyModeWrap: document.querySelector("#postBindingEfficacyModeWrap"),
  postBindingEfficacyMode: document.querySelector("#postBindingEfficacyMode"),
  closeSiteInteractionWrap: document.querySelector("#closeSiteInteractionWrap"),
  closeSiteInteractionMode: document.querySelector("#closeSiteInteractionMode"),
  rankCouplingBetaWrap: document.querySelector("#rankCouplingBetaWrap"),
  rankCouplingBeta: document.querySelector("#rankCouplingBeta"),
  repressionModeWrap: document.querySelector("#repressionModeWrap"),
  repressionMode: document.querySelector("#repressionMode"),
  ago2LoadingMode: document.querySelector("#ago2LoadingMode"),
  ago2PoolModeWrap: document.querySelector("#ago2PoolModeWrap"),
  ago2PoolMode: document.querySelector("#ago2PoolMode"),
  maxMirna: document.querySelector("#maxMirna"),
  activeMirnaFraction: document.querySelector("#activeMirnaFraction"),
  apoAgo2TurnoverRatio: document.querySelector("#apoAgo2TurnoverRatio"),
  cdsDecoyDemandWrap: document.querySelector("#cdsDecoyDemandWrap"),
  cdsDecoyDemandFraction: document.querySelector("#cdsDecoyDemandFraction"),
  nonconservedSpongeWrap: document.querySelector("#nonconservedSpongeWrap"),
  nonconservedSeedSpongeFraction: document.querySelector("#nonconservedSeedSpongeFraction"),
  amplitudeCalibrationWrap: document.querySelector("#amplitudeCalibrationWrap"),
  amplitudeCalibrationMode: document.querySelector("#amplitudeCalibrationMode"),
  stoichiometryModeWrap: document.querySelector("#stoichiometryModeWrap"),
  stoichiometryMode: document.querySelector("#stoichiometryMode"),
  localAccessibilityModeWrap: document.querySelector("#localAccessibilityModeWrap"),
  localAccessibilityMode: document.querySelector("#localAccessibilityMode"),
  observedCellularAgo2Occupancy: document.querySelector("#observedCellularAgo2Occupancy"),
  showcaseCardGrid: document.querySelector("#showcaseCardGrid"),
  repressionStrength: document.querySelector("#repressionStrength"),
  maxMrna: document.querySelector("#maxMrna"),
  stoichiometryRatio: document.querySelector("#stoichiometryRatio"),
  randomSeed: document.querySelector("#randomSeed"),
  mirnaDropzone: document.querySelector("#mirnaDropzone"),
  fileInput: document.querySelector("#fileInput"),
  mirnaFileBadge: document.querySelector("#mirnaFileBadge"),
  baselineDropzone: document.querySelector("#baselineDropzone"),
  baselineRnaFile: document.querySelector("#baselineRnaFile"),
  baselineFileBadge: document.querySelector("#baselineFileBadge"),
  baselineColumnConfig: document.querySelector("#baselineColumnConfig"),
  baselineInputUnit: document.querySelector("#baselineInputUnit"),
  baselineValueColumn: document.querySelector("#baselineValueColumn"),
  baselineLengthWrap: document.querySelector("#baselineLengthWrap"),
  baselineLengthColumn: document.querySelector("#baselineLengthColumn"),
  serverPathRow: document.querySelector("#serverPathRow"),
  serverFilePath: document.querySelector("#serverFilePath"),
  pasteDrawer: document.querySelector("#pasteDrawer"),
  pastedText: document.querySelector("#pastedText"),
  utrExtraDataDrawer: document.querySelector("#utrExtraDataDrawer"),
  utrIsoformProfilesText: document.querySelector("#utrIsoformProfilesText"),
  siteIsoformRatiosText: document.querySelector("#siteIsoformRatiosText"),
  step1UtrSequencesText: document.querySelector("#step1UtrSequencesText"),
  dataUseAcknowledged: document.querySelector("#dataUseAcknowledged"),
  availability: document.querySelector("#availability"),
  messages: document.querySelector("#messages"),
  metrics: document.querySelector("#metrics"),
  downloads: document.querySelector("#downloads"),
  analysisStamp: document.querySelector("#analysisStamp"),
  baselineTableDrawer: document.querySelector("#baselineTableDrawer"),
  geneTable: document.querySelector("#geneTable"),
  jobMeta: document.querySelector("#jobMeta"),
  demoButton: document.querySelector("#demoButton"),
  optionPanel: document.querySelector("#optionPanel"),
  optionMeta: document.querySelector("#optionMeta"),
  mirnaOptionForm: document.querySelector("#mirnaOptionForm"),
  optionMirnaFilter: document.querySelector("#optionMirnaFilter"),
  optionMirna: document.querySelector("#optionMirna"),
  modalityCardGrid: document.querySelector("#modalityCardGrid"),
  optionEffect: document.querySelector("#optionEffect"),
  optionLocusWrap: document.querySelector("#optionLocusWrap"),
  optionLocus: document.querySelector("#optionLocus"),
  optionLocusShareModeWrap: document.querySelector("#optionLocusShareModeWrap"),
  optionLocusShareMode: document.querySelector("#optionLocusShareMode"),
  optionLocusShareCustomWrap: document.querySelector("#optionLocusShareCustomWrap"),
  optionLocusShareCustom: document.querySelector("#optionLocusShareCustom"),
  tfCascadeMode: document.querySelector("#tfCascadeMode"),
  assayDurationHours: document.querySelector("#assayDurationHours"),
  doseModalitySelect: document.querySelector("#doseModalitySelect"),
  optionPerturbFamily: document.querySelector("#optionPerturbFamily"),
  optionFamilyHint: document.querySelector("#optionFamilyHint"),
  postAgo2IpDrawer: document.querySelector("#postAgo2IpDrawer"),
  postAgo2IpSampleId: document.querySelector("#postAgo2IpSampleId"),
  postAgo2IpReplicateCount: document.querySelector("#postAgo2IpReplicateCount"),
  postAgo2IpReplicateAggregationMode: document.querySelector("#postAgo2IpReplicateAggregationMode"),
  postAgo2IpDenominatorScope: document.querySelector("#postAgo2IpDenominatorScope"),
  postAgo2IpCellularOccupancy: document.querySelector("#postAgo2IpCellularOccupancy"),
  postAgo2IpPerturbedShare: document.querySelector("#postAgo2IpPerturbedShare"),
  postAgo2IpPanelShare: document.querySelector("#postAgo2IpPanelShare"),
  postAgo2IpCsvFile: document.querySelector("#postAgo2IpCsvFile"),
  postAgo2IpCsvText: document.querySelector("#postAgo2IpCsvText"),
  maskedSiteKeysText: document.querySelector("#maskedSiteKeysText"),
  siteAffinityOverridesText: document.querySelector("#siteAffinityOverridesText"),
  pertUtrSequencesText: document.querySelector("#pertUtrSequencesText"),
  empiricalDoseSeriesText: document.querySelector("#empiricalDoseSeriesText"),
  mediationTargetGene: document.querySelector("#mediationTargetGene"),
  mediationCandidateMediator: document.querySelector("#mediationCandidateMediator"),
  mediationPathwayType: document.querySelector("#mediationPathwayType"),
  mediationEvidenceJson: document.querySelector("#mediationEvidenceJson"),
  mediationVerifyButton: document.querySelector("#mediationVerifyButton"),
  doseResponseButton: document.querySelector("#doseResponseButton"),
  stoichiometryButton: document.querySelector("#stoichiometryButton"),
  reverseMirageForm: document.querySelector("#reverseMirageForm"),
  reverseInputMode: document.querySelector("#reverseInputMode"),
  reverseFormatGuide: document.querySelector("#reverseFormatGuide"),
  reverseExpressionPane: document.querySelector("#reverseExpressionPane"),
  reverseEffectPane: document.querySelector("#reverseEffectPane"),
  reverseReplicatePane: document.querySelector("#reverseReplicatePane"),
  observedDropzone: document.querySelector("#observedDropzone"),
  observedRnaFile: document.querySelector("#observedRnaFile"),
  observedFileBadge: document.querySelector("#observedFileBadge"),
  observedColumnConfig: document.querySelector("#observedColumnConfig"),
  observedInputUnit: document.querySelector("#observedInputUnit"),
  observedValueColumn: document.querySelector("#observedValueColumn"),
  observedLengthWrap: document.querySelector("#observedLengthWrap"),
  observedLengthColumn: document.querySelector("#observedLengthColumn"),
  observedRnaText: document.querySelector("#observedRnaText"),
  observedEffectFile: document.querySelector("#observedEffectFile"),
  observedEffectText: document.querySelector("#observedEffectText"),
  reverseAssumedRho: document.querySelector("#reverseAssumedRho"),
  replicateMatrixFile: document.querySelector("#replicateMatrixFile"),
  replicateMatrixText: document.querySelector("#replicateMatrixText"),
  replicateDesignText: document.querySelector("#replicateDesignText"),
  replicateDesignLiveSummary: document.querySelector("#replicateDesignLiveSummary"),
  reverseEstimandMode: document.querySelector("#reverseEstimandMode"),
  reversePermutations: document.querySelector("#reversePermutations"),
  reverseTargetScoreScope: document.querySelector("#reverseTargetScoreScope"),
  reversePerturbationTimeframe: document.querySelector("#reversePerturbationTimeframe"),
  vizBentoGrid: document.querySelector("#vizBentoGrid"),
  validationDesignerPanel: document.querySelector("#validationDesignerPanel"),
  isomirOptionForm: document.querySelector("#isomirOptionForm"),
  originalMirna: document.querySelector("#originalMirna"),
  isomirA: document.querySelector("#isomirA"),
  isomirAPercent: document.querySelector("#isomirAPercent"),
  isomirB: document.querySelector("#isomirB"),
  isomirBPercent: document.querySelector("#isomirBPercent"),
  isomirCandidateMode: document.querySelector("#isomirCandidateMode"),
  originalSequenceInput: document.querySelector("#originalSequenceInput"),
  isomirASequenceInput: document.querySelector("#isomirASequenceInput"),
  utrSequencesText: document.querySelector("#utrSequencesText"),
  experimentalSitesText: document.querySelector("#experimentalSitesText"),
  isomirAlignmentHint: document.querySelector("#isomirAlignmentHint"),
  optionMessages: document.querySelector("#optionMessages"),
  optionDownloads: document.querySelector("#optionDownloads"),
  optionTableWrap: document.querySelector("#optionTableWrap"),
  candidateCategoryTabs: document.querySelector("#candidateCategoryTabs"),
  optionGeneTable: document.querySelector("#optionGeneTable"),
};

const WORKFLOW_COPY = {
  forward: {
    heading: "摂動を予測",
    lead: "細胞背景の small RNA-seq（必須）と対照 RNA-seq（任意）から基準プロファイルを構築し、続けて摂動予測へ進みます。",
  },
  reverse: {
    heading: "発現変化からmiRNAを推定",
    lead: "まず基準状態 (Data A) の small RNA-seq と対照 RNA-seq を設定し、続けて発現表・差次発現表・反復行列から候補ファミリーを推定します。",
  },
  isomir: {
    heading: "5′ isomiRを比較",
    lead: "まず基準状態 (Data A) を構築し、同一前駆体 5′ isomiR 間のシード再配線とAGO2装填変化を比較します。",
  },
};

const MATCHING_MODE_LABELS = {
  stable_da: "Stable DA",
  continuous_langmuir: "Continuous Langmuir (装填競合ON・標的減衰ON)",
  loading_competition_only: "装填競合のみ (標的減衰OFF)",
  target_depletion_only: "標的結合減衰のみ (装填競合OFF)",
  no_competition: "No Competition (非競合対照)",
  greedy: "Greedy rank",
};

const REVERSE_MODE_GUIDES = {
  expression_table:
    "<strong>必要列（発現表）:</strong> <code>Gene_Symbol, TPM</code>（または FPKM / counts+effective_length）。明示的な <code>0</code> 行は完全抑制として保持し、表に未記載の遺伝子と区別します。",
  effect_table:
    "<strong>必要列（差次発現表）:</strong> <code>Gene_Symbol, log2FC, SE</code>（SEは任意；指定時は逆分散精度重みを併用）。例: <code>ZEB1,-1.42,0.18</code>。",
  replicate_matrix:
    "<strong>必要列（反復あり・4階層分離）:</strong> ①発現行列 <code>Gene_Symbol + 各測定列</code>、②デザイン表 <code>sample, group(control/treatment), donor(個体/独立系列), biosample(独立処置試料), batch(測定バッチ)</code>。同一処置試料の再測定は1試料へ縮約し、独立ドナー単位で置換検定を行います。",
};

const ZERO_EFFECT_REASON_LABELS = {
  no_conserved_or_registered_site: "保存部位なし",
  input_unmeasured_or_zero_baseline: "入力欠測・基準ゼロ",
  computed_zero_net_shift: "計算上の効果ゼロ",
};

const MECHANISM_META = {
  indeterminate_attribution_reconstruction: { label: "機構判定保留", pill: "indirect" },
  direct_ago2_repression: { label: "直接AGO2抑制", pill: "direct" },
  direct_ago2_derepression: { label: "直接AGO2脱抑制", pill: "direct" },
  sibling_family_compensation: { label: "同族パラログ代償抑制", pill: "comp" },
  ago2_competition_derepression: { label: "AGO2競合・間接上昇", pill: "comp" },
  freed_ago2_redistribution: { label: "空きAGO2再配分低下", pill: "comp" },
  secondary_tf_cascade: { label: "2次TFカスケード(探索)", pill: "tf" },
  unchanged: { label: "無変動", pill: "direct" },
};

const ISOFORM_BOUND_GUARANTEE_LABELS = {
  exact_zero_time: "開始時点（変化なし）",
  transient_envelope_evaluated_scenarios_only: "指定時点での保守的な範囲（評価済みの構成に限定）",
  explicit_transcripts_provided: "明示的転写産物プロファイル指定（一意構成）",
  exact_unique_configuration: "一意構成（共存・親和性不確かさなし）",
  exact_charnes_cooper_lfp: "大域保証（固定遊離濃度・Charnes–Cooper線形分数計画）",
  exact_calibrated_survival_ratio_lp: "大域保証（校正連成速度・固定遊離濃度線形計画）",
  exact_coupled_interval_bnb_1d: "大域保証（連成標的枯渇・1次元区間分枝限定法）",
  exact_coupled_kinetic_krawczyk_bnb_1d: "大域保証（連成定常速度・1次元Krawczyk区間分枝限定法）",
  exact_joint_utr_and_affinity_cartesian: "大域保証（UTR構成×結合親和性 直積厳密評価）",
  exact_coupled_joint_utr_and_affinity_cartesian: "大域保証（連成・TF伝播込みUTR×結合親和性 直積厳密評価）",
  exact_uncoupled_per_gene_affinity_cartesian: "大域保証（非連成モード・遺伝子別UTR×親和性直積厳密評価）",
  exact_uncoupled_tf_propagated_affinity_cartesian: "大域保証（TF伝播込み・遺伝子別UTR×親和性直積厳密評価）",
  sampled_shared_configurations_range_only: "評価した構成間の範囲（大域境界未保証）",
  sampled_joint_utr_and_affinity_range_only: "評価したUTR×親和性構成間の範囲（大域境界未保証）",
};

const VALIDATION_MATURITY_LABELS = {
  validated_core: "実測ベンチマーク検証済コア",
  mechanistic_post_hoc: "機構分解・事後監査指標",
  exploratory_unvalidated: "探索的モデル内部感度指標（実験濃度nM未校正）",
};

const INFERENCE_TIMING_LABELS = {
  pre_perturbation_predictive: "摂動前予測モード",
  post_perturbation_ago2_ip_explanatory: "摂動後AGO2-IP実測説明モード",
};

const ISOFORM_SIGN_STATUS_LABELS = {
  sign_flip_confirmed: "符号反転確認済（反対符号の許容構成が実在）",
  sign_flip_excluded: "符号不変保証（許容構成全域で同一符号）",
  unresolved: "符号判定保留（外側包絡または有限点評価のみ）",
};

const ISOFORM_CANDIDATE_1_5X_STATUS_LABELS = {
  robustly_included_1_5x: "1.5×採用保証（全域で|log2FC|≥log2(1.5)）",
  robustly_excluded_1_5x: "1.5×非採用保証（全域で|log2FC|<log2(1.5)）",
  threshold_1_5x_flip_confirmed: "1.5×閾値跨ぎ確認済（許容構成間で採用反転）",
  apa_assumption_dependent_1_5x: "未測定3′UTR短縮/APA構成比に依存（遠位部位消失時に1.5×未満；3′RACE/QuantSeq推奨）",
  affinity_assumption_dependent: "1.5×判定：結合親和性仮定に依存（親和性間で採用反転）",
  utr_share_assumption_dependent: "1.5×判定：3′UTR構成比仮定に依存（UTR構成間で採用反転）",
  joint_utr_and_affinity_assumption_dependent: "1.5×判定：UTR構成×結合親和性仮定に依存（採用反転）",
  undetermined_unbounded_affinity_space: "1.5×判定保留（親和性組合せ大域未保証）",
  undetermined_joint_utr_affinity_space: "1.5×判定保留（UTR×親和性外側包絡・有限点評価のみ）",
  unresolved: "1.5×閾値判定保留（外側包絡または有限点評価のみ）",
};

const ISOFORM_BOUND_SCOPE_LABELS = {
  explicit_gene_transcript_profile: "明示的遺伝子別転写産物プロファイル",
  exact_marginal_unique: "一意局所構成（共存自由度ゼロ）",
  unmeasured_distal_apa_interval: "試料固有APA未測定（遠位部位保持率 [0, 1] 感度区間を併記）",
  exact_marginal_independent_of_other_genes: "他遺伝子の構成不確実性に非依存な厳密境界",
  conditional_single_gene_other_genes_fixed: "他遺伝子構成固定下の単一遺伝子条件付き境界",
};

const GENE_COL_NAMES = new Set([
  "gene", "gene_symbol", "genesymbol", "gene symbol", "gene_name", "genename",
  "gene name", "symbol", "hgnc_symbol", "id", "name", "gene_id", "gene id",
]);
const LEN_COL_NAMES = new Set([
  "effective_length", "effectivelength", "eff_length", "efflength",
  "transcript_length", "gene_length", "length", "len",
]);

const VALUE_COL_NAMES = new Set([
  "expression", "value", "count", "counts", "read_count", "reads", "numreads",
  "expected_count", "rpm", "tpm", "fpkm", "rpkm", "cpm", "signal", "intensity",
]);

function populateRnaColumnControls(rawText, wrapEl, unitEl, valSelectEl, lenWrapEl, lenSelectEl) {
  if (!wrapEl || !valSelectEl || !lenSelectEl) return;
  const trimmed = (rawText || "").replace(/^\ufeff/, "").trim();
  if (!trimmed) {
    wrapEl.hidden = true;
    return;
  }
  const firstLine = trimmed.split(/\r?\n/).find((l) => l.trim() && !l.trim().startsWith("#")) || "";
  const delim = firstLine.includes("\t") ? "\t" : (firstLine.includes(",") ? "," : ";");
  const cols = firstLine.split(delim).map((c) => c.replace(/^["']|["']$/g, "").trim()).filter(Boolean);
  if (cols.length < 2) {
    wrapEl.hidden = true;
    return;
  }
  const hasHeader =
    cols.some((c) => {
      const low = c.toLowerCase();
      return GENE_COL_NAMES.has(low) || VALUE_COL_NAMES.has(low) || LEN_COL_NAMES.has(low);
    }) || (cols.length >= 2 && Number.isNaN(Number(cols[1])));
  wrapEl.hidden = false;
  valSelectEl.innerHTML = "";
  const autoOpt = document.createElement("option");
  autoOpt.value = "";
  autoOpt.textContent = hasHeader ? "自動 (TPM > FPKM > RPKM 優先)" : "自動 (2列目 / 複数列は要指定)";
  valSelectEl.append(autoOpt);

  lenSelectEl.innerHTML = "";
  const autoLenOpt = document.createElement("option");
  autoLenOpt.value = "";
  autoLenOpt.textContent = "自動 (effective_length / length)";
  lenSelectEl.append(autoLenOpt);

  if (hasHeader) {
    const valCands = cols.filter((c) => !GENE_COL_NAMES.has(c.toLowerCase()) && !LEN_COL_NAMES.has(c.toLowerCase()));
    const lenCands = cols.filter((c) => LEN_COL_NAMES.has(c.toLowerCase()) || !GENE_COL_NAMES.has(c.toLowerCase()));
    for (const c of valCands) {
      const o = document.createElement("option");
      o.value = c;
      o.textContent = c;
      valSelectEl.append(o);
    }
    for (const c of lenCands) {
      const o = document.createElement("option");
      o.value = c;
      o.textContent = c;
      lenSelectEl.append(o);
    }
    const tpmCol = valCands.find((c) => c.toLowerCase() === "tpm");
    if (valCands.length > 1 && tpmCol) {
      valSelectEl.value = tpmCol;
    }
  } else {
    for (let idx = 1; idx < cols.length; idx += 1) {
      const colSpec = `col_${idx + 1}`;
      const vo = document.createElement("option");
      vo.value = colSpec;
      vo.textContent = `${colSpec} (第${idx + 1}列)`;
      valSelectEl.append(vo);
      const lo = document.createElement("option");
      lo.value = colSpec;
      lo.textContent = `${colSpec} (第${idx + 1}列)`;
      lenSelectEl.append(lo);
    }
  }
  if (lenWrapEl && unitEl) {
    lenWrapEl.hidden = unitEl.value !== "counts" && !(hasHeader && cols.some((c) => LEN_COL_NAMES.has(c.toLowerCase())));
  }
}

async function inspectRnaFileHeader(fileInputEl, wrapEl, unitEl, valSelectEl, lenWrapEl, lenSelectEl) {
  const f = fileInputEl?.files?.[0];
  if (!f) {
    if (wrapEl) wrapEl.hidden = true;
    return;
  }
  if (f.name.toLowerCase().endsWith(".gz")) {
    if (wrapEl) wrapEl.hidden = false;
    return;
  }
  const headText = await f.slice(0, 4096).text();
  populateRnaColumnControls(headText, wrapEl, unitEl, valSelectEl, lenWrapEl, lenSelectEl);
}

function svgEl(tag, attrs = {}, text = "") {
  const node = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v !== undefined && v !== null) node.setAttribute(k, String(v));
  }
  if (text) node.textContent = text;
  return node;
}

const CONTINUOUS_MODES = new Set([
  "continuous_langmuir",
  "loading_competition_only",
  "target_depletion_only",
  "no_competition",
]);

function syncModelControlVisibility() {
  const modeVal = els.matchingMode?.value || "stable_da";
  const isCont = CONTINUOUS_MODES.has(modeVal);
  if (els.siteOverlapWrap) els.siteOverlapWrap.hidden = !isCont;
  if (els.continuousSurvivalFormulaWrap) els.continuousSurvivalFormulaWrap.hidden = !isCont;
  if (els.postBindingEfficacyModeWrap) els.postBindingEfficacyModeWrap.hidden = !isCont;
  if (els.closeSiteInteractionWrap) els.closeSiteInteractionWrap.hidden = !isCont;
  if (els.cdsDecoyDemandWrap) els.cdsDecoyDemandWrap.hidden = !isCont;
  if (els.nonconservedSpongeWrap) els.nonconservedSpongeWrap.hidden = !isCont;
  if (els.amplitudeCalibrationWrap) els.amplitudeCalibrationWrap.hidden = !isCont;
  if (els.stoichiometryModeWrap) els.stoichiometryModeWrap.hidden = !isCont;
  if (els.localAccessibilityModeWrap) els.localAccessibilityModeWrap.hidden = !isCont;
  if (els.continuousModelNote) els.continuousModelNote.hidden = !isCont;
  if (els.rankCouplingBetaWrap) els.rankCouplingBetaWrap.hidden = isCont;
  if (els.repressionModeWrap) els.repressionModeWrap.hidden = isCont;
  if (els.ago2PoolModeWrap) els.ago2PoolModeWrap.hidden = isCont;
}

function detectCurrentPresetId() {
  const modeVal = els.matchingMode?.value || "stable_da";
  const mirMol = Number(els.maxMirna?.value || 12000);
  const mrnaMol = Number(els.maxMrna?.value || 250000);
  const stoichRaw = els.stoichiometryRatio?.value?.trim() || "";
  const activeFrac = Number(els.activeMirnaFraction?.value || 0.5);
  const loadMode = els.ago2LoadingMode?.value || "calibrated";
  const poolMode = els.ago2PoolMode?.value || "proportional";
  const repStr = Number(els.repressionStrength?.value || 0.8);
  const apoRatio = Number(els.apoAgo2TurnoverRatio?.value || 1.0);
  const stdCounts = mirMol === 12000 && mrnaMol === 250000 && (!stoichRaw || Math.abs(Number(stoichRaw) - 0.048) < 1e-6);
  const stdPool = Math.abs(activeFrac - 0.5) < 1e-6 && Math.abs(apoRatio - 1.0) < 1e-6 && loadMode === "calibrated" && poolMode === "proportional" && Math.abs(repStr - 0.8) < 1e-6;
  const cdsFrac = Number(els.cdsDecoyDemandFraction?.value || 0);
  const spongeFrac = Number(els.nonconservedSeedSpongeFraction?.value || 0);
  const ampCalMode = els.amplitudeCalibrationMode?.value || "raw_biophysical";
  const stoichMode = els.stoichiometryMode?.value || "fixed_canonical";
  const locAccMode = els.localAccessibilityMode?.value || "off";
  const isStdOverlap =
    (els.siteOverlapMode?.value || "competitive") === "competitive" &&
    (els.continuousSurvivalFormula?.value || "additive_log_efficacy") === "additive_log_efficacy" &&
    (els.postBindingEfficacyMode?.value || "context_scaled") === "context_scaled" &&
    (els.closeSiteInteractionMode?.value || "none") === "none" &&
    Math.abs(cdsFrac) < 1e-6 &&
    Math.abs(spongeFrac) < 1e-6 &&
    ampCalMode === "raw_biophysical" &&
    stoichMode === "fixed_canonical" &&
    locAccMode === "off";
  const effPostBindVal = els.postBindingEfficacyMode?.value || "context_scaled";
  const isCanonicalSidecarCore =
    (els.siteOverlapMode?.value || "competitive") === "competitive" &&
    (els.continuousSurvivalFormula?.value || "additive_log_efficacy") === "coupled_steady_state_kinetic" &&
    (effPostBindVal === "pure_context_orthogonal" ||
      effPostBindVal === "pure_context_orthogonal_v1_25_3" ||
      effPostBindVal === "pure_context_orthogonal_v1_25_2" ||
      effPostBindVal === "pure_context_orthogonal_v1_25_1" ||
      effPostBindVal === "pure_context_orthogonal_v1_25_0" ||
      effPostBindVal === "pure_context_orthogonal_v1_24") &&
    (els.closeSiteInteractionMode?.value || "none") === "boltzmann_cooperative_13nt" &&
    Math.abs(apoRatio - 2.5) < 1e-6 &&
    Math.abs(cdsFrac - 0.30) < 1e-6 &&
    Math.abs(spongeFrac - 0.25) < 1e-6 &&
    (ampCalMode === "rate_space_kinetic_calibrated" || ampCalMode === "nested_cv_calibrated") &&
    locAccMode === "off";
  const isCanonicalBase =
    modeVal === "continuous_langmuir" &&
    stdCounts &&
    Math.abs(activeFrac - 0.85) < 1e-6 &&
    (loadMode === "calibrated" || (els.inputType?.value === "aqseq" && loadMode === "5nt_linear")) &&
    isCanonicalSidecarCore;
  if (isCanonicalBase && stoichMode === "lineage_and_ago_mrna_calibrated") {
    if (effPostBindVal === "pure_context_orthogonal_v1_25_3") {
      return "paper_benchmark_v1_25_3_lineage_stoich";
    }
    if (effPostBindVal === "pure_context_orthogonal_v1_25_2") {
      return "paper_benchmark_v1_25_2_lineage_stoich";
    }
    if (effPostBindVal === "pure_context_orthogonal_v1_25_1") {
      return "paper_benchmark_v1_25_1_lineage_stoich";
    }
    if (effPostBindVal === "pure_context_orthogonal_v1_25_0") {
      return "paper_benchmark_v1_25_0_lineage_stoich";
    }
    if (effPostBindVal === "pure_context_orthogonal_v1_24") {
      return "paper_benchmark_v1_24_1_lineage_stoich";
    }
    if (
      state.selectedPresetId === "paper_benchmark_v1_25_6_lineage_stoich" ||
      state.selectedPresetId === "paper_benchmark_v1_25_5_lineage_stoich" ||
      state.selectedPresetId === "paper_benchmark_v1_25_3_lineage_stoich" ||
      state.selectedPresetId === "paper_benchmark_v1_25_2_lineage_stoich" ||
      state.selectedPresetId === "paper_benchmark_v1_25_1_lineage_stoich" ||
      state.selectedPresetId === "paper_benchmark_v1_25_0_lineage_stoich" ||
      state.selectedPresetId === "paper_benchmark_v1_24_1_lineage_stoich"
    ) {
      return state.selectedPresetId;
    }
    return "paper_benchmark_v1_25_6_lineage_stoich";
  }
  if (isCanonicalBase && stoichMode === "fixed_canonical") {
    if (effPostBindVal === "pure_context_orthogonal_v1_25_3") {
      return "paper_benchmark_v1_25_3";
    }
    if (effPostBindVal === "pure_context_orthogonal_v1_25_2") {
      return "paper_benchmark_v1_25_2";
    }
    if (effPostBindVal === "pure_context_orthogonal_v1_25_1") {
      return "paper_benchmark_v1_25_1";
    }
    if (effPostBindVal === "pure_context_orthogonal_v1_25_0") {
      return "paper_benchmark_v1_25_0";
    }
    if (effPostBindVal === "pure_context_orthogonal_v1_24") {
      return state.selectedPresetId === "paper_benchmark_v1_24_0" ||
        state.selectedPresetId === "paper_benchmark_v1_23_5" ||
        state.selectedPresetId === "paper_benchmark_v1_23_4"
        ? state.selectedPresetId
        : "paper_benchmark_v1_24_1";
    }
    if (
      state.selectedPresetId === "paper_benchmark_v1_25_6" ||
      state.selectedPresetId === "paper_benchmark_v1_25_5" ||
      state.selectedPresetId === "paper_benchmark_v1_25_3" ||
      state.selectedPresetId === "paper_benchmark_v1_25_2" ||
      state.selectedPresetId === "paper_benchmark_v1_25_1" ||
      state.selectedPresetId === "paper_benchmark_v1_25_0" ||
      state.selectedPresetId === "paper_benchmark_v1_24_1" ||
      state.selectedPresetId === "paper_benchmark_v1_24_0" ||
      state.selectedPresetId === "paper_benchmark_v1_23_5" ||
      state.selectedPresetId === "paper_benchmark_v1_23_4"
    ) {
      return state.selectedPresetId;
    }
    return "paper_benchmark_v1_25_6";
  }
  const isV123 =
    (els.siteOverlapMode?.value || "competitive") === "competitive" &&
    (els.continuousSurvivalFormula?.value || "additive_log_efficacy") === "coupled_steady_state_kinetic" &&
    (els.postBindingEfficacyMode?.value || "context_scaled") === "context_scaled" &&
    (els.closeSiteInteractionMode?.value || "none") === "boltzmann_cooperative_13nt" &&
    Math.abs(apoRatio - 2.5) < 1e-6 &&
    Math.abs(cdsFrac - 0.30) < 1e-6 &&
    Math.abs(spongeFrac) < 1e-6 &&
    ampCalMode === "nested_cv_calibrated";
  if (modeVal === "continuous_langmuir" && stdCounts && Math.abs(activeFrac - 0.85) < 1e-6 && loadMode === "calibrated" && isV123) {
    return "paper_benchmark_v1_23";
  }
  if (modeVal === "continuous_langmuir" && stdCounts && stdPool && isStdOverlap) {
    return "paper_benchmark_v1_22_2";
  }
  if (modeVal === "loading_competition_only" && stdCounts && stdPool && isStdOverlap) {
    return "upregulation_top20_loading_only";
  }
  if (modeVal === "target_depletion_only" && stdCounts && stdPool && isStdOverlap) {
    return "direct_repression_depletion_only";
  }
  if (
    modeVal === "stable_da" &&
    stdCounts &&
    stdPool &&
    (els.repressionMode?.value || "cooperative") === "cooperative" &&
    Math.abs(Number(els.rankCouplingBeta?.value || 1.5) - 1.5) < 1e-6
  ) {
    return "discrete_stable_da";
  }
  return "custom";
}

const PRESET_TASK_NOTES = {
  discrete_stable_da:
    "離散1:1安定マッチング設定：単一分子単位の対応関係・境界較正係数 R・占有上限を明示追跡する基本設定です。",
  paper_benchmark_v1_25_6:
    "v1.25.6 研究用標準：7-nt AGO2立体排除＋8–35 nt TNRC6協同転送行列・摂動RNA-seqラベル0個のTandem-APA閉ループ×部位境界距離減衰S3・速度空間合成天井×TNRC6飽和校正を統合した推奨標準プリセットです。",
  paper_benchmark_v1_25_6_lineage_stoich:
    "v1.25.6 細胞系譜×AGO1-4/mRNA較正 (L9)：HeLa/HEK293T等の実測分子比事前値と試料RNA-seq内AGO1-4/TNRC6A発現量から経験ベイズ収縮で実効量比 ρ を自動較正します。",
  paper_benchmark_v1_25_5:
    "v1.25.5の標準設定を現行版で計算します。旧版の実行結果を再現するには当時のコードが必要です。",
  paper_benchmark_v1_25_5_lineage_stoich:
    "v1.25.5の細胞系譜別の実効量比設定を現行版で計算します。",
  paper_benchmark_v1_25_3:
    "v1.25.3 研究用標準：7-nt AGO2立体排除＋8–35 nt TNRC6協同転送行列・全長L_UTR残差0%の純粋部位境界距離×タンデムAPA減衰S3・速度空間合成天井×TNRC6飽和校正・ゼロ自由パラメータ80S/Turner-McCaskill L8を統合した推奨標準プリセットです。",
  paper_benchmark_v1_25_3_lineage_stoich:
    "v1.25.3 細胞系譜×AGO1-4/mRNA較正 (L9)：HeLa/HEK293T等の実測分子比事前値と試料RNA-seq内AGO1-4/TNRC6A発現量から経験ベイズ収縮で実効量比 ρ を自動較正します。",
  paper_benchmark_v1_25_2:
    "v1.25.2 過去再現固定プリセット：7-nt AGO2立体排除＋幾何平均部位境界距離S3・線形ネストCV天井校正の互換比較設定です。",
  paper_benchmark_v1_25_2_lineage_stoich:
    "v1.25.2 L9互換プリセット：v1.25.2 幾何平均部位境界距離S3上で細胞系譜×AGO1-4/mRNA化学量論を較正する比較設定です。",
  paper_benchmark_v1_25_1:
    "v1.25.1 過去再現固定プリセット：7-nt AGO2立体排除＋教師なしKD直交×全長3′UTR距離減衰S3・3量脱抑制契約の互換比較設定です。",
  paper_benchmark_v1_25_1_lineage_stoich:
    "v1.25.1 L9互換プリセット：v1.25.1 全長L_UTR距離減衰S3上で細胞系譜×AGO1-4/mRNA化学量論を較正する比較設定です。",
  paper_benchmark_v1_25_0:
    "v1.25.0 過去再現固定プリセット：7-nt AGO2立体排除＋教師なし2変数平坦直交S3 (ln KD + ln L_UTR_true)・3量脱抑制契約の互換比較設定です。",
  paper_benchmark_v1_25_0_lineage_stoich:
    "v1.25.0 L9互換プリセット：v1.25.0 2変数平坦直交S3上で細胞系譜×AGO1-4/mRNA化学量論を較正する比較設定です。",
  paper_benchmark_v1_24_1:
    "v1.24.1 互換標準プリセット：非重複S1+CDS緩衝統合＋LOO再較正＋2層脱抑制指標を統合した比較設定です。",
  paper_benchmark_v1_24_1_lineage_stoich:
    "v1.24.1 L9互換プリセット：組織系譜×内因性AGO/TNRC6量から化学量論を較正する比較設定です。",
  paper_benchmark_v1_24_0:
    "v1.24.0 研究用標準：2段階占有/効率分離監査＋創発的CVaR治療窓S(c)＋生存率空間APA ΔCt*証人＋2^3 Shapley細胞状態比較を統合した標準プリセットです。",
  paper_benchmark_v1_23_5:
    "v1.23.5 標準統合競合場：正規化S1シードスポンジ＋部位型内KD直交S3効率＋出典階層S4半減期＋S5符号付TFレギュロン＋時間連続緩和を統合した標準プリセットです。",
  paper_benchmark_v1_23_4:
    "v1.23.4 互換統合プリセット：S1/S3/S4/S5サイドカー統合設定です。",
  paper_benchmark_v1_23:
    "v1.23.3 統合生物物理モデル：13-nt AGO2立体排他＋8–35 nt TNRC6協同1D転送行列・連成定常mRNA動力学・低親和性リボソーム掃引CDSシンク・生理的Apo-AGO2分解(τ=2.5)・85%装填事前値を統合した推奨機構解析モードです。",
  paper_benchmark_v1_22_2:
    "論文再現アーカイブ（v1.22.6 基準設定）：外部4比較で上位20候補中、実測1.5倍以上上昇は平均2.25件、低下は11.50件。",
  paper_benchmark_v1_22:
    "完全機構モデル基準設定 v1.22.0（旧暫定版）：装填競合・標的減衰・TF/UTR同時外包絡・多ファミリーFWLデコンボリューションを統合した比較基準です。",
  paper_benchmark_v2_0:
    "完全機構モデル基準設定（互換エイリアス → v1.22.6）：装填競合・標的減衰を同時計算する機構分解対照基準です。",
  paper_benchmark_v1_20:
    "完全機構モデル基準設定：パラログ隔離3′補償部位解決・AGO2装填競合・標的結合減衰・連続TF外包絡・多ファミリー同時デコンボリューション・対応ドナーLODO逆推定nM検証を評価する機構対照基準です（課題別の最良順位精度には下の課題別プリセットを選択してください）。",
  paper_benchmark_v1_19:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・連続TF外包絡・座標別ガイド+ファミリーハイブリッド解決・局所LODO逆推定nM検証を評価する機構対照基準です（課題別の最良順位精度には下の課題別プリセットを選択してください）。",
  paper_benchmark_v1_18:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・一次MRE/TF総効果分離・6要素部位同一性・逆推定nM検証を評価する機構対照基準です（課題別の最良順位精度には下の課題別プリセットを選択してください）。",
  paper_benchmark_v1_17:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・容量遵守孤立反実仮想帰属・UTR×親和性同時許容範囲を評価する機構対照基準です（課題別の最良順位精度には下の課題別プリセットを選択してください）。",
  paper_benchmark_v1_16:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・容量遵守孤立反実仮想帰属を同時計算する比較基準です（課題別の最良精度には下の課題別プリセットも併用してください）。",
  paper_benchmark_v1_15:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・容量遵守孤立反実仮想帰属を同時計算する比較基準です（課題別の最良精度には下の課題別プリセットも併用してください）。",
  paper_benchmark_v1_14:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・容量遵守孤立反実仮想帰属を同時計算する比較基準です（課題別の最良精度には下の課題別プリセットも併用してください）。",
  paper_benchmark_v1_13:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・容量遵守孤立反実仮想帰属を同時計算する比較基準です（課題別の最良精度には下の課題別プリセットも併用してください）。",
  paper_benchmark_v1_12:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・容量遵守孤立反実仮想帰属を同時計算する比較基準です（課題別の最良精度には下の課題別プリセットも併用してください）。",
  paper_benchmark_v1_11:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・容量遵守孤立反実仮想帰属を同時計算する比較基準です（課題別の最良精度には下の課題別プリセットも併用してください）。",
  paper_benchmark_v1_10:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・装填前反実仮想帰属を同時計算する比較基準です（課題別の最良精度には下の課題別プリセットも併用してください）。",
  paper_benchmark_v1_9:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・反実仮想チャネル帰属を同時計算する比較基準です。",
  paper_benchmark_v1_8:
    "完全機構モデル基準設定：AGO2装填競合・標的結合減衰・反実仮想チャネル帰属を同時計算する比較基準です。",
  paper_benchmark_v1_7:
    "完全機構モデル基準設定：AGO2装填競合と標的結合減衰を同時計算する比較基準です。",
  upregulation_top20_loading_only:
    "急性導入後、上位20候補のうち実測で1.5倍以上上昇した平均は3.75件（較正線形基準2.50件）。外部2研究・4比較、研究内で対照を共有。",
  direct_repression_depletion_only:
    "課題別推奨（直接抑制順位付け）：標的結合減衰のみ（装填競合OFF）は導入miRNAによる直接抑制順位付けに適します。",
  custom:
    "カスタム設定：急性上昇Top20抽出には「装填競合のみ」、直接抑制順位付けには「標的結合減衰のみ」、統合機構評価には「Continuous Langmuir」または「Stable DA」が適します。",
};

function applyPresetProfile(presetId) {
  state.selectedPresetId = presetId || null;
  const isLineageStoichPreset =
    presetId === "paper_benchmark_v1_25_6_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_5_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_3_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_2_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_1_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_0_lineage_stoich" ||
    presetId === "paper_benchmark_v1_24_1_lineage_stoich";
  if (
    presetId === "paper_benchmark_v1_25_6" ||
    presetId === "paper_benchmark_v1_25_5" ||
    presetId === "paper_benchmark_v1_25_6_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_5_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_3" ||
    presetId === "paper_benchmark_v1_25_3_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_2" ||
    presetId === "paper_benchmark_v1_25_2_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_1" ||
    presetId === "paper_benchmark_v1_25_1_lineage_stoich" ||
    presetId === "paper_benchmark_v1_25_0" ||
    presetId === "paper_benchmark_v1_25_0_lineage_stoich" ||
    presetId === "paper_benchmark_v1_24_1" ||
    presetId === "paper_benchmark_v1_24_1_lineage_stoich" ||
    presetId === "paper_benchmark_v1_24_0" ||
    presetId === "paper_benchmark_v1_23_5" ||
    presetId === "paper_benchmark_v1_23_4"
  ) {
    if (els.matchingMode) els.matchingMode.value = "continuous_langmuir";
    if (els.siteOverlapMode) els.siteOverlapMode.value = "competitive";
    if (els.continuousSurvivalFormula) els.continuousSurvivalFormula.value = "coupled_steady_state_kinetic";
    if (els.postBindingEfficacyMode) {
      if (presetId === "paper_benchmark_v1_25_3" || presetId === "paper_benchmark_v1_25_3_lineage_stoich") {
        els.postBindingEfficacyMode.value = "pure_context_orthogonal_v1_25_3";
      } else if (presetId === "paper_benchmark_v1_25_2" || presetId === "paper_benchmark_v1_25_2_lineage_stoich") {
        els.postBindingEfficacyMode.value = "pure_context_orthogonal_v1_25_2";
      } else if (presetId === "paper_benchmark_v1_25_1" || presetId === "paper_benchmark_v1_25_1_lineage_stoich") {
        els.postBindingEfficacyMode.value = "pure_context_orthogonal_v1_25_1";
      } else if (presetId === "paper_benchmark_v1_25_0" || presetId === "paper_benchmark_v1_25_0_lineage_stoich") {
        els.postBindingEfficacyMode.value = "pure_context_orthogonal_v1_25_0";
      } else if (
        presetId === "paper_benchmark_v1_24_1" ||
        presetId === "paper_benchmark_v1_24_1_lineage_stoich" ||
        presetId === "paper_benchmark_v1_24_0" ||
        presetId === "paper_benchmark_v1_23_5" ||
        presetId === "paper_benchmark_v1_23_4"
      ) {
        els.postBindingEfficacyMode.value = "pure_context_orthogonal_v1_24";
      } else {
        els.postBindingEfficacyMode.value = "pure_context_orthogonal";
      }
    }
    if (els.closeSiteInteractionMode) els.closeSiteInteractionMode.value = "boltzmann_cooperative_13nt";
    if (els.activeMirnaFraction) els.activeMirnaFraction.value = "0.85";
    if (els.apoAgo2TurnoverRatio) els.apoAgo2TurnoverRatio.value = "2.5";
    if (els.cdsDecoyDemandFraction) els.cdsDecoyDemandFraction.value = "0.30";
    if (els.nonconservedSeedSpongeFraction) els.nonconservedSeedSpongeFraction.value = "0.25";
    if (els.amplitudeCalibrationMode) {
      els.amplitudeCalibrationMode.value =
        presetId === "paper_benchmark_v1_25_6" ||
        presetId === "paper_benchmark_v1_25_5" ||
        presetId === "paper_benchmark_v1_25_6_lineage_stoich" ||
        presetId === "paper_benchmark_v1_25_5_lineage_stoich" ||
        presetId === "paper_benchmark_v1_25_3" ||
        presetId === "paper_benchmark_v1_25_3_lineage_stoich"
          ? "rate_space_kinetic_calibrated"
          : "nested_cv_calibrated";
    }
    if (els.stoichiometryMode) {
      els.stoichiometryMode.value = isLineageStoichPreset ? "lineage_and_ago_mrna_calibrated" : "fixed_canonical";
    }
    if (els.localAccessibilityMode) els.localAccessibilityMode.value = "off";
    if (els.ago2LoadingMode) {
      els.ago2LoadingMode.value = els.inputType?.value === "aqseq" ? "5nt_linear" : "calibrated";
    }
    if (els.ago2PoolMode) els.ago2PoolMode.value = "proportional";
    if (els.repressionStrength) els.repressionStrength.value = "0.8";
    if (els.maxMirna) els.maxMirna.value = "12000";
    if (els.maxMrna) els.maxMrna.value = "250000";
    if (els.stoichiometryRatio) els.stoichiometryRatio.value = "";
  } else if (presetId === "paper_benchmark_v1_23") {
    if (els.stoichiometryMode) els.stoichiometryMode.value = "fixed_canonical";
    if (els.localAccessibilityMode) els.localAccessibilityMode.value = "off";
    if (els.matchingMode) els.matchingMode.value = "continuous_langmuir";
    if (els.siteOverlapMode) els.siteOverlapMode.value = "competitive";
    if (els.continuousSurvivalFormula) els.continuousSurvivalFormula.value = "coupled_steady_state_kinetic";
    if (els.postBindingEfficacyMode) els.postBindingEfficacyMode.value = "context_scaled";
    if (els.closeSiteInteractionMode) els.closeSiteInteractionMode.value = "boltzmann_cooperative_13nt";
    if (els.activeMirnaFraction) els.activeMirnaFraction.value = "0.85";
    if (els.apoAgo2TurnoverRatio) els.apoAgo2TurnoverRatio.value = "2.5";
    if (els.cdsDecoyDemandFraction) els.cdsDecoyDemandFraction.value = "0.30";
    if (els.nonconservedSeedSpongeFraction) els.nonconservedSeedSpongeFraction.value = "0";
    if (els.amplitudeCalibrationMode) els.amplitudeCalibrationMode.value = "nested_cv_calibrated";
    if (els.ago2LoadingMode) els.ago2LoadingMode.value = "calibrated";
    if (els.ago2PoolMode) els.ago2PoolMode.value = "proportional";
    if (els.repressionStrength) els.repressionStrength.value = "0.8";
    if (els.maxMirna) els.maxMirna.value = "12000";
    if (els.maxMrna) els.maxMrna.value = "250000";
    if (els.stoichiometryRatio) els.stoichiometryRatio.value = "";
  } else if (
    presetId === "paper_benchmark_v1_22_2" ||
    presetId === "paper_benchmark_v1_22" ||
    presetId === "paper_benchmark_v2_0" ||
    presetId === "paper_benchmark_v1_20" ||
    presetId === "paper_benchmark_v1_19" ||
    presetId === "paper_benchmark_v1_18" ||
    presetId === "paper_benchmark_v1_17" ||
    presetId === "paper_benchmark_v1_16" ||
    presetId === "paper_benchmark_v1_15" ||
    presetId === "paper_benchmark_v1_14" ||
    presetId === "paper_benchmark_v1_13" ||
    presetId === "paper_benchmark_v1_12" ||
    presetId === "paper_benchmark_v1_11" ||
    presetId === "paper_benchmark_v1_10" ||
    presetId === "paper_benchmark_v1_9" ||
    presetId === "paper_benchmark_v1_8" ||
    presetId === "paper_benchmark_v1_7" ||
    presetId === "paper_benchmark_v1_6" ||
    presetId === "paper_benchmark_v1_5" ||
    presetId === "paper_benchmark_v1_4"
  ) {
    if (els.matchingMode) els.matchingMode.value = "continuous_langmuir";
    if (els.siteOverlapMode) els.siteOverlapMode.value = "competitive";
    if (els.continuousSurvivalFormula) els.continuousSurvivalFormula.value = "additive_log_efficacy";
    if (els.postBindingEfficacyMode) els.postBindingEfficacyMode.value = "context_scaled";
    if (els.closeSiteInteractionMode) els.closeSiteInteractionMode.value = "none";
    if (els.activeMirnaFraction) els.activeMirnaFraction.value = "0.5";
    if (els.apoAgo2TurnoverRatio) els.apoAgo2TurnoverRatio.value = "1.0";
    if (els.cdsDecoyDemandFraction) els.cdsDecoyDemandFraction.value = "0";
    if (els.nonconservedSeedSpongeFraction) els.nonconservedSeedSpongeFraction.value = "0";
    if (els.amplitudeCalibrationMode) els.amplitudeCalibrationMode.value = "raw_biophysical";
    if (els.ago2LoadingMode) els.ago2LoadingMode.value = "calibrated";
    if (els.ago2PoolMode) els.ago2PoolMode.value = "proportional";
    if (els.repressionStrength) els.repressionStrength.value = "0.8";
    if (els.maxMirna) els.maxMirna.value = "12000";
    if (els.maxMrna) els.maxMrna.value = "250000";
    if (els.stoichiometryRatio) els.stoichiometryRatio.value = "";
  } else if (presetId === "upregulation_top20_loading_only") {
    if (els.stoichiometryMode) els.stoichiometryMode.value = "fixed_canonical";
    if (els.localAccessibilityMode) els.localAccessibilityMode.value = "off";
    if (els.matchingMode) els.matchingMode.value = "loading_competition_only";
    if (els.siteOverlapMode) els.siteOverlapMode.value = "competitive";
    if (els.continuousSurvivalFormula) els.continuousSurvivalFormula.value = "additive_log_efficacy";
    if (els.postBindingEfficacyMode) els.postBindingEfficacyMode.value = "context_scaled";
    if (els.closeSiteInteractionMode) els.closeSiteInteractionMode.value = "none";
    if (els.activeMirnaFraction) els.activeMirnaFraction.value = "0.5";
    if (els.apoAgo2TurnoverRatio) els.apoAgo2TurnoverRatio.value = "1.0";
    if (els.cdsDecoyDemandFraction) els.cdsDecoyDemandFraction.value = "0";
    if (els.nonconservedSeedSpongeFraction) els.nonconservedSeedSpongeFraction.value = "0";
    if (els.amplitudeCalibrationMode) els.amplitudeCalibrationMode.value = "raw_biophysical";
    if (els.ago2LoadingMode) els.ago2LoadingMode.value = "calibrated";
    if (els.ago2PoolMode) els.ago2PoolMode.value = "proportional";
    if (els.repressionStrength) els.repressionStrength.value = "0.8";
    if (els.maxMirna) els.maxMirna.value = "12000";
    if (els.maxMrna) els.maxMrna.value = "250000";
    if (els.stoichiometryRatio) els.stoichiometryRatio.value = "";
  } else if (presetId === "direct_repression_depletion_only") {
    if (els.stoichiometryMode) els.stoichiometryMode.value = "fixed_canonical";
    if (els.localAccessibilityMode) els.localAccessibilityMode.value = "off";
    if (els.matchingMode) els.matchingMode.value = "target_depletion_only";
    if (els.siteOverlapMode) els.siteOverlapMode.value = "competitive";
    if (els.continuousSurvivalFormula) els.continuousSurvivalFormula.value = "additive_log_efficacy";
    if (els.postBindingEfficacyMode) els.postBindingEfficacyMode.value = "context_scaled";
    if (els.closeSiteInteractionMode) els.closeSiteInteractionMode.value = "none";
    if (els.activeMirnaFraction) els.activeMirnaFraction.value = "0.5";
    if (els.apoAgo2TurnoverRatio) els.apoAgo2TurnoverRatio.value = "1.0";
    if (els.cdsDecoyDemandFraction) els.cdsDecoyDemandFraction.value = "0";
    if (els.nonconservedSeedSpongeFraction) els.nonconservedSeedSpongeFraction.value = "0";
    if (els.amplitudeCalibrationMode) els.amplitudeCalibrationMode.value = "raw_biophysical";
    if (els.ago2LoadingMode) els.ago2LoadingMode.value = "calibrated";
    if (els.ago2PoolMode) els.ago2PoolMode.value = "proportional";
    if (els.repressionStrength) els.repressionStrength.value = "0.8";
    if (els.maxMirna) els.maxMirna.value = "12000";
    if (els.maxMrna) els.maxMrna.value = "250000";
    if (els.stoichiometryRatio) els.stoichiometryRatio.value = "";
  } else if (presetId === "discrete_stable_da") {
    if (els.matchingMode) els.matchingMode.value = "stable_da";
    if (els.repressionMode) els.repressionMode.value = "cooperative";
    if (els.rankCouplingBeta) els.rankCouplingBeta.value = "1.5";
    if (els.activeMirnaFraction) els.activeMirnaFraction.value = "0.5";
    if (els.apoAgo2TurnoverRatio) els.apoAgo2TurnoverRatio.value = "1.0";
    if (els.cdsDecoyDemandFraction) els.cdsDecoyDemandFraction.value = "0";
    if (els.nonconservedSeedSpongeFraction) els.nonconservedSeedSpongeFraction.value = "0";
    if (els.amplitudeCalibrationMode) els.amplitudeCalibrationMode.value = "raw_biophysical";
    if (els.ago2LoadingMode) els.ago2LoadingMode.value = "calibrated";
    if (els.ago2PoolMode) els.ago2PoolMode.value = "proportional";
    if (els.repressionStrength) els.repressionStrength.value = "0.8";
    if (els.maxMirna) els.maxMirna.value = "12000";
    if (els.maxMrna) els.maxMrna.value = "250000";
    if (els.stoichiometryRatio) els.stoichiometryRatio.value = "";
  }
  updateCalculationSummary();
}

function updateCalculationSummary() {
  syncModelControlVisibility();
  const detectedPreset = detectCurrentPresetId();
  if (els.presetProfileSelect) {
    els.presetProfileSelect.value = detectedPreset;
  }
  if (els.presetTaskGuidanceNote) {
    els.presetTaskGuidanceNote.textContent = PRESET_TASK_NOTES[detectedPreset] || PRESET_TASK_NOTES.custom;
  }
  if (!els.calculationSummaryText) return;
  const modeVal = els.matchingMode?.value || "stable_da";
  const modeLabel = MATCHING_MODE_LABELS[modeVal] || modeVal;
  const isLangmuirFamily = CONTINUOUS_MODES.has(modeVal);
  const rawActiveFrac = Number(els.activeMirnaFraction?.value || 0.5);
  const reqActivePct = Math.round(rawActiveFrac * 100);
  const hasExplicitOcc = Boolean(els.observedCellularAgo2Occupancy?.value?.trim());
  const effActivePct = isLangmuirFamily && !hasExplicitOcc ? Math.min(85, reqActivePct) : reqActivePct;
  const activeNote = isLangmuirFamily && !hasExplicitOcc && reqActivePct > 85
    ? `稼働AGO2 実効${effActivePct}% (未実測85%事前上限)`
    : `稼働AGO2 ${effActivePct}%`;
  const repModeVal = els.repressionMode?.value || "cooperative";
  const repMaxPct = Math.round(Number(els.repressionStrength?.value || 0.8) * 100);
  const repLabel = isLangmuirFamily
    ? `生化学KD線形 (スケール${repMaxPct}%)`
    : `${repModeVal === "cooperative" ? "協同的Hill" : repModeVal === "variable" ? "可変" : "固定"} (最大${repMaxPct}% · β=${els.rankCouplingBeta?.value ?? 1.5})`;
  const mirMol = Number(els.maxMirna?.value || 12000).toLocaleString();
  const mrnaMol = Number(els.maxMrna?.value || 250000).toLocaleString();
  const stoichRaw = els.stoichiometryRatio?.value?.trim();
  const stoichNote = stoichRaw ? `量比ρ=${stoichRaw} (${mrnaMol}分子)` : `${mirMol} : ${mrnaMol}分子`;
  const overlapMap = {
    competitive: "区間排他競合",
    exact_coordinate_only: "完全一致座標のみ",
    independent: "独立占有",
  };
  const overlapNote = isLangmuirFamily
    ? ` · 結合区間:${overlapMap[els.siteOverlapMode?.value] || "区間排他競合"}`
    : "";
  els.calculationSummaryText.textContent =
    `計算モデル: ${modeLabel}${overlapNote} · ${activeNote} · ${repLabel} · ${stoichNote}`;
}

function setComplexityMode(mode) {
  state.complexity = mode === "expert" ? "expert" : "simple";
  document.body.dataset.complexity = state.complexity;
  const isSimple = state.complexity === "simple";
  if (els.simpleModeBtn) {
    els.simpleModeBtn.classList.toggle("active", isSimple);
    els.simpleModeBtn.setAttribute("aria-pressed", String(isSimple));
  }
  if (els.expertModeBtn) {
    els.expertModeBtn.classList.toggle("active", !isSimple);
    els.expertModeBtn.setAttribute("aria-pressed", String(!isSimple));
  }
  updateCalculationSummary();
}

function setWorkflowMode(mode) {
  state.workflow = ["forward", "reverse", "isomir"].includes(mode) ? mode : "forward";
  document.body.dataset.workflow = state.workflow;
  for (const btn of document.querySelectorAll("[data-workflow-target]")) {
    btn.classList.toggle("active", btn.dataset.workflowTarget === state.workflow);
  }
  for (const pane of document.querySelectorAll(".workflow-pane")) {
    pane.hidden = pane.dataset.pane !== state.workflow;
  }
  const copy = WORKFLOW_COPY[state.workflow] || WORKFLOW_COPY.forward;
  if (els.workflowLead) els.workflowLead.textContent = copy.lead;
  if (els.activeWorkflowHeading) els.activeWorkflowHeading.textContent = copy.heading;
  if (state.currentJobId && els.optionPanel && !els.optionPanel.hidden) {
    els.optionPanel.scrollIntoView({ behavior: "smooth", block: "nearest" });
  }
}

function parseCsvRowSimple(line, delim) {
  return line.split(delim).map((c) => c.replace(/^["']|["']$/g, "").trim());
}

function updateReplicateDesignLivePreview() {
  const previewEl = els.replicateDesignLiveSummary;
  if (!previewEl) return;
  const rawDesign = (els.replicateDesignText?.value || "").replace(/^\ufeff/, "").trim();
  previewEl.classList.remove("is-estimable", "is-unestimable");
  if (!rawDesign) {
    previewEl.textContent =
      "デザイン対応表を入力すると、実行前に独立ドナー数・処置試料数・測定件数・集団推論の可否を表示します。";
    return;
  }
  const lines = rawDesign.split(/\r?\n/).filter((l) => l.trim() && !l.trim().startsWith("#"));
  if (!lines.length) return;
  const delim = lines[0].includes("\t") ? "\t" : lines[0].includes(",") ? "," : ";";
  const rows = lines.map((l) => parseCsvRowSimple(l, delim)).filter((r) => r.some(Boolean));
  if (!rows.length) return;

  let matrixCols = null;
  const rawMat = (els.replicateMatrixText?.value || "").replace(/^\ufeff/, "").trim();
  if (rawMat) {
    const firstMat = rawMat.split(/\r?\n/).find((l) => l.trim() && !l.trim().startsWith("#")) || "";
    const matDelim = firstMat.includes("\t") ? "\t" : firstMat.includes(",") ? "," : ";";
    const mCols = parseCsvRowSimple(firstMat, matDelim).slice(1).filter(Boolean);
    if (mCols.length) matrixCols = new Set(mCols);
  }

  const grpCtrl = new Set(["control", "ctrl", "untreated", "wt", "vehicle", "mock", "baseline", "0", "a", "ref", "reference"]);
  const grpTrt = new Set(["treatment", "treated", "perturbation", "perturbed", "ko", "kd", "oe", "mimic", "inhibitor", "case", "1", "b"]);
  const hdrLow = rows[0].map((c) => c.toLowerCase());
  const isHeader = hdrLow.some((h) =>
    ["sample", "sample_id", "group", "condition", "donor", "subject", "biosample", "batch", "block", "clone"].includes(h),
  );
  let sampleIdx = 0;
  let groupIdx = 1;
  let donorIdx = null;
  let biosampleIdx = null;
  let batchIdx = null;
  let blockIdx = null;
  let cloneIdx = null;
  let dataStart = 0;
  if (isHeader) {
    dataStart = 1;
    hdrLow.forEach((h, idx) => {
      if (["sample", "sample_id", "sampleid", "column", "col", "replicate"].includes(h)) sampleIdx = idx;
      else if (["group", "condition", "arm", "treatment", "status", "class"].includes(h)) groupIdx = idx;
      else if (["donor", "donor_id", "subject", "subject_id", "individual", "patient", "animal", "mouse"].includes(h)) donorIdx = idx;
      else if (["biosample", "biosample_id", "biological_sample", "treated_unit", "well", "dish", "culture", "flask"].includes(h)) biosampleIdx = idx;
      else if (["batch", "batch_id", "run", "lane", "plate", "seq_batch", "tech_batch"].includes(h)) batchIdx = idx;
      else if (["block", "pair", "pair_id", "passage", "stratum"].includes(h)) blockIdx = idx;
      else if (["clone", "clone_id", "lineage", "cell_line", "unit_id", "biological_unit"].includes(h)) cloneIdx = idx;
    });
  } else {
    const nCol = rows[0].length;
    if (nCol >= 5) {
      donorIdx = 2;
      biosampleIdx = 3;
      batchIdx = 4;
    } else if (nCol === 4) {
      blockIdx = 2;
      cloneIdx = 3;
    } else if (nCol === 3) {
      blockIdx = 2;
    }
  }

  const validSamples = [];
  for (let i = dataStart; i < rows.length; i += 1) {
    const r = rows[i];
    if (r.length <= Math.max(sampleIdx, groupIdx)) continue;
    const sName = r[sampleIdx];
    const gRaw = (r[groupIdx] || "").toLowerCase();
    const grp = grpCtrl.has(gRaw) ? "control" : grpTrt.has(gRaw) ? "treatment" : null;
    if (!sName || !grp) continue;
    if (matrixCols && !matrixCols.has(sName)) continue;
    const rawDonor = donorIdx !== null && r[donorIdx] ? r[donorIdx] : "";
    const rawBio = biosampleIdx !== null && r[biosampleIdx] ? r[biosampleIdx] : "";
    const rawBatch = batchIdx !== null && r[batchIdx] ? r[batchIdx] : "";
    const rawBlock = blockIdx !== null && r[blockIdx] ? r[blockIdx] : "";
    const rawClone = cloneIdx !== null && r[cloneIdx] ? r[cloneIdx] : "";

    const donor = rawDonor || rawClone || rawBlock || `${grp}::${rawBio || sName}`;
    let biosample = rawBio;
    if (!biosample) {
      biosample = (rawBatch && (rawDonor || rawClone || rawBlock)) ? `${donor}::${grp}` : `${donor}::${grp}::${sName}`;
    }
    const batch = rawBatch || (rawDonor && rawBlock && rawBlock !== rawDonor ? rawBlock : "");
    validSamples.push({ sName, grp, donor, biosampleKey: `${donor}||${grp}||${biosample}`, batch });
  }

  if (!validSamples.length) {
    previewEl.textContent =
      "実行前デザイン診断: 有効な control / treatment 行が検出されていません（列名または試料名の一致を確認してください）。";
    return;
  }

  const nMeas = validSamples.length;
  const bioSet = new Set(validSamples.map((x) => x.biosampleKey));
  const donorGroups = new Map();
  const ctrlBios = new Set();
  const trtBios = new Set();
  const batches = new Set();
  for (const x of validSamples) {
    if (!donorGroups.has(x.donor)) donorGroups.set(x.donor, new Set());
    donorGroups.get(x.donor).add(x.grp);
    if (x.grp === "control") ctrlBios.add(x.biosampleKey);
    else trtBios.add(x.biosampleKey);
    if (x.batch) batches.add(x.batch);
  }
  const nBio = bioSet.size;
  const nDonors = donorGroups.size;
  const pairedDonors = [...donorGroups.values()].filter((gs) => gs.has("control") && gs.has("treatment")).length;
  const ctrlOnlyDonors = [...donorGroups.values()].filter((gs) => gs.has("control") && !gs.has("treatment")).length;
  const trtOnlyDonors = [...donorGroups.values()].filter((gs) => gs.has("treatment") && !gs.has("control")).length;

  let estimable = true;
  let reason = "";
  if (ctrlBios.size === 0 || trtBios.size === 0) {
    estimable = false;
    reason = "対照または処置試料が不足";
  } else if (nDonors < 2 || (pairedDonors === 1 && ctrlOnlyDonors === 0 && trtOnlyDonors === 0) || (pairedDonors === 0 && ctrlOnlyDonors <= 1 && trtOnlyDonors <= 1)) {
    estimable = false;
    reason = nDonors === 1 ? "単一ドナー内の技術/バッチ反復のみ（df=0・q=NA）" : "独立単位自由度 df=0（記述順位のみ・q=NA）";
  }

  const batchNote = nMeas > nBio ? `（再測定/バッチ${batches.size || "-"}件は${nBio}処置試料へ縮約）` : "";
  if (estimable) {
    previewEl.classList.add("is-estimable");
    previewEl.textContent =
      `実行前デザイン診断: ドナー/独立単位 ${nDonors}件、処置前後 ${nBio}試料、測定 ${nMeas}件${batchNote} — 集団推論可能`;
  } else {
    previewEl.classList.add("is-unestimable");
    previewEl.textContent =
      `実行前デザイン診断: ドナー${nDonors}人、処置前後${nBio}試料、測定${nMeas}件${batchNote} — 集団推論不可（${reason}）`;
  }
}

function setReverseInputMode(mode) {
  const valid = ["expression_table", "effect_table", "replicate_matrix"].includes(mode) ? mode : "expression_table";
  state.reverseInputMode = valid;
  if (els.reverseInputMode) els.reverseInputMode.value = valid;
  for (const btn of document.querySelectorAll("[data-reverse-mode]")) {
    btn.classList.toggle("active", btn.dataset.reverseMode === valid);
  }
  if (els.reverseFormatGuide) {
    els.reverseFormatGuide.innerHTML = REVERSE_MODE_GUIDES[valid] || REVERSE_MODE_GUIDES.expression_table;
  }
  if (els.reverseExpressionPane) els.reverseExpressionPane.hidden = valid !== "expression_table";
  if (els.reverseEffectPane) els.reverseEffectPane.hidden = valid !== "effect_table";
  if (els.reverseReplicatePane) els.reverseReplicatePane.hidden = valid !== "replicate_matrix";
  if (valid === "replicate_matrix") {
    updateReplicateDesignLivePreview();
  }
}

function syncModalityCards() {
  if (!els.modalityCardGrid || !els.optionEffect) return;
  const val = els.optionEffect.value;
  for (const card of els.modalityCardGrid.querySelectorAll(".modality-card")) {
    card.classList.toggle("active", card.dataset.effect === val);
  }
  updateLocusSelector();
}

function multiLocusBaseKey(canonical) {
  const s = (canonical || "").trim();
  const mLoc = s.match(/^(hsa-(?:miR|let)-\d+[a-z]*)-\d+-(5p|3p)(?:\.\d+)?$/i);
  if (mLoc) return mLoc[1];
  const noDot = s.includes(".") ? s.split(".")[0] : s;
  if (noDot.endsWith("-5p") || noDot.endsWith("-3p")) {
    return noDot.slice(0, -3);
  }
  return noDot;
}

function syncLocusShareControls() {
  const locusVisible = Boolean(els.optionLocusWrap && !els.optionLocusWrap.hidden);
  const isAllLoci = els.optionLocus?.value === "ALL_LOCI";
  const showShareMode = locusVisible && !isAllLoci;
  if (els.optionLocusShareModeWrap) {
    els.optionLocusShareModeWrap.hidden = !showShareMode;
  }
  if (els.optionLocusShareCustomWrap) {
    els.optionLocusShareCustomWrap.hidden = !(showShareMode && els.optionLocusShareMode?.value === "custom");
  }
}

function updateLocusSelector() {
  if (!els.optionLocusWrap || !els.optionLocus) return;
  const effectVal = els.optionEffect?.value || "";
  const selected = els.optionMirna?.value || "";
  if (effectVal !== "crispr_ko" || !selected) {
    els.optionLocusWrap.hidden = true;
    els.optionLocus.innerHTML = "";
    syncLocusShareControls();
    return;
  }
  const baseKey = multiLocusBaseKey(selected);
  const lociDefs = state.config?.multiLocusPrecursors?.[baseKey] || [];
  const encodingLoci = lociDefs.filter((d) => (d.arms || []).includes(selected));
  if (encodingLoci.length <= 1) {
    els.optionLocusWrap.hidden = true;
    els.optionLocus.innerHTML = "";
    syncLocusShareControls();
    return;
  }
  const prev = els.optionLocus.value;
  els.optionLocus.innerHTML = "";
  for (const loc of encodingLoci) {
    const opt = document.createElement("option");
    opt.value = loc.locusId;
    opt.textContent = `${loc.locusId}${loc.cytoband ? ` (${loc.cytoband})` : ""} — 単一座位欠失`;
    els.optionLocus.append(opt);
  }
  const allOpt = document.createElement("option");
  allOpt.value = "ALL_LOCI";
  allOpt.textContent = `全${encodingLoci.length}遺伝子座 一括欠失 (${encodingLoci.map((d) => d.locusId).join(" + ")})`;
  els.optionLocus.append(allOpt);
  if (prev && [...els.optionLocus.options].some((o) => o.value === prev)) {
    els.optionLocus.value = prev;
  }
  els.optionLocusWrap.hidden = false;
  syncLocusShareControls();
}

function setupDropzone(zoneEl, inputEl, badgeEl, emptyText, onChangeCallback) {
  if (!zoneEl || !inputEl) return;
  const refreshBadge = () => {
    const f = inputEl.files?.[0];
    if (!badgeEl) return;
    if (f) {
      const kb = Math.max(1, Math.round(f.size / 1024));
      badgeEl.textContent = `✓ 選択済: ${f.name} (${kb.toLocaleString()} KB)`;
      badgeEl.classList.add("loaded");
    } else {
      badgeEl.textContent = emptyText;
      badgeEl.classList.remove("loaded");
    }
  };
  zoneEl.addEventListener("dragover", (e) => {
    e.preventDefault();
    zoneEl.classList.add("drag-over");
  });
  zoneEl.addEventListener("dragleave", () => {
    zoneEl.classList.remove("drag-over");
  });
  zoneEl.addEventListener("drop", (e) => {
    e.preventDefault();
    zoneEl.classList.remove("drag-over");
    if (e.dataTransfer?.files?.length) {
      inputEl.files = e.dataTransfer.files;
      refreshBadge();
      if (onChangeCallback) onChangeCallback();
    }
  });
  inputEl.addEventListener("change", () => {
    refreshBadge();
    if (onChangeCallback) onChangeCallback();
  });
}

function wireTextFileToTextarea(fileInputEl, textareaEl) {
  if (!fileInputEl || !textareaEl) return;
  fileInputEl.addEventListener("change", async () => {
    const f = fileInputEl.files?.[0];
    const badgeEl = fileInputEl.closest(".dropzone-card")?.querySelector(".file-status-badge");
    if (!f) {
      if (badgeEl) {
        badgeEl.textContent = "未選択（下のテキスト貼り付けも利用可能）";
        badgeEl.classList.remove("loaded");
      }
      return;
    }
    if (badgeEl) {
      const kb = Math.max(1, Math.round(f.size / 1024));
      badgeEl.textContent = `✓ 選択済: ${f.name} (${kb.toLocaleString()} KB)`;
      badgeEl.classList.add("loaded");
    }
    textareaEl.value = await f.text();
  });
}

function analysisButton() {
  return els.form.querySelector("button[type='submit']");
}

function optionButtons() {
  return [
    els.mirnaOptionForm?.querySelector("button[type='submit']"),
    els.doseResponseButton,
    els.stoichiometryButton,
    els.reverseMirageForm?.querySelector("button[type='submit']"),
    els.isomirOptionForm?.querySelector("button[type='submit']"),
  ].filter(Boolean);
}

function currentProfileAvailable() {
  if (els.baselineRnaFile?.files?.length) return true;
  const tissue = state.config?.tissues.find((item) => item.code === els.tissue.value);
  if (!tissue) return false;
  return els.condition.value === "normal" ? tissue.hasNormal : tissue.hasCancer;
}

function syncSubmitState() {
  const button = analysisButton();
  button.disabled = state.busy || state.optionBusy || !currentProfileAvailable();
  const isoBtn = els.isomirOptionForm?.querySelector("button[type='submit']");
  const hasValidIso = Boolean(els.originalMirna?.value && els.isomirA?.value);
  for (const optBtn of optionButtons()) {
    if (optBtn === isoBtn) {
      optBtn.disabled = state.busy || state.optionBusy || !state.currentJobId || !hasValidIso;
    } else {
      optBtn.disabled = state.busy || state.optionBusy || !state.currentJobId;
    }
  }
}

function setMessage(text, type = "warn") {
  els.messages.innerHTML = "";
  if (!text) return;
  const item = document.createElement("div");
  item.className = `message ${type}`;
  item.textContent = text;
  els.messages.append(item);
}

function setOptionMessage(text, type = "error") {
  if (!els.optionMessages) {
    setMessage(text, type);
    return;
  }
  els.optionMessages.innerHTML = "";
  if (!text) return;
  const item = document.createElement("div");
  item.className = `message ${type}`;
  item.textContent = text;
  els.optionMessages.append(item);
  els.optionMessages.scrollIntoView({ behavior: "smooth", block: "nearest" });
}

function registerBlobUrl(blob, bucket = "designer") {
  const url = URL.createObjectURL(blob);
  if (bucket === "job") {
    state.jobBlobUrls.push(url);
  } else {
    state.designerBlobUrls.push(url);
  }
  return url;
}

function revokeBlobBucket(bucket = "designer") {
  const arr = bucket === "job" ? state.jobBlobUrls : state.designerBlobUrls;
  while (arr.length > 0) {
    const u = arr.pop();
    try {
      URL.revokeObjectURL(u);
    } catch {
      // Ignore already-revoked URL
    }
  }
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
  const span = document.createElement("span");
  span.textContent = label;
  const strong = document.createElement("strong");
  strong.textContent = value;
  node.append(span, strong);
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

function routeSiteOrGeneIsoformInput(rawText) {
  const trimmed = (rawText || "").trim();
  if (!trimmed) return {};
  if (trimmed.startsWith("{") || trimmed.startsWith("[")) {
    return { siteIsoformRatios: trimmed };
  }
  const firstDataLine = trimmed
    .split(/\r?\n/)
    .map((l) => l.trim())
    .find((l) => l && !l.startsWith("#")) || "";
  const delim = firstDataLine.includes("\t") ? "\t" : (firstDataLine.includes(",") ? "," : ";");
  const colCount = firstDataLine.split(delim).filter((c) => c.trim() !== "").length;
  if (colCount <= 2) {
    const dict = {};
    const lines = trimmed.split(/\r?\n/).map((l) => l.trim()).filter((l) => l && !l.startsWith("#"));
    for (let i = 0; i < lines.length; i += 1) {
      const parts = lines[i].split(delim).map((x) => x.replace(/^["']|["']$/g, "").trim());
      if (parts.length < 2) continue;
      const val = Number(parts[1]);
      if (i === 0 && Number.isNaN(val)) continue;
      if (!Number.isNaN(val) && parts[0]) {
        dict[parts[0]] = val;
      }
    }
    return Object.keys(dict).length ? { geneIsoformRatios: dict } : {};
  }
  return { siteIsoformRatios: trimmed };
}

function renderOptionMirnaOptions(preferredValue = "") {
  const current = preferredValue || els.optionMirna.value;
  const query = (els.optionMirnaFilter?.value || "").trim().toLowerCase();
  const allMirnas = state.config?.mirnas || [];
  const tsSet = new Set(state.config?.targetscanMirnas || []);
  const inputSet = state.inputMirnaSet;

  const filtered = allMirnas.filter((name) => !query || name.toLowerCase().includes(query));
  filtered.sort((a, b) => {
    const aTs = tsSet.has(a) ? 0 : 1;
    const bTs = tsSet.has(b) ? 0 : 1;
    const aIn = inputSet.has(a) ? 0 : 1;
    const bIn = inputSet.has(b) ? 0 : 1;
    const aRank = aTs * 2 + aIn;
    const bRank = bTs * 2 + bIn;
    if (aRank !== bRank) return aRank - bRank;
    return a.localeCompare(b);
  });

  els.optionMirna.innerHTML = "";
  for (const name of filtered) {
    const option = document.createElement("option");
    option.value = name;
    const tags = [];
    if (inputSet.has(name)) tags.push("入力内");
    tags.push(tsSet.has(name) ? "TS予測収録" : "TS予測未収録");
    option.textContent = `${name} (${tags.join("・")})`;
    els.optionMirna.append(option);
  }
  if (current && filtered.includes(current)) {
    els.optionMirna.value = current;
  } else if (filtered.length > 0) {
    els.optionMirna.value = filtered[0];
  }
  updateOptionFamilyHint();
  updateLocusSelector();
}

function updateOptionFamilyHint() {
  if (!els.optionFamilyHint) return;
  const selected = els.optionMirna?.value || "";
  const tsSet = new Set(state.config?.targetscanMirnas || []);
  const fam = state.config?.mirnaFamilies?.[selected];
  const count = fam ? (state.config?.familySizes?.[fam] ?? 1) : 0;
  if (selected && !tsSet.has(selected)) {
    els.optionFamilyHint.textContent = fam
      ? `（Seed: ${fam} · 登録${count}種 · TargetScan保存予測DBに未収録）`
      : "（Seedファミリー未登録・標的予測DB未収録）";
  } else if (fam) {
    els.optionFamilyHint.textContent = `（Seed: ${fam} · 登録 ${count}種 · TS保存予測収録）`;
  } else {
    els.optionFamilyHint.textContent = "";
  }
}

function fillPercentSelect(select, preferredValue) {
  if (!select) return;
  const current = select.value;
  select.innerHTML = "";
  for (const value of [0, 10, 20, 30, 40, 50]) {
    const option = document.createElement("option");
    option.value = String(value);
    option.textContent = `${value}%`;
    select.append(option);
  }
  select.value = current && ["0", "10", "20", "30", "40", "50"].includes(current)
    ? current
    : String(preferredValue);
}

function updateAvailability() {
  if (els.baselineRnaFile?.files?.length) {
    els.availability.textContent = "対照RNA-seq: カスタム ✓";
    els.availability.className = "availability-badge ready";
    syncSubmitState();
    return;
  }
  const tissue = state.config?.tissues.find((item) => item.code === els.tissue.value);
  if (!tissue) {
    els.availability.textContent = "";
    els.availability.className = "availability-badge warn";
    syncSubmitState();
    return;
  }
  const hasProfile = els.condition.value === "normal" ? tissue.hasNormal : tissue.hasCancer;
  els.availability.textContent = hasProfile ? "HPA参照 ✓" : "参照なし";
  els.availability.className = `availability-badge ${hasProfile ? "ready" : "warn"}`;
  syncSubmitState();
}

function renderReferenceStrip(config) {
  els.referenceStrip.innerHTML = "";
  const stats = config.stats || {};
  if (!config.dbReady) {
    els.referenceStrip.append(chip("reference-chip", "状態", "参照DB未構築"));
    return;
  }
  const siteRecs = stats.targetBindingSiteRecords ?? stats.targetBindingSites ?? 0;
  const uniqCoords = stats.distinctBindingCoordinates;
  const siteText = uniqCoords
    ? `${siteRecs.toLocaleString()}件 (一意座標 ${uniqCoords.toLocaleString()}か所)`
    : `${siteRecs.toLocaleString()}件`;
  els.referenceStrip.append(
    chip("reference-chip", "HPA mRNA", `${(stats.expressionProfiles ?? 0).toLocaleString()}件`),
    chip(
      "reference-chip",
      "TargetScan到達 / miRBase",
      `${(stats.targetscanMirnas ?? 0).toLocaleString()} / ${(stats.mirnaNames ?? 0).toLocaleString()} (${stats.targetFamilies ?? 0} family)`,
    ),
    chip("reference-chip", "予測遺伝子対", `${(stats.targetPredictions ?? 0).toLocaleString()}組`),
    chip("reference-chip", "部位レコード", siteText),
  );
}

function updateIsomirAlignmentHint() {
  if (!els.isomirAlignmentHint) return;
  const orig = els.originalMirna?.value || "";
  const isoA = els.isomirA?.value || "";
  const isoB = els.isomirB?.value || "";
  const partners = state.config?.verifiedIsomirCatalog?.[orig] || [];
  const metaA = partners.find((p) => p.isomir === isoA);
  if (!orig || !metaA) {
    els.isomirAlignmentHint.textContent = "※同一前駆体アームから生じる5′末端シフト予測ペアのみ比較可能です。";
    return;
  }
  const dirA = metaA.shiftNt > 0 ? `+${metaA.shiftNt}nt (5′短縮)` : `${metaA.shiftNt}nt (5′伸長)`;
  const metaB = isoB ? partners.find((p) => p.isomir === isoB) : null;
  const partBText = metaB
    ? ` ／ 第2変異 ${metaB.isomir}: ${metaB.shiftNt > 0 ? `+${metaB.shiftNt}nt` : `${metaB.shiftNt}nt`} (Seed ${metaB.isomirSeed})`
    : "";
  els.isomirAlignmentHint.textContent =
    `✓ 同一前駆体アライメント確認済: ${orig} [5′-${metaA.original5pNt} · Seed ${metaA.originalSeed}] → ` +
    `${isoA} [${dirA} · 5′-${metaA.isomir5pNt} · 新Seed ${metaA.isomirSeed} · 共通コア${metaA.coreOverlapNt}nt]${partBText}`;
}

function updateIsomirPartnerOptions(preferredA = "", preferredB = "") {
  if (!els.originalMirna || !els.isomirA || !els.isomirB) return;
  const orig = els.originalMirna.value || "";
  const partners = state.config?.verifiedIsomirCatalog?.[orig] || [];
  const prevA = preferredA || els.isomirA.value;
  const prevB = preferredB !== undefined ? preferredB : els.isomirB.value;

  els.isomirA.innerHTML = "";
  for (const p of partners) {
    const opt = document.createElement("option");
    opt.value = p.isomir;
    const shiftStr = p.shiftNt > 0 ? `+${p.shiftNt}nt` : `${p.shiftNt}nt`;
    opt.textContent = `${p.isomir} (${shiftStr} · 5′-${p.original5pNt}→${p.isomir5pNt} · Seed ${p.originalSeed}→${p.isomirSeed})`;
    els.isomirA.append(opt);
  }
  if (prevA && partners.some((p) => p.isomir === prevA)) {
    els.isomirA.value = prevA;
  } else if (partners.length > 0) {
    els.isomirA.value = partners[0].isomir;
  }

  const chosenA = els.isomirA.value;
  els.isomirB.innerHTML = "";
  const noneOpt = document.createElement("option");
  noneOpt.value = "";
  noneOpt.textContent = "なし (1対1 5′切断シフト比較)";
  els.isomirB.append(noneOpt);
  for (const p of partners) {
    if (p.isomir === chosenA) continue;
    const opt = document.createElement("option");
    opt.value = p.isomir;
    const shiftStr = p.shiftNt > 0 ? `+${p.shiftNt}nt` : `${p.shiftNt}nt`;
    opt.textContent = `${p.isomir} (${shiftStr} · Seed ${p.isomirSeed})`;
    els.isomirB.append(opt);
  }
  if (prevB && partners.some((p) => p.isomir === prevB && p.isomir !== chosenA)) {
    els.isomirB.value = prevB;
  } else {
    els.isomirB.value = "";
  }
  if (els.isomirBPercent) {
    if (!els.isomirB.value) {
      els.isomirBPercent.value = "0";
      els.isomirBPercent.disabled = true;
    } else {
      els.isomirBPercent.disabled = false;
    }
  }
  updateIsomirAlignmentHint();
  syncSubmitState();
}

function renderIsomirSelectors(preferredOriginal = "", preferredA = "", preferredB = "") {
  if (!els.originalMirna) return;
  const isoCat = state.config?.verifiedIsomirCatalog || {};
  const candidates = Object.keys(isoCat);
  const currentOrig = preferredOriginal || els.originalMirna.value;
  const inputSet = state.inputMirnaSet;

  candidates.sort((a, b) => {
    const aIn = inputSet.has(a) ? 0 : 1;
    const bIn = inputSet.has(b) ? 0 : 1;
    if (aIn !== bIn) return aIn - bIn;
    return a.localeCompare(b);
  });

  els.originalMirna.innerHTML = "";
  if (!candidates.length) {
    const emptyOpt = document.createElement("option");
    emptyOpt.value = "";
    emptyOpt.textContent = "（参照DB内に同一前駆体5′ isomiRペアなし）";
    els.originalMirna.append(emptyOpt);
    els.isomirA.innerHTML = "";
    els.isomirB.innerHTML = "";
    updateIsomirAlignmentHint();
    syncSubmitState();
    return;
  }

  for (const name of candidates) {
    const opt = document.createElement("option");
    opt.value = name;
    const partners = isoCat[name] || [];
    const p0 = partners[0];
    const shiftTag = p0 ? `${p0.shiftNt > 0 ? `+${p0.shiftNt}` : p0.shiftNt}nt` : "";
    const inTag = inputSet.has(name) ? "入力内 · " : "";
    opt.textContent = `${name} (${inTag}5′シフト ${shiftTag})`;
    els.originalMirna.append(opt);
  }
  if (currentOrig && candidates.includes(currentOrig)) {
    els.originalMirna.value = currentOrig;
  } else {
    const inInput = candidates.find((c) => inputSet.has(c));
    els.originalMirna.value = inInput || candidates[0];
  }
  updateIsomirPartnerOptions(preferredA, preferredB);
}

function renderConfig(config) {
  const previousTissue = els.tissue.value;
  const previousOptionMirna = els.optionMirna.value;
  const previousOriginalMirna = els.originalMirna.value;
  const previousIsomirA = els.isomirA.value;
  const previousIsomirB = els.isomirB.value;
  state.config = config;
  if (els.versionPill && config.modelVersion) {
    els.versionPill.textContent = `v${config.modelVersion}`;
  }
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
  const stats = config.stats || {};
  els.dbStatus.textContent = config.dbReady ? "利用可能" : "未構築";
  els.dbStatus.className = `reference-status-text ${stats.expressionProfiles ? "ready" : "warn"}`;
  els.serverPathRow.hidden = !config.serverPathInputEnabled;
  renderReferenceStrip(config);
  if (Array.isArray(config.signatureShowcases) && config.signatureShowcases.length > 0) {
    renderShowcaseCardsFromConfig(config.signatureShowcases);
  }
  renderOptionMirnaOptions(previousOptionMirna || config.targetscanMirnas?.[0] || config.mirnas?.[0]);
  fillPercentSelect(els.isomirAPercent, 20);
  fillPercentSelect(els.isomirBPercent, 0);
  renderIsomirSelectors(previousOriginalMirna, previousIsomirA, previousIsomirB);
  updateCalculationSummary();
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
    ? `<span aria-hidden="true">●</span><span>基準プロファイル構築中...</span>`
    : `<span aria-hidden="true">▶</span><span>基準プロファイル (Data A) 解析開始</span>`;
  syncSubmitState();
}

function setOptionBusy(busy) {
  state.optionBusy = busy;
  for (const btn of optionButtons()) {
    btn.setAttribute("aria-busy", busy ? "true" : "false");
  }
  syncSubmitState();
}

function renderAnalysisStamp(result) {
  els.analysisStamp.innerHTML = "";
  const summary = result.summary || {};
  const savedTissueCode = summary.tissue || result.tissue || "";
  const savedCondCode = summary.condition || result.condition || "";
  const tissueLabel = summary.tissueLabel || result.tissueLabel || savedTissueCode || "未記録";
  const conditionLabel = summary.conditionLabel || result.conditionLabel || savedCondCode || "未記録";
  const mMode = summary.matchingMode;
  const isCont = Boolean(mMode && CONTINUOUS_MODES.has(mMode));
  const matchingLabel = mMode ? (MATCHING_MODE_LABELS[mMode] || mMode) : "未記録";
  const betaRaw = summary.realizedRankCouplingBeta ?? summary.rankCouplingBeta;
  const betaVal = betaRaw !== null && betaRaw !== undefined ? betaRaw : "未記録";
  const realizedRep = summary.realizedRepressionMode || summary.repressionMode;
  const repModeLabel = !realizedRep
    ? "未記録"
    : realizedRep === "biochemical_kd_transcript_linear_survival" || realizedRep === "biochemical_kd_linear"
      ? "生化学KD・転写産物線形生存"
      : realizedRep === "cooperative"
        ? "協同的Hill"
        : realizedRep === "variable"
          ? "可変"
          : "固定";
  const ago2Mode = summary.ago2LoadingMode;
  const ago2Label = !ago2Mode
    ? "未記録"
    : ago2Mode === "linear"
      ? "生比例"
      : ago2Mode === "5nt_linear"
        ? "5′選好×生比例"
        : "5′較正";
  const poolMode = summary.ago2PoolMode;
  const poolLabel = !poolMode ? "未記録" : poolMode === "proportional" ? "比例装填" : "上位切断";
  const stoichVal = summary.stoichiometryRatio ?? "未記録";
  const mirVirt = summary.mirnaVirtualMolecules ?? "未記録";
  const mrnaVirt = summary.mrnaVirtualMolecules ?? "未記録";
  const hasActiveFrac = summary.realizedActiveMirnaFraction !== undefined || summary.activeMirnaFraction !== undefined;
  const reqActivePct = summary.activeMirnaFraction !== undefined ? Math.round(Number(summary.activeMirnaFraction) * 100) : null;
  const effActivePct = hasActiveFrac
    ? Math.round(Number(summary.realizedActiveMirnaFraction ?? summary.activeMirnaFraction) * 100)
    : null;
  const activeText = effActivePct === null
    ? "未記録"
    : summary.activeMirnaFractionCapped && reqActivePct !== null
      ? `実効${effActivePct}% (指定${reqActivePct}%)`
      : `${effActivePct}%`;
  const repressionPercent = summary.repressionStrength !== undefined && summary.repressionStrength !== null
    ? `${Math.round(Number(summary.repressionStrength) * 100)}%`
    : "未記録";
  const rnaProv = result.rnaInputProvenance;
  const realizedOv = summary.realizedSiteOverlapMode || summary.siteOverlapMode;
  const overlapLabel = !realizedOv
    ? "未記録"
    : realizedOv === "independent"
      ? "独立占有"
      : realizedOv === "exact_coordinate_only"
        ? "完全一致座標のみ"
        : "区間排他競合";
  const presetIdSaved = summary.presetProfile;
  const presetLabelShort =
    presetIdSaved === "paper_benchmark_v1_25_6_lineage_stoich" ||
    presetIdSaved === "paper_benchmark_v1_25_5_lineage_stoich" ||
    presetIdSaved === "paper_benchmark_v1_25_3_lineage_stoich" ||
    presetIdSaved === "paper_benchmark_v1_25_2_lineage_stoich" ||
    presetIdSaved === "paper_benchmark_v1_25_1_lineage_stoich" ||
    presetIdSaved === "paper_benchmark_v1_25_0_lineage_stoich" ||
    presetIdSaved === "paper_benchmark_v1_24_1_lineage_stoich"
      ? "完全機構モデル (L9系譜化学量論較正)"
      : presetIdSaved === "paper_benchmark" ||
          presetIdSaved === "paper_benchmark_v1_25_6" ||
          presetIdSaved === "paper_benchmark_v1_25_5" ||
          presetIdSaved === "paper_benchmark_v1_25_3" ||
          presetIdSaved === "paper_benchmark_v1_25_2" ||
          presetIdSaved === "paper_benchmark_v1_25_1" ||
          presetIdSaved === "paper_benchmark_v1_25_0" ||
          presetIdSaved === "paper_benchmark_v1_24_1" ||
          presetIdSaved === "paper_benchmark_v1_24_0" ||
          presetIdSaved === "paper_benchmark_v1_23_5" ||
          presetIdSaved === "paper_benchmark_v1_23_4" ||
          presetIdSaved === "paper_benchmark_v1_23" ||
    presetIdSaved === "paper_benchmark_v1_22_2" ||
    presetIdSaved === "paper_benchmark_v1_22_1" ||
    presetIdSaved === "paper_benchmark_v1_22" ||
    presetIdSaved === "paper_benchmark_v2_0" ||
    presetIdSaved === "paper_benchmark_v1_20" ||
    presetIdSaved === "paper_benchmark_v1_19" ||
    presetIdSaved === "paper_benchmark_v1_18" ||
    presetIdSaved === "paper_benchmark_v1_17" ||
    presetIdSaved === "paper_benchmark_v1_16" ||
    presetIdSaved === "paper_benchmark_v1_15" ||
    presetIdSaved === "paper_benchmark_v1_14" ||
    presetIdSaved === "paper_benchmark_v1_13" ||
    presetIdSaved === "paper_benchmark_v1_12" ||
    presetIdSaved === "paper_benchmark_v1_11" ||
    presetIdSaved === "paper_benchmark_v1_10" ||
    presetIdSaved === "paper_benchmark_v1_9" ||
    presetIdSaved === "paper_benchmark_v1_8" ||
    presetIdSaved === "paper_benchmark_v1_7" ||
    presetIdSaved === "paper_benchmark_v1_6" ||
    presetIdSaved === "paper_benchmark_v1_5" ||
    presetIdSaved === "paper_benchmark_v1_4"
      ? "完全機構モデル基準設定"
      : presetIdSaved === "upregulation_top20_loading_only"
        ? "課題別推奨：上昇Top20抽出"
        : presetIdSaved === "direct_repression_depletion_only"
          ? "課題別推奨：直接抑制順位付け"
          : presetIdSaved === "discrete_stable_da"
            ? "離散1:1安定マッチング設定"
            : presetIdSaved === "custom"
              ? "カスタム設定"
              : "未記録";
  els.analysisStamp.append(
    chip("stamp-chip", "プリセット", presetLabelShort),
    chip("stamp-chip", "試料背景", `${tissueLabel} / ${conditionLabel}`),
    chip(
      "stamp-chip",
      "実効モデル",
      !mMode ? "未記録" : isCont ? `${matchingLabel} · 結合区間:${overlapLabel}` : `${matchingLabel} (β=${betaVal})`,
    ),
    chip(
      "stamp-chip",
      "実効AGO2装填",
      isCont ? `${activeText} (${ago2Label})` : `${activeText} · ${poolLabel} (${ago2Label})`,
    ),
    chip("stamp-chip", "量比 ρ", `${stoichVal} (${mirVirt}:${mrnaVirt})`),
    chip("stamp-chip", "実効抑制式", `${repModeLabel} (${isCont ? "スケール" : "最大"}${repressionPercent})`),
    chip(
      "stamp-chip",
      "RNA単位・列",
      rnaProv
        ? `${(rnaProv.detectedInputUnit || "tpm").toUpperCase()} [${rnaProv.selectedValueColumn || "-"}]`
        : summary.customBaselineUsed
          ? "未記録"
          : "HPA参照 (TPM)",
    ),
  );
  const utrCustom = [];
  if (summary.utrIsoformProfilesProvided) utrCustom.push("3′UTRアイソフォーム表");
  if (summary.siteIsoformRatiosProvided || summary.geneIsoformRatiosProvided) utrCustom.push("部位/遺伝子有効率表");
  if (!utrCustom.length && result.utrUsageMode && result.utrUsageMode !== "reference_db_default") {
    utrCustom.push(result.utrUsageMode);
  }
  if (utrCustom.length) {
    els.analysisStamp.append(chip("stamp-chip", "追加UTRデータ", utrCustom.join(" + ")));
  }
  const poolCov = result.matchingDiagnostics?.ago2PoolCoverageSummary || summary.ago2PoolCoverageSummary;
  if (poolCov && typeof poolCov.unindexedNoSiteWeightPct === "number") {
    const dirPct = Number(poolCov.guideSpecificCoveredWeightPct || 0).toFixed(1);
    const famPct = Number(poolCov.familyFallbackCoveredWeightPct || 0).toFixed(1);
    const unidxPct = Number(poolCov.unindexedNoSiteWeightPct || 0).toFixed(1);
    els.analysisStamp.append(
      chip("stamp-chip", "AGO2参照網羅率", `ガイド直接${dirPct}% · family${famPct}% · 部位未収録${unidxPct}%`),
    );
  }
}

function renderResult(result) {
  revokeBlobBucket("job");
  revokeBlobBucket("designer");
  state.lastResult = result;
  state.lastPerturbationResult = null;
  els.messages.innerHTML = "";
  els.optionMessages.innerHTML = "";
  els.optionDownloads.innerHTML = "";
  if (els.vizBentoGrid) {
    els.vizBentoGrid.innerHTML = "";
    els.vizBentoGrid.hidden = true;
  }
  if (els.validationDesignerPanel) {
    els.validationDesignerPanel.innerHTML = "";
    els.validationDesignerPanel.hidden = true;
  }
  els.optionTableWrap.hidden = true;
  els.optionGeneTable.innerHTML = "";
  appendWarnings(result.warnings);
  state.currentJobId = result.jobId;
  document.body.dataset.hasJob = "true";
  state.inputMirnaSet = new Set(result.inputMirnaNames || []);
  const tsSet = new Set(state.config?.targetscanMirnas || []);
  const preferredInputMirna = (result.inputMirnaNames || []).find((m) => tsSet.has(m)) || result.inputMirnaNames?.[0];
  renderOptionMirnaOptions(preferredInputMirna);
  renderIsomirSelectors();

  els.optionPanel.hidden = false;
  els.optionMeta.textContent = `Job ${result.jobId.slice(0, 8)} · Data A 構築完了`;
  els.jobMeta.textContent = `${result.profileSource}`;
  renderAnalysisStamp(result);

  const summary = result.summary;
  els.metrics.innerHTML = "";
  els.metrics.append(
    metric(
      "入力miRNA (TS予測収録)",
      `${summary.inputMirnas} (${summary.predictionCoveredInputMirnas ?? "-"}種)`,
    ),
    metric("稼働AGO2分子数", `${summary.activeMirnaMolecules ?? "-"} (${Math.round((summary.activeMirnaFraction ?? 0) * 100)}%)`),
    metric("結合RISC対", summary.matchedPairs),
    metric("基準被抑制遺伝子", summary.genesWithMatches),
    metric("最大境界較正係数 R", `${summary.maxCorrectionR ?? "-"}×`),
    metric("Data A 総TPM", summary.dataATpmTotal ?? "-"),
  );

  els.downloads.innerHTML = "";
  const labels = {
    "data_a.csv": "⬇ データA & 補正R (data_a.csv)",
    "match_pairs.csv": "⬇ マッチング対 (match_pairs.csv)",
    "normalized_mirna.csv": "⬇ 正規化miRNA (normalized_mirna.csv)",
    "matching_diagnostics.csv": "⬇ マッチ診断 (diagnostics.csv)",
    "data_attribution.csv": "⬇ 出典帰属 (attribution.csv)",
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
    cell.colSpan = 7;
    cell.className = "empty";
    cell.textContent = "マッチした遺伝子はありません";
    row.append(cell);
    els.geneTable.append(row);
    syncSubmitState();
    return;
  }
  for (const item of rows) {
    const row = document.createElement("tr");
    for (const value of [
      item.Gene_Symbol,
      item.dataA_tpm,
      item.matched_state_tpm,
      item.correction_R,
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
  syncSubmitState();
}

function addDownloadLink(container, url, label) {
  const link = document.createElement("a");
  link.href = url;
  link.download = url.split("/").at(-1);
  link.textContent = `⬇ ${label}`;
  container.prepend(link);
}

/* Pure Zero-Dependency SVG Visualization Builders */
function buildStoichiometryDonutCard(result) {
  const card = document.createElement("div");
  card.className = "viz-card";
  const h = document.createElement("h4");
  h.textContent = "AGO2-RISC シェア3指標 & 化学量論状態";

  const share = Math.max(0, Math.min(1, Number(result.summary?.postPerturbationPoolShare ?? result.postPerturbationPoolShare ?? 0)));
  const actShare = Math.max(0, Math.min(1, Number(result.summary?.realizedActiveAgo2Share ?? result.realizedActiveAgo2Share ?? 0)));
  const matShare = Math.max(0, Math.min(1, Number(result.summary?.realizedMatchedRiscShare ?? result.realizedMatchedRiscShare ?? 0)));
  const sharePct = (share * 100).toFixed(1);
  const r = 44;
  const circ = 2 * Math.PI * r;
  const dash = share * circ;

  const svg = svgEl("svg", { viewBox: "0 0 245 134", class: "viz-svg", role: "img", "aria-label": "AGO2 pool stoichiometry summary" });
  svg.append(
    svgEl("circle", { cx: 60, cy: 67, r, "stroke-width": 12, class: "ring-track" }),
    svgEl("circle", {
      cx: 60,
      cy: 67,
      r,
      "stroke-width": 12,
      "stroke-dasharray": `${dash.toFixed(2)} ${circ.toFixed(2)}`,
      transform: "rotate(-90 60 67)",
      class: "ring-perturbed",
    }),
    svgEl("text", { x: 60, y: 69, "text-anchor": "middle", class: "ring-center-big" }, `${sharePct}%`),
    svgEl("text", { x: 60, y: 83, "text-anchor": "middle", class: "ring-center-sub" }, "モデル重み比"),
    svgEl("text", { x: 120, y: 36, class: "svg-gene-tag" }, `操作対象鎖: ${result.perturbedMirnas?.length ?? 1}種`),
    svgEl("text", { x: 120, y: 54, class: "svg-label" }, `活性AGO2内: ${(actShare * 100).toFixed(1)}%`),
    svgEl("text", { x: 120, y: 72, class: "svg-label" }, `結合RISC内: ${(matShare * 100).toFixed(1)}%`),
    svgEl("text", { x: 120, y: 90, class: "svg-label" }, `占有変化遺伝子: ${result.summary?.moleculeChangedGenes ?? 0}件`),
    svgEl("text", { x: 120, y: 108, class: "svg-label" }, `探索TF稼働: ${result.summary?.tfCascadeDriversActive ?? 0}種`),
  );
  card.append(h, svg);
  return card;
}

function appendShapeMarker(svg, shapeType, cx, cy, size, cls, titleText) {
  let marker;
  if (shapeType === "diamond") {
    const pts = `${cx},${(cy - size).toFixed(1)} ${(cx + size).toFixed(1)},${cy} ${cx},${(cy + size).toFixed(1)} ${(cx - size).toFixed(1)},${cy}`;
    marker = svgEl("polygon", { points: pts, class: cls });
  } else if (shapeType === "square") {
    const half = size * 0.85;
    marker = svgEl("rect", {
      x: (cx - half).toFixed(1),
      y: (cy - half).toFixed(1),
      width: (half * 2).toFixed(1),
      height: (half * 2).toFixed(1),
      class: cls,
    });
  } else if (shapeType === "cross") {
    const d = `M${(cx - size).toFixed(1)},${cy}L${(cx + size).toFixed(1)},${cy}M${cx},${(cy - size).toFixed(1)}L${cx},${(cy + size).toFixed(1)}`;
    marker = svgEl("path", { d, class: cls });
  } else if (shapeType === "overflow_up") {
    const pts = `${cx},${(cy - size - 1).toFixed(1)} ${(cx + size).toFixed(1)},${(cy + size).toFixed(1)} ${(cx - size).toFixed(1)},${(cy + size).toFixed(1)}`;
    marker = svgEl("polygon", { points: pts, class: cls });
  } else if (shapeType === "overflow_down") {
    const pts = `${cx},${(cy + size + 1).toFixed(1)} ${(cx + size).toFixed(1)},${(cy - size).toFixed(1)} ${(cx - size).toFixed(1)},${(cy - size).toFixed(1)}`;
    marker = svgEl("polygon", { points: pts, class: cls });
  } else {
    marker = svgEl("circle", { cx: cx.toFixed(1), cy: cy.toFixed(1), r: size.toFixed(1), class: cls });
  }
  if (titleText) {
    marker.append(svgEl("title", {}, titleText));
  }
  svg.append(marker);
  return marker;
}

function buildMaScatterCard(result) {
  const card = document.createElement("div");
  card.className = "viz-card";
  const h = document.createElement("h4");
  h.textContent = "全体 log2FC 密度分布（左）＋ 選択候補遺伝子プロット（右）";

  const pts = result.plotPoints || [];
  const ps = result.plotSummary || {};
  const totalExpressed = ps.totalExpressedGenes ?? (result.summary?.totalGenes || pts.length);
  const shiftedShown = ps.displayedShiftedCount ?? pts.filter((p) => p.m !== "unchanged").length;
  const bgShown = ps.displayedBackgroundSampleCount ?? ps.displayedBackgroundCount ?? pts.filter((p) => p.m === "unchanged").length;
  const clipLimit = Number(ps.axisClipAbsLog2FC || ps.yAxisLimit || 2.0);
  const clippedTotal = Number(
    ps.displayedOutOfBoundsCount ??
      ps.clippedCount ??
      pts.filter((p) => Math.abs(p.y) > clipLimit || p.ov).length,
  );

  const caption = document.createElement("p");
  caption.className = "viz-caption";
  const clipNote = clippedTotal > 0 ? ` · 軸範囲 (±${clipLimit}) 外 ${clippedTotal} 件は ▲/▼ と実値で表示` : "";
  caption.textContent =
    `全発現 ${totalExpressed.toLocaleString()} 遺伝子：左＝全遺伝子の log2FC 分布（中央値 ${ps.medianLog2FC ?? 0}）／ ` +
    `右＝変動上位 ${shiftedShown} 件＋背景標本 ${bgShown} 件を抽出表示${clipNote}`;

  const W = 620;
  const H = 205;
  const padT = 20;
  const padB = 28;
  const ph = H - padT - padB;

  const histL = 36;
  const histR = 152;
  const histW = histR - histL;

  const scatL = 196;
  const scatR = W - 16;
  const scatW = scatR - scatL;

  const xs = pts.map((p) => p.x);
  const ysInBounds = pts.map((p) => Math.min(clipLimit, Math.abs(p.y)));
  const minX = Math.min(0, ...(xs.length ? xs : [0]));
  const maxX = Math.max(4.5, ...(xs.length ? xs : [4.5]));
  const maxAbsY = clippedTotal > 0
    ? clipLimit
    : Math.max(1.0, Math.min(clipLimit, Math.max(...(ysInBounds.length ? ysInBounds : [1.0])) * 1.15));

  const mapScatX = (x) => scatL + ((x - minX) / Math.max(0.5, maxX - minX)) * scatW;
  const mapY = (y) => {
    const clamped = Math.max(-maxAbsY, Math.min(maxAbsY, y));
    return padT + ((maxAbsY - clamped) / (2 * maxAbsY)) * ph;
  };

  const svg = svgEl("svg", {
    viewBox: `0 0 ${W} ${H}`,
    class: "viz-svg",
    role: "img",
    "aria-label": "Whole-transcriptome log2FC density and candidate scatter plot",
  });

  const yZero = mapY(0);
  const yUp15 = mapY(Math.log2(1.5));
  const yDn15 = mapY(-Math.log2(1.5));

  // Panel headers & axes
  svg.append(
    svgEl("text", { x: (histL + histR) / 2, y: 12, "text-anchor": "middle", class: "svg-panel-title" }, `全遺伝子密度 (N=${totalExpressed})`),
    svgEl("text", { x: (scatL + scatR) / 2, y: 12, "text-anchor": "middle", class: "svg-panel-title" }, `候補探索 (上位${shiftedShown}+背景${bgShown})`),
    // Left histogram axes & grid
    svgEl("line", { x1: histL, y1: yZero, x2: histR, y2: yZero, class: "svg-zero" }),
    svgEl("line", { x1: histL, y1: padT, x2: histL, y2: H - padB, class: "svg-axis" }),
    svgEl("line", { x1: histL, y1: H - padB, x2: histR, y2: H - padB, class: "svg-axis" }),
    svgEl("text", { x: histL - 4, y: padT + 6, "text-anchor": "end", class: "svg-label" }, `+${maxAbsY.toFixed(1)}`),
    svgEl("text", { x: histL - 4, y: yZero + 3, "text-anchor": "end", class: "svg-label" }, "0"),
    svgEl("text", { x: histL - 4, y: H - padB, "text-anchor": "end", class: "svg-label" }, `-${maxAbsY.toFixed(1)}`),
    svgEl("text", { x: (histL + histR) / 2, y: H - 6, "text-anchor": "middle", class: "svg-label" }, "遺伝子数 (log1p幅)"),
    // Right scatter axes & grid
    svgEl("line", { x1: scatL, y1: yUp15, x2: scatR, y2: yUp15, class: "svg-grid" }),
    svgEl("line", { x1: scatL, y1: yDn15, x2: scatR, y2: yDn15, class: "svg-grid" }),
    svgEl("line", { x1: scatL, y1: yZero, x2: scatR, y2: yZero, class: "svg-zero" }),
    svgEl("line", { x1: scatL, y1: padT, x2: scatL, y2: H - padB, class: "svg-axis" }),
    svgEl("line", { x1: scatL, y1: H - padB, x2: scatR, y2: H - padB, class: "svg-axis" }),
    svgEl("text", { x: scatL - 4, y: yUp15 + 3, "text-anchor": "end", class: "svg-label" }, "+0.58"),
    svgEl("text", { x: scatL - 4, y: yZero + 3, "text-anchor": "end", class: "svg-label" }, "0"),
    svgEl("text", { x: scatL - 4, y: yDn15 + 3, "text-anchor": "end", class: "svg-label" }, "-0.58"),
    svgEl("text", { x: (scatL + scatR) / 2, y: H - 6, "text-anchor": "middle", class: "svg-label" }, "基準発現量 Log10(TPM_A)"),
  );

  // Left sub-panel: all-gene horizontal density bars (log1p-scaled so tail and bulk are both legible)
  const bins = ps.histogramBins || [];
  const maxLogCnt = Math.max(1, ...bins.map((b) => Math.log1p(Number(b.totalCount ?? b.count ?? 0))));
  for (const b of bins) {
    const totCnt = Number(b.totalCount ?? b.count ?? 0);
    if (totCnt <= 0) continue;
    const bLo = Number(b.binLo ?? b.binMin ?? b.lo ?? 0);
    const bHi = Number(b.binHi ?? b.binMax ?? b.hi ?? 0);
    if (bHi < -maxAbsY || bLo > maxAbsY) continue;
    const yTop = mapY(Math.min(maxAbsY, bHi));
    const yBot = mapY(Math.max(-maxAbsY, bLo));
    const bh = Math.max(1.8, yBot - yTop - 0.6);
    const bwAll = (Math.log1p(totCnt) / maxLogCnt) * (histW - 4);
    const rectAll = svgEl("rect", {
      x: histL + 1,
      y: yTop.toFixed(1),
      width: bwAll.toFixed(1),
      height: bh.toFixed(1),
      class: "hist-bar-all",
    });
    const dirCnt = Number(b.directTargetCount ?? 0);
    rectAll.append(svgEl("title", {}, `[${bLo.toFixed(2)}, ${bHi.toFixed(2)}]: 全${totCnt}件 (直接標的 ${dirCnt}件)`));
    svg.append(rectAll);
    if (dirCnt > 0) {
      const bwDir = (Math.log1p(dirCnt) / maxLogCnt) * (histW - 4);
      svg.append(
        svgEl("rect", {
          x: histL + 1,
          y: yTop.toFixed(1),
          width: bwDir.toFixed(1),
          height: bh.toFixed(1),
          class: "hist-bar-direct",
        }),
      );
    }
  }

  // Right sub-panel: background crosses first, then distinct shapes per mechanism, plus overflow ▲/▼
  const ordered = [...pts].sort((a, b) => (a.m === "unchanged" ? -1 : 1) - (b.m === "unchanged" ? -1 : 1));
  const overflowPoints = [];
  for (const p of ordered) {
    const cx = mapScatX(p.x);
    const isOverflowUp = p.ov === "up" || p.y > maxAbsY;
    const isOverflowDn = p.ov === "down" || p.y < -maxAbsY;
    const cy = isOverflowUp ? padT + 4 : isOverflowDn ? H - padB - 4 : mapY(p.y);
    const mechLabel = MECHANISM_META[p.m]?.label || p.m;
    const tip = `${p.g} | 実値 Log2FC: ${p.y >= 0 ? "+" : ""}${p.y} | ${mechLabel}`;

    if (isOverflowUp || isOverflowDn) {
      const mOv = appendShapeMarker(svg, isOverflowUp ? "overflow_up" : "overflow_down", cx, cy, 4.3, "overflow-marker", tip);
      wireInteractiveGeneElement(mOv, p.g);
      overflowPoints.push({ p, cx, cy, isOverflowUp });
      continue;
    }

    if (p.m === "unchanged") {
      appendShapeMarker(svg, "cross", cx, cy, 2.2, "dot-bg", tip);
    } else if (p.m === "secondary_tf_cascade") {
      wireInteractiveGeneElement(appendShapeMarker(svg, "square", cx, cy, 3.6, "dot-tf", tip), p.g);
    } else if (p.m === "direct_ago2_repression" || p.m === "direct_ago2_derepression") {
      wireInteractiveGeneElement(appendShapeMarker(svg, "circle", cx, cy, 3.7, "dot-direct", tip), p.g);
    } else {
      wireInteractiveGeneElement(appendShapeMarker(svg, "diamond", cx, cy, 4.1, "dot-comp", tip), p.g);
    }
  }

  // Annotate overflow points with ▲/▼ + exact unclipped value
  overflowPoints
    .sort((a, b) => Math.abs(b.p.y) - Math.abs(a.p.y))
    .slice(0, 5)
    .forEach(({ p, cx, cy, isOverflowUp }, idx) => {
      const arrow = isOverflowUp ? "▲" : "▼";
      const valStr = `${p.y >= 0 ? "+" : ""}${Number(p.y).toFixed(2)}`;
      const lx = Math.max(scatL + 4, Math.min(scatR - 78, cx + 6));
      const ly = isOverflowUp ? cy + 8 + (idx % 2) * 9 : cy - 4 - (idx % 2) * 9;
      svg.append(svgEl("text", { x: lx.toFixed(1), y: ly.toFixed(1), class: "svg-overflow-tag" }, `${arrow}${p.g} (${valStr})`));
    });

  // Label top in-bounds shifted genes
  const topLabeled = pts
    .filter((p) => p.m !== "unchanged" && !p.ov && Math.abs(p.y) <= maxAbsY && Math.abs(p.y) >= 0.25)
    .sort((a, b) => Math.abs(b.y) - Math.abs(a.y))
    .slice(0, 5);
  for (const p of topLabeled) {
    const lx = Math.min(scatR - 46, mapScatX(p.x) + 5).toFixed(1);
    const ly = Math.max(padT + 10, Math.min(H - padB - 4, mapY(p.y) - 4)).toFixed(1);
    svg.append(svgEl("text", { x: lx, y: ly, class: "svg-gene-tag" }, p.g));
  }

  const legend = document.createElement("div");
  legend.className = "viz-legend";
  legend.innerHTML = `
    <span class="legend-item"><span class="legend-shape teal">●</span>直接AGO2抑制/脱抑制</span>
    <span class="legend-item"><span class="legend-shape coral">◆</span>AGO2競合/再配分</span>
    <span class="legend-item"><span class="legend-shape violet">■</span>2次TFカスケード (探索層)</span>
    <span class="legend-item"><span class="legend-shape muted-shape">＋</span>背景標本</span>
    <span class="legend-item"><span class="legend-shape danger-shape">▲▼</span>軸範囲外 (実値併記)</span>
  `;
  card.append(h, caption, svg, legend);
  return card;
}

function buildDoseResponseSvgCard(result) {
  const card = document.createElement("div");
  card.className = "viz-card full-width";
  const h = document.createElement("h4");
  h.textContent = `${result.mirna} 外因性Mimic 用量反応曲線 (直接標的抑制 vs 非標的AGO2競合上昇)`;

  const curve = result.curve || [];
  const best = result.recommendedSweetSpot;
  const W = 620;
  const H = 190;
  const padL = 46;
  const padR = 46;
  const padT = 18;
  const padB = 28;
  const pw = W - padL - padR;
  const ph = H - padT - padB;

  const maxDrop = Math.max(1.5, ...curve.map((r) => Number(r.meanDirectFoldDrop || 1)));
  const maxHijack = Math.max(5, ...curve.map((r) => Number(r.indirectAgo2HijackUp1_5x || 0)));

  const mapX = (pct) => padL + ((pct - 5) / 45) * pw;
  const mapDropY = (fold) => padT + ((maxDrop - fold) / Math.max(0.4, maxDrop - 1.0)) * ph;
  const mapHijackY = (cnt) => padT + ((maxHijack - cnt) / maxHijack) * ph;

  const svg = svgEl("svg", { viewBox: `0 0 ${W} ${H}`, class: "viz-svg", role: "img", "aria-label": "Mimic dose-response curve" });

  if (best && typeof best.occupancyPct === "number") {
    const bx = mapX(best.occupancyPct);
    const zw = Math.min(36, pw * 0.12);
    svg.append(
      svgEl("rect", { x: Math.max(padL, bx - zw / 2), y: padT, width: zw, height: ph, class: "sweet-zone" }),
      svgEl("line", { x1: bx, y1: padT, x2: bx, y2: H - padB, class: "sweet-line" }),
      svgEl("text", { x: bx, y: padT - 4, "text-anchor": "middle", class: "svg-gene-tag" }, `推奨 ${best.occupancyPct}%`),
    );
  }

  svg.append(
    svgEl("line", { x1: padL, y1: padT, x2: padL, y2: H - padB, class: "svg-axis" }),
    svgEl("line", { x1: padL, y1: H - padB, x2: W - padR, y2: H - padB, class: "svg-axis" }),
  );

  const onPts = curve.map((r) => `${mapX(r.occupancyPct).toFixed(1)},${mapDropY(r.meanDirectFoldDrop).toFixed(1)}`).join(" ");
  const hjPts = curve.map((r) => `${mapX(r.occupancyPct).toFixed(1)},${mapHijackY(r.indirectAgo2HijackUp1_5x).toFixed(1)}`).join(" ");
  svg.append(
    svgEl("polyline", { points: onPts, class: "curve-ontarget" }),
    svgEl("polyline", { points: hjPts, class: "curve-hijack" }),
  );

  for (const r of curve) {
    const cx = mapX(r.occupancyPct);
    appendShapeMarker(svg, "circle", cx, mapDropY(r.meanDirectFoldDrop), 3.8, "dot-direct", `${r.occupancyPct}%: 平均低下 ${r.meanDirectFoldDrop}×`);
    appendShapeMarker(svg, "diamond", cx, mapHijackY(r.indirectAgo2HijackUp1_5x), 4.0, "dot-comp", `${r.occupancyPct}%: 非標的上昇 ${r.indirectAgo2HijackUp1_5x}件`);
    svg.append(svgEl("text", { x: cx.toFixed(1), y: H - 8, "text-anchor": "middle", class: "svg-label" }, `${r.occupancyPct}%`));
  }

  const legend = document.createElement("div");
  legend.className = "viz-legend";
  legend.innerHTML = `
    <span class="legend-item"><span class="legend-shape teal">●</span>直接標的平均低下倍率 (実線)</span>
    <span class="legend-item"><span class="legend-shape coral">◆</span>非標的AGO2競合 ≥1.5×上昇数 (破線)</span>
  `;
  card.append(h, svg, legend);
  return card;
}

function buildReverseDriversSvgCard(result) {
  const top = (result.topDrivers || []).slice(0, 8);
  if (!top.length) return null;
  const card = document.createElement("div");
  card.className = "viz-card full-width";
  const h = document.createElement("h4");
  h.textContent = "Reverse MiRAGE 候補 Seed Family 整合 Zスコア (解析的 q値 & 置換 p値)";

  const maxZ = Math.max(3, ...top.map((r) => Number(r.concordance_z_score || 0)));
  const rowH = 22;
  const W = 670;
  const H = 22 + top.length * rowH;
  const padL = 190;
  const padR = 165;
  const barMaxW = W - padL - padR;

  const svg = svgEl("svg", { viewBox: `0 0 ${W} ${H}`, class: "viz-svg", role: "img", "aria-label": "Reverse MiRAGE Seed Family Z-score bar chart" });
  top.forEach((r, idx) => {
    const y = 8 + idx * rowH;
    const bw = Math.max(4, (Number(r.concordance_z_score) / maxZ) * barMaxW);
    const isGain = r.inferred_direction === "upregulated_driver";
    const sigMark = r.is_significant ? "★" : "";
    const permText = r.empirical_permutation_p_value !== null && r.empirical_permutation_p_value !== undefined
      ? ` · perm p=${r.empirical_permutation_p_value}`
      : "";
    const analyticQSvg = r.analytic_q_value ?? r.q_value;
    const analyticQStr = analyticQSvg === null || analyticQSvg === undefined ? "NA" : String(analyticQSvg);
    svg.append(
      svgEl("text", { x: padL - 8, y: y + 13, "text-anchor": "end", class: "svg-gene-tag" }, `#${r.rank} ${sigMark}${r.seed_family}`),
      svgEl("rect", { x: padL, y: y + 3, width: bw.toFixed(1), height: 13, rx: 4, class: isGain ? "bar-gain" : "bar-loss" }),
      svgEl(
        "text",
        { x: (padL + bw + 6).toFixed(1), y: y + 13, class: "svg-label" },
        `Z=${r.concordance_z_score ?? "NA"} · 解析q=${analyticQStr}${permText}`,
      ),
    );
  });
  card.append(h, svg);
  return card;
}

function buildReproducibilityScriptText(pc, result) {
  const jobId = state.currentJobId || "YOUR_JOB_ID";
  const s1 = state.lastStep1Payload || {};
  const s2 = state.lastStep2Payload?.payload || {};
  const mir = pc?.perturbedMirna || result?.mirna || s2.mirna || els.optionMirna?.value || "hsa-miR-155-5p";
  const eff = result?.effect || s2.effect || els.optionEffect?.value || "mimic_35pct";
  const tgt = pc?.primaryValidationTarget || "TARGET_GENE";
  const tissue = state.lastResult?.summary?.tissue || s1.tissue || els.tissue?.value || "liver";
  const cond = state.lastResult?.summary?.condition || s1.condition || els.condition?.value || "normal";
  const inpType = state.lastResult?.inputType || s1.inputType || els.inputType?.value || "ngs";
  const presetId =
    state.lastResult?.summary?.presetProfile ||
    s1.options?.presetProfile ||
    els.presetProfileSelect?.value ||
    "paper_benchmark_v1_25_6";
  const tfMode = result?.tfCascadeMode || s2.tfCascadeMode || els.tfCascadeMode?.value || "auto";
  const assayHrs = result?.assayDurationHours ?? s2.assayDurationHours ?? null;
  const perturbFam = Boolean(result?.perturbFamily ?? s2.perturbFamily ?? false);
  const expectedHash = result?.effectiveModelConfigHash || state.lastResult?.effectiveModelConfigHash || null;
  const pyJsonLoadsExpr = (obj) => `json.loads(${JSON.stringify(JSON.stringify(obj))})`;
  const extraOpts = {};
  if (s1.options && typeof s1.options === "object") {
    for (const [ok, ov] of Object.entries(s1.options)) {
      if (ok !== "presetProfile" && ov !== undefined && ov !== "") {
        extraOpts[ok] = ov;
      }
    }
  }
  for (const rnaOptKey of ["baselineInputUnit", "baselineValueColumn", "baselineLengthColumn", "baselineGeneColumn"]) {
    if (s1[rnaOptKey] !== undefined && s1[rnaOptKey] !== "") {
      extraOpts[rnaOptKey] = s1[rnaOptKey];
    }
  }
  const s2Reserved = new Set(["jobId", "mirna", "effect", "tfCascadeMode", "perturbFamily", "assayDurationHours"]);
  const s2ExtraOpts = {};
  if (s2 && typeof s2 === "object") {
    for (const [sk, sv] of Object.entries(s2)) {
      if (!s2Reserved.has(sk) && sv !== undefined && sv !== "") {
        s2ExtraOpts[sk] = sv;
      }
    }
  }
  const mirnaSrcExpr = s1.serverFilePath
    ? `Path(${JSON.stringify(s1.serverFilePath)})`
    : s1.fileName && !s1.fileText
      ? `Path(${JSON.stringify(s1.fileName)})  # Place uploaded small-RNA file in working directory`
      : JSON.stringify(s1.fileText || els.pastedText?.value || `miRNA,count\n${mir},250\nhsa-let-7a-5p,750\n`);
  const baseRnaLines = [];
  const baseRnaFile = s1.baselineRnaFileName || els.baselineRnaFile?.files?.[0]?.name || "";
  if (s1.baselineRnaText) {
    baseRnaLines.push(`        baseline_rna=${JSON.stringify(s1.baselineRnaText)},`);
  } else if (baseRnaFile) {
    baseRnaLines.push(`        baseline_rna=Path(${JSON.stringify(baseRnaFile)}),`);
  }
  const lines = [
    "#!/usr/bin/env python3",
    `"""MiRAGE v${state.config?.modelVersion || "1.25.6"} Bit-Exact Reproducible Session & Orthogonal Arm-4 Rescue Script."""`,
    "import json",
    "from pathlib import Path",
    "from mirage_core import MirageEngine, build_wetlab_protocol_card",
    "",
    `# Exact replay of Web UI session for ${mir} -> ${tgt} (tissue=${tissue}/${cond}, input_type=${inpType}, refJob=${jobId})`,
    "with MirageEngine() as engine:",
    "    baseline = engine.fit_baseline(",
    `        mirna_counts=${mirnaSrcExpr},`,
    ...baseRnaLines,
    `        tissue=${JSON.stringify(tissue)},`,
    `        condition=${JSON.stringify(cond)},`,
    `        input_type=${JSON.stringify(inpType)},`,
    `        preset=${JSON.stringify(presetId)},`,
    ...(Object.keys(extraOpts).length ? [`        extra_options=${pyJsonLoadsExpr(extraOpts)},`] : []),
    "    )",
    "    perturbation = engine.predict_perturbation(",
    "        baseline['jobId'],",
    `        mirna=${JSON.stringify(mir)},`,
    `        effect=${JSON.stringify(eff)},`,
    `        tf_cascade_mode=${JSON.stringify(tfMode)},`,
    `        perturb_family=${perturbFam ? "True" : "False"},`,
    ...(assayHrs !== null && assayHrs !== undefined ? [`        assay_duration_hours=${Number(assayHrs)},`] : []),
    ...(Object.keys(s2ExtraOpts).length ? [`        extra_options=${pyJsonLoadsExpr(s2ExtraOpts)},`] : []),
    "    )",
    "    protocol = perturbation.get('wetlabProtocolCard') or engine.protocol_card(",
    `        perturbed_mirna=${JSON.stringify(mir)},`,
    `        target_gene=${JSON.stringify(tgt)},`,
    "    )",
  ];
  if (expectedHash) {
    lines.push(
      `assert perturbation.get("effectiveModelConfigHash") == ${JSON.stringify(expectedHash)}, (`,
      `    f"Config hash mismatch: {perturbation.get('effectiveModelConfigHash')} != ${expectedHash}"`,
      ")",
    );
  }
  lines.push(
    "print('Verified effectiveModelConfigHash:', perturbation.get('effectiveModelConfigHash'))",
    "print('Changed >=1.5x genes:', perturbation['summary']['changed1_5x'])",
    "print('Arm-4 Orthogonality Certificate:', protocol.get('arm4OrthogonalityCertificate'))",
    "print(protocol['markdownProtocol'])",
    "",
  );
  return lines.join("\n");
}

function buildProtocolCardElement(pc, fallbackResult) {
  const pcCard = document.createElement("div");
  pcCard.id = "activeProtocolCardContainer";
  pcCard.className = "designer-card full-width";
  const h = document.createElement("h4");
  const tgtLabel = pc.primaryValidationTarget ? ` · 標的 ${pc.primaryValidationTarget}` : "";
  h.textContent = `Wet-Lab プロスペクティブ検証 & 直交Arm-4レスキュー設計 (${pc.perturbedMirna || fallbackResult?.mirna || "-"}${tgtLabel})`;
  const p = document.createElement("p");
  const td = pc.doseDesign || pc.transfectionDesign || {};
  const pg = pc.paralogCompensationAudit || pc.paralogCompensationGuard || {};
  const pw = pc.fourArmMediationPowerPlan || pc.powerAnalysis80And90Pct || {};
  const cert = pc.arm4OrthogonalityCertificate || {};
  const doseNote = typeof td.recommendedConcentrationNm === "number"
    ? `推奨単一濃度: ${td.recommendedConcentrationNm} nM`
    : `3点パイロット滴定推奨: ${(td.pilotTitrationDosesNm || [1, 5, 25]).join(" / ")} nM`;
  const orthNote = cert.syntheticGuide7merSeed
    ? ` · [4] 直交Arm-4合成seed=${cert.syntheticGuide7merSeed} (内在性ヒト7mer衝突=${cert.endogenousHumanSeedCollisions ?? 0}件 / 走査${cert.screenedEndogenousSeedCount ?? 0}種 · GC保存=${cert.gcPreserved ? "○" : "△"})`
    : "";
  p.textContent =
    `[1] 用量設計: ${doseNote} · [2] パラログ代償監視: 同族補償率 ${pg.paralogCompensationPct ?? 0}% (${pg.crisprKnockoutStrategy || "-"}) · ` +
    `[3] 4群CRISPRレスキュー検出力(非心t・df補正): 80% n=${pw.minUnitsPerArmPower80Pct ?? 3}/群, 90% n=${pw.minUnitsPerArmPower90Pct ?? 4}/群${orthNote}`;
  pcCard.append(h, p);
  const mdStr = pc.markdownProtocol || pc.markdown;
  if (mdStr) {
    const dlRow = document.createElement("div");
    dlRow.className = "downloads";
    const safeSlug = `${pc.perturbedMirna || "mirage"}_${pc.primaryValidationTarget || "target"}`.replace(/[^a-zA-Z0-9_-]/g, "_");
    const mdBlobUrl = registerBlobUrl(new Blob([mdStr], { type: "text/markdown;charset=utf-8" }), "designer");
    const mdLink = document.createElement("a");
    mdLink.href = mdBlobUrl;
    mdLink.download = `wetlab_protocol_${safeSlug}.md`;
    mdLink.textContent = "⬇ Wet-Lab 検証プロトコル (.md)";
    const pyScript = buildReproducibilityScriptText(pc, fallbackResult);
    const pyBlobUrl = registerBlobUrl(new Blob([pyScript], { type: "text/x-python;charset=utf-8" }), "designer");
    const pyLink = document.createElement("a");
    pyLink.href = pyBlobUrl;
    pyLink.download = `reproduce_${safeSlug}.py`;
    pyLink.textContent = "⬇ 再現 Python SDK スクリプト (.py)";
    dlRow.append(mdLink, pyLink);
    const det = document.createElement("details");
    det.className = "rev-detail-drawer";
    const sum = document.createElement("summary");
    sum.textContent = "プロトコル全文（直交Arm-4変異・psiCHECK-2オリゴ・検出力表）を表示";
    const pre = document.createElement("pre");
    pre.className = "protocol-markdown-box";
    pre.textContent = mdStr;
    det.append(sum, pre);
    pcCard.append(dlRow, det);
  }
  return pcCard;
}

async function selectGeneForInteractiveProtocolCard(geneSymbol) {
  if (!geneSymbol || !state.currentJobId) return;
  const rowEl = document.getElementById(`option-gene-row-${geneSymbol}`);
  if (rowEl) {
    for (const prev of document.querySelectorAll(".sweet-spot-row")) {
      prev.classList.remove("sweet-spot-row");
    }
    rowEl.classList.add("sweet-spot-row");
  }
  const mirna = state.lastPerturbationResult?.mirna || els.optionMirna?.value || "";
  const effect = state.lastPerturbationResult?.effect || els.optionEffect?.value || "mimic_35pct";
  if (!mirna) return;
  try {
    const data = await runJsonJobWithAsyncQueue(
      "/api/options/protocol-card",
      "protocol_card",
      { jobId: state.currentJobId, mirna, effect, targetGene: geneSymbol },
      `${geneSymbol} の直交Arm-4検証プロトコル生成`,
      els.optionMessages,
    );
    const pc = data.protocolCard || data.wetlabProtocolCard || data;
    const newCard = buildProtocolCardElement(pc, state.lastPerturbationResult);
    const det = newCard.querySelector("details");
    if (det) det.open = true;
    const existing = document.getElementById("activeProtocolCardContainer");
    if (existing && existing.parentNode) {
      existing.replaceWith(newCard);
    } else if (els.validationDesignerPanel) {
      els.validationDesignerPanel.hidden = false;
      els.validationDesignerPanel.prepend(newCard);
    }
    newCard.scrollIntoView({ behavior: "smooth", block: "nearest" });
  } catch (err) {
    setOptionMessage(err.message || String(err), "error");
  }
}

function wireInteractiveGeneElement(el, geneSymbol) {
  if (!el || !geneSymbol) return;
  el.classList.add("interactive-gene-dot");
  el.setAttribute("tabindex", "0");
  el.setAttribute("role", "button");
  el.setAttribute("aria-label", `${geneSymbol}: クリックしてWet-Lab直交Arm-4プロトコルを生成`);
  el.addEventListener("click", () => selectGeneForInteractiveProtocolCard(geneSymbol));
  el.addEventListener("keydown", (ev) => {
    if (ev.key === "Enter" || ev.key === " ") {
      ev.preventDefault();
      selectGeneForInteractiveProtocolCard(geneSymbol);
    }
  });
}

const PHENOMENON_SPLIT_META = {
  all: { label: "すべて", shortTag: "ALL" },
  phenomenon_1_ago2_hijack_derepression: {
    label: "① 非直接標的の上昇（競合による脱抑制の候補）",
    shortTag: "① 脱抑制候補",
  },
  phenomenon_2_boltzmann_cooperative_steric: {
    label: "② 8–35nt Boltzmann協調・立体排他",
    shortTag: "② 協調・立体非線形",
  },
  phenomenon_3_saturation_paralog_buffering: {
    label: "③ 飽和・パラログによる緩衝候補",
    shortTag: "③ 既飽和緩衝",
  },
  phenomenon_4_apa_isoform_flip: {
    label: "④ 3′UTR APA符号/閾値反転",
    shortTag: "④ APA区間反転",
  },
  concordant_or_neutral: {
    label: "その他・変化小",
    shortTag: "その他",
  },
};

function buildTargetScanSplitViewCard(result) {
  const splitSum = result.targetscanSplitComparisonSummary;
  if (!splitSum || !Array.isArray(splitSum.rows) || !splitSum.rows.length) {
    return null;
  }
  const counts = splitSum.phenomenonCounts || {};
  const allRows = splitSum.rows;

  const card = document.createElement("div");
  card.className = "designer-card full-width ts-split-card";
  card.id = "targetscanSplitViewCard";

  const head = document.createElement("div");
  head.className = "ts-split-header";
  const verLabel = `v${state.config?.modelVersion || "1.25.6"}`;
  const h = document.createElement("h4");
  h.textContent =
    `TargetScan 8.0 (開放系・静的スコア) vs MiRAGE ${verLabel} の予測比較`;
  const sub = document.createElement("p");
  sub.className = "viz-caption";
  sub.textContent =
    `最大非線形乖離 max|Δ(MiRAGE − TargetScan)| = ${Number(splitSum.maxAbsNonlinearDeltaLog2FC || 0).toFixed(3)} log2FC · ` +
    `分類は機構仮説です。TargetScan の値はスコアからの近似で、実測値ではありません。`;
  head.append(h, sub);

  const filterBar = document.createElement("div");
  filterBar.className = "ts-filter-bar";
  filterBar.setAttribute("role", "tablist");
  filterBar.setAttribute("aria-label", "4大非線形現象フィルタ");

  const svgHost = document.createElement("div");
  svgHost.className = "ts-split-svg-host";

  let activeFilter = "all";
  const filterKeys = [
    ["all", allRows.length],
    ["phenomenon_1_ago2_hijack_derepression", counts.phenomenon_1_ago2_hijack_derepression ?? 0],
    ["phenomenon_2_boltzmann_cooperative_steric", counts.phenomenon_2_boltzmann_cooperative_steric ?? 0],
    ["phenomenon_3_saturation_paralog_buffering", counts.phenomenon_3_saturation_paralog_buffering ?? 0],
    ["phenomenon_4_apa_isoform_flip", counts.phenomenon_4_apa_isoform_flip ?? 0],
  ];

  const renderSplitSvg = () => {
    svgHost.innerHTML = "";
    const filtered = (
      activeFilter === "all"
        ? allRows
        : allRows.filter((r) => r.phenomenonClass === activeFilter)
    ).slice(0, 12);

    if (!filtered.length) {
      const emptyP = document.createElement("p");
      emptyP.className = "field-hint";
      emptyP.textContent = "この摂動条件では選択カテゴリの該当遺伝子はありません（上の他の現象タブを選択してください）。";
      svgHost.append(emptyP);
      return;
    }

    const maxAbs = Math.max(
      0.8,
      ...filtered.flatMap((r) => [
        Math.abs(Number(r.staticTargetScanLog2FC || 0)),
        Math.abs(Number(r.mirageLog2FC || 0)),
        Math.abs(Number(r.isoformMinLog2FC || 0)),
        Math.abs(Number(r.isoformMaxLog2FC || 0)),
      ]),
    );
    const W = 780;
    const headerH = 28;
    const rowH = 26;
    const H = headerH + filtered.length * rowH + 10;

    const tsZeroX = 250;
    const tsHalfW = 78;
    const mrZeroX = 468;
    const mrHalfW = 92;
    const scaleTs = (v) => tsZeroX + (Math.max(-maxAbs, Math.min(maxAbs, v)) / maxAbs) * tsHalfW;
    const scaleMr = (v) => mrZeroX + (Math.max(-maxAbs, Math.min(maxAbs, v)) / maxAbs) * mrHalfW;

    const svg = svgEl("svg", {
      viewBox: `0 0 ${W} ${H}`,
      class: "viz-svg ts-split-svg",
      role: "img",
      "aria-label": `TargetScan 8.0 vs MiRAGE ${verLabel} side-by-side diverging log2FC comparison`,
    });

    // Column headers & zero axes
    svg.append(
      svgEl("text", { x: 8, y: 18, class: "svg-axis-title" }, "遺伝子 / 非線形現象区分"),
      svgEl("text", { x: tsZeroX, y: 18, "text-anchor": "middle", class: "svg-axis-title" }, "TargetScan 8.0 (開放系・静的)"),
      svgEl("text", { x: mrZeroX, y: 18, "text-anchor": "middle", class: "svg-axis-title" }, `MiRAGE ${verLabel} (閉鎖系・校正制御LFC)`),
      svgEl("text", { x: 580, y: 18, class: "svg-axis-title" }, "Δ非線形差 & チャネル帰属"),
      svgEl("line", { x1: tsZeroX, y1: headerH - 4, x2: tsZeroX, y2: H - 6, class: "ts-zero-axis" }),
      svgEl("line", { x1: mrZeroX, y1: headerH - 4, x2: mrZeroX, y2: H - 6, class: "ts-zero-axis" }),
    );

    filtered.forEach((r, idx) => {
      const yTop = headerH + idx * rowH;
      const yMid = yTop + 13;
      const pMeta = PHENOMENON_SPLIT_META[r.phenomenonClass] || PHENOMENON_SPLIT_META.concordant_or_neutral;
      const tsVal = Number(r.staticTargetScanLog2FC || 0);
      const mrVal = Number(r.mirageLog2FC || 0);
      const dVal = Number(r.deltaNonlinearLog2FC || 0);

      if (idx % 2 === 1) {
        svg.append(svgEl("rect", { x: 2, y: yTop + 1, width: W - 4, height: rowH - 2, rx: 4, class: "ts-row-stripe" }));
      }

      const geneTxt = svgEl(
        "text",
        { x: 8, y: yMid + 4, class: "svg-gene-tag" },
        `${r.Gene_Symbol} · ${pMeta.shortTag}`,
      );
      wireInteractiveGeneElement(geneTxt, r.Gene_Symbol);
      svg.append(geneTxt);

      // Left Track: Static TargetScan 8.0
      if (Math.abs(tsVal) < 0.005 && Math.abs(mrVal) >= 0.12) {
        svg.append(
          svgEl(
            "text",
            { x: tsZeroX, y: yMid + 4, "text-anchor": "middle", class: "ts-blindspot-label" },
            "0.00 (結合部位なし・盲点)",
          ),
        );
      } else {
        const x1 = Math.min(tsZeroX, scaleTs(tsVal));
        const bw = Math.max(2, Math.abs(scaleTs(tsVal) - tsZeroX));
        svg.append(
          svgEl("rect", { x: x1.toFixed(1), y: yTop + 6, width: bw.toFixed(1), height: 13, rx: 3, class: "ts-bar-static" }),
          svgEl(
            "text",
            {
              x: (tsVal <= 0 ? x1 - 4 : x1 + bw + 4).toFixed(1),
              y: yMid + 4,
              "text-anchor": tsVal <= 0 ? "end" : "start",
              class: "svg-label",
            },
            tsVal.toFixed(2),
          ),
        );
      }

      // Right Track: MiRAGE v1.23.3 + Isoform [min, max] whisker
      const isoLo = Number(r.isoformMinLog2FC ?? mrVal);
      const isoHi = Number(r.isoformMaxLog2FC ?? mrVal);
      if (Math.abs(isoHi - isoLo) > 0.01) {
        svg.append(
          svgEl("line", {
            x1: scaleMr(isoLo).toFixed(1),
            y1: yMid,
            x2: scaleMr(isoHi).toFixed(1),
            y2: yMid,
            class: "ts-whisker-line",
          }),
        );
      }
      const mx1 = Math.min(mrZeroX, scaleMr(mrVal));
      const mbw = Math.max(2.5, Math.abs(scaleMr(mrVal) - mrZeroX));
      svg.append(
        svgEl("rect", {
          x: mx1.toFixed(1),
          y: yTop + 6,
          width: mbw.toFixed(1),
          height: 13,
          rx: 3,
          class: mrVal >= 0 ? "ts-bar-mirage-up" : "ts-bar-mirage-down",
        }),
        svgEl(
          "text",
          {
            x: (mrVal < 0 ? mx1 - 4 : mx1 + mbw + 4).toFixed(1),
            y: yMid + 4,
            "text-anchor": mrVal < 0 ? "end" : "start",
            class: "svg-label",
          },
          `${mrVal >= 0 ? "+" : ""}${mrVal.toFixed(2)}`,
        ),
      );

      // Rightmost: Delta + Theorem Sign Guarantee + Dominant Causal Channel
      const robBadge =
        r.isoformSignStatus === "sign_flip_confirmed"
          ? "⚠APA符号反転"
          : r.isoformDirectionRobust === true
            ? "✓符号保証"
            : "";
      const chParts = [];
      if (Math.abs(r.directChannelLog2FC) >= 0.02) chParts.push(`直${r.directChannelLog2FC >= 0 ? "+" : ""}${r.directChannelLog2FC.toFixed(2)}`);
      if (Math.abs(r.ago2EvictionChannelLog2FC) >= 0.02) chParts.push(`競合${r.ago2EvictionChannelLog2FC >= 0 ? "+" : ""}${r.ago2EvictionChannelLog2FC.toFixed(2)}`);
      if (Math.abs(r.nonlinearCooperativeChannelLog2FC) >= 0.02) chParts.push(`協調${r.nonlinearCooperativeChannelLog2FC >= 0 ? "+" : ""}${r.nonlinearCooperativeChannelLog2FC.toFixed(2)}`);
      const summaryTxt = `Δ=${dVal >= 0 ? "+" : ""}${dVal.toFixed(2)} ${robBadge} ${chParts.length ? `[${chParts.join(" / ")}]` : ""}`.trim();
      svg.append(svgEl("text", { x: 580, y: yMid + 4, class: "svg-label" }, summaryTxt));
    });

    svgHost.append(svg);
  };

  for (const [fKey, cntVal] of filterKeys) {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = `ts-filter-pill ${fKey === activeFilter ? "active" : ""}`;
    btn.textContent = `${PHENOMENON_SPLIT_META[fKey].label} (${cntVal})`;
    btn.addEventListener("click", () => {
      activeFilter = fKey;
      for (const b of filterBar.querySelectorAll(".ts-filter-pill")) {
        b.classList.remove("active");
      }
      btn.classList.add("active");
      renderSplitSvg();
    });
    filterBar.append(btn);
  }

  renderSplitSvg();
  card.append(head, filterBar, svgHost);
  return card;
}

/* Validation Candidate Renderer */
function renderValidationDesigner(result) {
  if (!els.validationDesignerPanel) return;
  revokeBlobBucket("designer");
  els.validationDesignerPanel.innerHTML = "";
  const cards = [];

  const splitViewCard = buildTargetScanSplitViewCard(result);
  if (splitViewCard) {
    cards.push(splitViewCard);
  }

  if (result.paralogDiagnostics && result.paralogDiagnostics.intactSiblingCount > 0 && !result.perturbFamily) {
    const pd = result.paralogDiagnostics;
    const ratioVal = pd.residualFamilyWeightRatio ?? pd.paralogCompensationIndex ?? 0;
    const pciPct = Math.round(ratioVal * 1000) / 10;
    const alertBox = document.createElement("div");
    alertBox.className = `designer-card paralog-${pd.compensationRisk}`;
    const h = document.createElement("h4");
    h.textContent = `残存ファミリーAGO2重み比: ${pciPct}% (同一Seed未変動メンバー ${pd.intactSiblingCount}種)`;
    const meterWrap = document.createElement("div");
    meterWrap.className = "meter-wrap";
    const prog = document.createElement("progress");
    prog.className = `carte-meter ${pd.compensationRisk === "high" ? "danger" : "warn"}`;
    prog.max = 100;
    prog.value = Math.min(100, pciPct);
    const pctSpan = document.createElement("span");
    pctSpan.textContent = `${pciPct}%`;
    meterWrap.append(prog, pctSpan);
    const p = document.createElement("p");
    p.textContent = pd.recommendation;
    alertBox.append(h, meterWrap, p);
    cards.push(alertBox);
  }

  if (result.locusContributionDiagnostics) {
    const ld = result.locusContributionDiagnostics;
    const statArms = Object.entries(ld.statisticalInterval95ByArm || {})
      .filter(([, b]) => b && typeof b.lower95 === "number")
      .map(([arm, b]) => `${arm.split("-").at(-1)}鎖 統計95%区間 [${b.lower95}, ${b.upper95}]`)
      .join(" / ");
    const gridSharesArr = ld.evaluatedGridShares || [];
    const gridPtCnt = ld.evaluatedGridPointCount ?? gridSharesArr.length ?? 0;
    const sensArms = Object.entries(ld.sensitivityShareBoundsByArm || {})
      .filter(([, b]) => b && typeof b.minDeletedShare === "number")
      .map(([arm, b]) => {
        const shares = b.evaluatedGridShares || gridSharesArr;
        const sharesTxt = shares.length ? ` [評価分率: ${shares.join(", ")}]` : "";
        return `${arm.split("-").at(-1)}鎖 感度区間 [${b.minDeletedShare}, ${b.maxDeletedShare}] (${shares.length || gridPtCnt || "-"}点評価${sharesTxt})`;
      })
      .join(" / ");
    if (statArms || sensArms) {
      const locBox = document.createElement("div");
      locBox.className = "designer-card full-width";
      const h = document.createElement("h4");
      h.textContent = `重複遺伝子座寄与率：統計区間と感度グリッド (${gridPtCnt || "-"}点) の分離診断`;
      const p = document.createElement("p");
      p.textContent =
        `推定根拠: ${ld.locusShareBasis || "-"} · ${statArms || "統計区間: 反対鎖リードなし"} · ${sensArms || "-"} · ` +
        `方向一貫直接標的 ${ld.locusDirectionRobustDirectTargetCount ?? 0}/${result.sampleExpressedTargetCount ?? "-"}件 ` +
        `(中間点を含む符号反転: ${ld.interiorSignFlipDirectTargetCount ?? 0}件)`;
      locBox.append(h, p);
      cards.push(locBox);
    }
  }

  if (result.channelPhysicalDeltas && result.channelPhysicalDeltas.perturbed) {
    const cpd = result.channelPhysicalDeltas;
    const stageLabels = {
      total_mature_mirna: "Stage 1: 総成熟miRNA量 (上下対称飽和装填 R^0.72)",
      ago2_loaded_guide: "Stage 2: AGO2装填済みガイド量",
      target_accessible_guide: "Stage 3: 標的結合可能なガイド比 (AGO2装填保持・立体阻害)",
    };
    const stgTxt = stageLabels[result.perturbationStage] || result.perturbationStage || "-";
    const fmtD = (v) => (typeof v === "number" ? `${v >= 0 ? "+" : ""}${v.toFixed(6)}` : "0");
    const physCard = document.createElement("div");
    physCard.className = "designer-card full-width";
    const h = document.createElement("h4");
    h.textContent = `閉鎖系AGO2質量保存則レジャー & 反実仮想帰属（${stgTxt}）`;
    const dPertBound = Number(cpd.perturbed?.deltaBoundAgo2PerMrna || 0);
    const dSibBound = Number(cpd.sibling?.deltaBoundAgo2PerMrna || 0);
    const dOthBound = Number(cpd.other?.deltaBoundAgo2PerMrna || 0);
    const dPertFree = Number(cpd.perturbed?.deltaFreeAgo2PerMrna || 0);
    const dSibFree = Number(cpd.sibling?.deltaFreeAgo2PerMrna || 0);
    const dOthFree = Number(cpd.other?.deltaFreeAgo2PerMrna || 0);
    const dEndoBound = dSibBound + dOthBound;
    const dTotFree = dPertFree + dSibFree + dOthFree;
    const dTotAcc =
      Number(cpd.perturbed?.deltaAccessibleAgo2PerMrna || 0) +
      Number(cpd.sibling?.deltaAccessibleAgo2PerMrna || 0) +
      Number(cpd.other?.deltaAccessibleAgo2PerMrna || 0);
    const p = document.createElement("p");
    p.textContent =
      `[保存則恒等式] Δ外来直接結合(${fmtD(dPertBound)}) + Δ内在性ガイド駆逐(${fmtD(dEndoBound)}) + Δ遊離AGO2(${fmtD(dTotFree)}) ≡ Δ総結合可能AGO2(${fmtD(dTotAcc)} / mRNA) · ` +
      `操作ガイド [装填Δ=${fmtD(cpd.perturbed.deltaLoadedAgo2PerMrna)}, 結合可能Δ=${fmtD(cpd.perturbed.deltaAccessibleAgo2PerMrna)}, 自由Δ=${fmtD(cpd.perturbed.deltaFreeAgo2PerMrna)}, 標的占有Δ=${fmtD(cpd.perturbed.deltaBoundAgo2PerMrna)}] · ` +
      `他miRNA群 [装填Δ=${fmtD(cpd.other.deltaLoadedAgo2PerMrna)}, 自由Δ=${fmtD(cpd.other.deltaFreeAgo2PerMrna)}, 標的占有Δ=${fmtD(cpd.other.deltaBoundAgo2PerMrna)}]（他ガイド占有不変なら競合解放log2FC=0を厳密保証）`;
    physCard.append(h, p);
    cards.push(physCard);
  }

  if (result.doseRangeStability && result.doseRangeStability.applicable) {
    const ds = result.doseRangeStability;
    const doseCard = document.createElement("div");
    doseCard.className = "designer-card";
    const h = document.createElement("h4");
    const gridTxt = Array.isArray(ds.evaluatedDoseGridShares)
      ? ds.evaluatedDoseGridShares.map((s) => `${Math.round(Number(s) * 100)}%`).join("/")
      : "5%–50%";
    h.textContent = `外因性装填シェア [${gridTxt}] 用量安定性診断`;
    const p = document.createElement("p");
    p.textContent =
      `処置後AGO2-IP未実測のため絶対効果量倍率は ${ds.medianEffectScaleRatio_50pct_over_5pct ?? "-"}× 変動しますが、` +
      `変動遺伝子の符号一致率 ${ds.shiftedGeneSignConsistentPct ?? 100}% (中間点符号反転 ${ds.interiorSignFlipGeneCount ?? 0}件) · ` +
      `順位相関 ρ=${ds.spearmanRankCorrelation_5pct_vs_50pct ?? "-"} · ` +
      `Top20両端共通=${ds.top20StableAcross5To50Count ?? "-"}件 / 全点共通=${ds.top20StableAcrossAllGridPointsCount ?? "-"}件`;
    doseCard.append(h, p);
    if (ds.recommendedSweetSpotSharePct != null) {
      const swBadge = document.createElement("div");
      swBadge.className = `sweetspot-badge ${ds.specificityRegimeLabel === "optimal_specificity_window" ? "optimal" : "caution"}`;
      swBadge.textContent =
        `🎯 創発的CVaR特異性スイートスポット推奨装填シェア: ${ds.recommendedSweetSpotSharePct}% ` +
        `(S₁=${ds.specificityIndexAtSweetSpotLog2FC ?? "-"} log2FC · nM換算は多ドナー滴定で決定)`;
      doseCard.append(swBadge);
    }
    cards.push(doseCard);
  }

  if (
    result.isoformCooccurrenceSummary &&
    (Number(result.isoformCooccurrenceSummary.ambiguousGeneCount || 0) > 0 ||
      Number(result.isoformCooccurrenceSummary.signFlipCount || 0) > 0 ||
      Number(result.isoformCooccurrenceSummary.candidateInclusionFlipCount1_5x || 0) > 0 ||
      Number(result.isoformCooccurrenceSummary.indeterminateRobustnessGeneCount || 0) > 0)
  ) {
    const ic = result.isoformCooccurrenceSummary;
    const isoCard = document.createElement("div");
    isoCard.className = "designer-card full-width";
    const h = document.createElement("h4");
    const layerLabel =
      (result.candidateTableEffectLayer || ic.candidateTableEffectLayer) === "total_with_tf_cascade"
        ? "TF伝播込み総効果（一次MRE境界もCSV併記）"
        : "一次MRE効果";
    h.textContent = `3′UTR構成・結合親和性の不確実性診断 (${ic.ambiguousGeneCount ?? 0}遺伝子 · 候補判定層: ${layerLabel})`;
    const p = document.createElement("p");
    const topGuar = ic.topAmbiguousGenes?.[0]?.boundGuarantee || "";
    const topScope = ic.topAmbiguousGenes?.[0]?.boundScope || ic.defaultBoundScope || "";
    const guarLabel = ISOFORM_BOUND_GUARANTEE_LABELS[topGuar] || topGuar || "共通構成境界";
    const scopeLabel = ISOFORM_BOUND_SCOPE_LABELS[topScope] || topScope || "-";
    p.textContent =
      `仮定=${ic.isoformCooccurrenceAssumption} (${guarLabel} · ${scopeLabel}) · 最大log2FC区間幅 ${ic.maxLog2fcBoundWidth ?? 0} · ` +
      `符号反転 ${ic.signFlipCount ?? 0}件 · 1.5×候補採否変化 ${ic.candidateInclusionFlipCount1_5x ?? 0}件 · ` +
      `判定不能 ${ic.indeterminateRobustnessGeneCount ?? 0}件`;
    if (ic.timeScope === "finite_time_conditional_envelopes") {
      p.textContent += "。指定時点の範囲には未確認の値も含まれます。区間がゼロを含むだけでは符号反転を確認できません。";
    }
    isoCard.append(h, p);
    const topAmb = Array.isArray(ic.topAmbiguousGenes) ? ic.topAmbiguousGenes : [];
    if (topAmb.length > 0) {
      const navWrap = document.createElement("div");
      navWrap.className = "zero-reason-strip";
      for (const gItem of topAmb.slice(0, 12)) {
        const gSym = gItem.Gene_Symbol;
        if (!gSym) continue;
        const navBtn = document.createElement("button");
        navBtn.type = "button";
        navBtn.className = "zero-reason-pill";
        const sBadge =
          gItem.signStatus === "sign_flip_confirmed"
            ? "符号反転"
            : gItem.signStatus === "unresolved"
              ? "符号保留"
              : "同一符号";
        const cBadge =
          ISOFORM_CANDIDATE_1_5X_STATUS_LABELS[gItem.candidate1_5xStatus] || gItem.candidate1_5xStatus || "-";
        const loTxt = typeof gItem.minLog2FC === "number" ? gItem.minLog2FC.toFixed(3) : "-";
        const hiTxt = typeof gItem.maxLog2FC === "number" ? gItem.maxLog2FC.toFixed(3) : "-";
        navBtn.textContent = `${gSym} [${loTxt}, ${hiTxt}] (${sBadge} · ${cBadge}) → 表へ移動`;
        navBtn.addEventListener("click", () => {
          const targetRow = document.getElementById(`option-gene-row-${gSym}`);
          if (targetRow) {
            els.optionTableWrap.hidden = false;
            targetRow.scrollIntoView({ behavior: "smooth", block: "center" });
            targetRow.classList.add("sweet-spot-row");
          }
        });
        navWrap.append(navBtn);
      }
      isoCard.append(navWrap);
      const witnessGrid = document.createElement("div");
      witnessGrid.className = "witness-minibar-list";
      for (const gItem of topAmb.slice(0, 6)) {
        const wRow = document.createElement("div");
        wRow.className = "witness-minibar-row";
        const wLbl = document.createElement("span");
        wLbl.className = "witness-gene-label";
        wLbl.textContent = gItem.Gene_Symbol || "-";
        wRow.append(wLbl, buildConstructiveWitnessMiniBarSvg(gItem));
        if (gItem.apaDisambiguationQpcrAssay) {
          const aq = gItem.apaDisambiguationQpcrAssay;
          const aqNote = document.createElement("span");
          aqNote.className = "apa-qpcr-chip";
          aqNote.textContent =
            `RT-qPCR決着: ψ*=${Number(aq.criticalDistalUsageRatioPsiStar).toFixed(2)} ` +
            `(ΔCt*=${Number(aq.criticalCorrectedDeltaCtStar).toFixed(2)}, 遠位${aq.distalExtendedAmpliconWindow1Based?.[0]}nt〜)`;
          wRow.append(aqNote);
        }
        witnessGrid.append(wRow);
      }
      isoCard.append(witnessGrid);
    }
    cards.push(isoCard);
  }

  if (result.counterfactualEquilibriumSummary) {
    const cf = result.counterfactualEquilibriumSummary;
    if (cf.counterfactualEquilibriumMode && cf.counterfactualEquilibriumMode !== "fixed_equilibrium_activity") {
      const cfCard = document.createElement("div");
      cfCard.className = "designer-card";
      const h = document.createElement("h4");
      h.textContent = `反実仮想平衡再計算 (${cf.counterfactualEquilibriumMode})`;
      const p = document.createElement("p");
      const occPct = typeof cf.maxCounterfactualCellularAgo2OccupancyFraction === "number"
        ? `${(cf.maxCounterfactualCellularAgo2OccupancyFraction * 100).toFixed(2)}%`
        : "-";
      const excessTxt = typeof cf.virtualExcessAgo2FractionOverCellularCapacity === "number" && cf.virtualExcessAgo2FractionOverCellularCapacity > 0
        ? ` · ⚠仮想超過AGO2: +${(cf.virtualExcessAgo2FractionOverCellularCapacity * 100).toFixed(2)}%`
        : "";
      p.textContent =
        `介入段階: ${cf.counterfactualInterventionStage || "-"} · 反実仮想内最大細胞AGO2装填率: ${occPct}${excessTxt} · ` +
        `独立再計算残差 max|ε|=${cf.maxEmpiricalReconstructionResidualLog2FC ?? 0}`;
      cfCard.append(h, p);
      cards.push(cfCard);
    }
  }

  const vr = result.validationRecommendations;
  if (vr) {
    const groups = [
      ["reporterPositiveControls", "検証候補：3′UTRレポーター / qPCR 陽性対照", "headroom"],
      ["phenotypeDriverCandidates", "検証候補：表現型関連因子 (TF・制御因子)", "fold"],
      ["saturatedCautionTargets", "既飽和ターゲット注意 (Mimicより阻害向き)", "saturation"],
      ["competitionOffTargetMonitors", "AGO2競合・間接変動モニター候補", "fold"],
    ];
    for (const [key, title, meterMode] of groups) {
      const items = vr[key] || [];
      if (!items.length) continue;
      const box = document.createElement("div");
      box.className = "designer-card";
      const h = document.createElement("h4");
      h.textContent = title;
      const ul = document.createElement("ul");
      ul.className = "carte-list";
      for (const item of items) {
        const li = document.createElement("li");
        li.className = "carte-row";
        const gSpan = document.createElement("span");
        gSpan.className = "carte-gene";
        gSpan.textContent = `${item.Gene_Symbol} (${item.direction === "up" ? "↑" : "↓"}${item.fold_change}×)`;
        const tpmSpan = document.createElement("span");
        tpmSpan.textContent = `TPM ${item.dataA_tpm}`;
        const mWrap = document.createElement("div");
        mWrap.className = "meter-wrap";
        const prog = document.createElement("progress");
        prog.className = `carte-meter ${meterMode === "saturation" ? "warn" : ""}`;
        prog.max = 100;
        if (meterMode === "saturation") {
          prog.value = Math.min(100, Number(item.baseline_saturation_pct || 0));
          const lbl = document.createElement("span");
          lbl.textContent = `占有${item.baseline_saturation_pct}%`;
          mWrap.append(prog, lbl);
        } else if (meterMode === "headroom") {
          const hrPct = Math.min(100, Math.round((Number(item.repression_headroom_fold || 1) / 5.0) * 100));
          prog.value = hrPct;
          const lbl = document.createElement("span");
          lbl.textContent = `余地${item.repression_headroom_fold}×`;
          mWrap.append(prog, lbl);
        } else {
          prog.value = Math.min(100, Math.round(Math.min(4, Number(item.fold_change || 1)) * 25));
          const lbl = document.createElement("span");
          lbl.textContent = `R=${item.correction_R}`;
          mWrap.append(prog, lbl);
        }
        li.append(gSpan, tpmSpan, mWrap);
        ul.append(li);
      }
      box.append(h, ul);
      cards.push(box);
    }
  }

  if (result.wetlabProtocolCard && typeof result.wetlabProtocolCard === "object") {
    cards.push(buildProtocolCardElement(result.wetlabProtocolCard, result));
  }

  if (cards.length) {
    els.validationDesignerPanel.append(...cards);
    els.validationDesignerPanel.hidden = false;
  } else {
    els.validationDesignerPanel.hidden = true;
  }
}

function renderDoseResponseResult(result) {
  if (els.vizBentoGrid) {
    els.vizBentoGrid.innerHTML = "";
    els.vizBentoGrid.append(buildDoseResponseSvgCard(result));
    els.vizBentoGrid.hidden = false;
  }
  if (!els.validationDesignerPanel) return;
  els.validationDesignerPanel.innerHTML = "";
  els.validationDesignerPanel.hidden = false;
  els.optionTableWrap.hidden = true;

  const runTag = result.optionRunId ? ` [${result.optionRunId.slice(0, 6)}]` : "";
  if (result.provenanceFile) {
    addDownloadLink(els.optionDownloads, result.provenanceFile, `${result.mirna}${runTag}: 用量解析 Provenance JSON`);
  }
  addDownloadLink(els.optionDownloads, result.file, `${result.mirna}${runTag}: Mimic用量反応 CSV`);
  els.optionMessages.innerHTML = "";
  for (const w of result.warnings || []) {
    const wNode = document.createElement("div");
    wNode.className = "message warn";
    wNode.textContent = w;
    els.optionMessages.append(wNode);
  }
  const best = result.recommendedSweetSpot;
  const hasBest = Boolean(best && typeof best.occupancyPct === "number");
  const drHash = (result.executedEffectiveModelConfigHash || result.effectiveModelConfigHash || "").replace(/^sha256:/, "").slice(0, 12);
  const drMaturity = VALIDATION_MATURITY_LABELS[result.validationMaturityTier] || "探索的モデル内部感度指標（実験濃度nM未校正）";
  const banner = document.createElement("div");
  if (hasBest) {
    const calAudit = result.experimentalDoseCalibrationAudit || {};
    const recByTgt = calAudit.recommendationByTarget || {};
    const donorSum = best.perDonorDoseSummary || {};
    const donorSpanTxt =
      Array.isArray(donorSum.donorDoseRangeNm) && donorSum.donorDoseRangeNm.length === 2
        ? ` [ドナー別推定幅 ${donorSum.donorDoseRangeNm[0]}〜${donorSum.donorDoseRangeNm[1]} nM]`
        : "";
    const rnaStatus = {
      calibrated_on_matched_panel: "RNA応答は同じ標的パネルで校正済み",
      target_panel_unverified: "実測とモデルのRNA標的パネルは照合未完了",
      estimand_or_panel_mismatch: "RNAの集計法または標的パネルが異なるため校正不可",
      heldout_validation_not_passed: "RNA応答の保留検証は未達"
    }[calAudit.rnaResponseCalibrationStatus];
    if (rnaStatus) {
      const note = document.createElement("p");
      note.textContent = rnaStatus;
      els.validationDesignerPanel.append(note);
    }
    const newDonorOk = Boolean(recByTgt.newUnseenDonor?.canRecommendSingleConcentrationNm ?? calAudit.canRecommendSingleConcentrationNm);
    const hasIdentifiedDonors = Number(recByTgt.newUnseenDonor?.identifiedDonors ?? calAudit.perDonorDoseSummary?.nIndependentDonors ?? 0) >= 1;
    const calTag =
      newDonorOk && typeof result.recommendedExperimentalConcentrationNm === "number"
        ? `保留ドナーLODO交差検証合格 ${result.recommendedExperimentalConcentrationNm} nM${donorSpanTxt}`
        : !hasIdentifiedDonors && result.experimentalConcentrationCalibrated && typeof result.recommendedExperimentalConcentrationNm === "number"
          ? `均一細胞株3段階校正 ${result.recommendedExperimentalConcentrationNm} nM`
          : typeof result.cohortMeanConcentrationEstimateNm === "number"
            ? `ドナー間異質性のため単一nM推奨不可 [コホート平均参考 ${result.cohortMeanConcentrationEstimateNm} nM · 新規ドナーは3点パイロット滴定]${donorSpanTxt}`
            : typeof result.recommendedConcentrationLowerBoundNm === "number"
              ? `飽和域のため単一推奨nMなし (片側下限 ≥ ${result.recommendedConcentrationLowerBoundNm} nM)`
              : calAudit.forwardResponseCalibrated
                ? "順方向応答は整合・逆推定識別性不足のため単一推奨nMなし"
                : result.experimentalConcentrationCalibrated
                  ? "実測検証範囲外の点は外挿として推奨nMから除外"
                  : "実験モル濃度nM未校正";
    banner.className = (newDonorOk || (!hasIdentifiedDonors && result.experimentalConcentrationCalibrated && typeof result.recommendedExperimentalConcentrationNm === "number")) ? "message ok" : "message warn";
    banner.textContent = `${result.mirna} 推奨モデル供給シェア (${drMaturity}${drHash ? ` · cfg:${drHash}` : ""}): ${best.occupancyPct}% [活性AGO2内 ${best.realizedActiveAgo2Pct ?? "-"}% / 結合RISC内 ${best.realizedMatchedRiscPct ?? "-"}% · ${calTag}] (全発現直接標的中央値低下 ${best.medianAllDirectFoldDrop ?? "-"}×・平均低下 ${best.meanDirectFoldDrop}×・抑制標的割合 ${best.repressedDirectTargetFractionPct ?? "-"}%・直接≥1.5倍低下 ${best.directDown1_5x}件・非標的AGO2競合≥1.5倍上昇 ${best.indirectAgo2HijackUp1_5x}件)`;
  } else {
    banner.className = "message warn";
    banner.textContent = `${result.mirna} 推奨モデル供給シェア (${drMaturity}${drHash ? ` · cfg:${drHash}` : ""}): 算出不可 — ${result.recommendationReason || "直接標的の応答が観察されないため推奨値を算出できません。"}`;
  }
  els.optionMessages.prepend(banner);

  const card = document.createElement("div");
  card.className = "designer-card full-width";
  const h = document.createElement("h4");
  h.textContent = `${result.mirna} 重みシェア別サマリー表 (全発現直接標的 ${result.curve?.[0]?.directTargetCount ?? 0}件分母)`;
  const tbl = document.createElement("table");
  tbl.innerHTML = `
    <thead>
      <tr>
        <th>投入重みシェア</th>
        <th>活性AGO2 / 結合RISC%</th>
        <th>実験濃度校正 (nM)</th>
        <th>全直接標的 中央値 / 平均低下</th>
        <th>抑制標的割合 (%)</th>
        <th>直接 ≥1.5× 低下</th>
        <th>非標的 ≥1.5× 上昇 (中央値|LFC|)</th>
        <th>特異性スコア</th>
      </tr>
    </thead>
  `;
  const tbody = document.createElement("tbody");
  for (const row of result.curve || []) {
    const tr = document.createElement("tr");
    const isBestRow = hasBest && row.occupancyPct === best.occupancyPct;
    if (isBestRow) {
      tr.className = "sweet-spot-row";
    }
    const nmText =
      typeof row.experimentalConcentrationNm === "number"
        ? `${row.experimentalConcentrationNm} nM (実測3段階・逆推定検証域内)`
        : row.concentrationCalibrationStatus === "cohort_mean_only_donor_heterogeneity_requires_titration" &&
            typeof row.cohortMeanConcentrationEstimateNm === "number"
          ? `単一推奨不可 [平均参考 ${row.cohortMeanConcentrationEstimateNm} nM · 3点滴定推奨]`
          : row.concentrationCalibrationStatus === "unreachable_above_max_tested_dose_one_sided_bound" &&
              typeof row.oneSidedConcentrationLowerBoundNm === "number"
            ? `到達不可 [実測最大 ≥ ${row.oneSidedConcentrationLowerBoundNm} nM 超]`
            : typeof row.oneSidedConcentrationLowerBoundNm === "number"
              ? `≥ ${row.oneSidedConcentrationLowerBoundNm} nM (飽和域・片側下限)`
              : row.isExtrapolatedConcentration && typeof row.extrapolatedConcentrationEstimateNm === "number"
                ? `NA [外挿参考 ${row.extrapolatedConcentrationEstimateNm} nM]`
                : "未校正";
    for (const val of [
      `${row.occupancyPct}%${isBestRow ? " (推奨)" : ""}`,
      `${row.realizedActiveAgo2Pct ?? "-"}% / ${row.realizedMatchedRiscPct ?? "-"}%`,
      nmText,
      `${row.medianAllDirectFoldDrop ?? "-"}× / ${row.meanDirectFoldDrop}×`,
      `${row.repressedDirectTargetFractionPct ?? 0}% (${row.repressedDirectTargetCount ?? 0}/${row.directTargetCount ?? 0})`,
      `${row.directDown1_5x} (${row.directDown1_5xPct ?? 0}%)`,
      `${row.indirectAgo2HijackUp1_5x} (${row.medianNonTargetAbsLog2FC ?? 0})`,
      row.sweetSpotScore,
    ]) {
      const td = document.createElement("td");
      td.textContent = val;
      tr.append(td);
    }
    tbody.append(tr);
  }
  tbl.append(tbody);
  card.append(h, tbl);
  els.validationDesignerPanel.append(card);
}

function renderReverseMirageResult(result) {
  if (els.vizBentoGrid) {
    els.vizBentoGrid.innerHTML = "";
    const barCard = buildReverseDriversSvgCard(result);
    if (barCard) {
      els.vizBentoGrid.append(barCard);
      els.vizBentoGrid.hidden = false;
    } else {
      els.vizBentoGrid.hidden = true;
    }
  }
  if (!els.validationDesignerPanel) return;
  els.validationDesignerPanel.innerHTML = "";
  els.validationDesignerPanel.hidden = false;
  els.optionTableWrap.hidden = true;

  const revTag = result.optionRunId ? ` [${result.optionRunId.slice(0, 6)}]` : "";
  if (result.provenanceFile) {
    addDownloadLink(els.optionDownloads, result.provenanceFile, `Reverse MiRAGE${revTag}: Provenance JSON`);
  }
  if (result.allHypothesesFile) {
    addDownloadLink(
      els.optionDownloads,
      result.allHypothesesFile,
      `Reverse MiRAGE${revTag}: 方向別全仮説 CSV (全${result.allHypothesesRowCount ?? "-"}行)`,
    );
  }
  addDownloadLink(
    els.optionDownloads,
    result.familyRankingFile || result.file,
    `Reverse MiRAGE${revTag}: family代表ランキング CSV (全${result.familyRankingRowCount ?? result.candidatesEvaluated ?? "-"}行)`,
  );
  els.optionMessages.innerHTML = "";
  const top1 = result.topDrivers?.[0];
  const obsProv = result.observedInputProvenance || {};
  const inputModeLabels = {
    single_sample_tpm: `発現表 (${obsProv.selectedValueColumn || "-"} · ${(obsProv.detectedInputUnit || "tpm").toUpperCase()})`,
    tpm_with_se: "発現表 + SE",
    effect_size_and_se: "差次発現表 (log2FC + SE)",
    multi_replicate_matrix: "反復発現行列 (デザイン対応表)",
  };
  const inputModeText = inputModeLabels[result.statisticalInputMode] || result.statisticalInputMode || "発現表";
  const permSum = result.permutationDesignSummary;
  const estimable = result.estimableTreatmentContrast !== false;
  const isZeroUnitDfDescriptive =
    result.designIdentifiability === "pseudoreplicated_single_unit_per_group" ||
    result.designIdentifiability === "pseudoreplicated_single_paired_unit" ||
    result.designIdentifiability === "zero_unit_residual_df_descriptive_only";
  const hasPermSummary = Boolean(permSum && permSum.minAchievablePermutationP !== null && permSum.minAchievablePermutationP !== undefined);
  const unitHeadline = permSum?.independentUnitsSummary || "単一表 (反復なし)";
  const reqPermTxt = permSum?.requestedPermutations ? `要求${permSum.requestedPermutations}回` : "自動";
  const hypCntTxt = permSum?.directionalHypothesesTested ?? result.allHypothesesRowCount ?? "-";
  const minQTxt = permSum?.minSingleDriverAchievablePermutationQ !== null && permSum?.minSingleDriverAchievablePermutationQ !== undefined
    ? `, 単一仮説最小q=${permSum.minSingleDriverAchievablePermutationQ}`
    : "";
  const permAuditDetail = hasPermSummary
    ? `置換(${permSum.mode}): ${reqPermTxt} → 実行割当 ${permSum.distinctAllocationsEvaluated}/${permSum.totalDistinctExchangeableAllocations}通り, 仮説数=${hypCntTxt}, 到達可能最小p=${permSum.minAchievablePermutationP}${minQTxt}`
    : !estimable
      ? `デザイン識別性: 推定不能 (${result.designIdentifiability || "unestimable"})`
      : "置換検定: 反復なし (解析的CAMERAのみ)";
  const scopeLabels = {
    sample_isoform_weighted: "試料別3′UTR有効率加重標的",
    reference_db_unadjusted: "参照DB標準標的全体(未補正)",
    reference_db_default: "参照DB標準標的",
  };
  const scopeText = scopeLabels[result.targetScoreScope] || result.targetScoreScope || "参照DB標準標的";
  const detailMetaLine =
    `入力形式: ${inputModeText} · 評価集合: ${scopeText} · 共通遺伝子 ${result.commonGenes}件` +
    ` [処置後0保持 ${result.measuredZeroInObserved ?? 0}件 / 対照0保持 ${result.measuredZeroInControl ?? 0}件] · ${permAuditDetail}`;
  const estimandLabels = {
    donor_population_mean: "ドナー集団への等重み平均効果",
    treated_biosample_mean: "独立処置試料への効果",
    not_applicable_no_replicates: "単一プロファイル",
  };
  const estimandTxt = estimandLabels[result.estimandMode] || result.estimandMode || "-";
  const popStatus = result.populationInferenceStatus || (estimable ? "estimable" : "unestimable");
  const isSingleProfileEnrichmentOnly = popStatus === "unestimable_without_replicates_or_se";
  const isInsufficientObservedSeCoverage = popStatus === "unestimable_insufficient_observed_se_coverage";
  const banner = document.createElement("div");
  if (isSingleProfileEnrichmentOnly || isInsufficientObservedSeCoverage) {
    banner.className = "message warn";
    const seReason = isInsufficientObservedSeCoverage
      ? "評価不能（観測SE被覆率不足のため欠測補完を行わず解析q=NA）"
      : "評価不能（反復・SEなしのため解析q=NA）";
    banner.textContent =
      `入力単位: ${unitHeadline} · 集団レベルの有意性: ${seReason} · ` +
      `プロファイル内標的濃縮 第1位: ${top1 ? `${top1.seed_family} (濃縮Z=${top1.enrichment_z_score ?? top1.concordance_z_score}, 濃縮q=${top1.within_profile_enrichment_q_value ?? "-"})` : "-"}`;
  } else if (isZeroUnitDfDescriptive) {
    banner.className = "message warn";
    banner.textContent =
      `独立単位数: ${unitHeadline} · 推定可否: 集団q=NA（プロファイル内濃縮順位のみ） · 第1位 ${top1 ? top1.seed_family : "-"} (最小置換p=${permSum?.minAchievablePermutationP ?? 0.5})`;
  } else if (!estimable) {
    banner.className = "message error";
    banner.textContent =
      `独立単位数: ${unitHeadline} · 推定可否: 推定不能（バッチ交絡または自由度不足のため集団p/q値はNA）`;
  } else if (result.significantDriverDetected && top1) {
    banner.className = "message ok";
    const basisTxt = top1.significance_basis_label || "★FDR有意";
    const permText = top1.empirical_permutation_p_value !== null && top1.empirical_permutation_p_value !== undefined
      ? `, 置換p=${top1.empirical_permutation_p_value}`
      : "";
    banner.textContent =
      `推定量: ${estimandTxt} (${unitHeadline}) · 主要結果: #1 ${top1.seed_family} [濃縮#${top1.enrichment_rank ?? 1} · ${basisTxt} · 集団解析q=${top1.analytic_q_value ?? top1.q_value}${permText}]`;
  } else {
    banner.className = "message warn";
    banner.textContent =
      `推定量: ${estimandTxt} (${unitHeadline}) · 集団レベルの有意基準 (BH-FDR q < 0.05) を満たすfamilyなし` +
      (top1 ? `（プロファイル内濃縮1位: ${top1.seed_family}, 濃縮Z=${top1.enrichment_z_score ?? top1.concordance_z_score}, 集団q=${top1.analytic_q_value ?? "NA"}）` : "");
  }
  const topDetails = document.createElement("details");
  topDetails.className = "rev-detail-drawer";
  const topSum = document.createElement("summary");
  topSum.textContent = "解析デザイン・置換解像度・ゼロ保持の詳細を表示";
  const topBody = document.createElement("div");
  topBody.className = "rev-detail-body";
  topBody.textContent = detailMetaLine;
  topDetails.append(topSum, topBody);
  els.optionMessages.append(banner, topDetails);
  for (const w of result.warnings || []) {
    const wItem = document.createElement("div");
    wItem.className = "message warn";
    wItem.textContent = w;
    els.optionMessages.append(wItem);
  }

  const sigScopeBadges = {
    both_sample_and_reference_db: "試料別・参照DBとも有意",
    sample_isoform_weighted_only: "試料別有効標的のみ有意",
    reference_db_unadjusted_only: "参照DB全体のみ有意(試料別非有意)",
  };

  const card = document.createElement("div");
  card.className = "designer-card full-width";
  const h = document.createElement("h4");
  h.textContent = `Reverse MiRAGE: 候補family結果 (代表${result.familyRankingRowCount ?? "-"}行 / 全${result.allHypothesesRowCount ?? "-"}仮説CSV出力)`;

  const kpiStrip = document.createElement("div");
  kpiStrip.className = "reverse-kpi-strip";
  const unmeasObs = Number(result.unmeasuredInObservedExcluded ?? 0);
  const unmeasCtrl = Number(result.unmeasuredInControlExcluded ?? 0);
  const unmeasRep = Number(result.unmeasuredInReplicatesExcluded ?? 0);
  const unmeasTotal = unmeasObs + unmeasCtrl + unmeasRep;
  const minTgtThresh = Number(result.minTargetCountThreshold ?? 3);
  const exclBelowMin = Number(result.excludedBelowMinTargetsFamilyCount ?? 0);
  const kpiDefs = [
    [
      `独立ドナー/単位数: ${unitHeadline}`,
      `集団推論: ${estimable && !isZeroUnitDfDescriptive ? "可能" : "不可 (記述順位のみ・q=NA)"}`,
    ],
    [
      `未測定除外遺伝子: 計 ${unmeasTotal}件`,
      `処置未記載 ${unmeasObs} / 対照未記載 ${unmeasCtrl} / 反復間欠測 ${unmeasRep} (測定0保持 ${result.measuredZeroInObserved ?? 0}件)`,
    ],
    [
      `候補採用閾値: 評価可能標的 ≥${minTgtThresh}件`,
      `閾値未満除外 ${exclBelowMin} family · 評価対象 ${result.familyRankingRowCount ?? result.candidatesEvaluated ?? 0} family`,
    ],
  ];
  for (const [titleTxt, subTxt] of kpiDefs) {
    const itemDiv = document.createElement("div");
    itemDiv.className = "reverse-kpi-item";
    const st = document.createElement("strong");
    st.textContent = titleTxt;
    const sp = document.createElement("span");
    sp.textContent = subTxt;
    itemDiv.append(st, sp);
    kpiStrip.append(itemDiv);
  }

  const tbl = document.createElement("table");
  tbl.innerHTML = `
    <thead>
      <tr>
        <th>候補family・方向</th>
        <th>プロファイル内標的濃縮順位 (濃縮Z / 濃縮q)</th>
        <th>試料・集団レベルの有意性 (集団q / 置換p)</th>
        <th>推定量・ドナー別効果・CAMERA型内部比較</th>
      </tr>
    </thead>
  `;
  const tbody = document.createElement("tbody");
  for (const row of (result.topDrivers || []).slice(0, 15)) {
    const tr = document.createElement("tr");
    if (row.is_significant) {
      tr.className = "sweet-spot-row";
    }
    const scopeBadge = sigScopeBadges[row.significance_scope_summary]
      ? ` [${sigScopeBadges[row.significance_scope_summary]}]`
      : "";
    const analyticQ = row.analytic_q_value ?? row.q_value;
    const seCovBadge = row.se_observed_targets !== undefined && row.evaluated_targets !== undefined && unitHeadline.includes("要約")
      ? ` [SE既知標的 ${row.se_observed_targets}/${row.evaluated_targets}, 背景SE ${row.background_se_coverage_pct ?? 0}%]`
      : "";
    const analyticPart = !estimable || analyticQ === null || analyticQ === undefined
      ? `集団q: NA (反復/SE不足または推定不能)${seCovBadge}`
      : `集団q=${analyticQ} (Z=${row.population_z_score ?? row.concordance_z_score})${seCovBadge}`;
    let permPart = !estimable && !isZeroUnitDfDescriptive ? "" : " · 置換なし";
    if (row.empirical_permutation_p_value !== null && row.empirical_permutation_p_value !== undefined) {
      const minP = row.min_achievable_permutation_p ?? permSum?.minAchievablePermutationP ?? "-";
      const pq = row.empirical_permutation_q_value !== null && row.empirical_permutation_q_value !== undefined
        ? `, 置換q=${row.empirical_permutation_q_value}`
        : "";
      permPart = ` · 置換p=${row.empirical_permutation_p_value} (最小p=${minP}${pq})`;
    }
    const rhoSensTxt = row.q_value_rho_0 !== null && row.q_value_rho_0 !== undefined
      ? ` [ρ感度 q(0/0.01/0.05)=${row.q_value_rho_0}/${row.q_value_rho_001}/${row.q_value_rho_005}]`
      : "";
    const condQPart = row.conditional_q_value !== null && row.conditional_q_value !== undefined
      ? ` · 条件付きq=${row.conditional_q_value} (同時Z=${row.joint_deconv_z_score ?? "-"})`
      : row.equivalence_group_id
        ? ` · 個別条件付きq=NA [同値群: ${row.equivalence_group_id}, 群解析q=${row.equivalence_group_q_value ?? "NA"}、群置換p=${row.equivalence_group_permutation_p_value ?? "NA"}、群置換q=${row.equivalence_group_permutation_q_value ?? "NA"}、最小p=${row.equivalence_group_min_permutation_p ?? "NA"}]`
        : "";
    const shadowWarn = row.collinearity_shadow_of
      ? ` ⚠重複影(${row.collinearity_shadow_of})`
      : "";
    const lodoWarn = row.leave_one_donor_out_sign_flip ? ` ⚠LODO符号反転(${row.influential_sign_flip_donors})` : "";
    const dirShort = row.hypothesis_direction === "gain_of_function"
      ? "機能亢進 (標的低下)"
      : row.baseline_loss_supported
        ? "機能喪失 (標的脱抑制)"
        : "標的上昇のみ (基準未発現)";
    const familyAndDirCol = `#${row.rank} ${row.seed_family} (${row.family_member_count ?? 1}種) · ${dirShort}${shadowWarn}${lodoWarn}`;
    const allDescShift = row.all_targets_descriptive_mean_shift_log2fc ?? row.weighted_mean_target_log2fc;
    const seObsShiftTxt =
      row.se_observed_mean_target_shift_log2fc !== null && row.se_observed_mean_target_shift_log2fc !== undefined
        ? ` · SE既知平均Δ=${row.se_observed_mean_target_shift_log2fc}`
        : "";
    const staticWcsTxt = row.static_wcs_rank !== undefined && row.static_wcs_rank !== null
      ? ` · 静的WCS#${row.static_wcs_rank}`
      : "";
    const enrichCol =
      `濃縮#${row.enrichment_rank ?? row.rank}${staticWcsTxt} · 濃縮Z=${row.enrichment_z_score ?? row.concordance_z_score} · ` +
      `プロファイル内q=${row.within_profile_enrichment_q_value ?? "-"} (全標的平均Δ=${allDescShift})`;
    const popSigCol = `${row.significance_basis_label || "-"} · ${analyticPart}${condQPart}${seObsShiftTxt}${permPart}${rhoSensTxt}${scopeBadge}`;
    const baseShareText = `${row.expressed_family_members || row.baseline_mirna_status || "-"} (${row.baseline_pool_share_pct ?? 0}%)`;

    for (const val of [familyAndDirCol, enrichCol, popSigCol]) {
      const td = document.createElement("td");
      td.textContent = val;
      tr.append(td);
    }
    const detailTd = document.createElement("td");
    const detailsEl = document.createElement("details");
    detailsEl.className = "rev-detail-drawer";
    const sumEl = document.createElement("summary");
    const camQVal = row.internal_camera_q_value ?? row.limma_camera_q_value;
    const camQStr = camQVal !== null && camQVal !== undefined
      ? `CAMERA内部比較 q=${camQVal}`
      : estimandTxt;
    sumEl.textContent = `詳細 (${camQStr})`;
    const bodyEl = document.createElement("div");
    bodyEl.className = "rev-detail-body";
    const allocAudit = hasPermSummary
      ? `割当 ${permSum.distinctAllocationsEvaluated}/${permSum.totalDistinctExchangeableAllocations} (${reqPermTxt})`
      : "単一表";
    const donorTxt = row.per_donor_target_shifts ? ` · ドナー別効果:[${row.per_donor_target_shifts}]` : "";
    const camTVal = row.internal_camera_t_stat ?? row.limma_camera_t_stat;
    const camVifVal = row.internal_camera_vif ?? row.limma_camera_vif;
    const camTxt = camTVal !== null && camTVal !== undefined
      ? ` · CAMERA型内部比較(t=${camTVal}, df=${row.internal_camera_df ?? "-"}, q=${camQVal}, VIF=${camVifVal})`
      : "";
    bodyEl.textContent =
      `推定量:${estimandTxt} · 基準発現:${baseShareText} · ${allocAudit} · VIF=${row.camera_vif ?? 1}${camTxt}${donorTxt} · 主要説明遺伝子: ${row.top_explained_targets || "-"}`;
    detailsEl.append(sumEl, bodyEl);
    detailTd.append(detailsEl);
    tr.append(detailTd);
    tbody.append(tr);
  }
  tbl.append(tbody);
  card.append(h, kpiStrip, tbl);
  els.validationDesignerPanel.append(card);

  const disambigPlans = Array.isArray(result.collinearDisambiguationPlans) ? result.collinearDisambiguationPlans : [];
  if (disambigPlans.length > 0) {
    const dCard = document.createElement("div");
    dCard.className = "designer-card full-width";
    const dh = document.createElement("h4");
    dh.textContent = `共線 Seed Family 分離実験設計 (D6: SVD対比識別性証明 & D-最適 RT-qPCR 決着パネル · ${disambigPlans.length}クラスタ)`;
    dCard.append(dh);
    for (const plan of disambigPlans.slice(0, 6)) {
      const famsTxt = (plan.collinearFamilies || []).join(" vs ");
      const identOk = Boolean(plan.identifiableByExclusiveTargets);
      const subP = document.createElement("p");
      subP.textContent =
        `[${famsTxt}] 識別性: ${identOk ? "✓ 排他的MREのみで全対比SVD識別可能" : "⚠ 標準MREのみではランク不足 (要AGO2-RIP/選択的LNA)"} ` +
        `(rank=${plan.panelMatrixRank ?? 0}/${(plan.collinearFamilies || []).length}) — ${plan.experimentalInterventionRule || ""}`;
      dCard.append(subP);
      const panelGenes = plan.recommendedRtQpcrDisambiguationPanel || [];
      if (panelGenes.length > 0) {
        const pillRow = document.createElement("div");
        pillRow.className = "channel-badge-row";
        for (const pg of panelGenes) {
          const sp = document.createElement("span");
          sp.className = `ch-pill ${identOk ? "eta-gauge" : "apa-warn"}`;
          sp.textContent = `${pg.geneSymbol} → ${pg.discriminatesFamily} (排他差=${pg.exclusiveAffinityMargin}, TPM=${pg.baselineTpm})`;
          pillRow.append(sp);
        }
        dCard.append(pillRow);
      }
    }
    els.validationDesignerPanel.append(dCard);
  }
}

function renderIsomirResult(result) {
  if (els.vizBentoGrid) {
    els.vizBentoGrid.innerHTML = "";
    els.vizBentoGrid.hidden = true;
  }
  if (!els.validationDesignerPanel) return;
  els.validationDesignerPanel.innerHTML = "";
  els.validationDesignerPanel.hidden = false;
  els.optionTableWrap.hidden = true;

  const isoRunTag = result.optionRunId ? ` [${result.optionRunId.slice(0, 6)}]` : "";
  if (result.provenanceFile) {
    addDownloadLink(els.optionDownloads, result.provenanceFile, `5′ isomiR${isoRunTag}: Provenance JSON`);
  }
  if (result.geneComparisonFile) {
    addDownloadLink(
      els.optionDownloads,
      result.geneComparisonFile,
      `5′ isomiR (${result.originalMirna} vs ${result.isomirA})${isoRunTag}: 全候補遺伝子比較 CSV (全${result.geneLevelTotalCount ?? "-"}件)`,
    );
  }
  addDownloadLink(
    els.optionDownloads,
    result.file,
    `5′ isomiR (${result.originalMirna} vs ${result.isomirA})${isoRunTag}: 比較条件別 CSV`,
  );
  els.optionMessages.innerHTML = "";
  for (const w of result.warnings || []) {
    const wNode = document.createElement("div");
    wNode.className = "message warn";
    wNode.textContent = w;
    els.optionMessages.append(wNode);
  }

  const c0 = result.cleavageDiagnostics?.[0];
  const rw = result.rewiringSummary || {};
  const abProv = result.abundanceProvenance || {};
  const sourceModeLabels = {
    measured_coexpression_reallocated: `実測共存 (実測比率 ${abProv.measuredIsomirSharePct ?? "-"}% → 指定 ${result.isomirAPercent}%)`,
    measured_single_isoform_virtual_split: `単一型実測からの指定配分 (${100 - result.isomirAPercent - (result.isomirBPercent || 0)}%:${result.isomirAPercent}%)`,
    imputed_from_absent_baseline: `未検出からの最小正値補完 (${abProv.imputedTotalAbundance ?? "-"})`,
  };
  const sourceModeText = sourceModeLabels[abProv.sourceMode] || abProv.sourceMode || "";
  const candModeLabels = {
    db_only: "DB保存予測のみ",
    db_plus_sequence_shifted: "DB予測＋シード遷移/3′UTR走査",
    db_plus_utr_sequence_scan: "DB予測＋実3′UTR配列走査",
    utr_sequence_scan: "実3′UTR配列走査のみ",
    db_plus_experimental: "DB予測＋配列走査/遷移＋実測結合部位",
  };
  const candModeText = candModeLabels[result.isomirCandidateMode] || result.isomirCandidateMode || "DB予測＋3′UTR配列スキャン";
  const banner = document.createElement("div");
  banner.className = "message ok";
  const shiftInfo = c0
    ? `${c0.shiftNt > 0 ? `+${c0.shiftNt}nt` : `${c0.shiftNt}nt`} · 5′-${c0.original5pNt}→${c0.isomir5pNt} (AGO2相対比 ×${c0.ago2BiasRatio}) · Seed ${c0.originalSeed}→${c0.isomirSeed}`
    : "";
  const extCorrEntries = Object.values(result.externalSequenceCorrespondence || {});
  const extSeqInfo = extCorrEntries.length
    ? ` · 外部配列指定: ${extCorrEntries.map((e) => `${e.mirnaName}[5′-${e.input5pNt}, seed一致=${e.seedMatch ? "○" : "×"}, 全長一致=${e.fullMatureSequenceMatch ? "○" : "不一致"}]`).join(" / ")}`
    : "";
  const isoHash = (result.executedEffectiveModelConfigHash || result.effectiveModelConfigHash || "").replace(/^sha256:/, "").slice(0, 12);
  const panelRows = result.panelGeneComparison || [];
  const depStatuses = new Set([
    "joint_utr_and_affinity_assumption_dependent",
    "affinity_assumption_dependent",
    "utr_share_assumption_dependent",
    "utr_isoform_assumption_dependent",
    "threshold_1_5x_flip_confirmed",
  ]);
  const flipCnt = panelRows.filter((r) => r.selectivity_direction_status === "sign_flip_confirmed").length;
  const jointDepCnt = panelRows.filter(
    (r) => depStatuses.has(r.canonical_1_5x_candidate_status) || depStatuses.has(r.isomir_a_1_5x_candidate_status),
  ).length;
  const jointAuditSuffix =
    flipCnt || jointDepCnt
      ? ` · 同時不確実性監査: 選択性符号反転確認 ${flipCnt}件 / 1.5×閾値仮定依存 ${jointDepCnt}件`
      : "";
  banner.textContent =
    `5′ isomiR 比較完了${isoHash ? ` [cfg:${isoHash}]` : ""}: ${result.originalMirna} vs ${result.isomirA} (${result.isomirAPercent}%)` +
    (result.isomirB ? ` + ${result.isomirB} (${result.isomirBPercent}%)` : "") +
    (shiftInfo ? ` [${shiftInfo}]` : "") +
    extSeqInfo +
    ` · 候補範囲: ${candModeText}` +
    (sourceModeText ? ` · 量由来: ${sourceModeText}` : "") +
    ` — 全候補 ${result.geneLevelTotalCount ?? "-"}遺伝子 (Canonical専用 ${rw.canonicalExclusiveTargets ?? 0} / 新規5′-isomiR専用 ${rw.deNovoIsomirExclusiveTargets ?? 0} / 共有 ${rw.sharedTargets ?? 0}［うち配列スキャン追加共有 ${rw.sequenceDerivedAddedSharedTargets ?? 0}］)${jointAuditSuffix}`;
  els.optionMessages.prepend(banner);

  const rewiringLabels = {
    canonical_only_target: "Canonical専用標的",
    de_novo_isomir_target: "新規5′-isomiR標的",
    shared_dual_target: "両鎖共有標的",
    indirect_ago2_competition: "非標的AGO2競合",
  };
  const compLabels = {
    no_original_miRNA_vs_coexist: "Canonical喪失 vs 共存",
    no_5p_isomiR_vs_coexist: "5′-isomiR喪失 vs 共存",
  };

  const card = document.createElement("div");
  card.className = "designer-card full-width";
  const h = document.createElement("h4");
  h.textContent = `5′ isomiR 標的再配線候補テーブル (画面表示上位 — 全 ${result.geneLevelTotalCount ?? "-"} 遺伝子の集計は「全候補遺伝子比較 CSV」に出力)`;
  const tbl = document.createElement("table");
  tbl.innerHTML = `
    <thead>
      <tr>
        <th>比較条件</th>
        <th>Gene Symbol</th>
        <th>標的再配線クラス</th>
        <th>共存基準 TPM</th>
        <th>比較条件 TPM</th>
        <th>方向</th>
        <th>制御FC (Reg log2FC / 生TPM log2比)</th>
      </tr>
    </thead>
  `;
  const tbody = document.createElement("tbody");
  const topRows = result.topChanges || [];
  if (!topRows.length) {
    const tr = document.createElement("tr");
    const td = document.createElement("td");
    td.colSpan = 7;
    td.className = "empty";
    td.textContent = "1.5倍以上変化した遺伝子はありません（微小変動を含む全候補はCSVを参照してください）";
    tr.append(td);
    tbody.append(tr);
  } else {
    for (const row of topRows) {
      const tr = document.createElement("tr");
      const regLfc = typeof row.log2_fold_change === "number" ? row.log2_fold_change.toFixed(3) : (row.log2_fold_change ?? "-");
      const compLfc = typeof row.compositional_tpm_log2fc === "number" ? row.compositional_tpm_log2fc.toFixed(3) : (row.compositional_tpm_log2fc ?? "-");
      for (const val of [
        compLabels[row.comparison] || row.comparison,
        row.Gene_Symbol,
        rewiringLabels[row.rewiring_class] || row.rewiring_class || "-",
        row.reference_tpm,
        row.variant_tpm,
        row.direction === "up" ? "↑ up" : "↓ down",
        `${row.fold_change}× (${regLfc} / ${compLfc})`,
      ]) {
        const td = document.createElement("td");
        td.textContent = val;
        tr.append(td);
      }
      tbody.append(tr);
    }
  }
  tbl.append(tbody);
  card.append(h, tbl);
  els.validationDesignerPanel.append(card);
}

function renderStoichiometryResult(result) {
  if (els.vizBentoGrid) {
    els.vizBentoGrid.innerHTML = "";
    els.vizBentoGrid.hidden = true;
  }
  if (!els.validationDesignerPanel) return;
  els.validationDesignerPanel.innerHTML = "";
  els.validationDesignerPanel.hidden = false;
  els.optionTableWrap.hidden = true;

  const stTag = result.optionRunId ? ` [${result.optionRunId.slice(0, 6)}]` : "";
  if (result.provenanceFile) {
    addDownloadLink(els.optionDownloads, result.provenanceFile, `${result.mirna}${stTag}: 量比感度 Provenance JSON`);
  }
  addDownloadLink(els.optionDownloads, result.file, `${result.mirna}${stTag}: 量比感度 & 解像度収束 CSV`);

  els.optionMessages.innerHTML = "";
  const er = result.effectSizeRange || {};
  const delLociStr = result.deletedLoci?.length
    ? ` · 欠失座位: ${result.deletedLoci.map((d) => d.locusId).join("+")}`
    : "";
  const banner = document.createElement("div");
  banner.className = "message ok";
  const robSummaryLabel =
    result.robustnessStatus === "indeterminate_fewer_than_two_distinct_realized_ratios"
      ? `量比頑健性: 判定不能 (独立な実現量比 ${result.distinctRealizedRatioCount ?? 1}条件 < 2)`
      : `独立な実現量比(${result.distinctRealizedRatioCount ?? result.stoichiometryRatioSweep?.length ?? 0}条件)で安定な上位候補 ${result.stoichiometryRobustTargets?.length ?? 0}遺伝子`;
  const stHash = (result.executedEffectiveModelConfigHash || result.effectiveModelConfigHash || "").replace(/^sha256:/, "").slice(0, 12);
  banner.textContent =
    `${result.mirna} [${result.effect}${delLociStr}]${stHash ? ` [cfg:${stHash}]` : ""} 量比・解像度分離評価完了 — ` +
    `${robSummaryLabel} · ` +
    `≥1.5×変動数の幅 ${er.minChanged1_5xAcrossRatios ?? 0}〜${er.maxChanged1_5xAcrossRatios ?? 0}件`;
  els.optionMessages.append(banner);
  for (const w of result.warnings || []) {
    const wNode = document.createElement("div");
    wNode.className = "message warn";
    wNode.textContent = w;
    els.optionMessages.append(wNode);
  }

  const buildSweepTableCard = (title, rows, overlapHeader, overlapKey) => {
    const card = document.createElement("div");
    card.className = "designer-card full-width";
    const h = document.createElement("h4");
    h.textContent = title;
    const tbl = document.createElement("table");
    tbl.innerHTML = `
      <thead>
        <tr>
          <th>miRNA : mRNA 分子数</th>
          <th>実現量比 ρ</th>
          <th>≥1.5× 変動 (up/down)</th>
          <th>${overlapHeader}</th>
          <th>Spearman 順位相関</th>
          <th>直接標的 LFC中央値 / P90|LFC|</th>
        </tr>
      </thead>
    `;
    const tbody = document.createElement("tbody");
    if (!rows || !rows.length) {
      const tr = document.createElement("tr");
      const td = document.createElement("td");
      td.colSpan = 6;
      td.className = "empty";
      td.textContent = "指定量比を分子数上下限内で維持できる有効な解像度条件がありません";
      tr.append(td);
      tbody.append(tr);
    } else {
      for (const r of rows) {
        const tr = document.createElement("tr");
        const top20Display =
          r[overlapKey] === null || r[overlapKey] === undefined || r.top20Jaccard === null || r.top20Jaccard === undefined
            ? (r.top20Status || "評価対象なし")
            : `${r[overlapKey]}/20 (J=${r.top20Jaccard})`;
        const spDisplay =
          r.spearmanRankCorr === null || r.spearmanRankCorr === undefined
            ? (r.spearmanStatus || "算出不能")
            : r.spearmanRankCorr;
        for (const val of [
          `${r.mirnaMolecules} : ${r.mrnaMolecules}`,
          r.stoichiometryRatio,
          `${r.changed1_5x} (${r.up1_5x}/${r.down1_5x})`,
          top20Display,
          spDisplay,
          `${r.medianDirectLog2FC} / ${r.p90DirectAbsLog2FC}`,
        ]) {
          const td = document.createElement("td");
          td.textContent = val;
          tr.append(td);
        }
        tbody.append(tr);
      }
    }
    tbl.append(tbody);
    card.append(h, tbl);
    return card;
  };

  els.validationDesignerPanel.append(
    buildSweepTableCard(
      `① 量比固定・離散化解像度収束試験 (固定量比 ρ = ${result.fixedRatio})`,
      result.fixedRatioConvergence,
      "最大解像度とのTop20一致",
      "top20OverlapWithMaxRes",
    ),
    buildSweepTableCard(
      `② 解像度固定・生物学的 miRNA:mRNA 量比感度試験 (固定mRNA解像度 = ${result.evalMrnaMolecules}分子)`,
      result.stoichiometryRatioSweep,
      "中央量比とのTop20一致",
      "top20OverlapWithMidRatio",
    ),
  );

  if (result.stoichiometryRobustTargets?.length) {
    const robCard = document.createElement("div");
    robCard.className = "designer-card full-width";
    const h = document.createElement("h4");
    h.textContent = "③ 量比間で一貫した上位検証候補 (≥75%の独立実現量比でTop20入り)";
    const tbl = document.createElement("table");
    tbl.innerHTML = `
      <thead>
        <tr>
          <th>Gene Symbol</th>
          <th>直接標的</th>
          <th>Top20一致条件数</th>
          <th>LFC中央値</th>
          <th>効果量の幅 (min 〜 max Log2FC)</th>
        </tr>
      </thead>
    `;
    const tbody = document.createElement("tbody");
    for (const r of result.stoichiometryRobustTargets) {
      const tr = document.createElement("tr");
      for (const val of [
        r.Gene_Symbol,
        r.isDirectTarget ? "Direct MRE" : "Indirect",
        `${r.ratiosInTop20}/${r.testedRatios}`,
        r.medianLog2FC,
        `${r.minLog2FC} 〜 ${r.maxLog2FC}`,
      ]) {
        const td = document.createElement("td");
        td.textContent = val;
        tr.append(td);
      }
      tbody.append(tr);
    }
    tbl.append(tbody);
    robCard.append(h, tbl);
    els.validationDesignerPanel.append(robCard);
  }
}

function buildDiscordanceQuadrantSvgCard(result) {
  const card = document.createElement("div");
  card.className = "viz-card";
  const h = document.createElement("h4");
  h.textContent = "Why Static TargetScan Fails Here: 4象限乖離アトラス (静的WCS vs MiRAGE)";
  const cap = document.createElement("p");
  const dq = result.discordanceQuadrantsSummary || {};
  const q2Cnt = dq.q2_ago2_hijack_upregulated_count ?? (Array.isArray(dq.indirectDerepressionNonTarget1_5x) ? dq.indirectDerepressionNonTarget1_5x.length : 0);
  const q1Cnt = dq.q1_saturated_high_affinity_count ?? (Array.isArray(dq.endogenousSaturationMaskedDirect) ? dq.endogenousSaturationMaskedDirect.length : 0);
  const q3Cnt = dq.q3_concordant_direct_repressed_count ?? (Array.isArray(dq.concordantDirectRepression1_5x) ? dq.concordantDirectRepression1_5x.length : 0);
  const q4Cnt = dq.q4_apa_shortening_vulnerable_count ?? (Array.isArray(dq.apaShorteningVulnerableDirect) ? dq.apaShorteningVulnerableDirect.length : 0);
  const tugCnt =
    dq.tug_of_war_cancellation_count ??
    (result.topChanges || []).filter((r) => Boolean(r.antagonistic_direct_vs_eviction_cancellation)).length;
  cap.className = "viz-caption";
  cap.textContent =
    `Q2 静的=0・AGO2競合脱抑制 (≥1.5×↑): ${q2Cnt}件 · ` +
    `Q1 高親和性既飽和/綱引き相殺: ${q1Cnt}件 (相殺=${tugCnt}件) · ` +
    `Q3 整合直接抑制: ${q3Cnt}件 · ` +
    `Q4 APA脆弱/背景: ${q4Cnt}件`;

  const svg = svgEl("svg", {
    viewBox: "0 0 360 220",
    class: "viz-svg",
    role: "img",
    "aria-label": "4-Quadrant Discordance Atlas comparing static TargetScan WCS against MiRAGE competitive log2FC",
  });

  const padL = 44;
  const padR = 14;
  const padT = 16;
  const padB = 30;
  const plotW = 360 - padL - padR;
  const plotH = 220 - padT - padB;
  const zeroY = padT + plotH * 0.48;
  const splitX = padL + plotW * 0.25; // |static WCS| = 0.25 threshold
  const bandHalfH = (0.25 / 2.0) * (plotH * 0.45);

  // Q2 (upper-left): Indirect AGO2 derepression on non-targets
  svg.append(
    svgEl("rect", {
      x: padL,
      y: padT,
      width: splitX - padL,
      height: Math.max(4, zeroY - bandHalfH - padT),
      class: "quad-bg-hijack",
    }),
    // Q1 (right-middle): Strong static WCS (>=0.25) yet unresponsive (|LFC| < 0.25) due to saturation / competition
    svgEl("rect", {
      x: splitX,
      y: zeroY - bandHalfH,
      width: padL + plotW - splitX,
      height: bandHalfH * 2,
      class: "quad-bg-sat",
    }),
    // Q3 (lower-right): Concordant direct repression
    svgEl("rect", {
      x: splitX,
      y: zeroY + bandHalfH,
      width: padL + plotW - splitX,
      height: Math.max(4, padT + plotH - (zeroY + bandHalfH)),
      class: "quad-bg-rep",
    }),
    // Q4 (left-middle): Inert background / low-WCS
    svgEl("rect", {
      x: padL,
      y: zeroY - bandHalfH,
      width: splitX - padL,
      height: bandHalfH * 2,
      class: "quad-bg-inert",
    }),
  );

  for (const [x1, y1, x2, y2, cls] of [
    [padL, zeroY, padL + plotW, zeroY, "svg-zero"],
    [splitX, padT, splitX, padT + plotH, "svg-grid"],
    [padL, padT + plotH, padL + plotW, padT + plotH, "svg-axis"],
    [padL, padT, padL, padT + plotH, "svg-axis"],
  ]) {
    svg.append(svgEl("line", { x1, y1, x2, y2, class: cls }));
  }

  // Prefer true static TargetScan WCS points (`discordancePlotPoints` spanning Q1..Q4); fallback to `topChanges`
  const rawPts = Array.isArray(result.discordancePlotPoints) && result.discordancePlotPoints.length > 0
    ? result.discordancePlotPoints
    : (result.topChanges || []).slice(0, 80).map((r) => ({
        g: r.Gene_Symbol,
        staticWcs: Number(r.static_weighted_context_score ?? (Math.abs(Number(r.perturbed_mirna_log2fc || 0)) > 0.03 ? -0.35 : 0.0)),
        calibratedLog2FC: Number(r.calibrated_log2_fold_change ?? r.log2_fold_change ?? 0),
        rawLog2FC: Number(r.log2_fold_change ?? 0),
        mech: r.mechanism_class || "-",
      }));

  const tugSet = new Set(
    (result.topChanges || [])
      .filter((r) => Boolean(r.antagonistic_direct_vs_eviction_cancellation))
      .map((r) => r.Gene_Symbol),
  );
  for (const pt of rawPts) {
    const wcsVal = Number(pt.staticWcs ?? pt.wcs ?? 0);
    const lfcRaw = Number(pt.calibratedLog2FC ?? pt.yCal ?? pt.rawLog2FC ?? pt.y ?? 0);
    const mechVal = pt.mech ?? pt.m ?? "-";
    const isTug = Boolean(pt.tugOfWar || (pt.g && tugSet.has(pt.g)));
    const lfc = Math.max(-2.0, Math.min(2.0, lfcRaw));
    const staticStrength = Math.min(1.0, Math.max(0.0, Math.abs(wcsVal) / 1.0));
    const cx = padL + staticStrength * plotW;
    const cy = zeroY - (lfc / 2.0) * (plotH * 0.45);
    let dotCls = "dot-inert";
    const isInhibMode = result?.direction === "down";
    if (isTug) {
      dotCls = "dot-tug";
    } else if (pt.q === "Q1" || (staticStrength >= 0.25 && Math.abs(lfc) < 0.25)) {
      dotCls = "dot-sat";
    } else if (pt.q === "Q3" || (isInhibMode ? staticStrength >= 0.25 && lfc >= 0.25 : lfc <= -0.25)) {
      dotCls = "dot-direct";
    } else if (pt.q === "Q2" || (!isInhibMode && lfc >= 0.25) || (isInhibMode && staticStrength < 0.25 && lfc <= -0.25)) {
      dotCls = "dot-comp";
    }
    const c = svgEl("circle", { cx: cx.toFixed(1), cy: cy.toFixed(1), r: isTug ? "4.2" : "3.4", class: dotCls });
    c.append(
      svgEl(
        "title",
        {},
        `${pt.g} [${isTug ? "綱引き相殺 (直接↓ vs 脱抑制↑)" : (pt.q || "-")}] | Static TargetScan WCS=${wcsVal.toFixed(3)} | MiRAGE log2FC=${lfcRaw.toFixed(3)} (${mechVal}) — クリックで直交Arm-4検証プロトコル生成`,
      ),
    );
    if (pt.g) {
      wireInteractiveGeneElement(c, pt.g);
    }
    svg.append(c);
  }

  for (const [tx, ty, txt] of [
    [padL + 3, padT + 11, "Q2: 静的=0・競合脱抑制↑"],
    [splitX + 5, zeroY - 3, "Q1: 静的強・既飽和不応"],
    [splitX + 5, padT + plotH - 6, "Q3: 整合直接抑制↓"],
    [padL + 3, zeroY + 11, "Q4: 背景"],
    [padL + plotW * 0.32, padT + 204, "静的 TargetScan |WCS| 親和性強度 →"],
  ]) {
    svg.append(svgEl("text", { x: tx, y: ty, class: "svg-label" }, txt));
  }

  card.append(h, cap, svg);
  return card;
}

function buildAgo2PhaseDiagramSvgCard(result) {
  const card = document.createElement("div");
  card.className = "viz-card";
  const h = document.createElement("h4");
  h.textContent = "細胞内 AGO2 量論競合レジーム相図 (Share × ρ)";
  const s = result.summary || {};
  const pr = result.perturbationRealization || {};
  const mdB = result.matchingDiagnosticsDataB || {};
  const mdA = result.matchingDiagnosticsDataA || state.lastResult?.matchingDiagnostics || {};
  const fallbackRho = Number(els.maxMirna?.value || 12000) / Math.max(1, Number(els.maxMrna?.value || 250000));
  const rho = Number(mdB.loadedAgo2PerMrna ?? mdB.stoichiometryRatio ?? mdA.loadedAgo2PerMrna ?? state.lastResult?.stoichiometryRatio ?? fallbackRho);
  const shareA = Number(pr.baselinePerturbedLoadedShare ?? s.baselinePoolShare ?? 0.02) * 100;
  const shareB = Number(pr.perturbedGuideTotalLoadedShare ?? pr.realizedLoadedShare ?? s.postPerturbationPoolShare ?? s.realizedActiveAgo2Share ?? 0.35) * 100;
  const cap = document.createElement("p");
  cap.className = "viz-caption";
  cap.textContent = `実効量比 ρ=${rho.toFixed(4)} · 操作ガイド装填シェア ${shareA.toFixed(1)}% (Data A) → ${shareB.toFixed(1)}% (Data B)`;

  const svg = svgEl("svg", {
    viewBox: "0 0 360 220",
    class: "viz-svg",
    role: "img",
    "aria-label": "Intracellular AGO2 stoichiometric competition phase diagram across loaded share and miRNA:mRNA ratio",
  });

  const padL = 42;
  const padT = 16;
  const plotW = 304;
  const plotH = 174;
  const mapX = (shPct) => padL + Math.min(1, Math.max(0, shPct / 65)) * plotW;
  const mapY = (rhoV) => (padT + plotH) - Math.min(1, Math.max(0, Math.log10(Math.max(0.005, rhoV) / 0.005) / 2.3)) * plotH;

  // Background zone base + recommended sweet-spot window (15% - 35% loaded share)
  svg.append(
    svgEl("rect", { x: padL, y: padT, width: plotW, height: plotH, class: "phase-zone-dilute" }),
    svgEl("rect", {
      x: mapX(15).toFixed(1),
      y: padT,
      width: (mapX(35) - mapX(15)).toFixed(1),
      height: plotH,
      class: "phase-sweetspot-band",
    }),
  );

  // Curved hyperbolic mass-action regime boundaries `s_comp(rho)` & `s_sat(rho)` across `rho in [0.005, 1.0]`
  const rhoGrid = [0.005, 0.01, 0.02, 0.048, 0.1, 0.25, 0.5, 1.0];
  const compPts = rhoGrid.map((rv) => {
    const sComp = 9.0 + 18.0 * (rv / (0.06 + rv));
    return `${mapX(sComp).toFixed(1)},${mapY(rv).toFixed(1)}`;
  });
  const satPts = rhoGrid.map((rv) => {
    const sSat = 28.0 + 24.0 * (0.08 / (0.08 + rv));
    return `${mapX(sSat).toFixed(1)},${mapY(rv).toFixed(1)}`;
  });
  svg.append(
    svgEl("path", { d: `M ${compPts.join(" L ")}`, class: "phase-curve-line" }),
    svgEl("path", { d: `M ${satPts.join(" L ")}`, class: "phase-curve-line" }),
    svgEl("line", { x1: padL, y1: padT + plotH, x2: padL + plotW, y2: padT + plotH, class: "svg-axis" }),
    svgEl("line", { x1: padL, y1: padT, x2: padL, y2: padT + plotH, class: "svg-axis" }),
  );

  for (const [lx, ly, ltxt] of [
    [padL + 4, padT + 13, "①希薄線形域"],
    [mapX(16), padT + 13, "②スイートスポット / 装填競合"],
    [mapX(43), padT + 13, "③スポンジ飽和域"],
    [10, padT + 96, "ρ↑"],
  ]) {
    svg.append(svgEl("text", { x: Number(lx).toFixed(1), y: String(ly), class: "svg-label" }, ltxt));
  }

  const xa = mapX(shareA);
  const xb = mapX(shareB);
  const yp = mapY(rho);

  svg.append(
    svgEl("line", { x1: xa.toFixed(1), y1: yp.toFixed(1), x2: xb.toFixed(1), y2: yp.toFixed(1), class: "phase-traj-arrow" }),
  );

  for (const [px, py, cls, lbl] of [
    [xa, yp, "phase-point-a", `A (${shareA.toFixed(0)}%)`],
    [xb, yp, "phase-point-b", `B (${shareB.toFixed(0)}%)`],
  ]) {
    svg.append(
      svgEl("circle", { cx: Number(px).toFixed(1), cy: Number(py).toFixed(1), r: "5.0", class: String(cls) }),
      svgEl("text", { x: (Number(px) + 6).toFixed(1), y: (Number(py) - 6).toFixed(1), class: "svg-gene-tag" }, String(lbl)),
    );
  }

  svg.append(svgEl("text", { x: "98", y: "210", class: "svg-label" }, "操作ガイド実効AGO2装填シェア (%) →"));

  card.append(h, cap, svg);
  return card;
}

function buildGeneChannelWaterfallSvg(item) {
  const svg = svgEl("svg", {
    viewBox: "0 0 360 126",
    class: "viz-svg",
    role: "img",
    "aria-label": `${item.Gene_Symbol || "Gene"} open-vs-closed Δlog2FC channel waterfall and static TargetScan WCS badge`,
  });
  const hasCal = typeof item.calibrated_log2_fold_change === "number";
  const pick = (calK, rawK) =>
    Number((hasCal && typeof item[calK] === "number" ? item[calK] : item[rawK]) ?? item[rawK] ?? 0);
  const pCh = pick("calibrated_perturbed_mirna_log2fc", "perturbed_mirna_log2fc");
  const sCh = pick("calibrated_sibling_family_log2fc", "sibling_family_log2fc");
  const oCh = pick("calibrated_other_mirnas_log2fc", "other_mirnas_log2fc");
  const nlCh = pick("calibrated_nonlinear_interaction_log2fc", "nonlinear_interaction_log2fc");
  const tfCh = pick("calibrated_tf_cascade_log2fc", "tf_cascade_log2fc");
  const totCh = pick("calibrated_log2_fold_change", "log2_fold_change");
  const openDirectCh = pCh;
  const rawWcs = item.static_weighted_context_score;
  const hasWcs = typeof rawWcs === "number" && Number.isFinite(rawWcs) && Math.abs(rawWcs) > 1e-4;
  const wcsText = hasWcs ? `静的TS WCS ${Number(rawWcs).toFixed(2)} (無次元)` : "静的TS WCS 0.00 (部位なし)";

  // Header strip: Δlog2FC axis label + dimensionless static TargetScan WCS badge (strictly decoupled from Δlog2FC axis)
  svg.append(
    svgEl("text", { x: "6", y: "13", class: "svg-label" }, "開放系vs閉鎖系 (Δlog₂FC)"),
    svgEl("rect", { x: "204", y: "3", width: "150", height: "14", rx: "4", class: "wf-wcs-badge-bg" }),
    svgEl("text", { x: "279", y: "13", "text-anchor": "middle", class: "wf-wcs-badge-text" }, wcsText),
  );

  const stepDefs = [
    ["①操作直接", pCh],
    ["②同族補償", sCh],
    ["③他miR競合", oCh],
    ["④非線形協調", nlCh],
    ["⑤TF二次", tfCh],
  ];
  let cum = 0;
  const rows = [{ lbl: "開放系単独", v: openDirectCh, x0: 0, x1: openDirectCh, kind: "open" }];
  for (const [lbl, dv] of stepDefs) {
    const next = cum + dv;
    rows.push({ lbl, v: dv, x0: cum, x1: next, kind: "step" });
    cum = next;
  }
  rows.push({ lbl: "閉鎖系合計", v: totCh, x0: 0, x1: totCh, kind: "net" });

  const maxSpan = Math.max(
    0.25,
    ...rows.flatMap((r) => [Math.abs(r.x0), Math.abs(r.x1), Math.abs(r.v)]),
  );
  const zeroX = 205;
  const scale = 138 / maxSpan;
  const mapX = (val) => zeroX + val * scale;

  svg.append(svgEl("line", { x1: String(zeroX), y1: "20", x2: String(zeroX), y2: "122", class: "svg-zero" }));

  rows.forEach((r, idx) => {
    const y = 22 + idx * 14.5;
    const signStr = r.v >= 0 ? "+" : "";
    svg.append(
      svgEl("text", { x: "6", y: (y + 9).toFixed(1), class: "svg-label" }, `${r.lbl} (${signStr}${r.v.toFixed(2)})`),
    );
    const px0 = mapX(r.x0);
    const px1 = mapX(r.x1);
    const left = Math.min(px0, px1);
    const w = Math.max(1.5, Math.abs(px1 - px0));
    const barX = Math.abs(px1 - px0) < 1.5 && r.v < 0 ? px0 - 1.5 : left;
    const cls =
      r.kind === "open"
        ? "wf-bar-static"
        : r.kind === "net"
          ? "wf-bar-net"
          : r.v >= 0
            ? "wf-bar-pos"
            : "wf-bar-neg";
    svg.append(
      svgEl("rect", {
        x: barX.toFixed(1),
        y: (y + 1).toFixed(1),
        width: w.toFixed(1),
        height: "9",
        rx: "2",
        class: cls,
      }),
    );
    if (r.kind === "step" && idx + 1 < rows.length && rows[idx + 1].kind === "step") {
      svg.append(
        svgEl("line", {
          x1: px1.toFixed(1),
          y1: (y + 10).toFixed(1),
          x2: px1.toFixed(1),
          y2: (y + 15.5).toFixed(1),
          class: "wf-step-guide",
        }),
      );
    }
  });
  return svg;
}

function buildMediationForestSvg(result) {
  const decl = result.declaredExperimentAudit || {};
  const arms = [
    ["Intact (WT)", decl.intactEffectLog2FC, decl.intactEffectSeLog2FC],
    ["Mediator Deletion", decl.mediatorDeletionEffectLog2FC, decl.mediatorDeletionSeLog2FC],
    ["Restored Rescue", decl.restoredEffectLog2FC, decl.restoredEffectSeLog2FC],
  ].filter(([, mu]) => typeof mu === "number" && Number.isFinite(mu));
  if (!arms.length) return null;

  const svg = svgEl("svg", {
    viewBox: "0 0 460 110",
    class: "viz-svg",
    role: "img",
    "aria-label": "Batch-orthogonal 4-arm causal mediation forest plot",
  });
  const maxAbs = Math.max(0.4, ...arms.map(([, m, se]) => Math.abs(m) + 2.2 * Number(se || 0.05)));
  const zeroX = 270;
  const scale = 155 / maxAbs;

  const zLine = document.createElementNS(SVG_NS, "line");
  zLine.setAttribute("x1", String(zeroX));
  zLine.setAttribute("y1", "12");
  zLine.setAttribute("x2", String(zeroX));
  zLine.setAttribute("y2", "96");
  zLine.setAttribute("class", "svg-zero");
  svg.append(zLine);

  arms.forEach(([name, mu, se], idx) => {
    const y = 26 + idx * 28;
    const ciHalf = 1.96 * Number(se || 0);
    const xLo = zeroX + (mu - ciHalf) * scale;
    const xHi = zeroX + (mu + ciHalf) * scale;
    const xMu = zeroX + mu * scale;

    const lbl = document.createElementNS(SVG_NS, "text");
    lbl.setAttribute("x", "10");
    lbl.setAttribute("y", String(y + 4));
    lbl.setAttribute("class", "svg-gene-tag");
    lbl.textContent = `${name}: ${mu >= 0 ? "+" : ""}${mu.toFixed(3)} ± ${ciHalf.toFixed(3)}`;
    svg.append(lbl);

    const whisker = document.createElementNS(SVG_NS, "line");
    whisker.setAttribute("x1", xLo.toFixed(1));
    whisker.setAttribute("y1", String(y));
    whisker.setAttribute("x2", xHi.toFixed(1));
    whisker.setAttribute("y2", String(y));
    whisker.setAttribute("class", "svg-axis");
    svg.append(whisker);

    const dot = document.createElementNS(SVG_NS, "circle");
    dot.setAttribute("cx", xMu.toFixed(1));
    dot.setAttribute("cy", String(y));
    dot.setAttribute("r", "4.5");
    dot.setAttribute("class", idx === 1 ? "dot-direct" : "dot-comp");
    svg.append(dot);
  });
  return svg;
}

function renderMediationResult(result) {
  if (els.vizBentoGrid) {
    els.vizBentoGrid.innerHTML = "";
    els.vizBentoGrid.hidden = true;
  }
  els.optionTableWrap.hidden = true;
  els.optionMessages.innerHTML = "";
  const banner = document.createElement("div");
  const provenFull = Boolean(result.specificIntracellularMediationProven);
  const provenPartial = Boolean(result.partialIntracellularMediationProven);
  const fragileDonors = result.experimentalConcordance?.indispensableDonors || [];
  const designNote = fragileDonors.length ? ` · 処置とバッチの識別が単一ドナーに依存 (${fragileDonors.join(", ")})` : "";
  const axes = result.evidenceAxes || result.experimentalConcordance?.evidenceAxes || {};
  const axesTxt = Object.keys(axes).length
    ? ` [4証拠軸: 基準結合=${axes.baselineBindingVerified ? "○" : "×"}, 欠失依存=${axes.deletionDependencySupported ? "○" : "×"}, 装填/占有変化=${axes.loadingAndOccupancyShiftConcordant ? "○" : "×"}, 復元回復=${axes.restorationRescueSupported ? "○" : "×"}${axes.batchConfounded ? ", ⚠バッチ交絡" : ""}]`
    : "";
  banner.className = provenFull || provenPartial ? "message ok" : "message warn";
  banner.textContent =
    `媒介経路検証完了 [${result.mediationVerificationStatus}]: ${result.targetGene} ← ${result.candidateMediator} · ` +
    `モデル媒介変化 Δlog2FC=${result.modelMediatedShiftLog2FC} (寄与率 ${((result.modelMediationFraction || 0) * 100).toFixed(1)}%)${axesTxt}${designNote} · ` +
    `完全媒介の実験的支持=${provenFull ? "成立" : "未成立"} / 部分媒介の実験的支持=${provenPartial ? "成立" : "未成立"} — ${result.mediationLabelJa || ""}`;
  els.optionMessages.append(banner);
  if (result.provenanceFile) {
    addDownloadLink(els.optionDownloads, result.provenanceFile, `Mediation (${result.targetGene}): Provenance JSON`);
  }
  els.validationDesignerPanel.innerHTML = "";
  els.validationDesignerPanel.hidden = false;
  const card = document.createElement("div");
  card.className = "designer-card full-width";
  const h = document.createElement("h4");
  h.textContent = `細胞内4証拠軸スコアカード & バッチ直交フォレストプロット (${result.targetGene} · ${result.candidateMediator})`;
  card.append(h);

  const axesGrid = document.createElement("div");
  axesGrid.className = "mediation-axes-grid";
  for (const [title, okFlag, statusStr] of [
    ["1. 基準物理結合", axes.baselineBindingVerified, axes.baselineBindingStatus || "-"],
    ["2. 欠失依存性 (ΔMRE/KO)", axes.deletionDependencySupported, axes.deletionDependencyStatus || "-"],
    ["3. 装填・占有変化整合", axes.loadingAndOccupancyShiftConcordant, axes.siteOccupancyShiftStatus || "-"],
    ["4. 復元レスキュー回復", axes.restorationRescueSupported, axes.restorationStatus || "-"],
    ["5. バッチ直交識別性", axes.batchDeconfounded !== false && !axes.batchConfounded, axes.batchConfounded ? "confounded" : "orthogonal"],
  ]) {
    const ac = document.createElement("div");
    ac.className = `med-axis-card ${okFlag ? "axis-pass" : "axis-fail"}`;
    const st = document.createElement("strong");
    st.textContent = `${okFlag ? "✓" : "△"} ${title}`;
    const sp = document.createElement("span");
    sp.textContent = `状態: ${statusStr}`;
    ac.append(st, sp);
    axesGrid.append(ac);
  }
  card.append(axesGrid);

  const forestSvg = buildMediationForestSvg(result);
  if (forestSvg) {
    card.append(forestSvg);
  }

  const rawDet = document.createElement("details");
  rawDet.className = "rev-detail-drawer";
  const rawSum = document.createElement("summary");
  rawSum.textContent = "監査用 完全JSON出力を表示";
  const pre = document.createElement("pre");
  pre.className = "mediation-json-preview";
  pre.textContent = JSON.stringify(result, null, 2);
  rawDet.append(rawSum, pre);
  card.append(rawDet);
  els.validationDesignerPanel.append(card);
}

function renderDiffRewireResult(result) {
  if (els.vizBentoGrid) {
    els.vizBentoGrid.innerHTML = "";
    els.vizBentoGrid.hidden = true;
  }
  els.optionTableWrap.hidden = true;
  els.optionMessages.innerHTML = "";
  const banner = document.createElement("div");
  banner.className = "message ok";
  const rhoMap = result.effectiveStoichiometryRatio || {};
  const rhoA = rhoMap[result.stateA] ?? "-";
  const rhoB = rhoMap[result.stateB] ?? "-";
  banner.textContent =
    `2^3=8 Shapley 細胞状態再配線分解完了: ${result.stateA} (ρ=${rhoA}) → ${result.stateB} (ρ=${rhoB}) · 操作 ${result.perturbedMirna} [${result.effect}] — ` +
    `共発現 ${result.coExpressedGeneCount ?? 0}遺伝子 · 有意再配線 ${result.significantRewiredGeneCount ?? 0}件 · ` +
    `応答符号反転 ${result.signInversionGeneCount ?? 0}件 (うち直接vs競合綱引き反転 ${result.tugOfWarSignInversionCount ?? 0}件) · ` +
    `Shapley加法残差 max|ε|=${result.maxAbsShapleyAdditivityResidual ?? 0}`;
  els.optionMessages.append(banner);

  if (!els.validationDesignerPanel) return;
  els.validationDesignerPanel.innerHTML = "";
  els.validationDesignerPanel.hidden = false;

  const card = document.createElement("div");
  card.className = "designer-card full-width";
  const h = document.createElement("h4");
  h.textContent = `細胞文脈パラドックス 2^3=8 Shapley 三角座標アトラス & 因子帰属表 (${result.stateA} vs ${result.stateB})`;
  card.append(h);

  if (typeof result.shapleySvg === "string" && result.shapleySvg.includes("<svg")) {
    const parser = new DOMParser();
    const doc = parser.parseFromString(result.shapleySvg, "image/svg+xml");
    const svgNode = doc.documentElement;
    if (svgNode && svgNode.nodeName.toLowerCase() === "svg") {
      const host = document.createElement("div");
      host.className = "shapley-svg-host";
      host.append(document.importNode(svgNode, true));
      card.append(host);
    }
  }

  const topRows = (result.topRewiredGenes || result.allCoExpressedDecompositions || []).slice(0, 15);
  if (topRows.length > 0) {
    const tbl = document.createElement("table");
    const thead = document.createElement("thead");
    const hr = document.createElement("tr");
    for (const colTitle of [
      "Gene Symbol",
      `State A LFC (${result.stateA})`,
      `State B LFC (${result.stateB})`,
      "ΔΔlog2FC (B − A)",
      "φ_M (内因性miRNome)",
      "φ_T (背景mRNAスポンジ)",
      "φ_R (実効AGO2:mRNA量比)",
      "再配線支配機構",
    ]) {
      const th = document.createElement("th");
      th.textContent = colTitle;
      hr.append(th);
    }
    thead.append(hr);
    const tbody = document.createElement("tbody");
    for (const r of topRows) {
      const tr = document.createElement("tr");
      if (r.signInversion) tr.className = "sweet-spot-row";
      const fmtS = (v) => (typeof v === "number" ? `${v >= 0 ? "+" : ""}${v.toFixed(3)}` : "-");
      const clsTag = `${r.rewiringMechanismClass || "-"}${r.signInversion ? " [⚡符号反転]" : ""}${r.tugOfWarDirectVsCompetitionFlip ? " [⚔綱引き]" : ""}`;
      for (const cellTxt of [
        r.geneSymbol,
        fmtS(r.log2FCStateA),
        fmtS(r.log2FCStateB),
        fmtS(r.deltaDeltaLog2FC),
        fmtS(r.shapleyMirnomeM),
        fmtS(r.shapleyTranscriptomePoolT),
        fmtS(r.shapleyStoichiometryR),
        clsTag,
      ]) {
        const td = document.createElement("td");
        td.textContent = cellTxt;
        tr.append(td);
      }
      tbody.append(tr);
    }
    tbl.append(thead, tbody);
    card.append(tbl);
  }
  els.validationDesignerPanel.append(card);
}

function renderOptionResult(result) {
  if (result.option === "diff_rewire") {
    renderDiffRewireResult(result);
    return;
  }
  if (result.option === "mediation_verification") {
    renderMediationResult(result);
    return;
  }
  if (result.option === "dose_response") {
    renderDoseResponseResult(result);
    return;
  }
  if (result.option === "reverse_mirage") {
    renderReverseMirageResult(result);
    return;
  }
  if (result.option === "isomir") {
    renderIsomirResult(result);
    return;
  }
  if (result.option === "stoichiometry_sensitivity") {
    renderStoichiometryResult(result);
    return;
  }
  state.lastPerturbationResult = result;
  els.optionMessages.innerHTML = "";
  for (const warning of result.warnings || []) {
    const item = document.createElement("div");
    item.className = "message warn";
    item.textContent = warning;
    els.optionMessages.append(item);
  }

  const summary = document.createElement("div");
  summary.className = "message ok";
  if (els.vizBentoGrid) {
    els.vizBentoGrid.innerHTML = "";
    els.vizBentoGrid.append(
      buildStoichiometryDonutCard(result),
      buildMaScatterCard(result),
      buildDiscordanceQuadrantSvgCard(result),
      buildAgo2PhaseDiagramSvgCard(result),
    );
    els.vizBentoGrid.hidden = false;
  }
  renderValidationDesigner(result);
  const scopeSuffix = result.clusterLabel
    ? ` [${result.clusterLabel} 計${result.perturbedMirnas?.length ?? 1}種]`
    : result.perturbFamily && (result.perturbedMirnas?.length ?? 0) > 1
      ? ` + 同一Seedファミリー計${result.perturbedMirnas.length}種`
      : (result.perturbedMirnas?.length ?? 0) > 1
        ? ` (計${result.perturbedMirnas.length}鎖)`
        : "";
  const locusNote = result.deletedPrecursorLoci?.length ? ` · 座位:${result.deletedPrecursorLoci.join("+")}` : "";
  const runIdBadge = result.optionRunId ? ` #${result.optionRunId.slice(0, 6)}` : "";
  const tag = `${result.mirna}${scopeSuffix} [${result.effectLabel || result.effect}${locusNote}]${runIdBadge}`;
  const s = result.summary || {};
  const pr = result.perturbationRealization || {};
  const deltaActText = typeof pr.deltaActiveMolecules === "number"
    ? `・実効活性Δ=${pr.deltaActiveMolecules >= 0 ? "+" : ""}${pr.deltaActiveMolecules}分子`
    : "";
  const shareText = typeof s.postPerturbationPoolShare === "number"
    ? `・重みシェア ${(s.postPerturbationPoolShare * 100).toFixed(1)}% (活性AGO2 ${(Number(s.realizedActiveAgo2Share || 0) * 100).toFixed(1)}% / 結合RISC ${(Number(s.realizedMatchedRiscShare || 0) * 100).toFixed(1)}%)${deltaActText}`
    : "";
  const gammaOffset = typeof s.compositionalClosureLog2Offset === "number"
    ? `・組成閉包オフセット log2(γ)=${s.compositionalClosureLog2Offset >= 0 ? "+" : ""}${s.compositionalClosureLog2Offset.toFixed(4)}`
    : "";
  const tfDiagStatus = result.tfCascadeDiagnostics?.status || s.tfCascadeStatus || "disabled";
  const tfText = s.tfCascadeDriversActive
    ? `・探索的2次TF層 ${s.tfCascadeDriversActive}種稼働 (${tfDiagStatus}, η=${result.tfCascadeEta})`
    : `・TF層:${tfDiagStatus}`;
  if (result.files?.provenance) {
    addDownloadLink(els.optionDownloads, result.files.provenance, `${tag}: Provenance JSON`);
  }
  const jwMap = result.isoformCooccurrenceSummary?.jointSignAndAffinityWitnessesByGene;
  if (jwMap && Object.keys(jwMap).length > 0) {
    const blobUrl = registerBlobUrl(
      new Blob([JSON.stringify(jwMap, null, 2)], { type: "application/json;charset=utf-8" }),
      "job",
    );
    const wLink = document.createElement("a");
    wLink.href = blobUrl;
    wLink.download = `witness_overrides_${(result.optionRunId || "run").slice(0, 8)}.json`;
    wLink.textContent = `⬇ ${tag}: 反例・境界Witness再現JSON (${Object.keys(jwMap).length}遺伝子)`;
    els.optionDownloads.prepend(wLink);
  }
  if (result.files?.dataB) {
    addDownloadLink(els.optionDownloads, result.files.dataB, `${tag}: データB 全遺伝子 CSV (4チャネル内訳 & 2種LFC併記)`);
  }
  if (result.files?.changed2x) {
    addDownloadLink(
      els.optionDownloads,
      result.files.changed2x,
      `${tag}: ≥2.0倍 変動遺伝子 CSV (${s.changed2x ?? 0}件)`,
    );
  }
  if (result.files?.changed1_5x) {
    addDownloadLink(
      els.optionDownloads,
      result.files.changed1_5x,
      `${tag}: ≥1.5倍 変動遺伝子 CSV (${s.changed1_5x ?? 0}件)`,
    );
  }
  const ptHash = (result.executedEffectiveModelConfigHash || result.effectiveModelConfigHash || "").replace(/^sha256:/, "").slice(0, 12);
  const ptTiming = INFERENCE_TIMING_LABELS[result.inferenceTimingMode] || "";
  const ptMetaTag = [ptTiming, ptHash ? `cfg:${ptHash}` : ""].filter(Boolean).join(" · ");
  summary.textContent = `${tag}${ptMetaTag ? ` (${ptMetaTag})` : ""}${shareText}${tfText}${gammaOffset} (Data B vs Data A): ≥1.5倍 ${s.changed1_5x}遺伝子 (up ${s.up1_5x ?? 0} / down ${s.down1_5x ?? 0})、≥2.0倍 ${s.changed2x}遺伝子 (up ${s.up2x ?? 0} / down ${s.down2x ?? 0})`;
  const scopeAudit = result.applicabilityScopeAudit;
  if (scopeAudit && scopeAudit.regimeBanner === "secondary_transcriptional_remodeling_dominant") {
    const rBanner = document.createElement("div");
    rBanner.className = "regime-scope-banner warning";
    rBanner.textContent = scopeAudit.regimeWarningMessage || "⚠ 慢性KO・長期阻害レジーム: 数日スケールの2次転写・クロマチン再編が支配的となり得るため、探索的TF仮説層 (tfCascadeMode='chronic') と併せて解釈してください。";
    summary.append(rBanner);
  }
  const zb = result.predictionFunnel?.zeroEffectBreakdown || s.zeroEffectBreakdown;
  if (zb) {
    const zbStrip = document.createElement("div");
    zbStrip.className = "zero-reason-strip";
    const zbPills = [
      `効果ゼロ遺伝子の内訳 — 保存部位なし: ${zb.noConservedOrRegisteredSiteGenes ?? 0}件`,
      `入力欠測・基準ゼロ: ${zb.inputUnmeasuredOrZeroBaselineGenes ?? 0}件`,
      `計算上の効果ゼロ: ${zb.computedZeroNetShiftGenes ?? 0}件`,
    ];
    for (const txt of zbPills) {
      const p = document.createElement("span");
      p.className = "zero-reason-pill";
      p.textContent = txt;
      zbStrip.append(p);
    }
    summary.append(zbStrip);
  }
  els.optionMessages.prepend(summary);

  const changes = result.topChanges || [];
  const seenChangeGenes = new Set(changes.map((r) => r.Gene_Symbol));
  const extraUncertainRows = (result.uncertainGeneRows || []).filter(
    (r) => r && r.Gene_Symbol && !seenChangeGenes.has(r.Gene_Symbol),
  );
  const allDisplayRows = [
    ...changes.map((r) => ({ item: r, isSubThresholdUncertain: false })),
    ...extraUncertainRows.map((r) => ({ item: r, isSubThresholdUncertain: true })),
  ];
  const tabBuckets = result.threeTabCandidateRows || {};
  const directRows = (tabBuckets.directRepressionRows || changes.filter((r) => r.direction === "down")).map((r) => ({
    item: r,
    isSubThresholdUncertain: false,
  }));
  const hijackRows = (
    tabBuckets.zeroSiteHijackRows ||
    changes
      .filter((r) => r.mechanism_class === "ago2_competition_derepression")
      .sort((a, b) => Number(b.calibrated_ago2_eviction_log2fc || 0) - Number(a.calibrated_ago2_eviction_log2fc || 0))
  ).map((r) => ({ item: r, isSubThresholdUncertain: false }));
  const tugRows = (
    tabBuckets.tugOfWarAndTrapRows ||
    allDisplayRows
      .map((x) => x.item)
      .filter(
        (r) =>
          Boolean(r.antagonistic_direct_vs_eviction_cancellation) ||
          r.nonlinear_phenomenon_class === "phenomenon_3_saturation_paralog_buffering" ||
          r.nonlinear_phenomenon_class === "phenomenon_4_apa_isoform_flip",
      )
  ).map((r) => ({ item: r, isSubThresholdUncertain: false }));

  const tabDefs = [
    ["all", `すべて (${allDisplayRows.length})`, allDisplayRows],
    ["direct_down", `直接抑制 ↓ (${directRows.length})`, directRows],
    ["zero_site_hijack_up", `登録部位なし・脱抑制候補 ↑ (${hijackRows.length})`, hijackRows],
    ["tug_of_war_and_traps", `綱引き相殺 & 既飽和/APAトラップ (${tugRows.length})`, tugRows],
  ];
  state.candidateTab = "all";
  els.optionTableWrap.hidden = false;

  const renderSelectedCandidateRows = (tabKey) => {
    state.candidateTab = tabKey;
    if (els.candidateCategoryTabs) {
      els.candidateCategoryTabs.innerHTML = "";
      for (const [tk, tLabel] of tabDefs) {
        const tBtn = document.createElement("button");
        tBtn.type = "button";
        tBtn.className = `ts-filter-pill ${tk === tabKey ? "active" : ""}`;
        tBtn.setAttribute("role", "tab");
        tBtn.setAttribute("aria-selected", tk === tabKey ? "true" : "false");
        tBtn.textContent = tLabel;
        tBtn.addEventListener("click", () => renderSelectedCandidateRows(tk));
        els.candidateCategoryTabs.append(tBtn);
      }
    }
    const foundDef = tabDefs.find(([tk]) => tk === tabKey) || tabDefs[0];
    const displayRows = foundDef[2];
    els.optionGeneTable.innerHTML = "";
    if (!displayRows.length) {
      const row = document.createElement("tr");
      const cell = document.createElement("td");
      cell.colSpan = 7;
      cell.className = "empty";
      const zbSuffix = zb
        ? `（内訳 — 保存部位なし: ${zb.noConservedOrRegisteredSiteGenes ?? 0}件 / 入力欠測・基準ゼロ: ${zb.inputUnmeasuredOrZeroBaselineGenes ?? 0}件 / 計算上の効果ゼロ: ${zb.computedZeroNetShiftGenes ?? 0}件）`
        : "";
      cell.textContent =
        tabKey !== "all"
          ? "選択した現象タブに該当する候補遺伝子はありません（他のタブを選択してください）。"
          : pr.effectivePerturbationRealized === false
            ? `モデル上の実効活性分子数変化がゼロ (${pr.perturbationStatus}) のため予測変化は0件です${zbSuffix}`
            : `1.5倍以上変化した遺伝子はありません${zbSuffix}（全遺伝子と効果ゼロ理由はデータB全遺伝子CSVで確認できます）`;
      row.append(cell);
      els.optionGeneTable.append(row);
      return;
    }
    const isCalMode = !["none", "off", "uncalibrated", "raw_biophysical"].includes(
      String(s.amplitudeCalibrationMode || "nested_cv_calibrated"),
    );
    for (const { item, isSubThresholdUncertain } of displayRows) {
      const row = document.createElement("tr");
      row.id = `option-gene-row-${item.Gene_Symbol}`;
      row.dataset.geneSymbol = item.Gene_Symbol;
      const geneCell = document.createElement("td");
      const txSuffix = item.representative_transcript_id ? ` (${item.representative_transcript_id})` : "";
      const subBadge = isSubThresholdUncertain ? " [<1.5× 不確実性対象]" : "";
      geneCell.textContent = `${item.Gene_Symbol}${txSuffix}${subBadge}`;
      geneCell.className = "carte-gene";

      const mechCell = document.createElement("td");
      const zeroReasonLabel = ZERO_EFFECT_REASON_LABELS[item.zero_effect_reason];
      const meta = MECHANISM_META[item.mechanism_class] || { label: item.mechanism_class || "-", pill: "direct" };
      const mBadge = document.createElement("span");
      mBadge.className = `mech-pill ${meta.pill}`;
      mBadge.textContent = zeroReasonLabel ? `${meta.label} (${zeroReasonLabel})` : meta.label;
      mechCell.append(mBadge);
      if (item.gene_role === "TF_Regulator") {
        const rBadge = document.createElement("span");
        rBadge.className = "role-pill";
        rBadge.textContent = "TF";
        mechCell.append(rBadge);
      }

      const effLfcNum = Number(
        (isCalMode && typeof item.calibrated_log2_fold_change === "number"
          ? item.calibrated_log2_fold_change
          : item.log2_fold_change) ?? 0,
      );
      const rawLfcNum = Number(item.log2_fold_change ?? 0);
      const effFold = Math.pow(2, Math.abs(effLfcNum)).toFixed(3);
      const effDir = Math.abs(effLfcNum) < 1e-4 ? "unchanged" : effLfcNum > 0 ? "up" : "down";

      const dirCell = document.createElement("td");
      dirCell.className = effDir === "up" ? "dir-up" : effDir === "down" ? "dir-down" : "";
      dirCell.textContent = effDir === "up" ? "↑ up" : effDir === "down" ? "↓ down" : "→ unchanged";

      const fcDisplay = `${effFold}× (${effLfcNum >= 0 ? "+" : ""}${effLfcNum.toFixed(3)} / 生${rawLfcNum >= 0 ? "+" : ""}${rawLfcNum.toFixed(3)})`;
      const pickCh = (calK, rawK) => Number((isCalMode && typeof item[calK] === "number" ? item[calK] : item[rawK]) ?? 0);
      const pChVal = pickCh("calibrated_perturbed_mirna_log2fc", "perturbed_mirna_log2fc");
      const sChVal = pickCh("calibrated_sibling_family_log2fc", "sibling_family_log2fc");
      const oChVal = pickCh("calibrated_other_mirnas_log2fc", "other_mirnas_log2fc");
      const nlChVal = pickCh("calibrated_nonlinear_interaction_log2fc", "nonlinear_interaction_log2fc");
      const tChVal = pickCh("calibrated_tf_cascade_log2fc", "tf_cascade_log2fc");
      const pCh = pChVal.toFixed(2);
      const sCh = sChVal.toFixed(2);
      const oCh = oChVal.toFixed(2);
      const nlCh = nlChVal.toFixed(2);
      const tCh = tChVal.toFixed(2);
      const dOccP = typeof item.delta_bound_ago2_perturbed === "number" ? item.delta_bound_ago2_perturbed.toFixed(3) : "0";
      const guarTag = item.isoform_bound_guarantee
        ? (ISOFORM_BOUND_GUARANTEE_LABELS[item.isoform_bound_guarantee] || item.isoform_bound_guarantee)
        : "";
      const scopeTag = item.isoform_bound_scope
        ? (ISOFORM_BOUND_SCOPE_LABELS[item.isoform_bound_scope] || item.isoform_bound_scope)
        : "";
      const signTag = item.isoform_sign_status
        ? ` · ${ISOFORM_SIGN_STATUS_LABELS[item.isoform_sign_status] || item.isoform_sign_status}`
        : "";
      const c15Tag = item.isoform_candidate_1_5x_status
        ? ` · ${ISOFORM_CANDIDATE_1_5X_STATUS_LABELS[item.isoform_candidate_1_5x_status] || item.isoform_candidate_1_5x_status}`
        : "";
      const isoMetaTag = guarTag ? ` (${guarTag}${scopeTag ? ` · ${scopeTag}` : ""}${signTag}${c15Tag})` : "";
      const primDiffers =
        typeof item.primary_isoform_min_log2fc === "number" &&
        typeof item.primary_isoform_max_log2fc === "number" &&
        typeof item.isoform_min_log2fc === "number" &&
        typeof item.isoform_max_log2fc === "number" &&
        (Math.abs(item.primary_isoform_min_log2fc - item.isoform_min_log2fc) > 1e-4 ||
          Math.abs(item.primary_isoform_max_log2fc - item.isoform_max_log2fc) > 1e-4);
      const primTag = primDiffers
        ? ` [一次MRE区間: ${item.primary_isoform_min_log2fc.toFixed(2)}..${item.primary_isoform_max_log2fc.toFixed(2)}]`
        : "";
      const utrOnlyDiffers =
        typeof item.utr_only_min_log2fc === "number" &&
        typeof item.utr_only_max_log2fc === "number" &&
        typeof item.isoform_min_log2fc === "number" &&
        typeof item.isoform_max_log2fc === "number" &&
        (Math.abs(item.utr_only_min_log2fc - item.isoform_min_log2fc) > 1e-4 ||
          Math.abs(item.utr_only_max_log2fc - item.isoform_max_log2fc) > 1e-4 ||
          (item.utr_only_sign_status && item.utr_only_sign_status !== item.isoform_sign_status));
      const utrCondTag = utrOnlyDiffers
        ? ` [UTR単独条件付: ${item.utr_only_min_log2fc.toFixed(2)}..${item.utr_only_max_log2fc.toFixed(2)} · ${ISOFORM_SIGN_STATUS_LABELS[item.utr_only_sign_status] || item.utr_only_sign_status || "-"}]`
        : "";
      const isoRange =
        typeof item.isoform_min_log2fc === "number" &&
        typeof item.isoform_max_log2fc === "number" &&
        (Math.abs(item.isoform_max_log2fc - item.isoform_min_log2fc) > 1e-4 ||
          item.isoform_sign_status === "sign_flip_confirmed" ||
          item.isoform_sign_status === "unresolved" ||
          primDiffers ||
          utrOnlyDiffers)
          ? ` · 許容区間[${item.isoform_min_log2fc.toFixed(2)}, ${item.isoform_max_log2fc.toFixed(2)}]${isoMetaTag}${primTag}${utrCondTag}`
          : "";
      const satHeadR = `操作:${pCh} 同族:${sCh} 他:${oCh} 非線形:${nlCh} TF:${tCh} · Δ占有:${dOccP}${isoRange} · R=${item.correction_R}`;
      row.append(geneCell, mechCell);
      for (const v of [item.dataA_tpm, item.dataB_tpm]) {
        const c = document.createElement("td");
        c.textContent = v;
        row.append(c);
      }
      row.append(dirCell);
      const fcCell = document.createElement("td");
      fcCell.textContent = fcDisplay;
      row.append(fcCell);

      const chCell = document.createElement("td");
      const badgeWrap = document.createElement("div");
      badgeWrap.className = "channel-badge-row";
      for (const [lbl, nv] of [
        ["操作", pChVal],
        ["同族", sChVal],
        ["他miR", oChVal],
        ["非線形", nlChVal],
        ["TF", tChVal],
      ]) {
        if (Math.abs(nv) < 0.01 && lbl !== "操作") continue;
        const bp = document.createElement("span");
        bp.className = `ch-pill ${nv > 0.01 ? "pos" : nv < -0.01 ? "neg" : ""}`;
        bp.textContent = `${lbl}:${nv >= 0 ? "+" : ""}${nv.toFixed(2)}`;
        badgeWrap.append(bp);
      }
      const evicVal = Number(item.calibrated_ago2_eviction_log2fc || 0);
      const hrVal = Number(item.baseline_repression_headroom_log2fc || 0);
      const etaVal = Number(item.fractional_derepression_eta || 0);
      const zHijVal = Number(item.competition_hijack_z_score || 0);
      if (evicVal >= 0.10) {
        const evPill = document.createElement("span");
        evPill.className = "ch-pill pos";
        evPill.textContent = `AGO2追い出し:+${evicVal.toFixed(2)}${zHijVal >= 1.5 ? ` (Z=${zHijVal.toFixed(1)})` : ""}`;
        badgeWrap.append(evPill);
      }
      if (hrVal >= 0.25 && etaVal >= 0.08) {
        const etaPill = document.createElement("span");
        etaPill.className = "ch-pill eta-gauge";
        etaPill.textContent = `ブレーキ解放η:${Math.round(etaVal * 100)}% (余地${hrVal.toFixed(2)})`;
        badgeWrap.append(etaPill);
      }
      if (item.antagonistic_direct_vs_eviction_cancellation === true || item.antagonistic_direct_vs_eviction_cancellation === "True") {
        const tugPill = document.createElement("span");
        tugPill.className = "ch-pill tug-warn";
        tugPill.textContent = `⚔綱引き相殺 (直接${pChVal.toFixed(2)} vs 追い出し+${evicVal.toFixed(2)})`;
        badgeWrap.append(tugPill);
      }
      if (item.apa_assumption_dependent_1_5x === true || item.apa_assumption_dependent_1_5x === "True") {
        const apaPill = document.createElement("span");
        apaPill.className = "ch-pill apa-warn";
        apaPill.textContent = "APA依存(要3′UTR定量)";
        badgeWrap.append(apaPill);
      }
      if (item.dose_top20_all_grid === true || item.dose_top20_all_grid === "True") {
        const stPill = document.createElement("span");
        stPill.className = "ch-pill sweetspot-stable-pill";
        stPill.textContent = "★全用量Top20安定";
        badgeWrap.append(stPill);
      }
      const protoBtn = document.createElement("button");
      protoBtn.type = "button";
      protoBtn.className = "gene-protocol-btn";
      protoBtn.textContent = "🧪 検証設計";
      protoBtn.addEventListener("click", () => selectGeneForInteractiveProtocolCard(item.Gene_Symbol));
      badgeWrap.append(protoBtn);
      const wfDet = document.createElement("details");
      wfDet.className = "channel-waterfall-drawer";
      const wfSum = document.createElement("summary");
      wfSum.textContent = isoRange ? "5チャネル内訳・許容区間を表示" : "5チャネル内訳・ウォーターフォールを表示";
      const wfMeta = document.createElement("p");
      wfMeta.className = "channel-waterfall-meta";
      wfMeta.textContent = satHeadR;
      wfDet.append(wfSum, wfMeta, buildGeneChannelWaterfallSvg(item));
      if (isoRange) {
        wfDet.append(buildConstructiveWitnessMiniBarSvg(item));
      }
      chCell.append(badgeWrap, wfDet);
      row.append(chCell);
      els.optionGeneTable.append(row);
    }
  };
  renderSelectedCandidateRows("all");
}

function buildConstructiveWitnessMiniBarSvg(gItem) {
  const ns = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(ns, "svg");
  svg.setAttribute("viewBox", "0 0 220 26");
  svg.setAttribute("class", "witness-minibar-svg");
  const loOuter = Number(gItem.outerMinLog2FC ?? gItem.minLog2FC ?? gItem.isoform_min_log2fc ?? 0);
  const hiOuter = Number(gItem.outerMaxLog2FC ?? gItem.maxLog2FC ?? gItem.isoform_max_log2fc ?? 0);
  const loAch = Number(gItem.achievedMinLog2FC ?? gItem.isoform_achieved_min_log2fc ?? loOuter);
  const hiAch = Number(gItem.achievedMaxLog2FC ?? gItem.isoform_achieved_max_log2fc ?? hiOuter);
  const nom = Number(gItem.nestedLog2FC ?? gItem.calibrated_log2_fold_change ?? gItem.log2_fold_change ?? 0);
  const spanAbs = Math.max(0.85, Math.abs(loOuter), Math.abs(hiOuter), Math.abs(nom)) * 1.15;
  const toX = (val) => Math.max(8, Math.min(212, 110 + (Number(val || 0) / spanAbs) * 100));

  const mk = (tag, attrs) => {
    const el = document.createElementNS(ns, tag);
    for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
    return el;
  };
  svg.append(
    mk("line", { x1: 8, y1: 13, x2: 212, y2: 13, class: "witness-axis-line" }),
    mk("line", { x1: 110, y1: 3, x2: 110, y2: 23, class: "witness-zero-line" }),
    mk("line", { x1: toX(-0.585), y1: 5, x2: toX(-0.585), y2: 21, class: "witness-thr-line" }),
    mk("line", { x1: toX(0.585), y1: 5, x2: toX(0.585), y2: 21, class: "witness-thr-line" })
  );
  const xOut1 = toX(Math.min(loOuter, hiOuter));
  const xOut2 = toX(Math.max(loOuter, hiOuter));
  svg.append(mk("rect", { x: xOut1, y: 7, width: Math.max(2, xOut2 - xOut1), height: 12, rx: 3, class: "witness-band-outer" }));
  const xAch1 = toX(Math.min(loAch, hiAch));
  const xAch2 = toX(Math.max(loAch, hiAch));
  svg.append(mk("rect", { x: xAch1, y: 9, width: Math.max(2, xAch2 - xAch1), height: 8, rx: 2, class: "witness-band-achieved" }));
  svg.append(
    mk("circle", { cx: xAch1, cy: 13, r: 3.5, class: "witness-dot-min" }),
    mk("circle", { cx: xAch2, cy: 13, r: 3.5, class: "witness-dot-max" }),
    mk("line", { x1: toX(nom), y1: 4, x2: toX(nom), y2: 22, class: "witness-nominal-tick" })
  );
  const ttl = document.createElementNS(ns, "title");
  ttl.textContent = `外側包含=[${loOuter.toFixed(3)}, ${hiOuter.toFixed(3)}] / 構成的達成証人=[${loAch.toFixed(3)}, ${hiAch.toFixed(3)}] log2FC`;
  svg.append(ttl);
  return svg;
}

const OPTION_URL_TO_ASYNC_JOB_TYPE = {
  "/api/options/mirna-perturbation": "mirna_perturbation",
  "/api/options/mirna": "mirna_perturbation",
  "/api/options/isomir": "isomir",
  "/api/options/reverse-mirage": "reverse_mirage",
  "/api/options/dose-response": "dose_response",
  "/api/options/stoichiometry-sensitivity": "stoichiometry",
  "/api/options/stoichiometry": "stoichiometry",
  "/api/options/mediation-verification": "mediation_verify",
  "/api/options/mediation-verify": "mediation_verify",
  "/api/options/protocol-card": "protocol_card",
  "/api/options/diff-rewire": "diff_rewire",
};

async function runJsonJobWithAsyncQueue(syncUrl, asyncJobType, payload, labelText, messageTargetEl = els.messages) {
  const msgContainer = messageTargetEl || els.messages;
  if (!state.config?.asyncJobsSupported || !asyncJobType) {
    const response = await fetch(syncUrl, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const data = await readApiResponse(response);
    if (!response.ok) throw new Error(data.error || "Request failed.");
    return data;
  }

  const subRes = await fetch("/api/jobs/submit", {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({ endpoint: syncUrl, jobType: asyncJobType, payload }),
  });
  if (subRes.status === 404) {
    const response = await fetch(syncUrl, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const data = await readApiResponse(response);
    if (!response.ok) throw new Error(data.error || "Request failed.");
    return data;
  }
  const subData = await readApiResponse(subRes);
  if (!subRes.ok) throw new Error(subData.error || "Job submission failed.");
  const asyncJobId = subData.asyncJobId;
  let cancelledByUser = false;
  let cancelRequestedMs = 0;

  const banner = document.createElement("div");
  banner.className = "message warn async-job-banner";
  const statusSpan = document.createElement("span");
  statusSpan.textContent = `${labelText} を実行中... (ジョブ ${asyncJobId})`;
  const cancelBtn = document.createElement("button");
  cancelBtn.type = "button";
  cancelBtn.className = "async-cancel-btn";
  cancelBtn.textContent = "中断";
  cancelBtn.addEventListener("click", async () => {
    cancelledByUser = true;
    cancelRequestedMs = Date.now();
    cancelBtn.disabled = true;
    statusSpan.textContent = `${labelText} の協調的中断を要求中... (ジョブ ${asyncJobId})`;
    try {
      await fetch(`/api/jobs/${encodeURIComponent(asyncJobId)}`, { method: "DELETE" });
    } catch {
      // Ignore network race on cancellation
    }
  });
  banner.append(statusSpan, cancelBtn);
  msgContainer.innerHTML = "";
  msgContainer.append(banner);

  const startedMs = Date.now();
  while (true) {
    await new Promise((resolve) => setTimeout(resolve, Date.now() - startedMs < 2000 ? 220 : 450));
    const pollRes = await fetch(`/api/jobs/${encodeURIComponent(asyncJobId)}`);
    const pollData = await readApiResponse(pollRes);
    if (!pollRes.ok) throw new Error(pollData.error || "Failed to poll async job status.");
    const st = pollData.status;
    if (st === "completed" && pollData.result && !cancelledByUser) {
      msgContainer.innerHTML = "";
      return pollData.result;
    }
    if (st === "failed") {
      throw new Error(pollData.error || "Async analysis failed.");
    }
    if (st === "cancelled" || (cancelledByUser && st === "completed") || (cancelledByUser && Date.now() - cancelRequestedMs > 30000)) {
      throw new Error("解析ジョブを中断しました。");
    }
    const elapsedSec = ((Date.now() - startedMs) / 1000).toFixed(1);
    statusSpan.textContent = st === "cancelling"
      ? `${labelText} を安全に停止中 (${elapsedSec}s)...`
      : `${labelText} を計算中 (${st} · ${elapsedSec}s)...`;
  }
}

async function postOption(url, payload) {
  if (!state.currentJobId) {
    throw new Error("先に基準状態 (Data A) の解析を実行してください。");
  }
  setOptionBusy(true);
  try {
    state.lastStep2Payload = { url, payload: JSON.parse(JSON.stringify(payload)) };
    const asyncType = OPTION_URL_TO_ASYNC_JOB_TYPE[url] || "";
    const data = await runJsonJobWithAsyncQueue(url, asyncType, payload, "Step 2 摂動・逆推論", els.optionMessages);
    renderOptionResult(data);
  } finally {
    setOptionBusy(false);
  }
}

async function stageBaselineRnaFile(baselineFile) {
  const response = await fetch("/api/stage-baseline-rna", {
    method: "POST",
    headers: {
      "Content-Type": "application/octet-stream",
      "X-Mir-File-Name": encodeURIComponent(baselineFile.name),
    },
    body: baselineFile,
  });
  const data = await readApiResponse(response);
  if (!response.ok) throw new Error(data.error || "RNA-seq upload failed.");
  return data.baselineRnaToken;
}

async function submitAnalysis(event) {
  event.preventDefault();
  if (state.busy || state.optionBusy) return;
  setBusy(true);
  setMessage("");
  try {
    const file = els.fileInput.files?.[0];
    const baselineFile = els.baselineRnaFile?.files?.[0];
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
    if (baselineFile && !state.demoInput) {
      filePayload.baselineRnaFileName = baselineFile.name;
      filePayload.baselineRnaToken = await stageBaselineRnaFile(baselineFile);
      if (els.baselineInputUnit?.value) filePayload.baselineInputUnit = els.baselineInputUnit.value;
      if (els.baselineValueColumn?.value) filePayload.baselineValueColumn = els.baselineValueColumn.value;
      if (els.baselineLengthColumn?.value) filePayload.baselineLengthColumn = els.baselineLengthColumn.value;
    }
    const stoichRaw = els.stoichiometryRatio?.value?.trim() || "";
    const utrProfilesRaw = els.utrIsoformProfilesText?.value?.trim() || "";
    const siteOrGeneIso = routeSiteOrGeneIsoformInput(els.siteIsoformRatiosText?.value || "");
    const optionsObj = {
      presetProfile: els.presetProfileSelect ? els.presetProfileSelect.value : "custom",
      matchingMode: els.matchingMode.value,
      siteOverlapMode: els.siteOverlapMode ? els.siteOverlapMode.value : "competitive",
      continuousSurvivalFormula: els.continuousSurvivalFormula ? els.continuousSurvivalFormula.value : "additive_log_efficacy",
      postBindingEfficacyMode: els.postBindingEfficacyMode ? els.postBindingEfficacyMode.value : "context_scaled",
      closeSiteInteractionMode: els.closeSiteInteractionMode ? els.closeSiteInteractionMode.value : "none",
      rankCouplingBeta: els.rankCouplingBeta ? Number(els.rankCouplingBeta.value) : 1.5,
      repressionMode: els.repressionMode ? els.repressionMode.value : "cooperative",
      ago2LoadingMode: els.ago2LoadingMode ? els.ago2LoadingMode.value : "calibrated",
      ago2PoolMode: els.ago2PoolMode ? els.ago2PoolMode.value : "proportional",
      maxMirnaMolecules: Number(els.maxMirna.value || 12000),
      stoichiometryRatio: stoichRaw ? Number(stoichRaw) : undefined,
      activeMirnaFraction: Number(els.activeMirnaFraction.value || 0.5),
      apoAgo2TurnoverRatio: els.apoAgo2TurnoverRatio ? Number(els.apoAgo2TurnoverRatio.value || 1.0) : 1.0,
      cdsDecoyDemandFraction: els.cdsDecoyDemandFraction ? Number(els.cdsDecoyDemandFraction.value || 0.0) : 0.0,
      nonconservedSeedSpongeFraction: els.nonconservedSeedSpongeFraction ? Number(els.nonconservedSeedSpongeFraction.value || 0.0) : 0.0,
      amplitudeCalibrationMode: els.amplitudeCalibrationMode ? els.amplitudeCalibrationMode.value : "raw_biophysical",
      stoichiometryMode: els.stoichiometryMode ? els.stoichiometryMode.value : "fixed_canonical",
      localAccessibilityMode: els.localAccessibilityMode ? els.localAccessibilityMode.value : "off",
      observedCellularAgo2OccupancyFraction: els.observedCellularAgo2Occupancy?.value?.trim()
        ? Number(els.observedCellularAgo2Occupancy.value)
        : undefined,
      repressionStrength: Number(els.repressionStrength.value || 0.8),
      maxMrnaMolecules: Number(els.maxMrna.value || 250000),
      randomSeed: els.randomSeed.value ? Number(els.randomSeed.value) : undefined,
      ...siteOrGeneIso,
    };
    if (utrProfilesRaw) {
      optionsObj.utrIsoformProfiles = utrProfilesRaw;
    }
    const step1UtrSeqRaw = els.step1UtrSequencesText?.value?.trim() || "";
    if (step1UtrSeqRaw) {
      optionsObj.utrSequencesText = step1UtrSeqRaw;
    }
    if (state.showcaseBaselineRnaText) {
      filePayload.baselineRnaText = state.showcaseBaselineRnaText;
    }
    if (state.activeShowcaseOptionsOverride) {
      Object.assign(optionsObj, state.activeShowcaseOptionsOverride);
    }
    const payload = {
      tissue: els.tissue.value,
      condition: els.condition.value,
      inputType: els.inputType.value,
      dataUseAcknowledged: els.dataUseAcknowledged.checked,
      ...filePayload,
      options: optionsObj,
    };
    state.lastStep1Payload = JSON.parse(JSON.stringify(payload));
    if (els.pastedText?.value && !state.lastStep1Payload.fileText && !file) {
      state.lastStep1Payload.fileText = els.pastedText.value;
    }
    let data;
    if (file && !state.demoInput && !serverFilePath) {
      const response = await fetch("/api/analyze-upload", {
        method: "POST",
        headers: {
          "Content-Type": "application/octet-stream",
          "X-Mir-File-Name": encodeURIComponent(file.name),
          "X-Mir-Analysis": encodeURIComponent(JSON.stringify(payload)),
        },
        body: file,
      });
      data = await readApiResponse(response);
      if (!response.ok) throw new Error(data.error || "Analysis failed.");
    } else {
      data = await runJsonJobWithAsyncQueue("/api/analyze", "step1_baseline", payload, "Step 1 基準状態平衡");
    }
    renderResult(data);
  } catch (error) {
    setMessage(error.message || String(error), "error");
  } finally {
    setBusy(false);
  }
}

function attachLocusOptionsToPayload(reqPayload) {
  if (els.optionLocus && !els.optionLocusWrap?.hidden && els.optionLocus.value) {
    reqPayload.locusId = els.optionLocus.value;
    if (els.optionLocus.value !== "ALL_LOCI" && els.optionLocusShareMode?.value) {
      reqPayload.locusShareMode = els.optionLocusShareMode.value;
      if (els.optionLocusShareMode.value === "custom" && els.optionLocusShareCustom?.value !== "") {
        reqPayload.locusShare = Number(els.optionLocusShareCustom.value);
      }
    }
  }
}

function attachPostPerturbationAgo2IpToPayload(reqPayload) {
  const sampleId = els.postAgo2IpSampleId?.value?.trim() || "";
  const csvText = els.postAgo2IpCsvText?.value?.trim() || "";
  const pertShareRaw = els.postAgo2IpPerturbedShare?.value?.trim() || "";
  const cellOccRaw = els.postAgo2IpCellularOccupancy?.value?.trim() || "";
  const panelShareRaw = els.postAgo2IpPanelShare?.value?.trim() || "";
  if (!sampleId && !csvText && !pertShareRaw && !cellOccRaw && !panelShareRaw) {
    return;
  }
  if (!sampleId) {
    throw new Error("処置後AGO2-IPデータを指定する場合は「処置後試料ID」を入力してください。");
  }
  if (!csvText && !pertShareRaw) {
    throw new Error("処置後AGO2-IP指定時は「ガイドカウント表」または「操作ガイド最終総装填シェア」のいずれかを入力してください。");
  }
  const repCnt = Math.max(1, Math.round(Number(els.postAgo2IpReplicateCount?.value || 1)));
  const repAggMode = els.postAgo2IpReplicateAggregationMode?.value || "biological_replicates";
  const denomScope = els.postAgo2IpDenominatorScope?.value || "all_sequenced_ago2_guides";
  const postObj = {
    sampleId,
    replicateCount: repCnt,
    replicateAggregationMode: repAggMode,
    denominatorScope: denomScope,
  };
  if (csvText) {
    postObj.csvText = csvText;
  }
  if (pertShareRaw !== "") {
    postObj.observedPerturbedLoadedShare = Number(pertShareRaw);
  }
  if (cellOccRaw !== "") {
    postObj.observedCellularAgo2OccupancyFraction = Number(cellOccRaw);
  }
  if (panelShareRaw !== "") {
    postObj.observedPanelLoadedShare = Number(panelShareRaw);
  }
  reqPayload.postPerturbationAgo2Ip = postObj;
}

function attachExpertPerturbationOverrides(reqPayload) {
  const maskedRaw = els.maskedSiteKeysText?.value?.trim() || "";
  if (maskedRaw) {
    if (maskedRaw.startsWith("[")) {
      reqPayload.maskedSiteKeys = JSON.parse(maskedRaw);
    } else {
      reqPayload.maskedSiteKeys = maskedRaw
        .split(/\r?\n/)
        .map((s) => s.trim())
        .filter(Boolean);
    }
  }
  const affRaw = els.siteAffinityOverridesText?.value?.trim() || "";
  if (affRaw) {
    reqPayload.siteAffinityOverrides = affRaw.startsWith("{") || affRaw.startsWith("[") ? JSON.parse(affRaw) : affRaw;
  }
  const utrSeqRaw = els.pertUtrSequencesText?.value?.trim() || "";
  if (utrSeqRaw) {
    reqPayload.utrSequencesText = utrSeqRaw;
  }
}

async function submitMirnaOption(event) {
  event.preventDefault();
  if (state.optionBusy) return;
  setOptionMessage("");
  try {
    const reqPayload = {
      jobId: state.currentJobId,
      mirna: els.optionMirna.value,
      effect: els.optionEffect.value,
      tfCascadeMode: els.tfCascadeMode ? els.tfCascadeMode.value : "auto",
      perturbFamily: Boolean(els.optionPerturbFamily?.checked),
    };
    const rawAssayHrs = els.assayDurationHours?.value?.trim() ?? "";
    if (rawAssayHrs !== "") {
      reqPayload.assayDurationHours = Number(rawAssayHrs);
    }
    attachLocusOptionsToPayload(reqPayload);
    attachPostPerturbationAgo2IpToPayload(reqPayload);
    attachExpertPerturbationOverrides(reqPayload);
    await postOption("/api/options/mirna-perturbation", reqPayload);
  } catch (error) {
    setOptionMessage(error.message || String(error), "error");
  }
}

async function submitDoseResponse() {
  if (state.optionBusy) return;
  setOptionMessage("");
  try {
    const reqPayload = {
      jobId: state.currentJobId,
      mirna: els.optionMirna.value,
      perturbFamily: Boolean(els.optionPerturbFamily?.checked),
      modality: els.doseModalitySelect ? els.doseModalitySelect.value : "mimic",
      tfCascadeMode: els.tfCascadeMode ? els.tfCascadeMode.value : "off",
    };
    attachExpertPerturbationOverrides(reqPayload);
    const empDoseRaw = els.empiricalDoseSeriesText?.value?.trim() || "";
    if (empDoseRaw) {
      reqPayload.empiricalDoseSeries = JSON.parse(empDoseRaw);
    }
    await postOption("/api/options/dose-response", reqPayload);
  } catch (error) {
    setOptionMessage(error.message || String(error), "error");
  }
}

async function submitMediationVerification() {
  if (state.optionBusy) return;
  setOptionMessage("");
  try {
    const targetGene = els.mediationTargetGene?.value?.trim() || "";
    const candidateMediator = els.mediationCandidateMediator?.value?.trim() || "";
    if (!targetGene || !candidateMediator) {
      throw new Error("媒介経路検証には「検証対象遺伝子 (targetGene)」と「候補媒介因子 / 部位キー (candidateMediator)」の両方を入力してください。");
    }
    const reqPayload = {
      jobId: state.currentJobId,
      mirna: els.optionMirna.value,
      effect: els.optionEffect.value,
      perturbFamily: Boolean(els.optionPerturbFamily?.checked),
      targetGene,
      candidateMediator,
      pathwayType: els.mediationPathwayType?.value || "endogenous_mirna_derepression",
    };
    attachExpertPerturbationOverrides(reqPayload);
    const evRaw = els.mediationEvidenceJson?.value?.trim() || "";
    if (evRaw) {
      reqPayload.experimentalBlindedEvidence = JSON.parse(evRaw);
    }
    await postOption("/api/options/mediation-verification", reqPayload);
  } catch (error) {
    setOptionMessage(error.message || String(error), "error");
  }
}

async function submitStoichiometrySensitivity() {
  if (state.optionBusy) return;
  setOptionMessage("");
  try {
    const reqPayload = {
      jobId: state.currentJobId,
      mirna: els.optionMirna.value,
      effect: els.optionEffect.value,
      tfCascadeMode: els.tfCascadeMode ? els.tfCascadeMode.value : "auto",
      perturbFamily: Boolean(els.optionPerturbFamily?.checked),
    };
    const rawAssayHrs = els.assayDurationHours?.value?.trim() ?? "";
    if (rawAssayHrs !== "") {
      reqPayload.assayDurationHours = Number(rawAssayHrs);
    }
    if (els.optionLocus && !els.optionLocusWrap?.hidden && els.optionLocus.value) {
      reqPayload.locusId = els.optionLocus.value;
      if (els.optionLocus.value !== "ALL_LOCI" && els.optionLocusShareMode?.value) {
        reqPayload.locusShareMode = els.optionLocusShareMode.value;
        if (els.optionLocusShareMode.value === "custom" && els.optionLocusShareCustom?.value !== "") {
          reqPayload.locusShare = Number(els.optionLocusShareCustom.value);
        }
      }
    }
    attachPostPerturbationAgo2IpToPayload(reqPayload);
    attachExpertPerturbationOverrides(reqPayload);
    await postOption("/api/options/stoichiometry-sensitivity", reqPayload);
  } catch (error) {
    setOptionMessage(error.message || String(error), "error");
  }
}

async function submitReverseMirage(event) {
  event.preventDefault();
  if (state.optionBusy) return;
  setOptionMessage("");
  try {
    const payload = { jobId: state.currentJobId };
    if (els.reverseTargetScoreScope?.value) payload.targetScoreScope = els.reverseTargetScoreScope.value;
    if (els.reversePerturbationTimeframe?.value) payload.perturbationTimeframe = els.reversePerturbationTimeframe.value;

    const mode = state.reverseInputMode || "expression_table";
    if (mode === "effect_table") {
      const effText = els.observedEffectText?.value?.trim() || "";
      if (!effText) {
        throw new Error("差次発現表 (Gene_Symbol, log2FC, SE) を選択または貼り付けてください。");
      }
      payload.observedEffectText = effText;
      if (els.reverseAssumedRho?.value !== undefined && els.reverseAssumedRho?.value !== "") {
        payload.assumedInterGeneCorrelation = Number(els.reverseAssumedRho.value);
      }
    } else if (mode === "replicate_matrix") {
      const matText = els.replicateMatrixText?.value?.trim() || "";
      const desText = els.replicateDesignText?.value?.trim() || "";
      if (!matText || !desText) {
        throw new Error("反復発現行列と実験デザイン対応表 (sample, group, donor, biosample, batch) の両方を入力してください。");
      }
      payload.replicateMatrixText = matText;
      payload.replicateDesignText = desText;
      if (els.reverseEstimandMode?.value) payload.estimandMode = els.reverseEstimandMode.value;
      payload.permutationCount = Number(els.reversePermutations?.value ?? 500);
    } else {
      const obsFile = els.observedRnaFile?.files?.[0];
      const obsText = els.observedRnaText?.value?.trim() || "";
      if (els.observedInputUnit?.value) payload.observedInputUnit = els.observedInputUnit.value;
      if (els.observedValueColumn?.value) payload.observedValueColumn = els.observedValueColumn.value;
      if (els.observedLengthColumn?.value) payload.observedLengthColumn = els.observedLengthColumn.value;
      if (obsFile) {
        payload.observedRnaToken = await stageBaselineRnaFile(obsFile);
      } else if (obsText) {
        payload.observedRnaText = obsText;
      } else {
        throw new Error("処置後 RNA-seq ファイルを選択するか、発現表を貼り付けてください。");
      }
    }
    await postOption("/api/options/reverse-mirage", payload);
  } catch (error) {
    setOptionMessage(error.message || String(error), "error");
  }
}

async function submitIsomirOption(event) {
  event.preventDefault();
  if (state.optionBusy) return;
  setOptionMessage("");
  try {
    const isoBVal = els.isomirB?.value || "";
    const expSites = els.experimentalSitesText?.value?.trim() || "";
    const utrSeqText = els.utrSequencesText?.value?.trim() || "";
    const rawCandMode = els.isomirCandidateMode?.value || "db_plus_sequence_shifted";
    const effCandMode = expSites && rawCandMode === "db_plus_sequence_shifted" ? "db_plus_experimental" : rawCandMode;
    const origSeq = els.originalSequenceInput?.value?.trim() || "";
    const isoASeq = els.isomirASequenceInput?.value?.trim() || "";
    const reqPayload = {
      jobId: state.currentJobId,
      originalMirna: els.originalMirna.value,
      isomirA: els.isomirA.value,
      isomirAPercent: Number(els.isomirAPercent.value),
      isomirB: isoBVal,
      isomirBPercent: isoBVal ? Number(els.isomirBPercent.value) : 0,
      isomirCandidateMode: effCandMode,
    };
    attachExpertPerturbationOverrides(reqPayload);
    if (origSeq) {
      reqPayload.originalSequence = origSeq;
    }
    if (isoASeq) {
      reqPayload.isomirASequence = isoASeq;
    }
    if (utrSeqText) {
      reqPayload.utrSequencesText = utrSeqText;
    }
    if (expSites) {
      reqPayload.experimentalSitesText = expSites;
    }
    await postOption("/api/options/isomir", reqPayload);
  } catch (error) {
    setOptionMessage(error.message || String(error), "error");
  }
}

async function loadDemoInput() {
  const demo = state.config?.demoInputs?.find((item) => item.id === "HCT116_miRNA.fastq");
  const keepContinuousMode = CONTINUOUS_MODES.has(els.matchingMode?.value || "");
  if (!demo) {
    state.demoInput = null;
    els.tissue.value = "liver";
    els.condition.value = "normal";
    els.inputType.value = "ngs";
    if (!keepContinuousMode) {
      els.matchingMode.value = "stable_da";
    }
    els.activeMirnaFraction.value = "0.5";
    els.repressionStrength.value = "0.8";
    els.fileInput.value = "";
    els.serverFilePath.value = "";
    els.pastedText.value = [
      "miRNA,expression",
      "hsa-miR-demo-a-5p,42",
      "hsa-miR-demo-b-5p,31",
      "hsa-miR-demo-c-3p,18",
      "hsa-miR-demo-iso-3p.1,16",
      "hsa-miR-demo-d-5p,9",
    ].join("\n");
    if (els.pasteDrawer) els.pasteDrawer.open = true;
    els.dataUseAcknowledged.checked = true;
    renderIsomirSelectors("hsa-miR-demo-iso-3p.1");
    updateCalculationSummary();
    setMessage("デモ入力を読み込みました（liver / normal）— 「基準プロファイル (Data A) 解析開始」を押してください。", "ok");
    updateAvailability();
    return;
  }
  state.demoInput = demo.id;
  els.tissue.value = demo.tissue;
  els.condition.value = demo.condition;
  els.inputType.value = "ngs";
  if (!keepContinuousMode) {
    els.matchingMode.value = "stable_da";
  }
  els.activeMirnaFraction.value = "0.5";
  els.repressionStrength.value = "0.8";
  if (state.config?.mirnas?.includes("hsa-let-7a-5p")) {
    renderOptionMirnaOptions("hsa-let-7a-5p");
  }
  renderIsomirSelectors();
  els.fileInput.value = "";
  els.serverFilePath.value = "";
  els.pastedText.value = "";
  els.dataUseAcknowledged.checked = true;
  updateCalculationSummary();
  setMessage(`${demo.label} デモを読み込みました（colon / cancer）— 「基準プロファイル (Data A) 解析開始」を押してください。`, "ok");
  updateAvailability();
}

/* Wire Interactive Controls */
els.simpleModeBtn?.addEventListener("click", () => setComplexityMode("simple"));
els.expertModeBtn?.addEventListener("click", () => setComplexityMode("expert"));
els.openExpertInlineBtn?.addEventListener("click", () => setComplexityMode("expert"));
els.presetProfileSelect?.addEventListener("change", () => {
  if (els.presetProfileSelect.value && els.presetProfileSelect.value !== "custom") {
    applyPresetProfile(els.presetProfileSelect.value);
  }
});

for (const btn of document.querySelectorAll("[data-workflow-target]")) {
  btn.addEventListener("click", () => setWorkflowMode(btn.dataset.workflowTarget));
}

for (const btn of document.querySelectorAll("[data-reverse-mode]")) {
  btn.addEventListener("click", () => setReverseInputMode(btn.dataset.reverseMode));
}

for (const settingEl of [
  els.matchingMode,
  els.siteOverlapMode,
  els.continuousSurvivalFormula,
  els.postBindingEfficacyMode,
  els.closeSiteInteractionMode,
  els.activeMirnaFraction,
  els.apoAgo2TurnoverRatio,
  els.cdsDecoyDemandFraction,
  els.nonconservedSeedSpongeFraction,
  els.amplitudeCalibrationMode,
  els.stoichiometryMode,
  els.localAccessibilityMode,
  els.observedCellularAgo2Occupancy,
  els.rankCouplingBeta,
  els.repressionMode,
  els.ago2LoadingMode,
  els.ago2PoolMode,
  els.repressionStrength,
  els.maxMirna,
  els.maxMrna,
  els.stoichiometryRatio,
]) {
  const onManualSettingEdit = () => {
    state.selectedPresetId = null;
    updateCalculationSummary();
  };
  settingEl?.addEventListener("change", onManualSettingEdit);
  settingEl?.addEventListener("input", onManualSettingEdit);
}

els.modalityCardGrid?.addEventListener("click", (event) => {
  const card = event.target.closest(".modality-card");
  if (!card || !els.optionEffect) return;
  els.optionEffect.value = card.dataset.effect;
  syncModalityCards();
});
els.optionEffect?.addEventListener("change", syncModalityCards);
els.optionLocus?.addEventListener("change", syncLocusShareControls);
els.optionLocusShareMode?.addEventListener("change", syncLocusShareControls);

wireTextFileToTextarea(els.observedEffectFile, els.observedEffectText);
wireTextFileToTextarea(els.replicateMatrixFile, els.replicateMatrixText);
wireTextFileToTextarea(els.postAgo2IpCsvFile, els.postAgo2IpCsvText);
els.replicateMatrixFile?.addEventListener("change", () => setTimeout(updateReplicateDesignLivePreview, 50));
els.replicateMatrixText?.addEventListener("input", updateReplicateDesignLivePreview);
els.replicateDesignText?.addEventListener("input", updateReplicateDesignLivePreview);

setupDropzone(
  els.mirnaDropzone,
  els.fileInput,
  els.mirnaFileBadge,
  "未選択（デモまたは下の貼り付けも可）",
  clearDemoInput,
);
setupDropzone(
  els.baselineDropzone,
  els.baselineRnaFile,
  els.baselineFileBadge,
  "未指定：選択組織のHPA参照を使用",
  () => {
    clearDemoInput();
    updateAvailability();
    inspectRnaFileHeader(
      els.baselineRnaFile,
      els.baselineColumnConfig,
      els.baselineInputUnit,
      els.baselineValueColumn,
      els.baselineLengthWrap,
      els.baselineLengthColumn,
    );
  },
);
setupDropzone(
  els.observedDropzone,
  els.observedRnaFile,
  els.observedFileBadge,
  "未選択（下のテキスト貼り付けも利用可能）",
  () => {
    inspectRnaFileHeader(
      els.observedRnaFile,
      els.observedColumnConfig,
      els.observedInputUnit,
      els.observedValueColumn,
      els.observedLengthWrap,
      els.observedLengthColumn,
    );
  },
);
els.baselineInputUnit?.addEventListener("change", () => {
  if (els.baselineLengthWrap && els.baselineInputUnit) {
    els.baselineLengthWrap.hidden = els.baselineInputUnit.value !== "counts";
  }
});
els.observedInputUnit?.addEventListener("change", () => {
  if (els.observedLengthWrap && els.observedInputUnit) {
    els.observedLengthWrap.hidden = els.observedInputUnit.value !== "counts";
  }
});
els.observedRnaText?.addEventListener("input", () => {
  if (!els.observedRnaFile?.files?.length) {
    populateRnaColumnControls(
      els.observedRnaText.value,
      els.observedColumnConfig,
      els.observedInputUnit,
      els.observedValueColumn,
      els.observedLengthWrap,
      els.observedLengthColumn,
    );
  }
});
els.inputType?.addEventListener("change", () => {
  if (els.inputType.value === "ago2_ip") {
    // S-05: AGO2-IP measures guide composition within loaded AGO2, NOT 100% cellular AGO2 saturation!
    if (els.activeMirnaFraction) els.activeMirnaFraction.value = "0.85";
    if (els.ago2LoadingMode) els.ago2LoadingMode.value = "linear";
    updateCalculationSummary();
  } else if (els.inputType.value === "aqseq") {
    // G-01: 4N UMI-deduplicated AQ-seq eliminates ligation saturation -> switch to 5'-nt linear MID loading
    if (els.ago2LoadingMode) els.ago2LoadingMode.value = "5nt_linear";
    updateCalculationSummary();
  } else if (els.ago2LoadingMode && els.ago2LoadingMode.value === "5nt_linear") {
    els.ago2LoadingMode.value = "calibrated";
    updateCalculationSummary();
  }
});

function renderShowcaseCardsFromConfig(showcases) {
  if (!els.showcaseCardGrid || !Array.isArray(showcases) || showcases.length === 0) return;
  els.showcaseCardGrid.innerHTML = "";
  for (const sc of showcases) {
    const btn = document.createElement("button");
    btn.type = "button";
    btn.className = "showcase-card";
    btn.dataset.showcaseId = sc.id;
    const kicker = document.createElement("span");
    kicker.className = "showcase-kicker";
    kicker.textContent = sc.badge || "Discovery Showcase";
    const strong = document.createElement("strong");
    strong.textContent = sc.title || sc.id;
    const small = document.createElement("small");
    small.textContent = sc.subtitle || sc.whyUnique || "";
    btn.append(kicker, strong, small);
    els.showcaseCardGrid.append(btn);
  }
}

async function runSignatureShowcase(showcaseId) {
  if (state.busy || state.optionBusy) return;
  const showcases = state.config?.signatureShowcases || [];
  // Support both canonical SSOT IDs and legacy HTML fallback IDs
  const legacyMap = {
    ago2_hijack_hmga2: "showcase_indirect_derepression",
    isomir_5p_rewiring: "showcase_5p_isomir_rewiring",
    reverse_paralog_deconvolution: "showcase_reverse_driver_vs_shadow",
  };
  const resolvedId = legacyMap[showcaseId] || showcaseId;
  const sc = showcases.find((item) => item.id === resolvedId || item.id === showcaseId);
  if (!sc) return;

  clearDemoInput();
  // Clear stale file inputs & expert overrides before 1-click showcase execution
  for (const fileEl of [els.fileInput, els.baselineRnaFile, els.observedRnaFile, els.observedEffectFile, els.replicateMatrixFile, els.postAgo2IpCsvFile]) {
    if (fileEl) fileEl.value = "";
  }
  for (const txtEl of [
    els.serverFilePath,
    els.utrIsoformProfilesText,
    els.siteIsoformRatiosText,
    els.observedCellularAgo2Occupancy,
    els.maskedSiteKeysText,
    els.siteAffinityOverridesText,
    els.pertUtrSequencesText,
    els.postAgo2IpSampleId,
    els.postAgo2IpCsvText,
    els.postAgo2IpPerturbedShare,
    els.postAgo2IpCellularOccupancy,
    els.postAgo2IpPanelShare,
    els.observedRnaText,
  ]) {
    if (txtEl) txtEl.value = "";
  }
  if (els.mirnaFileBadge) {
    els.mirnaFileBadge.textContent = "未選択（デモまたは下の貼り付けも可）";
    els.mirnaFileBadge.classList.remove("loaded");
  }
  if (els.baselineFileBadge) {
    els.baselineFileBadge.textContent = "未指定：選択組織のHPA参照を使用";
    els.baselineFileBadge.classList.remove("loaded");
  }
  state.showcaseBaselineRnaText = sc.step1?.baselineRnaText || "";
  state.activeShowcaseOptionsOverride = sc.step1?.options ? { ...sc.step1.options } : null;
  if (els.dataUseAcknowledged) els.dataUseAcknowledged.checked = true;
  if (els.pasteDrawer) els.pasteDrawer.open = true;

  const s1 = sc.step1 || {};
  if (s1.tissue && els.tissue) {
    els.tissue.value = s1.tissue;
    updateAvailability();
  }
  if (s1.condition && els.condition) {
    els.condition.value = s1.condition;
    updateAvailability();
  }
  if (s1.inputType && els.inputType) {
    els.inputType.value = s1.inputType;
  }
  const opts = s1.options || {};
  if (opts.presetProfile && els.presetProfileSelect) {
    els.presetProfileSelect.value = opts.presetProfile;
    applyPresetProfile(opts.presetProfile);
  }
  if (opts.matchingMode && els.matchingMode) els.matchingMode.value = opts.matchingMode;
  if (opts.activeMirnaFraction != null && els.activeMirnaFraction) els.activeMirnaFraction.value = String(opts.activeMirnaFraction);
  if (opts.observedCellularAgo2OccupancyFraction != null && els.observedCellularAgo2Occupancy) {
    els.observedCellularAgo2Occupancy.value = String(opts.observedCellularAgo2OccupancyFraction);
  }
  if (opts.maxMirnaMolecules != null && els.maxMirna) els.maxMirna.value = String(opts.maxMirnaMolecules);
  if (opts.maxMrnaMolecules != null && els.maxMrna) els.maxMrna.value = String(opts.maxMrnaMolecules);
  if (opts.apoAgo2TurnoverRatio != null && els.apoAgo2TurnoverRatio) els.apoAgo2TurnoverRatio.value = String(opts.apoAgo2TurnoverRatio);
  if (els.pastedText && s1.pastedText) {
    els.pastedText.value = s1.pastedText;
  }
  if (els.step1UtrSequencesText) {
    els.step1UtrSequencesText.value = s1.utrSequencesText || "";
  }
  if (opts.presetProfile && els.presetProfileSelect) {
    els.presetProfileSelect.value = opts.presetProfile;
  }
  syncSubmitState();

  const s2Opt = sc.step2Option;
  const s2 = sc.step2Payload || {};
  if (s2Opt === "isomir") {
    setWorkflowMode("isomir");
  } else if (s2Opt === "reverse_mirage") {
    setWorkflowMode("reverse");
  } else {
    setWorkflowMode("forward");
  }

  try {
    await submitAnalysis(new Event("submit"));
  } finally {
    state.showcaseBaselineRnaText = "";
    state.activeShowcaseOptionsOverride = null;
  }
  if (!state.currentJobId) return;

  if (s2Opt === "mirna_perturbation") {
    if (els.optionMirna && s2.mirna) {
      renderOptionMirnaOptions(s2.mirna);
      els.optionMirna.value = s2.mirna;
    }
    if (els.optionEffect && s2.effect) els.optionEffect.value = s2.effect;
    syncModalityCards();
    await postOption("/api/options/mirna-perturbation", { jobId: state.currentJobId, ...s2 });
  } else if (s2Opt === "dose_response") {
    if (els.optionMirna && s2.mirna) {
      renderOptionMirnaOptions(s2.mirna);
      els.optionMirna.value = s2.mirna;
    }
    syncModalityCards();
    await postOption("/api/options/dose-response", { jobId: state.currentJobId, ...s2 });
  } else if (s2Opt === "isomir") {
    if (els.originalMirna && s2.originalMirna) {
      renderIsomirSelectors(s2.originalMirna, s2.isomirA || "", s2.isomirB || "");
    }
    const pctA = s2.isomirAPercent ?? s2.percentA;
    if (els.isomirAPercent && pctA != null) {
      els.isomirAPercent.value = String(pctA);
    }
    await postOption("/api/options/isomir", {
      jobId: state.currentJobId,
      ...s2,
      ...(pctA != null ? { isomirAPercent: Number(pctA), percentA: Number(pctA) } : {}),
    });
  } else if (s2Opt === "reverse_mirage") {
    setReverseInputMode("effect_table");
    if (els.observedEffectText && s2.effectTableText) {
      els.observedEffectText.value = s2.effectTableText;
    }
    await postOption("/api/options/reverse-mirage", {
      jobId: state.currentJobId,
      reverseInputMode: "effect_table",
      ...s2,
    });
  } else if (s2Opt === "diff_rewire") {
    await postOption("/api/options/diff-rewire", {
      jobId: state.currentJobId,
      ...s2,
    });
  }
}

els.showcaseCardGrid?.addEventListener("click", (ev) => {
  const btn = ev.target.closest("[data-showcase-id]");
  if (btn) {
    runSignatureShowcase(btn.dataset.showcaseId);
  }
});

els.form.addEventListener("submit", submitAnalysis);
els.tissue.addEventListener("change", () => {
  clearDemoInput();
  updateAvailability();
});
els.condition.addEventListener("change", () => {
  clearDemoInput();
  updateAvailability();
});
els.serverFilePath.addEventListener("input", clearDemoInput);
els.pastedText.addEventListener("input", clearDemoInput);
els.demoButton.addEventListener("click", loadDemoInput);
els.optionMirnaFilter?.addEventListener("input", () => renderOptionMirnaOptions());
els.optionMirna?.addEventListener("change", () => {
  updateOptionFamilyHint();
  updateLocusSelector();
});
els.originalMirna?.addEventListener("change", () => updateIsomirPartnerOptions());
els.isomirA?.addEventListener("change", () => updateIsomirPartnerOptions(els.isomirA.value, els.isomirB?.value || ""));
els.isomirB?.addEventListener("change", () => {
  if (els.isomirBPercent) {
    if (!els.isomirB.value) {
      els.isomirBPercent.value = "0";
      els.isomirBPercent.disabled = true;
    } else {
      if (els.isomirBPercent.value === "0") els.isomirBPercent.value = "10";
      els.isomirBPercent.disabled = false;
    }
  }
  updateIsomirAlignmentHint();
});
els.mirnaOptionForm.addEventListener("submit", submitMirnaOption);
els.doseResponseButton?.addEventListener("click", submitDoseResponse);
els.stoichiometryButton?.addEventListener("click", submitStoichiometrySensitivity);
els.mediationVerifyButton?.addEventListener("click", submitMediationVerification);
els.reverseMirageForm?.addEventListener("submit", submitReverseMirage);
els.isomirOptionForm.addEventListener("submit", submitIsomirOption);

loadConfig().catch((error) => {
  els.dbStatus.textContent = "DBエラー";
  els.dbStatus.className = "reference-status-text warn";
  els.referenceStrip.innerHTML = "";
  els.referenceStrip.append(chip("reference-chip", "状態", "読み込みエラー"));
  syncSubmitState();
  setMessage(error.message, "error");
});

applyPresetProfile(els.presetProfileSelect.value);
setComplexityMode("simple");
setWorkflowMode("forward");
setReverseInputMode("expression_table");
syncModalityCards();
syncSubmitState();
