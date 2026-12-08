import { el, linePath, option, svg, svgLine, valueRange } from "./ui.js";

const METHODS = {
  v2: "SCAW-RVNE",
  v2_segment_mean: "Segmentation only",
  fixed_uniform_7: "Uniform window (7 columns)",
  scaw_rvne: "SCAW-RVNE",
  rvne_retuned: "Independently tuned RVNE",
  rvne_shared: "RVNE (shared parameters)",
  retuned: "Independently tuned RVNE",
  column_shared: "RVNE (shared parameters)",
  A: "A · Uniform window",
  B: "B · Segmentation",
  C: "C · Center weighting",
  D: "D · SCAW-RVNE",
  shannon: "Shannon",
  kl: "KL divergence",
  jsd: "Jensen–Shannon divergence",
  blosum62_sop: "BLOSUM62 sum of pairs",
  blosum62_cost: "BLOSUM62 substitution cost",
  adjusted_entropy: "Adjusted entropy",
  al2co_variance: "AL2CO variance",
  clustalw_consensus: "ClustalW consensus",
};
const METRICS = {
  auroc: "AUROC", auprc: "AUPRC", iou: "IoU", spearman: "Spearman",
  recall_5: "Top-5% recall", recall_10: "Top-10% recall",
  motif_iou: "Motif IoU", motif_recall: "Motif recall",
  rate_spearman: "Rate Spearman", auroc_low_medium: "Low vs medium AUROC",
  auroc_medium_high: "Medium vs high AUROC", auroc_low_high: "Low vs high AUROC",
  sensitivity: "Sensitivity", specificity: "Specificity", scored_fraction: "Scored fraction",
};
const SCENARIOS = {
  "main/all": "Main experiment",
  "motif/3": "Synthetic motif · 3 residues",
  "motif/5": "Synthetic motif · 5 residues",
  "motif/8": "Synthetic motif · 8 residues",
  "indel/low": "Low gap occupancy",
  "indel/medium": "Medium gap occupancy",
  "indel/high": "High gap occupancy",
  "mutation/all": "Three mutation rates",
};
const CRITERIA = [["auroc", "Validation AUROC"], ["auprc", "Validation AUPRC"]];
const CATALYTIC_ORDER = ["scaw_rvne", "rvne_shared", "rvne_retuned",
  "shannon", "kl", "jsd", "blosum62_sop", "blosum62_cost", "adjusted_entropy", "al2co_variance", "clustalw_consensus"];
const SYNTHETIC_ORDER = ["column_shared", "retuned", "A", "B", "C", "D"];
const COMPARISON_ORDER = ["SCAW-RVNE", "RVNE", "Shannon", "KL", "JSD", "BLOSUM62"];
const methodLabel = (method) => METHODS[method] ?? method;
const stat = (value) => value == null ? "—" : value.toFixed(4);
const isScaw = (method) => ["SCAW-RVNE", "scaw_rvne", "D", "v2"].includes(method);
const copy = (text) => el("p", { className: "bench-copy", text });
const intro = (text) => el("p", { className: "bench-copy bench-intro", text });

function table(headers, rows) {
  const head = el("thead", {}, [el("tr", {}, headers.map((text) => el("th", { scope: "col", text })))]);
  const body = el("tbody", {}, rows.map(([name, ...values]) => el("tr", {}, [
    el("th", { scope: "row", text: name }),
    ...values.map((text) => el("td", { text })),
  ])));
  return el("div", { className: "table-scroll" }, [el("table", {}, [head, body])]);
}

function labeledSelect(label, options) {
  const select = el("select", {}, options.map(([value, text]) => option(value, text)));
  return [el("label", { className: "field" }, [el("span", { text: label }), select]), select];
}

function panel(title, ...children) {
  return el("section", { className: "panel bench-panel" }, [
    el("div", { className: "panel-heading" }, [el("h2", { text: title })]),
    ...children,
  ]);
}

function barChart(rows, label, { low = 0, high = 1, format = stat } = {}) {
  const x = (value) => (value - low) * 100 / (high - low);
  const bars = rows.map(([method, value]) => el("div", { className: "bar-row" }, [
    el("span", { text: methodLabel(method) }),
    el("div", { className: "bar-track", "aria-hidden": "true" }, [
      ...(low < 0 ? [el("i", { className: "bar-zero" })] : []),
      ...(value == null ? [] : [el("i", {
        className: isScaw(method) ? "bar" : "bar bar-comparator",
        style: `left:${Math.min(x(0), x(value))}%;width:${Math.abs(x(value) - x(0))}%`,
      })]),
    ]),
    el("span", { className: "bar-value", text: format(value) }),
  ]));
  const ticks = Array.from({ length: 5 }, (_, i) =>
    el("span", { text: String(Number((low + i * (high - low) / 4).toFixed(2))) }));
  const axis = el("div", { className: "bar-row bar-axis", "aria-hidden": "true" }, [
    el("span", { text: label }), el("div", { className: "bar-ticks" }, ticks), el("span"),
  ]);
  return el("div", { className: "bar-chart", role: "group", "aria-label": `${label} by method` }, [...bars, axis]);
}

function comparison(data, order, metrics, selected) {
  const rows = order.filter((method) => data[method]).map((method) => [method, data[method]]);
  if (!rows.length) return [copy("Recorded results are unavailable.")];
  return [el("div", { className: metrics.length <= 4 ? "bench-comparison bench-comparison-pair" : "bench-comparison" }, [
    barChart(rows.map(([method, scores]) => [method, scores[selected]]), METRICS[selected],
      { low: ["spearman", "rate_spearman"].includes(selected) ? -1 : 0 }),
    table(["Method", ...metrics.map((key) => METRICS[key])],
      rows.map(([method, scores]) => [methodLabel(method), ...metrics.map((key) => stat(scores[key]))])),
  ])];
}

function benchmark1({ comparison: overview, experiments }) {
  const mainMetrics = ["auroc", "auprc", "iou", "spearman"];
  const [mainField, mainMetric] = labeledSelect("Chart metric", mainMetrics.map((key) => [key, METRICS[key]]));
  const main = el("div");
  const showMain = () => main.replaceChildren(...comparison(overview, COMPARISON_ORDER, mainMetrics, mainMetric.value));
  mainMetric.addEventListener("change", showMain);
  showMain();

  const [scenarioField, scenario] = labeledSelect("Experiment", Object.entries(SCENARIOS)
    .filter(([key]) => experiments[key]));
  const [ablationField, ablationMetric] = labeledSelect("Chart metric", []);
  const ablation = el("div");
  let availableMetrics = [];
  const showAblation = () => ablation.replaceChildren(...comparison(
    experiments[scenario.value] ?? {}, SYNTHETIC_ORDER, availableMetrics, ablationMetric.value));
  function chooseScenario() {
    const methods = Object.values(experiments[scenario.value] ?? {});
    availableMetrics = Object.keys(METRICS).filter((key) => methods.some((scores) => scores[key] != null));
    const previous = ablationMetric.value;
    ablationMetric.replaceChildren(...availableMetrics.map((key) => option(key, METRICS[key])));
    if (availableMetrics.includes(previous)) ablationMetric.value = previous;
    showAblation();
  }
  scenario.addEventListener("change", chooseScenario);
  ablationMetric.addEventListener("change", showAblation);
  chooseScenario();
  return [
    panel("Benchmark 1 · Simulated conservation",
      intro("24 INDELible alignments from 12 test families. RVNE and SCAW-RVNE share (r, s1, s2) = (0.1, 0.5, 0.4). IoU compares predicted and simulated conserved columns. Spearman is shown for RVNE and SCAW-RVNE."),
      el("div", { className: "benchmark-filters" }, [mainField]), main),
    panel("Synthetic experiments and ablations",
      intro("192 test alignments across the main, motif, indel and mutation-rate experiments. Independently tuned RVNE uses (0.1, 0.7, 0.5). The shared RVNE control and ablations A–D use (0.1, 0.5, 0.4)."),
      el("div", { className: "benchmark-filters" }, [scenarioField, ablationField]), ablation),
  ];
}

function catalyticPanel(catalytic) {
  const metrics = ["auroc", "auprc", "recall_5", "recall_10"];
  const [criterionField, criterion] = labeledSelect("Tuning criterion", CRITERIA);
  const [gapField, gap] = labeledSelect("Column gap limit", [["0.3", "30%"], ["0.5", "50%"]]);
  const [familyField, family] = labeledSelect("Test family", []);
  const [metricField, metric] = labeledSelect("Chart metric", metrics.map((key) => [key, METRICS[key]]));
  const parameters = copy("");
  const results = el("div");
  const current = () => catalytic[criterion.value]?.gaps[gap.value];
  const params = (settings) => settings ? `(${[settings.r, settings.s1, settings.s2].join(", ")})` : "—";
  function showResults() {
    const dataset = current();
    const data = family.value ? dataset?.families[family.value] : dataset?.summary;
    const settings = catalytic[criterion.value];
    parameters.textContent = `Fixed (r, s1, s2) · Independent RVNE ${params(settings?.rvne)} · SCAW-RVNE and shared RVNE ${params(settings?.scaw)}`;
    results.replaceChildren(...comparison(data ?? {}, CATALYTIC_ORDER, metrics, metric.value));
  }
  function chooseDataset() {
    const previous = family.value;
    const families = Object.keys(current()?.families ?? {}).sort();
    family.replaceChildren(option("", "All five families"), ...families.map((id) => option(id, id)));
    if (families.includes(previous)) family.value = previous;
    showResults();
  }
  criterion.addEventListener("change", chooseDataset);
  gap.addEventListener("change", chooseDataset);
  family.addEventListener("change", showResults);
  metric.addEventListener("change", showResults);
  chooseDataset();
  return panel("Benchmark 2 · Catalytic-site ranking",
    intro("5 held-out Pfam families, weighted equally in the summary. Unannotated reference columns serve as background. Top-k% recall is the fraction of annotated sites in the top k% of ranked columns."),
    el("div", { className: "benchmark-filters" }, [criterionField, gapField, familyField, metricField]),
    parameters, results);
}

function motifPanel(motifs) {
  const metrics = ["auroc", "auprc", "iou"];
  const [criterionField, criterion] = labeledSelect("Tuning criterion", CRITERIA);
  criterion.value = "auprc";
  const [metricField, metric] = labeledSelect("Chart metric", metrics.map((key) => [key, METRICS[key]]));
  metric.value = "iou";
  const results = el("div");
  const show = () => results.replaceChildren(...comparison(
    motifs[criterion.value] ?? {}, COMPARISON_ORDER, metrics, metric.value));
  criterion.addEventListener("change", show);
  metric.addEventListener("change", show);
  show();
  return panel("Short-motif supplement",
    intro("6 PROSITE motifs from 4 test families. IoU compares each annotated interval with the top-scoring window of the same length."),
    el("div", { className: "benchmark-filters" }, [criterionField, metricField]), results);
}

function scoringRuntimePanel(scoring) {
  const [cohortField, cohort] = labeledSelect("Test set", [
    ["benchmark1", "Benchmark 1 · Simulated"],
    ["benchmark2", "Benchmark 2 · Pfam"],
  ]);
  const note = el("p", { className: "bench-copy" });
  const results = el("div");
  const format = (ms) => ms.toFixed(3);
  function showResults() {
    const rows = [...(scoring[cohort.value] ?? [])].sort((a, b) => a.ms - b.ms);
    note.textContent = cohort.value === "benchmark2"
      ? "5 held-out Pfam alignments. RVNE settings selected by validation AUPRC."
      : "24 test alignments from 12 INDELible families.";
    results.replaceChildren(...(rows.length ? [
      barChart(rows.map(({ method, ms }) => [method, ms]), "Median (ms)",
        { high: Math.ceil(rows.at(-1).ms * 1.05), format }),
    ] : [copy("Recorded timings are unavailable.")]));
  }
  cohort.addEventListener("change", showResults);
  showResults();
  return panel("Scoring runtime by method",
    intro("From in-memory MSA to scores, including sequence weighting and gap handling. Median of per-alignment medians."),
    el("div", { className: "runtime-controls" }, [cohortField, note]), results);
}

function runtimePanel({ methods, scaling, scoring }) {
  const order = ["v2", "v2_segment_mean", "fixed_uniform_7"].filter((method) => methods[method]);
  const rows = order.map((method) => [method, methods[method].ms]);
  return el("div", { className: "bench-runtime" }, [
    scoringRuntimePanel(scoring),
    panel("Runtime ablations",
      intro("Context-only median across 12 INDELible alignments, using precomputed RVNE scores."),
      ...(rows.length ? [
        barChart(rows, "Median (ms)", { high: Math.ceil(Math.max(1, ...rows.map(([, ms]) => ms))),
          format: (ms) => ms.toFixed(3) }),
      ] : [copy("Recorded timings are unavailable.")])),
    panel("SCAW context runtime by length",
      intro("Median of 3 runs after warm-up with 1 OpenBLAS thread."),
      ...(scaling.length ? [table(["Profile length (columns)", "Median (ms)", "Timed runs"],
        scaling.map(({ columns, ms, repeats }) => [columns.toLocaleString("en-US"), ms.toFixed(3), repeats]))]
        : [copy("Recorded timings are unavailable.")])),
  ]);
}

function casePanel(data) {
  const title = "MSA method comparison: MAFFT vs ClustalW";
  if (!data?.sites?.length) return panel(title,
    el("p", { className: "bench-copy", text: data?.error ?? "Run MAFFT and ClustalW to generate the P02144 profiles." }));
  const tracks = [["mafft", "MAFFT", "final-line"], ["clustalw", "ClustalW", "raw-line"]];
  const [low, high] = valueRange(data.sites.flatMap((row) => [row.mafft, row.clustalw]));
  const plotLeft = 52;
  const plotRight = 764;
  const x = (index) => plotLeft + (plotRight - plotLeft) * index / Math.max(1, data.sites.length - 1);
  const y = (value) => 141 - 118 * (value - low) / (high - low);
  const ticks = Array.from({ length: 4 }, (_, i) => low + i * (high - low) / 3);
  const chart = svg("svg", { class: "case-chart", viewBox: "0 0 800 166", role: "img",
    "aria-label": "MAFFT and ClustalW profiles by ungapped P02144 reference residue" }, [
    ...ticks.flatMap((value) => {
      const tickY = y(value);
      const label = svg("text", {
        x: plotLeft - 10, y: tickY, "text-anchor": "end", "dominant-baseline": "middle",
      });
      label.textContent = value.toFixed(2);
      return [svgLine(plotLeft, tickY, plotRight, tickY, "plot-grid"), label];
    }),
    ...tracks.map(([key, , style]) => svg("path", { d: linePath(data.sites.map((row) => row[key]), x, y), class: style })),
  ]);
  return panel(title,
    el("p", { className: "bench-copy", text: `Jointly scored residues: ${data.joint}/${data.sites.length}${data.pearson == null ? "" : ` · Pearson r = ${data.pearson.toFixed(3)}`}` }),
    chart,
    el("div", { className: "case-legend" }, [
      ...tracks.map(([, label, style]) => el("span", {}, [el("i", { className: `line-key ${style}` }), label])),
      el("span", { text: `P02144 reference residues 1-${data.sites.length}` }),
    ]),
    el("p", { className: "bench-copy" }, [
      el("strong", { text: "Conclusion:" }),
      " MAFFT and ClustalW gave similar conservation profiles in this globin case.",
    ]));
}


export function renderBenchmarks(target, data) {
  const views = [
    ["Benchmark 1", benchmark1(data.benchmark1)],
    ["Benchmark 2", [catalyticPanel(data.benchmark2.catalytic), motifPanel(data.benchmark2.motifs), casePanel(data.case)]],
    ["Runtime", [
      panel("Scoring time complexity",
        el("p", { className: "bench-copy bench-intro" }, [
          el("strong", { text: "N" }), " is the number of sequences, ",
          el("strong", { text: "L" }), " the number of alignment columns, and ",
          el("strong", { text: "A" }), " the alphabet size.",
        ]),
        el("div", { className: "bench-copy bench-intro" }, [
          el("p", {}, ["SCAW-RVNE ", el("strong", { text: "O(NL + L²)" })]),
          el("p", {}, ["RVNE ", el("strong", { text: "O(NL + LA³)" })]),
          el("p", {}, ["Shannon entropy, KL divergence, Jensen–Shannon divergence, AL2CO variance, ClustalW consensus ", el("strong", { text: "O(NL + LA)" })]),
          el("p", {}, ["BLOSUM62, Adjusted entropy ", el("strong", { text: "O(NL + LA²)" })]),
        ]),
        el("p", { className: "bench-copy bench-intro" }, [
          "The three baselines are ", el("strong", { text: "O(NL)" }), " for the fixed alphabet of 20 amino acids.",
        ])),
      runtimePanel(data.runtime),
    ]],
  ];
  const sections = views.map(([, panels], i) => el("div", { id: `benchmark-view-${i}` }, panels));
  const controls = views.map(([text], i) => el("button", {
    className: "button", type: "button", text, "aria-controls": sections[i].id,
  }));
  function showView(index) {
    sections.forEach((view, i) => {
      view.hidden = i !== index;
      controls[i].setAttribute("aria-pressed", String(i === index));
    });
  }
  controls.forEach((control, i) => control.addEventListener("click", () => showView(i)));
  showView(0);
  target.replaceChildren(
    el("div", { className: "page-heading" }, [el("h1", { text: "SCAW-RVNE benchmarks" })]),
    el("div", { className: "bench-navigation", role: "group", "aria-label": "Benchmark views" }, controls),
    ...sections,
  );
}
