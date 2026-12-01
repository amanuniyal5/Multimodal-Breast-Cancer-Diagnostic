// Final presentation deck: "Which Truth Does the Slide See?" (17 main slides + backup section).
// Numbers come from docs/FINAL_RESULTS.md and the committed result tables under results/.
const pptxgen = require("pptxgenjs");
const path = require("path");
const SKILL = "C:/Users/sriva/AppData/Local/Claude-Data/claude_pzs8sxrjxfjjc/local-agent-mode-sessions/skills-plugin/3b6ea08f-16e5-48f5-a31c-e76254899bdc/107bb0d0-2373-4581-96f0-efad282483e2/skills/pptx";
const { applyTheme } = require(SKILL + "/scripts/apply_theme.js");
const REPO = "C:/Users/sriva/Desktop/TopicsinAIforHealthCare/Multimodal-Breast-Cancer-Diagnostic";
const OUT = REPO + "/slides/final_presentation.pptx";

const THEME = {
  name: "Which Truth",
  headFontFace: "Calibri",
  bodyFontFace: "Calibri",
  colors: {
    dk1: "1F2430", lt1: "FFFFFF", dk2: "2B2450", lt2: "F3F1F8",
    accent1: "4B3F8C", accent2: "C95B7C", accent3: "9AA0AA", accent4: "2E8B6E",
    accent5: "B8A3D9", accent6: "6E7BB8", hlink: "4B3F8C", folHlink: "6D2E46",
  },
};
// hex shortcuts (same values as the theme)
const INK = "1F2430", NAVY = "2B2450", TINT = "F3F1F8", PURPLE = "4B3F8C", PINK = "C95B7C",
  GRAY = "9AA0AA", MUTED = "5B6170", LAV = "B8A3D9", GRID = "E4E1EC", WHITE = "FFFFFF";

const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE"; // 13.333 x 7.5
pres.theme = { headFontFace: THEME.headFontFace, bodyFontFace: THEME.bodyFontFace };
pres.title = "Which Truth Does the Slide See? Final presentation";
pres.author = "Aman Uniyal, Aman Srivastava";

// ---------------------------------------------------------------- layouts
pres.defineSlideMaster({
  title: "TITLE",
  background: { color: NAVY },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 2.0, w: 11.7, h: 1.5, fontSize: 44, bold: true, color: WHITE, valign: "bottom", align: "left", margin: 0 }, text: "" } },
    { placeholder: { options: { name: "subtitle", type: "body", x: 0.8, y: 3.7, w: 11.0, h: 1.1, fontSize: 20, color: LAV, valign: "top", margin: 0 }, text: "" } },
    { placeholder: { options: { name: "meta", type: "body", x: 0.8, y: 6.0, w: 11.7, h: 0.8, fontSize: 14, color: "D9D4E8", valign: "bottom", margin: 0 }, text: "" } },
  ],
});
const contentObjects = (tagDefault) => [
  { placeholder: { options: { name: "tag", type: "body", x: 0.6, y: 0.28, w: 8, h: 0.3, fontSize: 11, color: PURPLE, bold: true, margin: 0, charSpacing: 1 }, text: tagDefault } },
  { placeholder: { options: { name: "title", type: "title", x: 0.6, y: 0.58, w: 12.1, h: 0.72, fontSize: 32, bold: true, color: INK, valign: "middle", align: "left", margin: 0 }, text: "" } },
  { placeholder: { options: { name: "msg", type: "body", x: 0.6, y: 1.3, w: 12.1, h: 0.45, fontSize: 17, italic: true, color: MUTED, valign: "top", margin: 0 }, text: "" } },
  { text: { text: "Which Truth Does the Slide See?  ·  TCGA-BRCA, site-grouped out-of-hospital evaluation", options: { x: 0.6, y: 7.0, w: 9, h: 0.3, fontSize: 10, color: GRAY, margin: 0 } } },
];
pres.defineSlideMaster({ title: "CONTENT", background: { color: WHITE }, objects: contentObjects(""),
  slideNumber: { x: 12.2, y: 7.0, w: 0.53, h: 0.3, fontSize: 10, color: GRAY, align: "right" } });
pres.defineSlideMaster({
  title: "DARK",
  background: { color: NAVY },
  objects: [
    { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 1.0, w: 11.7, h: 1.3, fontSize: 44, bold: true, color: WHITE, valign: "bottom", align: "left", margin: 0 }, text: "" } },
    { placeholder: { options: { name: "body", type: "body", x: 0.8, y: 2.6, w: 11.7, h: 3.8, fontSize: 18, color: "E6E2F0", valign: "top", margin: 0 }, text: "" } },
  ],
  slideNumber: { x: 12.2, y: 7.0, w: 0.53, h: 0.3, fontSize: 10, color: LAV, align: "right" },
});

// ---------------------------------------------------------------- helpers
const FONT = "+mn-lt";
function slideOf(master, section, tag, title, msg) {
  const s = pres.addSlide({ masterName: master, sectionTitle: section });
  if (tag !== undefined) s.addText(tag, { placeholder: "tag" });
  if (title) s.addText(title, { placeholder: "title" });
  if (msg) s.addText(msg, { placeholder: "msg" });
  return s;
}
function card(s, x, y, w, h, big, label, opts = {}) {
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h, fill: { color: opts.fill || TINT }, line: { color: opts.fill || TINT }, rectRadius: 0.08, objectName: "card" });
  const bigH = opts.bigH || Math.min(0.75, h * 0.45);
  s.addText(big, { x: x + 0.22, y: y + 0.16, w: w - 0.44, h: bigH, fontSize: opts.bigSize || 30, bold: true, color: opts.color || PURPLE, margin: 0, valign: "middle", isTextBox: true, fit: "none" });
  label = label.replace(/ ([=<≥]) /g, "\u00A0$1\u00A0");
  s.addText(label, { x: x + 0.22, y: y + 0.18 + bigH, w: w - 0.44, h: h - bigH - 0.3, fontSize: opts.size || 14, color: INK, margin: 0, valign: "top", isTextBox: true });
}
function bullets(s, items, x, y, w, h, size = 16, color = INK) {
  const arr = items.map((t, i) => {
    const runs = Array.isArray(t) ? t : [{ text: t }];
    return runs.map((r, j) => ({ text: r.text, options: Object.assign({ bullet: j === 0 ? { indent: 16 } : undefined, breakLine: j === runs.length - 1 && i < items.length - 1, paraSpaceAfter: 8 }, r.options || {}) }));
  }).flat();
  s.addText(arr, { x, y, w, h, fontSize: size, color, valign: "top", margin: 0, isTextBox: true });
}
function caption(s, text, x, y, w, h = 0.5) {
  s.addText(text, { x, y, w, h, fontSize: 12, color: MUTED, margin: 0, valign: "top", isTextBox: true });
}
const axis = {
  catAxisLabelColor: MUTED, valAxisLabelColor: MUTED, catAxisLabelFontSize: 12, valAxisLabelFontSize: 11,
  catAxisLabelFontFace: FONT, valAxisLabelFontFace: FONT, dataLabelFontFace: FONT, legendFontFace: FONT, titleFontFace: FONT,
  valGridLine: { color: GRID, size: 0.75 }, catGridLine: { style: "none" }, catAxisLineShow: false, valAxisLineShow: false,
  dataLabelColor: INK, dataLabelFontSize: 11, legendFontSize: 12, legendColor: MUTED, titleColor: INK, titleFontSize: 14,
};
function chart(s, type, data, o) { s.addChart(type, data, Object.assign({}, axis, o)); }
function table(s, rows, o) {
  const head = rows[0].map((t) => ({ text: t, options: { bold: true, color: WHITE, fill: { color: PURPLE } } }));
  const body = rows.slice(1).map((r, i) => r.map((t) => (typeof t === "object" ? t : { text: String(t), options: { fill: { color: i % 2 ? WHITE : TINT } } })));
  s.addTable([head, ...body], Object.assign({ fontSize: 13, color: INK, border: { type: "solid", pt: 0.5, color: GRID }, valign: "middle", margin: 0.06 }, o));
}
const B = (text) => ({ text, options: { bold: true } });

// ================================================================ TITLE
pres.addSection({ title: "Opening" });
let s = pres.addSlide({ masterName: "TITLE", sectionTitle: "Opening" });
s.addText("Which Truth Does the Slide See?", { placeholder: "title" });
s.addText("Auditing and benchmarking H&E foundation models for breast-cancer receptor status when IHC, RNA and protein disagree", { placeholder: "subtitle" });
s.addText("Aman Uniyal  ·  Aman Srivastava\nTopics in AI for Healthcare, IIIT Hyderabad  ·  Final presentation, December 2026", { placeholder: "meta" });
s.addNotes("Introduce the team and the one-line idea: we test which reference standard an H&E foundation-model classifier actually learns, then turn that audit into a benchmark of what matters in the AI pipeline.");

// ================================================================ EARLIER WORK (3 slides)
pres.addSection({ title: "Earlier work" });
s = slideOf("CONTENT", "Earlier work", "EARLIER WORK  ·  1 / 3", "The question: which truth does the slide see?",
  "ER, PR and HER2 are read by IHC, which disagrees with RNA in 5-17 % of tumours");
// pipeline diagram (left)
const box = (x, y, w, h, t, fill, color, size = 15) => {
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h, fill: { color: fill }, line: { color: fill }, rectRadius: 0.08 });
  s.addText(t, { x, y, w, h, fontSize: size, bold: true, color, align: "center", valign: "middle", margin: 0.05, isTextBox: true });
};
box(0.6, 2.35, 2.1, 1.0, "H&E whole-slide image", TINT, INK);
box(3.1, 2.35, 2.3, 1.0, "Frozen foundation model\n(UNI · CONCH · TITAN)", TINT, INK, 14);
box(5.8, 2.35, 1.9, 1.0, "Classifier\nER / PR / HER2", PURPLE, WHITE, 14);
[[2.7, 3.1], [5.4, 5.8]].forEach(([a, b]) => s.addShape(pres.shapes.LINE, { x: a, y: 2.85, w: b - a, h: 0, line: { color: GRAY, width: 1.5, endArrowType: "triangle" } }));
s.addText("Trained and scored against which reference standard?", { x: 0.6, y: 3.75, w: 7.1, h: 0.4, fontSize: 15, italic: true, color: MUTED, margin: 0, isTextBox: true });
[["IHC", "clinical standard, read by a pathologist"], ["RNA", "ESR1 / PGR / ERBB2 expression"], ["Protein / DNA", "RPPA; HER2 amplification (GISTIC)"]].forEach(([a, b], i) => {
  const x = 0.6 + i * 2.43;
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y: 4.3, w: 2.23, h: 1.25, fill: { color: WHITE }, line: { color: LAV, width: 1.25 }, rectRadius: 0.08 });
  s.addText([{ text: a, options: { bold: true, fontSize: 18, color: i === 0 ? PINK : PURPLE, breakLine: true } }, { text: b, options: { fontSize: 13, color: INK } }],
    { x: x + 0.15, y: 4.38, w: 1.95, h: 1.1, margin: 0, valign: "middle", isTextBox: true });
});
s.addText("When the labels disagree, the model's answer tells us what it actually learned from the tissue.", { x: 0.6, y: 5.85, w: 7.1, h: 0.7, fontSize: 15, color: INK, margin: 0, isTextBox: true });
// setup (right)
card(s, 8.3, 1.95, 4.4, 1.12, "1,097 patients", "TCGA-BRCA, 40 hospitals, public data", { bigSize: 22, bigH: 0.38, size: 13 });
card(s, 8.3, 3.17, 4.4, 1.12, "Site-grouped CV", "5 folds × 5 seeds; a patient's hospital is never in training", { bigSize: 22, bigH: 0.38, size: 13 });
card(s, 8.3, 4.39, 4.4, 1.12, "5 model variants", "TITAN linear · UNI / CONCH mean-pool · UNI / CONCH ABMIL", { bigSize: 22, bigH: 0.38, size: 13 });
card(s, 8.3, 5.61, 4.4, 1.12, "One change only", "Same patients, slides and folds; only the label differs", { bigSize: 22, bigH: 0.38, size: 13 });
s.addNotes("IHC is the clinical test but it disagrees with RNA in a meaningful minority of tumours. We keep everything fixed (patients, slides, folds, models) and only swap the reference label. If the model is consistently better at predicting one label, or sides with one label when they disagree, that tells us which biology the slide encodes.");

s = slideOf("CONTENT", "Earlier work", "EARLIER WORK  ·  2 / 3", "Main finding: the slide follows RNA, not IHC",
  "ER from RNA is more predictable from H&E, and discordant tumours are called the RNA way");
chart(s, pres.charts.BAR, [{ name: "ΔAUC (RNA − IHC)", labels: ["TITAN linear", "UNI mean-pool", "CONCH mean-pool", "UNI ABMIL", "CONCH ABMIL"], values: [0.057, 0.036, 0.030, 0.018, 0.045] }], {
  x: 0.6, y: 1.95, w: 6.6, h: 4.3, barDir: "col", chartColors: [PURPLE], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "+0.000",
  valAxisMinVal: 0, valAxisMaxVal: 0.07, valAxisMajorUnit: 0.02, valAxisLabelFormatCode: "0.00", showLegend: false,
  showTitle: true, title: "ER: AUC with RNA label minus AUC with IHC label (n = 801)", barGapWidthPct: 60,
});
caption(s, "Positive in 5 of 5 variants; DeLong 95 % CI excludes 0 in 4 of 5 (UNI ABMIL +0.018, CI −0.008 to +0.044). Holds under 3 RNA cut-offs.", 0.6, 6.3, 6.6, 0.6);
card(s, 7.7, 1.95, 2.4, 2.25, "+0.036", "ER ΔAUC, primary model (UNI mean-pool); CI +0.007 to +0.065, Holm p = 0.042", { size: 13 });
card(s, 10.3, 1.95, 2.4, 2.25, "34 : 20", "54 IHC/RNA-discordant ER tumours side with RNA (FFPE slide, p = 0.076)", { size: 13 });
card(s, 7.7, 4.4, 2.4, 2.25, "39 : 13", "Same question on the frozen slide cut next to the sequenced tissue (p = 0.0004)", { size: 13 });
card(s, 10.3, 4.4, 2.4, 2.25, "42 : 18", "HER2: the slide follows DNA amplification over the clinical label (p = 0.003)", { size: 13, color: PINK });
s.addNotes("Experiment 1a: the same model is better at predicting the RNA-defined ER label than the IHC label, in all five variants. Experiment 1b: a model trained on concordant patients, applied to the 54 discordant ones, sides with RNA 34 to 20; on the frozen section next to the sequenced tissue it is 39 to 13. HER2 follows amplification. PR showed no preference once the cut-off was prevalence-matched (backup).");

s = slideOf("CONTENT", "Earlier work", "EARLIER WORK  ·  3 / 3", "The finding survives every check we tried",
  "Slide type, section-to-section variation, hospital leakage and negative controls");
const r3 = [
  ["0.000", "FFPE vs frozen interaction (CI −0.024 to +0.024; n = 947). Equivalent within ±0.05 AUC (TOST p < 0.001)"],
  ["ICC 0.87-0.89", "Two frozen sections of one tumour agree; 8-11 % of calls flip, all close to the 0.5 threshold"],
  ["81.6 %", "Hospital identifiable from embeddings (chance 18 %): random folds would leak, so all CV is site-grouped"],
  ["0.42-0.54", "AUC for HER2 0 vs 1+ / 0 vs low from H&E, vs 0.65 / 0.69 from ERBB2 mRNA: HER2-low is not visible"],
];
r3.forEach(([big, lab], i) => card(s, 0.6 + i * 3.08, 2.0, 2.9, 2.55, big, lab, { bigSize: big.length > 7 ? 26 : 32, size: 14, color: i === 3 ? PINK : PURPLE }));
bullets(s, [
  [B("Controls pass: "), { text: "shuffled labels AUC 0.43-0.51; hospital-ID-only model 0.53-0.59." }],
  [B("PR: "), { text: "the apparent “IHC preference” disappears with a prevalence-matched RNA cut-off (67 : 66)." }],
  [B("Subtypes: "), { text: "15/15 Basal IHC+/RNA− called ER−; 9/9 LumA IHC−/RNA+ called ER+; HER2-enriched is the exception." }],
], 0.6, 4.9, 12.1, 1.7, 16);
s.addNotes("This closes the earlier work. The FFPE-vs-frozen comparison shows no change, two frozen sections agree well, and leakage through hospital identity is real, which is why every number is site-grouped. HER2-low, a clinically hot topic, is not visible from H&E with any model. Details are in the backup slides.");

// ================================================================ PROFESSOR-SUGGESTED WORK
pres.addSection({ title: "Extensions" });
s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  ENCODERS", "Do we need pathology foundation models?",
  "Yes, but newer or larger ones do not improve ER");
chart(s, pres.charts.BAR, [
  { name: "ResNet-50 (ImageNet)", labels: ["ER (IHC)", "ER (RNA)", "PR (IHC)", "HER2"], values: [0.736, 0.714, 0.663, 0.480] },
  { name: "UNI", labels: ["ER (IHC)", "ER (RNA)", "PR (IHC)", "HER2"], values: [0.867, 0.885, 0.777, 0.663] },
  { name: "TITAN", labels: ["ER (IHC)", "ER (RNA)", "PR (IHC)", "HER2"], values: [0.912, 0.956, 0.827, 0.669] },
], { x: 0.6, y: 1.95, w: 6.0, h: 4.5, barDir: "col", chartColors: [GRAY, PURPLE, LAV], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.00", dataLabelFontSize: 10,
  valAxisMinVal: 0.4, valAxisMaxVal: 1.0, valAxisMajorUnit: 0.1, valAxisLabelFormatCode: "0.0", showLegend: true, legendPos: "b",
  showTitle: true, title: "AUC, fixed 436-patient subset", barGapWidthPct: 50 });
const enc = [["CTransPath", 0.833], ["GigaPath", 0.833], ["GigaPath-slide", 0.844], ["CONCH", 0.847], ["Hibou-L", 0.851], ["UNI2-h", 0.865], ["UNI 10x", 0.866], ["CHIEF", 0.868], ["H-optimus-0", 0.869], ["UNI", 0.870], ["TITAN", 0.873]];
chart(s, pres.charts.BAR, [{ name: "ER (IHC) AUC", labels: enc.map((e) => e[0]), values: enc.map((e) => e[1]) }], {
  x: 6.9, y: 1.95, w: 5.8, h: 4.5, barDir: "bar", chartColors: [PURPLE], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.000", dataLabelFontSize: 10,
  valAxisMinVal: 0.7, valAxisMaxVal: 0.9, valAxisMajorUnit: 0.05, valAxisLabelFormatCode: "0.00", showLegend: false, catAxisLabelFontSize: 11,
  showTitle: true, title: "ER (IHC) AUC, 11 encoders, full cohort (n = 801)", barGapWidthPct: 35 });
caption(s, "ResNet-50 vs UNI: −0.11 to −0.18 AUC on every task, HER2 at chance.", 0.6, 6.5, 6.0, 0.4);
caption(s, "All within 0.04 with overlapping CIs (ceiling ≈ 0.87). The RNA-over-IHC preference is positive in all 11 (CI excludes 0 in 9).", 6.9, 6.5, 5.8, 0.45);
s.addNotes("Left: on a fixed random subset, an ImageNet ResNet-50 is far below the pathology models, so domain pretraining matters. Right: across eleven pathology encoders, ER AUC sits in a narrow band; no newer or larger model clearly beats UNI v1. And the central finding, RNA over IHC, holds in all eleven.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  LABEL EFFICIENCY", "Slide-level pretraining saves labels",
  "TITAN with 25 labelled patients ≈ UNI with about 150");
const ns = ["25", "50", "100", "200", "400", "all"];
chart(s, pres.charts.LINE, [
  { name: "TITAN (slide encoder)", labels: ns, values: [0.833, 0.841, 0.859, 0.874, 0.873, 0.885] },
  { name: "UNI", labels: ns, values: [0.721, 0.756, 0.822, 0.843, 0.860, 0.878] },
  { name: "CONCH", labels: ns, values: [0.752, 0.783, 0.813, 0.831, 0.834, 0.856] },
  { name: "H-optimus-0", labels: ns, values: [0.692, 0.745, 0.812, 0.837, 0.859, 0.880] },
], { x: 0.6, y: 1.95, w: 8.2, h: 4.75, chartColors: [PURPLE, PINK, GRAY, LAV], lineSize: 2.5, lineDataSymbol: "circle", lineDataSymbolSize: 7,
  valAxisMinVal: 0.65, valAxisMaxVal: 0.9, valAxisMajorUnit: 0.05, valAxisLabelFormatCode: "0.00", showLegend: true, legendPos: "b",
  showTitle: true, title: "ER (IHC) AUC vs number of labelled training patients", showCatAxisTitle: true, catAxisTitle: "labelled training patients", catAxisTitleColor: MUTED, catAxisTitleFontSize: 12 });
card(s, 9.2, 1.95, 3.5, 1.5, "0.833 vs 0.721", "TITAN vs UNI with 25 labels", { bigSize: 26, bigH: 0.5 });
card(s, 9.2, 3.6, 3.5, 1.5, "≈ 6×", "fewer labels for the same AUC (TITAN @ 25 sits between UNI @ 100 and @ 200)", { bigSize: 26, bigH: 0.5, size: 13 });
card(s, 9.2, 5.25, 3.5, 1.45, "Converges", "with all ~800 patients: 0.885 vs 0.878", { bigSize: 26, bigH: 0.5 });
s.addNotes("Repeated subsamples of the training hospitals. With very few labels the slide encoder is far ahead; with the full cohort the curves meet. Practical message: a hospital with few labelled cases should start from a slide-level model.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  AGGREGATION", "Aggregation is second-order",
  "Mean + SD pooling matches trained MIL heads at no GPU cost");
const agg = [["kNN (k = 25)", 0.754], ["Prototype", 0.817], ["Mean pool", 0.869], ["Mean + max", 0.873], ["DSMIL", 0.873], ["TransMIL", 0.880], ["ACMIL", 0.883], ["CLAM-SB", 0.889], ["ABMIL", 0.891], ["Mean + SD pool", 0.893]];
chart(s, pres.charts.BAR, [{ name: "ER (IHC) AUC", labels: agg.map((a) => a[0]), values: agg.map((a) => a[1]) }], {
  x: 0.6, y: 1.95, w: 7.0, h: 4.8, barDir: "bar", chartColors: [PURPLE], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.000",
  valAxisMinVal: 0.7, valAxisMaxVal: 0.92, valAxisMajorUnit: 0.05, valAxisLabelFormatCode: "0.00", showLegend: false,
  showTitle: true, title: "UNI features, 10 aggregation methods, ER (IHC), n = 801", barGapWidthPct: 35 });
table(s, [["Head", "Parameters", "GPU hours"], ["Mean + SD pool", "closed form", "0"], ["ABMIL", "0.33 M", "2.8"], ["DSMIL", "0.38 M", "4.4"], ["CLAM-SB", "0.79 M", "4.7"], ["ACMIL", "0.33 M", "6.7"], ["TransMIL", "2.67 M", "8.1"]],
  { x: 8.0, y: 1.95, w: 4.7, colW: [1.9, 1.5, 1.3], fontSize: 13, rowH: 0.42 });
bullets(s, ["Mean + SD beats plain mean by +0.024 (CI +0.011 to +0.037) and equals ABMIL", "Replicated on CONCH: 0.872 vs ABMIL 0.868", "Paper defaults, no tuning; the RNA preference holds for every head"], 8.0, 5.05, 4.7, 1.7, 14);
s.addNotes("We re-implemented four modern MIL heads. None beats ABMIL. Adding the per-feature standard deviation to the mean gives the same AUC as ABMIL with no training, so for ER the aggregator is not the bottleneck. Caveat: paper defaults, no hyper-parameter search.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  IMPROVEMENTS", "What helps training, and what doesn't",
  "Gains came from the feature summary and the labels; capacity and domain tricks did not help");
const imp = [
  ["ESR1-mRNA regression as score · H-optimus-0", 0.035, 1], ["Soft latent-class labels · H-optimus-0", 0.028, 1], ["Mean + SD pooling · UNI", 0.024, 1], ["Mean + SD pooling · CONCH", 0.024, 1],
  ["Soft latent-class labels · TITAN", 0.016, 1], ["Soft latent-class labels · UNI", 0.015, 1],
  ["Late fusion of encoders", 0.010, 0], ["Early fusion of encoders", 0.007, 0], ["Label smoothing · UNI", 0.004, 0], ["GCE noise-robust loss · ABMIL", 0.001, 0],
  ["20x + 10x magnification", 0.001, 0], ["Domain-adversarial (DANN) · ABMIL", 0.0005, 0], ["Multi-task ABMIL", -0.0003, 0], ["Per-hospital standardisation · UNI", -0.002, 0],
].reverse();
chart(s, pres.charts.BAR, [
  { name: "Gain (95 % CI above 0)", labels: imp.map((r) => r[0] + "   " + (r[1] >= 0 ? "+" : "−") + Math.abs(r[1]).toFixed(3)), values: imp.map((r) => (r[2] ? r[1] : 0)) },
  { name: "No detectable change", labels: imp.map((r) => r[0] + "   " + (r[1] >= 0 ? "+" : "−") + Math.abs(r[1]).toFixed(3)), values: imp.map((r) => (r[2] ? 0 : r[1])) },
], { x: 0.6, y: 1.9, w: 8.6, h: 4.95, barDir: "bar", barGrouping: "stacked", chartColors: [PURPLE, GRAY], showValue: false, catAxisLabelPos: "low", valAxisMinVal: -0.01, valAxisMaxVal: 0.04, valAxisMajorUnit: 0.01, valAxisLabelFormatCode: "+0.00;-0.00;0",
  showLegend: true, legendPos: "b", catAxisLabelFontSize: 11, showTitle: true, title: "ΔAUC vs baseline, ER scored against IHC, same patients and folds", barGapWidthPct: 30 });
card(s, 9.6, 1.95, 3.1, 1.55, "Labels", "Soft labels from several tests help in 3 of 3 encoders", { bigSize: 24, bigH: 0.45, size: 13 });
card(s, 9.6, 3.65, 3.1, 1.55, "Summary", "Mean + SD pooling: free +0.024 on two encoders", { bigSize: 24, bigH: 0.45, size: 13 });
card(s, 9.6, 5.35, 3.1, 1.5, "Null", "Fusion, multi-scale, multi-task, DANN, robust losses", { bigSize: 24, bigH: 0.45, size: 13, color: MUTED });
s.addNotes("Each bar is a paired comparison on the same patients and folds. Purple bars have a confidence interval above zero. The pattern: changing what the model is trained on (labels, a richer slide summary, a continuous mRNA target) helps; adding capacity or domain-adaptation tricks does not. Standardisation gives no AUC gain but removes leakage (slide 12).");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  REGRESSION", "Predict the gene, not the class",
  "Regressing continuous mRNA expression from H&E beats a thresholded classifier");
table(s, [
  ["Gene (log2)", "Ridge r", "ABMIL r", "Δ r (95 % CI)"],
  ["ESR1", "0.671", "0.728", "+0.057 (+0.032, +0.083)"],
  ["ERBB2", "0.234", "0.318", "+0.084 (+0.021, +0.146)"],
  ["PGR", "0.559", "0.568", "+0.009 (−0.024, +0.041)"],
], { x: 0.6, y: 1.95, w: 6.4, colW: [1.6, 1.3, 1.3, 2.2], fontSize: 14, rowH: 0.55 });
caption(s, "UNI features, n = 1,039; ABMIL regression head vs ridge on mean-pooled features.", 0.6, 4.25, 6.4, 0.5);
const RG = ["H-optimus-0", "GigaPath-slide", "GigaPath", "CHIEF", "TITAN", "UNI"];
chart(s, pres.charts.BAR, [
  { name: "Classifier on IHC label", labels: RG, values: [0.869, 0.844, 0.833, 0.868, 0.873, 0.870] },
  { name: "ESR1 regression used as score", labels: RG, values: [0.904, 0.866, 0.857, 0.888, 0.887, 0.882] },
], { x: 7.3, y: 1.95, w: 5.4, h: 4.8, barDir: "col", chartColors: [GRAY, PURPLE], showValue: false, catAxisLabelFontSize: 10,
  valAxisMinVal: 0.8, valAxisMaxVal: 0.92, valAxisMajorUnit: 0.02, valAxisLabelFormatCode: "0.00", showLegend: true, legendPos: "b",
  showTitle: true, title: "ER (IHC) AUC", barGapWidthPct: 50 });
bullets(s, ["Regression gains are significant for H-optimus-0 (+0.035), CHIEF, GigaPath and GigaPath-slide; others n.s.", "PAM50 panel (UNI): luminal (ESR1, FOXA1, MLPH) and proliferation genes (ORC6, CDC20, CCNE1) best predicted, r ≈ 0.6-0.67; HER2-amplicon genes (ERBB2, GRB7) worst."], 0.6, 4.9, 6.4, 1.9, 14);

s.addNotes("Instead of training on a yes/no label, we train the model to predict the continuous expression of ESR1, PGR and ERBB2. An attention-based (ABMIL) regression head beats ridge regression for ESR1 and ERBB2. Used as a score for the ER call, ESR1 regression improves over the classifier for four encoders, most for H-optimus-0 (0.869 to 0.904): the cut-off throws away information the model can use.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  LABELS AND EVALUATION", "Better labels beat bigger models",
  "A latent-class model of IHC, RNA and protein gives better training labels and a fairer test");
box(0.6, 2.05, 1.7, 0.75, "IHC", TINT, PINK, 16); box(0.6, 3.0, 1.7, 0.75, "RNA", TINT, PURPLE, 16); box(0.6, 3.95, 1.7, 0.75, "Protein", TINT, PURPLE, 16);
[2.42, 3.37, 4.32].forEach((y) => s.addShape(pres.shapes.LINE, { x: 2.3, y: Math.min(y, 3.37), w: 0.6, h: Math.abs(3.37 - y), flipV: y > 3.37, line: { color: GRAY, width: 1.25, endArrowType: "triangle" } }));
box(2.95, 2.85, 1.9, 1.05, "Latent truth\n(Dawid-Skene)", PURPLE, WHITE, 14);
table(s, [["Test", "Sensitivity", "Specificity"], ["IHC", "0.98", "0.89"], ["RNA", "0.99", "0.98"], ["Protein", "0.99", "0.85"]],
  { x: 0.6, y: 4.95, w: 4.25, colW: [1.45, 1.4, 1.4], fontSize: 13, rowH: 0.36 });
caption(s, "Estimated error rates for ER, 824 patients. Fitted on training hospitals only.", 0.6, 6.5, 4.25, 0.45);
const L = ["UNI", "H-optimus-0", "TITAN", "CONCH", "UNI2-h", "GigaPath", "Hibou-L"];
chart(s, pres.charts.BAR, [
  { name: "Scored against IHC", labels: L, values: [0.870, 0.869, 0.873, 0.847, 0.865, 0.833, 0.851] },
  { name: "Scored against latent truth", labels: L, values: [0.909, 0.915, 0.921, 0.891, 0.899, 0.883, 0.889] },
], { x: 5.3, y: 1.95, w: 7.4, h: 4.3, barDir: "col", chartColors: [GRAY, PURPLE], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.00", dataLabelFontSize: 10,
  valAxisMinVal: 0.8, valAxisMaxVal: 0.95, valAxisMajorUnit: 0.05, valAxisLabelFormatCode: "0.00", showLegend: true, legendPos: "b",
  showTitle: true, title: "Same IHC-trained models, two answer keys (ER, n = 801)", barGapWidthPct: 50 });
caption(s, "Every model gains +0.033 to +0.050 AUC against the latent truth, yet H&E stays less accurate than IHC itself (0.85-0.89 vs 0.96). Training on the soft labels adds +0.015 to +0.028 even when scored against IHC. Caveat: two of three tests are molecular.", 5.3, 6.3, 7.4, 0.65);
s.addNotes("No single test is the truth, so we model IHC, RNA and protein as three imperfect raters (Dawid-Skene). RNA comes out the most specific test. Scored against this latent truth, every H&E model looks better than against IHC: the IHC benchmark under-states them. Trained on its soft labels, models improve even on the IHC benchmark.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  BENCHMARKING", "Benchmark winners depend on the reference label",
  "17 models on the same patients: change the label and the leaderboard reshuffles");
table(s, [
  ["Reference label", "Top-ranked model"],
  ["ER · IHC", "UNI mean + SD pool"], ["ER · RNA", "TITAN"], ["ER · protein", "UNI mean + SD pool"],
  ["PR · IHC", "UNI CLAM-SB"], ["PR · RNA", "TITAN"], ["HER2 · clinical", "UNI CLAM-SB"], ["HER2 · amplification", "UNI mean + SD pool"],
], { x: 0.6, y: 2.0, w: 6.2, colW: [2.8, 3.4], fontSize: 15, rowH: 0.55 });
card(s, 7.3, 2.0, 2.6, 2.15, "τ 0.54-0.74", "Kendall rank agreement between leaderboards built on two labels", { bigSize: 26, size: 13 });
card(s, 10.1, 2.0, 2.6, 2.15, "57-91 %", "of bootstraps name a different top model when the label changes", { bigSize: 30, size: 13, color: PINK });
card(s, 7.3, 4.35, 2.6, 2.05, "9 places", "largest rank shift of a single model (ER)", { bigSize: 30, size: 13 });
card(s, 10.1, 4.35, 2.6, 2.05, "Report it", "Benchmarks should state, and ideally vary, their reference standard", { bigSize: 26, size: 13 });
s.addNotes("This is the most general AI lesson. Public pathology benchmarks pick one label and crown a winner. With seventeen models on identical patients, the winner changes with the reference label in 57 to 91 percent of bootstrap samples. A single-label leaderboard is not a stable answer to which model is best.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  DOMAIN SHIFT", "Hospital leakage can be removed for free",
  "Per-hospital standardisation erases hospital identity without costing accuracy");
const EN = ["UNI", "H-optimus-0", "TITAN", "CONCH"];
chart(s, pres.charts.BAR, [
  { name: "Plain features", labels: EN, values: [0.956, 0.960, 0.816, 0.834] },
  { name: "Standardised per hospital", labels: EN, values: [0.006, 0.008, 0.001, 0.016] },
], { x: 0.6, y: 1.95, w: 7.4, h: 4.6, barDir: "col", chartColors: [PINK, PURPLE], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0%",
  valAxisMinVal: 0, valAxisMaxVal: 1, valAxisMajorUnit: 0.25, valAxisLabelFormatCode: "0%", showLegend: true, legendPos: "b",
  showTitle: true, title: "Accuracy of predicting the hospital from slide features (chance 18 %)", barGapWidthPct: 60 });
card(s, 8.4, 1.95, 4.3, 1.5, "−0.002 AUC", "ER change after standardisation (UNI; CI −0.019 to +0.015)", { bigSize: 26, bigH: 0.5, size: 13 });
card(s, 8.4, 3.6, 4.3, 1.5, "4 of 4", "encoders keep the RNA-over-IHC preference: it is not a hospital artefact", { bigSize: 26, bigH: 0.5, size: 13 });
card(s, 8.4, 5.25, 4.3, 1.5, "92.7 → 93.4 %", "hospital ID after adversarial training (DANN): it does not remove it", { bigSize: 26, bigH: 0.5, size: 13, color: PINK });
s.addNotes("Embeddings carry the hospital's stain and scanner signature. Subtracting each hospital's own mean and dividing by its own SD drops hospital identification from about 96 percent to below chance, with no AUC loss, and our main finding survives. A domain-adversarial network, the textbook fix, did not remove the signal.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  RELIABILITY", "When can a single prediction be trusted?",
  "Calibration and conformal prediction work on average, not for every hospital");
const sites = [["EW", 0.98], ["E9", 0.97], ["A8", 0.96], ["A7", 0.95], ["AC", 0.94], ["A2", 0.92], ["BH", 0.92], ["D8", 0.92], ["AO", 0.89], ["E2", 0.89], ["AR", 0.87], ["B6", 0.83], ["AN", 0.78], ["C8", 0.75]];
chart(s, pres.charts.BAR, [
  { name: "≥ 0.90 target", labels: sites.map((x) => x[0]), values: sites.map((x) => (x[1] >= 0.9 ? x[1] : 0)) },
  { name: "< 0.90 target", labels: sites.map((x) => x[0]), values: sites.map((x) => (x[1] < 0.9 ? x[1] : 0)) },
], { x: 0.6, y: 1.95, w: 7.4, h: 4.6, barDir: "col", barGrouping: "stacked", chartColors: [PURPLE, PINK], showValue: false,
  valAxisMinVal: 0.6, valAxisMaxVal: 1.0, valAxisMajorUnit: 0.1, valAxisLabelFormatCode: "0.0", showLegend: true, legendPos: "b",
  showTitle: true, title: "ER conformal coverage per held-out hospital (≥ 20 patients); overall 0.900", barGapWidthPct: 40 });
card(s, 8.4, 1.95, 4.3, 1.5, "ECE 0.094 → 0.048", "Platt calibration on a site-grouped inner fold; AUC unchanged", { bigSize: 24, bigH: 0.5, size: 13 });
card(s, 8.4, 3.6, 4.3, 1.5, "0.876 → 0.927", "ER accuracy when the 20 % least confident cases are deferred", { bigSize: 24, bigH: 0.5, size: 13 });
card(s, 8.4, 5.25, 4.3, 1.5, "OR 4.5", "abstentions are enriched for frozen-section flips (p = 0.003) and IHC/RNA discordance (OR 2.5)", { bigSize: 24, bigH: 0.5, size: 13 });
s.addNotes("Split-conformal sets reach exactly 90 percent coverage over all patients, but 6 of 14 hospitals fall below target: the guarantee is marginal. Deferring the least confident fifth of cases lifts accuracy by five points, and the cases the model refuses are exactly those where the reference standards themselves are unstable. MC-dropout and half-bag uncertainty were no better than the probability itself (backup).");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  DISTRIBUTION SHIFT", "FFPE → frozen: ranking transfers, calibration does not",
  "Same patients and folds; train on one slide type, test on the other");
const tt = ["FFPE → FFPE", "FFPE → frozen", "frozen → frozen", "frozen → FFPE"];
chart(s, pres.charts.BAR, [{ name: "AUC", labels: tt, values: [0.881, 0.852, 0.899, 0.814] }], {
  x: 0.6, y: 1.95, w: 5.6, h: 4.4, barDir: "col", chartColors: [PURPLE], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.000",
  valAxisMinVal: 0.7, valAxisMaxVal: 0.95, valAxisMajorUnit: 0.05, valAxisLabelFormatCode: "0.00", showLegend: false,
  showTitle: true, title: "ER (IHC) AUC, n = 947", barGapWidthPct: 60 });
chart(s, pres.charts.BAR, [{ name: "ECE", labels: tt, values: [0.094, 0.227, 0.095, 0.060] }], {
  x: 6.5, y: 1.95, w: 3.9, h: 4.4, barDir: "col", chartColors: [PINK], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.00",
  valAxisMinVal: 0, valAxisMaxVal: 0.25, valAxisMajorUnit: 0.05, valAxisLabelFormatCode: "0.00", showLegend: false, catAxisLabelFontSize: 10,
  showTitle: true, title: "Calibration error (lower is better)", barGapWidthPct: 60 });
card(s, 10.7, 1.95, 2.0, 2.1, "0.90 → 0.80", "conformal coverage on frozen slides with FFPE calibration", { bigSize: 20, bigH: 0.45, size: 12, color: PINK });
card(s, 10.7, 4.25, 2.0, 2.1, "−0.046", "AUC, FFPE model on frozen vs frozen-trained", { bigSize: 22, bigH: 0.45, size: 12 });
caption(s, "The RNA-over-IHC preference survives the transfer in both directions. A frozen-section tool needs its own calibration.", 0.6, 6.4, 12.1, 0.45);
s.addNotes("A realistic deployment shift: a model trained on FFPE applied to frozen sections. The ranking survives with a modest drop, but the probabilities become badly calibrated and the conformal guarantee falls from 90 to 80 percent. Guarantees must be re-established on each slide type.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  INTERPRETABILITY", "Seeing why: exact maps and MIL attention",
  "The probe's logit decomposes exactly over patches; attention agrees and sits on tumour");
const IMG = REPO + "/results/bench/x5/maps/panels/TCGA-AR-A0TP_";
[["he", "H&E"], ["contribution", "Exact contribution (red = ER+, blue = ER−)"], ["abmil_attention", "ABMIL attention (percentile)"]].forEach(([k, cap], i) => {
  const x = 0.6 + i * 2.88;
  s.addImage({ path: IMG + k + ".png", x, y: 1.95, w: 2.7, h: 2.98, altText: cap, objectName: "map_" + k });
  caption(s, cap, x, 5.02, 2.7, 0.55);
});
caption(s, "Example: Basal tumour, IHC ER+ but RNA ER−; called ER− (P = 0.06). Evidence for ER− spreads over the tumour.", 0.6, 5.75, 8.4, 0.6);
const im = [["3.9 × 10⁻⁶", "max error of logit = bias + mean patch contribution (exact)"], ["0.41-0.50", "Spearman of 4 MIL attention maps with the exact map (13 of 14 positive)"], ["86 %", "of ABMIL attention on tumour patches covering 44 % of tissue"], ["0.44 vs 0.0006", "logit shift deleting the top vs random 5 % of patches"]];
im.forEach(([big, lab], i) => card(s, 9.35, 1.95 + i * 1.2, 3.35, 1.1, big, lab, { bigSize: 18, bigH: 0.34, size: 12 }));
s.addNotes("For the linear probe the explanation is exact, not approximate: each patch's contribution adds up to the logit. We use it as a reference to check attention maps from four MIL heads: they agree, they concentrate on tumour, and deleting the top-ranked patches moves the prediction far more than deleting random ones. Fourteen patients; concepts are zero-shot CONCH labels, not pathologist annotation.");

s = slideOf("CONTENT", "Extensions", "EXTENSIONS  ·  APPLICATION", "ReceptorCheck: an interactive AI lab",
  "A Streamlit application over out-of-hospital predictions; every number is recomputed live from saved results");
const pagesApp = [
  ["Overview", "Headline numbers and a better / worse table"], ["Model inspector", "One patient, 28 models side by side; maps and faithfulness"],
  ["Benchmark", "11 encoders, 10 heads, live paired-bootstrap head-to-head"], ["Training choices", "Every tried change vs its baseline, with CIs"],
  ["Reliability lab", "Live calibration, conformal per hospital, selective prediction"], ["Representations", "CKA, hospital leakage, what embeddings encode"],
  ["Clinical view", "Second reader: calibrated call, reliability status, IHC check"],
];
pagesApp.forEach(([h, d], i) => {
  const col = i % 4, row = Math.floor(i / 4);
  const x = 0.6 + col * 3.05, y = 2.0 + row * 2.05;
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w: 2.85, h: 1.85, fill: { color: i === 6 ? WHITE : TINT }, line: { color: i === 6 ? LAV : TINT, width: 1.25 }, rectRadius: 0.08 });
  s.addShape(pres.shapes.OVAL, { x: x + 0.22, y: y + 0.22, w: 0.42, h: 0.42, fill: { color: PURPLE }, line: { color: PURPLE } });
  s.addText(String(i + 1), { x: x + 0.22, y: y + 0.22, w: 0.42, h: 0.42, fontSize: 13, bold: true, color: WHITE, align: "center", valign: "middle", margin: 0, isTextBox: true });
  s.addText(h, { x: x + 0.75, y: y + 0.2, w: 2.0, h: 0.46, fontSize: 16, bold: true, color: INK, valign: "middle", margin: 0, isTextBox: true });
  s.addText(d, { x: x + 0.22, y: y + 0.78, w: 2.45, h: 0.95, fontSize: 13, color: INK, valign: "top", margin: 0, isTextBox: true });
});
card(s, 9.75, 4.05, 2.95, 1.85, "0.46 vs 0.055", "ER flag-for-retest precision vs base rate; HER2 failed acceptance, so it is not offered", { bigSize: 20, bigH: 0.4, size: 12, color: PINK });
s.addText("streamlit run app/receptorcheck.py   ·   research demo, not a medical device", { x: 0.6, y: 6.3, w: 12.1, h: 0.4, fontSize: 13, color: MUTED, fontFace: "Courier New", margin: 0, isTextBox: true });
s.addNotes("The application turns the benchmark into something you can explore: pick a patient and see all models, run a live head-to-head with a bootstrap, move the abstention slider and watch accuracy and coverage change. The original clinical second-reader view is kept as the last page. It runs from committed results on a laptop. It does not take new slide uploads; that would need on-the-fly feature extraction.");

// ================================================================ THANK YOU
pres.addSection({ title: "Closing" });
s = pres.addSlide({ masterName: "DARK", sectionTitle: "Closing" });
s.addText("Thank you", { placeholder: "title" });
s.addText([
  { text: "H&E foundation models follow the tumour's transcriptional state, not its IHC readout.", options: { bullet: { indent: 18 }, breakLine: true, paraSpaceAfter: 12 } },
  { text: "Labels and evaluation matter more than model size: better labels help, bigger models and MIL heads do not, and leaderboards flip with the reference label.", options: { bullet: { indent: 18 }, breakLine: true, paraSpaceAfter: 12 } },
  { text: "Trust needs per-group checks: calibration and conformal guarantees break across hospitals and slide types.", options: { bullet: { indent: 18 }, breakLine: true, paraSpaceAfter: 28 } },
  { text: "Questions?", options: { color: LAV, fontSize: 20, bold: true } },
], { placeholder: "body" });
s.addNotes("Three take-home messages, then open for questions. Backup slides follow.");

// ================================================================ BACKUP
pres.addSection({ title: "Backup" });
s = pres.addSlide({ masterName: "DARK", sectionTitle: "Backup" });
s.addText("Backup slides", { placeholder: "title" });
const BL = ["B1  Experiment 1a in full", "B2  Experiment 1b per model", "B3  Who are the discordant tumours?", "B4  Frozen slides: 1c and 1e", "B5  Statistics beyond p-values", "B6  Controls and leakage", "B7  Zero-shot CONCH audit",
  "B8  Aggregation methods in full", "B9  What the embeddings encode", "B10  Latent-class model and auditor", "B11  Uncertainty and conformal", "B12  ReceptorCheck acceptance", "B13  Pipeline and settings", "B14  Limitations"];
[BL.slice(0, 7), BL.slice(7)].forEach((col, c) => s.addText(col.map((t, i) => ({ text: t, options: { breakLine: i < col.length - 1, paraSpaceAfter: 6 } })),
  { x: 0.8 + c * 6.0, y: 2.6, w: 5.6, h: 4.0, fontSize: 17, color: "E6E2F0", valign: "top", margin: 0, isTextBox: true }));

const bk = (n, title, msg) => slideOf("CONTENT", "Backup", "BACKUP  ·  B" + n, title, msg);

s = bk(1, "Experiment 1a in full", "ΔAUC (molecular − IHC label), same patients, DeLong 95 % CI; bold = CI excludes 0");
const bold = (t) => ({ text: t, options: { bold: true, color: PURPLE } });
table(s, [
  ["Comparison", "n", "TITAN linear", "UNI mean", "CONCH mean", "UNI ABMIL", "CONCH ABMIL"],
  ["ER: RNA − IHC", "801", bold("+0.057 (+0.030, +0.084)"), bold("+0.036 (+0.007, +0.065)"), bold("+0.030 (+0.002, +0.058)"), "+0.018 (−0.008, +0.044)", bold("+0.045 (+0.018, +0.072)")],
  ["ER: protein − IHC", "801", "+0.026 (−0.007, +0.058)", bold("+0.041 (+0.010, +0.071)"), bold("+0.033 (+0.005, +0.062)"), "+0.000 (−0.032, +0.032)", "+0.000 (−0.032, +0.033)"],
  ["PR: RNA − IHC (GMM)", "986", "−0.006 (−0.037, +0.024)", bold("−0.048 (−0.082, −0.013)"), "−0.027 (−0.059, +0.005)", bold("−0.044 (−0.078, −0.010)"), bold("−0.045 (−0.079, −0.011)")],
  ["PR: RNA − IHC (prev.-matched)", "986", bold("+0.033 (+0.003, +0.063)"), "-", "-", "−0.002 (−0.035, +0.031)", "+0.007 (−0.025, +0.039)"],
  ["HER2: amplification − strict", "478", "+0.044 (−0.019, +0.107)", bold("+0.071 (+0.007, +0.135)"), bold("+0.074 (+0.014, +0.134)"), "+0.032 (−0.029, +0.092)", bold("+0.080 (+0.016, +0.144)")],
  ["HER2: protein − strict", "478", "+0.010 (−0.064, +0.083)", "+0.045 (−0.032, +0.122)", "+0.044 (−0.031, +0.120)", "+0.011 (−0.058, +0.079)", bold("+0.100 (+0.023, +0.176)")],
], { x: 0.6, y: 1.95, w: 12.1, colW: [2.6, 0.6, 1.78, 1.78, 1.78, 1.78, 1.78], fontSize: 12, rowH: 0.55 });
caption(s, "Seed-averaged out-of-fold probabilities (TITAN 5 seeds, mean-pool 5, ABMIL 3). The PR GMM “IHC preference” disappears with the prevalence-matched cut-off (PGR 6.95). TITAN PR p = 0.032 is a single borderline result, labelled not robust.", 0.6, 6.05, 12.1, 0.7);

s = bk(2, "Experiment 1b per model", "Discordant patients: calls siding with the molecular label : calls siding with IHC");
table(s, [
  ["Discordant pair", "n", "TITAN", "UNI mean", "CONCH mean", "UNI ABMIL", "CONCH ABMIL", "Consensus (p)", "Molecular side (95 % CI)"],
  ["ER: IHC vs RNA", "54", "39 : 15", "34 : 20", "35 : 19", "34 : 20", "36 : 18", "34 : 20 (0.076)", "66 % (54-76 %)"],
  ["ER: IHC vs protein", "63", "33 : 30", "35 : 28", "32 : 31", "34 : 29", "30 : 33", "33 : 30 (0.801)", "52 % (41-64 %)"],
  ["PR: IHC vs RNA (GMM)", "169", "69 : 100", "55 : 114", "61 : 108", "51 : 118", "70 : 99", "53 : 116 (< 0.001)", "36 % (30-42 %)"],
  ["PR: IHC vs RNA (prev.-matched)", "133", "69 : 64", "-", "-", "64 : 69", "63 : 70", "67 : 66 (1.000)", "49 % (42-57 %)"],
  ["HER2: strict vs amplification", "60", "35 : 25", "44 : 16", "39 : 21", "47 : 13", "34 : 26", "42 : 18 (0.003)", "66 % (58-75 %)"],
], { x: 0.6, y: 1.95, w: 12.1, colW: [2.55, 0.55, 0.95, 1.05, 1.15, 1.05, 1.2, 1.65, 1.95], fontSize: 12, rowH: 0.55 });
bullets(s, ["Consensus = one call per patient from the mean probability over variants; binomial test vs 50 : 50 (never summed per-model counts).",
  "Frozen slide, same 52 ER patients: 39 : 13 (p < 0.001) vs FFPE 34 : 18; ABMIL 41 : 11 (McNemar FFPE vs frozen p = 0.039).",
  "Bayes factors: FFPE consensus BF10 ≈ 1.0 (inconclusive); frozen BF10 ≈ 134 (decisive)."], 0.6, 5.4, 12.1, 1.5, 14);

s = bk(3, "Who are the discordant tumours?", "The ER call follows the intrinsic (PAM50) subtype");
card(s, 0.6, 2.0, 2.85, 1.9, "15 / 15", "Basal tumours that are IHC+ / RNA− are called ER−", { size: 14 });
card(s, 3.65, 2.0, 2.85, 1.9, "9 / 9", "LumA tumours that are IHC− / RNA+ are called ER+", { size: 14 });
card(s, 6.7, 2.0, 2.85, 1.9, "8 / 11", "HER2-enriched IHC+ / RNA− called ER+: the exception", { size: 14, color: PINK });
card(s, 9.75, 2.0, 2.95, 1.9, "8 / 10", "ER-low (IHC+ < 10 %, RNA−) called ER− on FFPE; 7 / 10 frozen", { size: 14 });
bullets(s, [
  [B("Why HER2-enriched is the exception: "), { text: "the model learns “ER-negative” mostly from Basal tumours (72 % of concordant ER−; 23 % HER2-enriched). HER2-enriched tumours look luminal / apocrine; HER2 signalling suppresses ESR1, so RNA says negative while the morphology looks positive." }],
  [B("ER-low: "), { text: "n = 10, a lead only; consistent with guidelines treating ER-low as biologically close to ER-negative." }],
  [B("Attention: "), { text: "on ER-low Basal cases attention sits on high-grade tumour cells; on HER2-enriched cases on cohesive / apocrine cells." }],
], 0.6, 4.2, 12.1, 2.6, 15);

s = bk(4, "Frozen slides: experiments 1c and 1e", "FFPE (DX) vs frozen (TS) slide of the same tumour; TS vs BS = two frozen sections");
table(s, [
  ["1c: label pair", "n", "DX ΔAUC", "TS ΔAUC", "Interaction TS − DX", "p"],
  ["ER: RNA vs IHC", "947", "+0.032 (+0.007, +0.058)", "+0.032 (+0.011, +0.055)", "−0.000 (−0.024, +0.024)", "0.98"],
  ["ER: protein vs IHC", "777", "+0.041 (+0.009, +0.073)", "+0.007 (−0.024, +0.039)", "−0.035 (−0.066, −0.001)", "0.045 *"],
  ["PR: RNA (prev.) vs IHC", "944", "−0.003 (−0.039, +0.031)", "+0.026 (−0.006, +0.058)", "+0.029 (−0.007, +0.066)", "0.12"],
  ["HER2: amp vs strict", "537", "+0.045 (−0.019, +0.111)", "+0.014 (−0.048, +0.079)", "−0.030 (−0.110, +0.046)", "0.44"],
], { x: 0.6, y: 1.95, w: 12.1, colW: [2.6, 0.7, 2.45, 2.45, 2.7, 1.2], fontSize: 12, rowH: 0.48 });
caption(s, "* single borderline result, not replicated with ABMIL (+0.013, p = 0.45): labelled not robust. ABMIL ER interaction +0.018 (−0.008, +0.046), TOST p = 0.012.", 0.6, 4.45, 12.1, 0.5);
card(s, 0.6, 5.05, 2.9, 1.75, "373 pairs", "TS / BS frozen-section pairs of one tumour", { bigSize: 24, bigH: 0.45, size: 13 });
card(s, 3.65, 5.05, 2.9, 1.75, "ICC 0.87 / 0.89", "IHC-trained / RNA-trained model; κ 0.73 / 0.81", { bigSize: 22, bigH: 0.45, size: 13 });
card(s, 6.7, 5.05, 2.9, 1.75, "10.9 % / 7.6 %", "calls flip; ABMIL 7.9 % / 8.7 %; McNemar p ≥ 0.43", { bigSize: 22, bigH: 0.45, size: 13 });
card(s, 9.75, 5.05, 2.95, 1.75, "0.06 vs 0.42", "median |P − 0.5| of flipped vs stable calls: flips sit at the threshold", { bigSize: 22, bigH: 0.45, size: 13 });

s = bk(5, "Statistics beyond p-values", "Confirmatory claims are pre-specified; everything else is reported with all variants");
table(s, [
  ["Tool", "Where", "Result"],
  ["Holm correction (3 primary claims)", "P1 ER 1a, P2 ER 1b, P3 ER 1c", "P1 p 0.014 → 0.042; P2 0.076 → 0.152; P3 judged by CI"],
  ["Equivalence test (TOST, ±0.05 AUC)", "1c “no change”", "p < 0.001; smallest equivalence margin 0.019 (ABMIL 0.040)"],
  ["Bayes factors", "1b consensus", "FFPE BF10 ≈ 1.0 (inconclusive); frozen BF10 ≈ 134 (decisive)"],
  ["Exact / McNemar tests", "1b FFPE vs frozen; 1e TS vs BS", "ABMIL 1 vs 8 discordant changes, p = 0.039; no systematic TS/BS shift"],
  ["Wilson CIs, paired bootstrap, DeLong", "all proportions and AUC differences", "DeLong generalised to two labels on the same patients"],
  ["Multiple-testing budget", "~80 tests in 1a-1e", "~4 false positives expected; single borderline p-values labelled not robust"],
  ["Replication rule", "extensions (hundreds of comparisons)", "a claim needs CI excluding 0 in ≥ 2 encoders or both heads"],
], { x: 0.6, y: 1.95, w: 12.1, colW: [3.6, 3.4, 5.1], fontSize: 13, rowH: 0.58 });

s = bk(6, "Controls and leakage", "Why every reported number uses site-grouped folds");
chart(s, pres.charts.BAR, [
  { name: "Random folds", labels: ["HER2 0 vs 1+"], values: [0.63] },
  { name: "Site-grouped folds", labels: ["HER2 0 vs 1+"], values: [0.50] },
], { x: 0.6, y: 1.95, w: 4.6, h: 4.4, barDir: "col", chartColors: [PINK, PURPLE], showValue: true, dataLabelPosition: "outEnd", dataLabelFormatCode: "0.00",
  valAxisMinVal: 0.4, valAxisMaxVal: 0.7, valAxisMajorUnit: 0.1, valAxisLabelFormatCode: "0.0", showLegend: true, legendPos: "b",
  showTitle: true, title: "Leakage makes a null task look learnable", barGapWidthPct: 80 });
caption(s, "Site-grouped value ≈ chance (0.45-0.54 across models).", 0.6, 6.4, 4.6, 0.4);
table(s, [
  ["Control", "Result", "Meaning"],
  ["Shuffled ER labels", "AUC 0.43-0.51", "no hidden label leakage"],
  ["Hospital-ID-only model", "AUC 0.53-0.59", "hospital alone does not predict ER"],
  ["Hospital from embeddings", "81.6 % (chance 18.4 %)", "random folds would leak"],
  ["Label-only: mRNA → IHC", "ER 0.96 · PR 0.92 · HER2 0.87", "labels agree mostly; discordance is real"],
  ["Extraction equivalence", "cosine 1.0000 on 46 slides", "our frozen-slide features match TRACE"],
], { x: 5.6, y: 1.95, w: 7.1, colW: [2.4, 2.4, 2.3], fontSize: 13, rowH: 0.62 });

s = bk(7, "Zero-shot CONCH: a label-free audit", "Text prompts and nameable concepts, no training labels for the concept scores");
card(s, 0.6, 2.0, 3.8, 2.0, "0.40-0.56", "AUC of direct receptor prompts (“ER-positive luminal” vs “ER-negative basal-like”): at chance", { size: 13, color: PINK });
card(s, 4.65, 2.0, 3.8, 2.0, "+0.036", "ER ΔAUC (RNA − IHC) of a 14-concept model (CI +0.010 to +0.065): the preference is reproduced", { size: 13 });
card(s, 8.7, 2.0, 4.0, 2.0, "36 : 18", "discordant ER tumours side with RNA in the concept-only model (p = 0.020)", { size: 13 });
bullets(s, ["Concepts: tubules, pleomorphism, mitoses, necrosis, lymphocytes, apocrine, stroma, fat and others, scored per patch by CONCH's text encoder.",
  "Message: the RNA preference is carried by nameable morphology (grade and differentiation), not by an opaque feature.",
  "Exploratory: FFPE slides, one encoder, zero-shot concepts (not pathologist annotation)."], 0.6, 4.35, 12.1, 2.4, 15);

s = bk(8, "Aggregation methods in full", "ER (IHC) AUC with 95 % CI; Δ vs mean pool; UNI and CONCH features");
table(s, [
  ["Method", "UNI AUC (95 % CI)", "Δ vs mean (CI)", "CONCH AUC", "Δ vs mean"],
  ["Mean pool", "0.869 (0.839-0.899)", "-", "0.848", "-"],
  ["Mean + SD pool", "0.893 (0.867-0.920)", "+0.024 (+0.011, +0.037)", "0.872", "+0.024"],
  ["Mean + max pool", "0.873 (0.843-0.903)", "+0.003 (−0.007, +0.014)", "0.868", "+0.020"],
  ["kNN (k = 25)", "0.754 (0.712-0.796)", "−0.115 (−0.151, −0.080)", "0.828", "−0.021"],
  ["Prototype", "0.817 (0.781-0.852)", "−0.053 (−0.079, −0.026)", "0.800", "−0.048"],
  ["ABMIL", "0.891 (0.864-0.918)", "+0.022 (+0.005, +0.039)", "0.868", "+0.020"],
  ["CLAM-SB", "0.889 (0.860-0.917)", "+0.020 (+0.003, +0.037)", "0.865", "+0.016"],
  ["TransMIL", "0.880 (0.848-0.912)", "+0.011 (−0.012, +0.034)", "-", "-"],
  ["DSMIL", "0.873 (0.843-0.903)", "+0.004 (−0.017, +0.024)", "-", "-"],
  ["ACMIL", "0.883 (0.854-0.912)", "+0.014 (−0.005, +0.032)", "-", "-"],
], { x: 0.6, y: 1.95, w: 12.1, colW: [2.4, 2.9, 2.9, 1.9, 2.0], fontSize: 13, rowH: 0.43 });
caption(s, "Re-implemented in PyTorch with paper defaults (TransMIL with exact attention). Our ABMIL reproduces the original to ≤ 0.0002 AUC per seed on CONCH.", 0.6, 6.75, 12.1, 0.3);

s = bk(9, "What the embeddings encode", "Unsupervised neighbourhoods reflect the hospital more than receptor status");
const EM = ["UNI", "UNI2-h", "GigaPath", "H-optimus-0", "Hibou-L", "CONCH", "TITAN", "CHIEF"];
chart(s, pres.charts.BAR, [
  { name: "Same hospital (above chance)", labels: EM, values: [0.626, 0.661, 0.562, 0.624, 0.629, 0.321, 0.288, 0.350] },
  { name: "Same ER status (above chance)", labels: EM, values: [0.080, 0.076, 0.077, 0.077, 0.051, 0.118, 0.164, 0.129] },
], { x: 0.6, y: 1.95, w: 7.6, h: 4.8, barDir: "col", chartColors: [PINK, PURPLE], showValue: false,
  valAxisMinVal: 0, valAxisMaxVal: 0.7, valAxisMajorUnit: 0.1, valAxisLabelFormatCode: "0.0", showLegend: true, legendPos: "b",
  showTitle: true, title: "kNN purity minus chance, slide embeddings", barGapWidthPct: 50 });
card(s, 8.6, 1.95, 4.1, 1.5, "CKA 0.33-0.96", "pairwise similarity of 11 encoders' slide embeddings (mean 0.69)", { bigSize: 22, bigH: 0.45, size: 13 });
card(s, 8.6, 3.6, 4.1, 1.5, "Slide encoders", "TITAN and CHIEF carry the least hospital signal and the most ER signal", { bigSize: 22, bigH: 0.45, size: 13 });
card(s, 8.6, 5.25, 4.1, 1.5, "Why fusion fails", "highly similar geometry: little complementary information", { bigSize: 22, bigH: 0.45, size: 13 });

s = bk(10, "Latent-class model and the H&E auditor", "Using disagreement between tests as information");
table(s, [
  ["ER test", "Sensitivity (95 % CI)", "Specificity (95 % CI)", "Accuracy vs latent"],
  ["IHC", "0.979 (0.967-0.990)", "0.890 (0.844-0.932)", "0.961"],
  ["RNA (ESR1)", "0.986 (0.974-0.997)", "0.982 (0.954-1.000)", "0.982"],
  ["Protein (RPPA)", "0.991 (0.982-0.997)", "0.846 (0.789-0.895)", "0.959"],
  ["H&E (UNI, IHC-trained)", "0.923", "0.729", "-"],
], { x: 0.6, y: 1.95, w: 7.2, colW: [2.2, 1.9, 1.9, 1.2], fontSize: 13, rowH: 0.5 });
caption(s, "Two-class Dawid-Skene, 824 patients; assumes independent errors given the truth (RNA and protein errors are probably correlated).", 0.6, 4.55, 7.2, 0.6);
card(s, 8.2, 1.95, 4.5, 1.45, "AUC 0.78-0.87", "H&E score finds IHC ≠ RNA tumours (7 encoders)", { bigSize: 22, bigH: 0.42, size: 13 });
card(s, 8.2, 3.55, 4.5, 1.45, "9 of top 10", "consensus flags are real discordances (base rate 5.5 %)", { bigSize: 22, bigH: 0.42, size: 13 });
card(s, 8.2, 5.15, 4.5, 1.45, "+0.000 to +0.020", "training on the RNA label, scored against IHC (5 of 5 encoders ≥ 0)", { bigSize: 22, bigH: 0.42, size: 13 });
bullets(s, ["Removing flagged labels does not improve training; soft labels do.", "Training on RNA helps most with few labels (50 patients)."], 0.6, 5.3, 7.2, 1.4, 14);

s = bk(11, "Uncertainty and conformal details", "Which uncertainty score ranks errors best; conformal variants");
table(s, [
  ["ER uncertainty score", "AURC vs IHC", "AUC on kept 80 %"],
  ["ABMIL |p − 0.5|", "0.0435", "0.920"], ["ABMIL MC-dropout SD", "0.0437", "0.921"], ["ABMIL half-bag SD", "0.0442", "0.919"],
  ["UNI probe |p − 0.5|", "0.0624", "0.912"], ["Ensemble |p − 0.5|", "0.0637", "0.910"], ["Ensemble member SD", "0.0806", "0.906"],
], { x: 0.6, y: 1.95, w: 5.9, colW: [2.9, 1.5, 1.5], fontSize: 13, rowH: 0.5 });
caption(s, "Lower AURC is better. Extra uncertainty machinery adds nothing over the probability itself.", 0.6, 5.55, 5.9, 0.5);
table(s, [
  ["Task · method", "Coverage", "Pos / neg", "Abstain"],
  ["ER · standard", "0.900", "0.93 / 0.81", "6.9 %"], ["ER · Mondrian", "0.917", "0.91 / 0.94", "31 %"],
  ["PR · standard", "0.909", "0.94 / 0.84", "40 %"], ["PR · Mondrian", "0.910", "0.91 / 0.91", "50 %"],
  ["HER2 · standard", "0.942", "0.89 / 0.96", "71 %"], ["HER2 · Mondrian", "0.902", "0.92 / 0.90", "75 %"],
], { x: 6.9, y: 1.95, w: 5.8, colW: [2.1, 1.1, 1.5, 1.1], fontSize: 13, rowH: 0.5 });
caption(s, "Mondrian (class-wise) conformal equalises coverage across classes at the cost of more abstention. HER2 sets are mostly uninformative.", 6.9, 5.55, 5.8, 0.6);

s = bk(12, "ReceptorCheck: acceptance checks", "Retrospective, out-of-fold, out-of-hospital; RNA as the oracle for IHC errors");
table(s, [
  ["Check", "ER", "PR", "HER2"],
  ["Conformal coverage within 0.90 ± 0.03", "0.900 ✓", "0.909 ✓", "0.942 ✗"],
  ["Flag precision above base rate", "0.46 vs 0.055 ✓", "0.46 vs 0.135 ✓", "0.14 ✗"],
  ["Per-hospital AUC (min - median - max)", "0.76 - 0.92 - 0.99", "0.64 - 0.83 - 0.94", "0.53 - 0.69 - 0.87"],
  ["Offered in the app", "yes", "yes", "no"],
], { x: 0.6, y: 1.95, w: 12.1, colW: [4.6, 2.5, 2.5, 2.5], fontSize: 14, rowH: 0.55 });
card(s, 0.6, 4.95, 3.85, 1.8, "0.876 → 0.927", "ER accuracy, abstain on 20 % least confident", { bigSize: 24, bigH: 0.45, size: 13 });
card(s, 4.75, 4.95, 3.85, 1.8, "0.80 precision", "top 1 % of ER discordance scores (8 of 10 true)", { bigSize: 24, bigH: 0.45, size: 13 });
card(s, 8.9, 4.95, 3.8, 1.8, "17 ms", "mean case-bundle load; OOD flag rate on held-out hospitals 0.2 %", { bigSize: 24, bigH: 0.45, size: 13 });

s = bk(13, "Pipeline and fixed settings", "Frozen before the frozen-slide and extension results");
const steps = [["Slides", "TCGA-BRCA FFPE (DX) and frozen (TS/BS); IDC copy"], ["Patches", "TRIDENT / TRACE, 256 px at 20x (CONCH 512 px)"], ["Encoders", "11 frozen FMs + ResNet-50; UNI v1 primary"], ["Heads", "LR C = 0.01 balanced on mean pool; ABMIL; 4 more MIL heads"], ["Evaluation", "site-grouped 5 folds × 5 seeds (ABMIL 3); DeLong, bootstrap"]];
steps.forEach(([h, d], i) => {
  const x = 0.6 + i * 2.45;
  s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y: 2.05, w: 2.25, h: 1.85, fill: { color: i === 4 ? PURPLE : TINT }, line: { color: i === 4 ? PURPLE : TINT }, rectRadius: 0.08 });
  s.addText([{ text: h, options: { bold: true, fontSize: 17, breakLine: true, color: i === 4 ? WHITE : PURPLE } }, { text: d, options: { fontSize: 13, color: i === 4 ? WHITE : INK } }],
    { x: x + 0.15, y: 2.15, w: 1.95, h: 1.65, valign: "top", margin: 0, isTextBox: true, paraSpaceAfter: 6 });
  if (i < 4) s.addShape(pres.shapes.LINE, { x: x + 2.25, y: 2.97, w: 0.2, h: 0, line: { color: GRAY, width: 1.5, endArrowType: "triangle" } });
});
bullets(s, [
  [B("Labels: "), { text: "ER/PR IHC from the clinical biotab; RNA = 2-component GMM on log2 RSEM (ESR1 10.17, PGR 8.58 / prevalence-matched 6.95, ERBB2 15.14); HER2_STRICT (IHC 3+ or FISH+); amplification = GISTIC 2; protein via GMM on RPPA." }],
  [B("Splits: "), { text: "one fixed file (data/splits/folds.csv), version-independent; every RNA claim checked under 3 cut-offs." }],
  [B("Environment: "), { text: "scikit-learn 1.9.1 pinned; GPU runs on the IIIT Ada cluster (RTX 2080 Ti)." }],
], 0.6, 4.25, 12.1, 2.5, 15);

s = bk(14, "Limitations", "What these results do and do not show");
[["One cohort", "TCGA-BRCA only; the CPTAC external check was prepared but is on hold"],
 ["Small subgroups", "54 discordant ER, 10 ER-low: subgroup results are leads, not conclusions"],
 ["Imperfect labels", "RNA cut-offs are data-driven; the latent-class model assumes independent test errors"],
 ["Frozen encoders", "No fine-tuning; MIL heads with paper defaults; ResNet-50 on a 436-patient subset"],
 ["Interpretability", "14 patients, zero-shot concepts, reviewed by non-pathologists"],
 ["Application", "Retrospective and research-only: no reader study, no prospective test, no live upload"]].forEach(([h, d], i) =>
  card(s, 0.6 + (i % 3) * 4.08, 2.0 + Math.floor(i / 3) * 2.4, 3.86, 2.2, h, d, { bigSize: 22, bigH: 0.45, size: 15, color: i < 3 ? PURPLE : PINK }));

// ---------------------------------------------------------------- write
(async () => {
  await pres.writeFile({ fileName: OUT });
  await applyTheme(OUT, THEME);
  console.log("wrote", OUT);
})();
