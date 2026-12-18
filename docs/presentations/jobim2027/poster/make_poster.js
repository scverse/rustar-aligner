// A0 portrait poster (841 x 1189 mm), JOBIM 2027, v3: question headline, mirror hero, asymmetric body.
// Text and numbers come from results.json; figures (hero, determinism, bench) from R.
const pptxgen = require("pptxgenjs");
const sharp = require("sharp");
const QR = require("qrcode");
const fs = require("fs");
const React = require("react");
const { renderToStaticMarkup } = require("react-dom/server");
const fa = require("react-icons/fa6");
const R = JSON.parse(fs.readFileSync(__dirname + "/results.json", "utf8"));
const OUT = process.argv[2] || "poster.pptx";
const FIG = process.argv[3] || __dirname + "/figures";      // determinism.png, bench.png
const HERO = process.argv[4] || __dirname + "/figures";     // hero.png
const ICON = __dirname + "/../../../src/assets/rustar-icon.svg";
const REPO = "https://github.com/scverse/rustar-aligner";

const W = 33.11, H = 46.81, M = 1.3, GAP = 0.9;
const CW = W - 2 * M, COLW = (CW - 2 * GAP) / 3, WIDE = 2 * COLW + GAP;
const col = (i) => M + i * (COLW + GAP);
const INK = "1D1A18", MUTED = "5E5852", RUST = "C8371F", ORANGE = "F29A2E", TINT = "FBF1E6",
  GREY = "7A746E", GREEN = "2E7D4F", LINE = "E4DDD5", WHITE = "FFFFFF", SOFT = "BDB6AE";
const FONT = "Arial";

const b64 = (buf) => "image/png;base64," + buf.toString("base64");
const icon = async (C, color) => b64(await sharp(Buffer.from(renderToStaticMarkup(React.createElement(C, { color: "#" + color, size: 512 }))), { density: 600 }).resize({ width: 512 }).png().toBuffer());
const figure = async (file) => { const b = fs.readFileSync(file); const m = await sharp(b).metadata(); return { data: b64(b), ratio: m.height / m.width }; };

(async () => {
  const pres = new pptxgen();
  pres.defineLayout({ name: "A0P", width: W, height: H });
  pres.layout = "A0P";
  pres.title = "rustar-aligner, JOBIM 2027 poster";
  pres.theme = { headFontFace: FONT, bodyFontFace: FONT };
  const s = pres.addSlide();
  s.background = { color: WHITE };
  const T = (text, o) => s.addText(text, { isTextBox: true, fontFace: FONT, color: INK, margin: 0, valign: "top", ...o });
  const rect = (x, y, w, h, color) => s.addShape(pres.shapes.RECTANGLE, { x, y, w, h, fill: { color }, line: { color } });
  const rbox = (x, y, w, h, fill, line, r = 0.3) => s.addShape(pres.shapes.ROUNDED_RECTANGLE, { x, y, w, h, fill: { color: fill }, line: line ? { color: line, width: 3 } : { color: fill }, rectRadius: r });
  const crab = await sharp(fs.readFileSync(ICON), { density: 72 }).resize({ height: 1400 }).png().toBuffer();
  const cm = await sharp(crab).metadata(), crabR = cm.width / cm.height;

  // ================= header (white) =================
  const ch = 5.4, cw = ch * crabR;
  s.addImage({ data: b64(crab), x: M, y: 0.8, w: cw, h: ch, altText: "rustar-aligner crab holding a star" });
  const tx = M + cw + 0.8, tw = W - tx - M, PILL = 7.4;
  rbox(W - M - PILL, 0.9, PILL, 0.95, RUST, null, 0.47);
  T("JOBIM 2027 · Grenoble", { x: W - M - PILL, y: 0.9, w: PILL, h: 0.95, fontSize: 28, bold: true, color: WHITE, align: "center", valign: "middle" });
  T("rustar-aligner", { x: tx, y: 0.55, w: tw - PILL - 0.4, h: 2.0, fontSize: 130, bold: true, color: RUST });
  T("The STAR RNA-seq aligner, rewritten in Rust", { x: tx, y: 2.6, w: tw, h: 1.0, fontSize: 54, bold: true });
  T(R.authorsRuns.map(([t, u]) => ({ text: t, options: { underline: u ? { style: "sng" } : undefined } })), { x: tx, y: 3.75, w: tw, h: 1.1, fontSize: 30 });
  T(R.affiliations, { x: tx, y: 4.95, w: tw, h: 1.4, fontSize: 20, color: MUTED });

  // ================= logo band =================
  const LY = 6.7, LBH = 1.5;
  {
    const n = R.logos.length, slot = CW / n, maxH = 0.95, maxW = slot - 0.7;
    for (let i = 0; i < n; i++) {
      const f = __dirname + "/logos/" + R.logos[i] + ".png", m = await sharp(f).metadata();
      let h = maxH, w = h * m.width / m.height;
      if (w > maxW) { w = maxW; h = w * m.height / m.width; }
      s.addImage({ data: b64(fs.readFileSync(f)), x: M + i * slot + (slot - w) / 2, y: LY + (LBH - h) / 2, w, h, altText: R.logos[i] + " logo" });
    }
    s.addShape(pres.shapes.LINE, { x: M, y: LY + LBH, w: CW, h: 0, line: { color: LINE, width: 2 } });
  }

  // ================= headline + mirror hero =================
  const QY = LY + LBH + 0.6;
  T(R.headline, { x: M, y: QY, w: CW, h: 1.4, fontSize: 74, bold: true });
  T(R.heroSub, { x: M, y: QY + 1.5, w: CW, h: 0.7, fontSize: 30, color: MUTED });
  const hero = await figure(HERO + "/hero.png");
  const HY = QY + 2.45, HHt = CW * hero.ratio;
  s.addImage({ data: hero.data, x: M, y: HY, w: CW, h: HHt, altText: "Reads aligned over CCT8 by STAR (top, grey) and rustar-aligner (bottom, rust, mirrored): the two halves are identical" });
  T(R.heroCaption, { x: M, y: HY + HHt + 0.1, w: CW, h: 0.6, fontSize: 20, color: MUTED });

  // ================= answer band (dark) =================
  const AY = HY + HHt + 0.8, AH = 5.0;
  rect(0, AY, W, AH, INK);
  T(R.answer, { x: M, y: AY + 0.3, w: 8.0, h: 1.9, fontSize: 110, bold: true, color: ORANGE });
  T(R.yesLine, { x: M + 7.9, y: AY + 0.45, w: 9.6, h: 1.6, fontSize: 28, color: WHITE, valign: "middle" });
  const okI = await icon(fa.FaCheck, WHITE), eqI = await icon(fa.FaEquals, WHITE);
  const CHW = 5.6, CHH = 0.85;
  R.chips.forEach(([t, ok], i) => {
    const x = M + (i % 3) * (CHW + 0.3), y = AY + 2.3 + Math.floor(i / 3) * (CHH + 0.25);
    rbox(x, y, CHW, CHH, INK, "4A4440", 0.45);
    s.addShape(pres.shapes.OVAL, { x: x + 0.12, y: y + 0.12, w: 0.66, h: 0.66, fill: { color: ok ? GREEN : ORANGE }, line: { color: ok ? GREEN : ORANGE } });
    s.addImage({ data: ok ? okI : eqI, x: x + 0.27, y: y + 0.27, w: 0.36, h: 0.36, altText: ok ? "identical" : "nearly identical" });
    T(t, { x: x + 0.95, y, w: CHW - 1.05, h: CHH, fontSize: 22, color: WHITE, valign: "middle" });
  });
  T(R.limits, { x: M, y: AY + 4.3, w: 17.4, h: 0.6, fontSize: 17, color: SOFT });
  const SX = M + 18.0, SW = (W - M - SX) / 2;
  [[R.speedup, R.bigLabels[0]], [R.rssDown, R.bigLabels[1]]].forEach(([big, small], i) => {
    T(big, { x: SX + i * SW, y: AY + 0.25, w: SW, h: 2.4, fontSize: 140, bold: true, color: ORANGE, align: "center" });
    T(small, { x: SX + i * SW + 0.2, y: AY + 2.7, w: SW - 0.4, h: 1.1, fontSize: 26, color: WHITE, align: "center" });
  });
  T(R.statFoot, { x: SX, y: AY + 4.0, w: W - M - SX, h: 0.9, fontSize: 18, color: SOFT, align: "center" });

  // ================= asymmetric body =================
  const BY0 = AY + AH + 0.8;
  const title = (x, y, w, t) => T(t, { x, y, w, h: 1.2, fontSize: 50, bold: true });
  // wide: reproducibility
  title(M, BY0, WIDE, R.reproTitle);
  T(R.reproText, { x: M, y: BY0 + 1.25, w: WIDE, h: 1.0, fontSize: 22, color: INK });
  const fd = await figure(FIG + "/determinism.png");
  const DY = BY0 + 2.35, DH = WIDE * fd.ratio;
  s.addImage({ data: fd.data, x: M, y: DY, w: WIDE, h: DH, altText: "Each run compared with the same tool at one thread" });
  T(R.reproTake, { x: M, y: DY + DH + 0.15, w: WIDE, h: 0.9, fontSize: 26, bold: true, color: GREEN });
  const SY = DY + DH + 1.3;
  title(M, SY, WIDE, R.scTitle);
  T(R.scText.map(([t, b]) => ({ text: t, options: { bold: b } })), { x: M, y: SY + 1.25, w: WIDE, h: 1.5, fontSize: 22, color: INK });
  const fsc = await figure(FIG + "/sc.png");
  const SCH = WIDE * fsc.ratio;
  s.addImage({ data: fsc.data, x: M, y: SY + 2.85, w: WIDE, h: SCH, altText: "rustar-aligner and alevin-fry against Cell Ranger: UMIs per cell and per gene" });
  const endWide = SY + 2.85 + SCH;
  // narrow: speed and memory
  title(col(2), BY0, COLW, "Fast and light");
  const fb = await figure(FIG + "/bench.png");
  const FBH = COLW * fb.ratio;
  s.addImage({ data: fb.data, x: col(2), y: BY0 + 1.3, w: COLW, h: FBH, altText: "Wall time and peak memory, STAR vs rustar-aligner" });
  T(R.benchNote, { x: col(2), y: BY0 + 1.4 + FBH, w: COLW, h: 2.0, fontSize: 16, color: MUTED });
  const SNY = BY0 + 3.5 + FBH, SNH = 3.0;
  rbox(col(2), SNY, COLW, SNH, TINT, null, 0.3);
  T(R.soonTitle, { x: col(2) + 0.35, y: SNY + 0.2, w: COLW - 0.7, h: 0.8, fontSize: 30, bold: true, color: RUST });
  T(R.soonText, { x: col(2) + 0.35, y: SNY + 1.0, w: COLW - 0.7, h: 1.85, fontSize: 20, color: INK, valign: "top" });
  const endNarrow = SNY + SNH;

  // ================= crab + try it band =================
  const TY = Math.max(endWide, endNarrow) + 0.5, TH = 4.8;
  rect(0, TY, W, TH, TINT);
  const kh = 3.8, kw = kh * crabR;
  s.addImage({ data: b64(crab), x: M, y: TY + (TH - kh) / 2, w: kw, h: kh, altText: "rustar-aligner crab" });
  const BX = M + kw + 0.7, BW = 10.2, BH = 0.92;
  R.bubbles.forEach(([k, v], i) => {
    const y = TY + 0.3 + i * (BH + 0.14);
    s.addShape(pres.shapes.ISOSCELES_TRIANGLE, { x: BX - 0.42, y: y + BH / 2 - 0.25, w: 0.5, h: 0.5, rotate: 270, fill: { color: WHITE }, line: { color: WHITE } });
    rbox(BX, y, BW, BH, WHITE, null, 0.4);
    T([{ text: k + " ", options: { bold: true, color: RUST } }, { text: v }], { x: BX + 0.3, y, w: BW - 0.5, h: BH, fontSize: 21, valign: "middle" });
  });
  const QS = 3.9, QX = W - M - QS;
  const qsvg = await QR.toString(REPO, { type: "svg", margin: 0, color: { dark: "#1D1A18", light: "#FBF1E6" } });
  const qpng = await sharp(Buffer.from(qsvg), { density: 600 }).resize(1200, 1200, { kernel: "nearest" }).png().toBuffer();
  s.addImage({ data: b64(qpng), x: QX, y: TY + (TH - QS) / 2, w: QS, h: QS, altText: "QR code to " + REPO });
  const IX = BX + BW + 0.8, IW = QX - 0.6 - IX;
  T("Try it", { x: IX, y: TY + 0.45, w: IW, h: 1.1, fontSize: 50, bold: true });
  rbox(IX, TY + 1.7, IW, 1.0, INK, null, 0.2);
  T(R.install, { x: IX + 0.3, y: TY + 1.7, w: IW - 0.4, h: 1.0, fontSize: 19, color: WHITE, fontFace: "Courier New", valign: "middle" });
  T([{ text: "github.com/scverse/rustar-aligner", options: { bold: true, color: RUST, breakLine: true } },
     { text: R.installNote + " Open source (MIT) · not the official STAR.", options: { fontSize: 17, color: MUTED } }],
    { x: IX, y: TY + 2.85, w: IW, h: 1.3, fontSize: 28 });
  T(R.next, { x: IX, y: TY + 4.2, w: IW, h: 0.5, fontSize: 18, color: INK });

  // ================= footer =================
  const FY = TY + TH + 0.3;
  T([
    { text: "References. ", options: { bold: true } },
    { text: "Dobin A. et al. (2013) STAR: ultrafast universal RNA-seq aligner. Bioinformatics 29:15–21. Kaminow B. et al. (2021) STARsolo, bioRxiv 2021.05.05.442755. Gustavsson E.K. et al. (2022) ggtranscript. Bioinformatics 38:3844–3846. Patro R. et al. (2017) Salmon. Nat Methods 14:417–419. He D. et al. (2022) alevin-fry. Nat Methods 19:316–322. Data: GEUVADIS, 1000 Genomes 30×, 10x Genomics pbmc_1k_v3.  " },
    { text: "Acknowledgements. ", options: { bold: true } },
    { text: "Every algorithm here is Alexander Dobin's; this port invents nothing. Thanks to the scverse community and every contributor.  " },
    { text: "AI disclosure. ", options: { bold: true } },
    { text: "Most of the code was written with Claude Code (Anthropic) under human direction; every change is reviewed and checked against STAR's output." },
  ], { x: M, y: FY, w: CW, h: H - FY - 0.5, fontSize: 17, color: MUTED, valign: "middle" });

  if (R.provisional) T("PROVISIONAL NUMBERS", { x: 0, y: AY - 1, w: W, h: 3, fontSize: 200, bold: true, color: RUST, align: "center", rotate: -20, transparency: 75 });
  await pres.writeFile({ fileName: OUT });
  console.log("wrote", OUT, "| hero", HY.toFixed(2), "+", HHt.toFixed(2), "| answer", AY.toFixed(2), "| body ends", endWide.toFixed(2), endNarrow.toFixed(2), "| try", TY.toFixed(2), "| footer", FY.toFixed(2), "-> room", (H - FY).toFixed(2));
})();
