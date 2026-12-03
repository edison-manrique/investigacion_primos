/*
 * neighbor_ml.ts — Fase 4: ¿los adyacentes n-1 y n+1 revelan la primalidad de n?
 *
 * Entrena regresiones logísticas con features derivadas EXCLUSIVAMENTE de n-1 y n+1
 * sobre la banda de candidatos n = +/-1 (mod 6) generada por src/c/neighbors.c.
 *
 * Se comparan tres familias de features:
 *   A) criba en los muros: ¿q divide a n-1 o n+1? para q = 5,7,...,47
 *   B) factorización/suavidad de los muros: omega, Omega, Pmax, v2, v3, libre de cuadrados
 *   C) combinación A+B
 *
 * Salidas:
 *   data/neighbor_ml_results.csv     métricas (AUC, accuracy, F1, log-loss, ...)
 *   data/neighbor_ml_coeffs.csv      coeficientes estandarizados del modelo combinado
 *   data/neighbor_calibration.csv    calibración por deciles del modelo combinado
 *
 * Ejecutar desde la raíz del repo:
 *   npx tsx src/ts/neighbor_ml.ts
 * o vía emcp run_code ({lang:"ts", file:".../neighbor_ml.ts"}).
 */

import * as fs from "fs";
import * as path from "path";

function resolveDataDir(): string {
  const candidates = [
    path.join(process.cwd(), "data"),
    "C:/EMC/GDRIVE/app-center/GITHUB/investigacion_primos/data",
    path.join(process.cwd(), "..", "..", "investigacion_primos", "data"),
  ];
  for (const c of candidates) {
    if (fs.existsSync(path.join(c, "neighbor_band.csv"))) return c;
  }
  throw new Error("No se encontró data/neighbor_band.csv. Ejecuta antes src/c/neighbors.c");
}

const DATA = resolveDataDir();

function readCsv(file: string): { header: string[]; rows: string[][] } {
  const text = fs.readFileSync(path.join(DATA, file), "utf8").replace(/^\uFEFF/, "");
  const lines = text.split(/\r?\n/).filter((l) => l.trim().length > 0);
  const header = lines[0].split(",");
  const rows = lines.slice(1).map((l) => l.split(","));
  return { header, rows };
}

function auc(y: number[], s: number[]): number {
  const idx = y.map((_, i) => i).sort((a, b) => s[a] - s[b]);
  let rank = 1, sumRanksPos = 0, nPos = 0;
  for (let i = 0; i < idx.length; ) {
    let j = i;
    while (j < idx.length && s[idx[j]] === s[idx[i]]) j++;
    const avgRank = (rank + (rank + (j - i) - 1)) / 2;
    for (let k = i; k < j; k++) if (y[idx[k]] === 1) { sumRanksPos += avgRank; nPos++; }
    rank += j - i;
    i = j;
  }
  const nNeg = y.length - nPos;
  return (sumRanksPos - (nPos * (nPos + 1)) / 2) / (nPos * nNeg);
}

function sigmoid(z: number): number {
  if (z >= 0) return 1 / (1 + Math.exp(-z));
  const e = Math.exp(z);
  return e / (1 + e);
}

function mulberry32(a: number): () => number {
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function shuffle<T>(arr: T[], rnd: () => number): T[] {
  for (let i = arr.length - 1; i > 0; i--) {
    const j = Math.floor(rnd() * (i + 1));
    [arr[i], arr[j]] = [arr[j], arr[i]];
  }
  return arr;
}

type Model = {
  w: number[];
  b: number;
  predTr: number[];
  predTe: number[];
  aucTe: number;
};

function trainLogistic(
  Xtr: number[][], ytr: number[], Xte: number[][], yte: number[],
  seed: number, l2 = 1e-3, steps = 7000, batch = 512
): Model {
  const d = Xtr[0].length;
  const w = new Array(d).fill(0);
  let b = 0;
  const rnd = mulberry32(seed);
  for (let it = 0; it < steps; it++) {
    const lr = 0.08 / (1 + it / 1500);
    const gw = new Array(d).fill(0);
    let gb = 0;
    for (let k = 0; k < batch; k++) {
      const i = Math.floor(rnd() * Xtr.length);
      let z = b;
      for (let j = 0; j < d; j++) z += w[j] * Xtr[i][j];
      const e = sigmoid(z) - ytr[i];
      for (let j = 0; j < d; j++) gw[j] += e * Xtr[i][j];
      gb += e;
    }
    for (let j = 0; j < d; j++) w[j] -= lr * (gw[j] / batch + l2 * w[j]);
    b -= lr * (gb / batch);
  }
  const predTr = Xtr.map((x) => sigmoid(b + x.reduce((s, v, j) => s + v * w[j], 0)));
  const predTe = Xte.map((x) => sigmoid(b + x.reduce((s, v, j) => s + v * w[j], 0)));
  return { w, b, predTr, predTe, aucTe: auc(yte, predTe) };
}

function bestF1Threshold(y: number[], p: number[]): { thr: number; f1: number } {
  let best = { thr: 0.5, f1: -1 };
  for (let t = 0.01; t <= 0.99; t += 0.005) {
    let tp = 0, fp = 0, fn = 0;
    for (let i = 0; i < y.length; i++) {
      const yh = p[i] >= t ? 1 : 0;
      if (yh === 1 && y[i] === 1) tp++;
      else if (yh === 1 && y[i] === 0) fp++;
      else if (yh === 0 && y[i] === 1) fn++;
    }
    const prec = tp / (tp + fp || 1);
    const rec = tp / (tp + fn || 1);
    const f1 = (2 * prec * rec) / (prec + rec || 1);
    if (f1 > best.f1) best = { thr: t, f1 };
  }
  return best;
}

const Q = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47];
const BASE = [
  "om_m", "Om_m", "logP_m", "v2_m", "v3_m", "sqf_m",
  "om_p", "Om_p", "logP_p", "v2_p", "v3_p", "sqf_p",
];

function main() {
  const { header, rows } = readCsv("neighbor_band.csv");
  const col: Record<string, number> = {};
  header.forEach((h, i) => (col[h] = i));

  const Xbase: number[][] = [], Xsieve: number[][] = [], Xall: number[][] = [], Xpure: number[][] = [];
  const Y: number[] = [], N: number[] = [], score: number[] = [], wscore: number[] = [];
  const omsum: number[] = [], logPsum: number[] = [], llrHit: number[] = [], llrFull: number[] = [];

  for (const r of rows) {
    const y = Number(r[col["label"]]);
    if (y !== 0 && y !== 1) continue;
    const n = Number(r[col["n"]]);
    const base = BASE.map((f) => Number(r[col[f]]));
    const sieve: number[] = [];
    const pure: number[] = [];
    let ws = 0, lh = 0, lf = 0;
    for (const q of Q) {
      const hit = ((n - 1) % q === 0 || (n + 1) % q === 0) ? 1 : 0;
      sieve.push(hit);
      pure.push(hit);
      ws += hit / (q - 2);
      if (hit) {
        lh += Math.log(q / (q - 1));
        lf += Math.log(q / (q - 1));
      } else {
        lf += Math.log((q * (q - 3)) / ((q - 1) * (q - 2)));
      }
    }
    sieve.push(ws, lh, lf);
    Xbase.push(base);
    Xsieve.push(sieve);
    Xpure.push(pure);
    Xall.push(base.concat(sieve));
    Y.push(y);
    N.push(n);
    score.push(Number(r[col["score"]]));
    wscore.push(ws);
    llrHit.push(lh);
    llrFull.push(lf);
    omsum.push(Number(r[col["Omega_sum"]]));
    logPsum.push(Number(r[col["logP_m"]]) + Number(r[col["logP_p"]]));
  }

  const n = Y.length;
  const nPos = Y.reduce((a, b) => a + b, 0);
  const baseRate = nPos / n;

  // Split estratificado determinista 70/30.
  const rnd = mulberry32(20261202);
  const pos: number[] = [], neg: number[] = [];
  for (let i = 0; i < n; i++) (Y[i] === 1 ? pos : neg).push(i);
  shuffle(pos, rnd); shuffle(neg, rnd);
  const cutP = Math.floor(pos.length * 0.7), cutN = Math.floor(neg.length * 0.7);
  const trainIdx = pos.slice(0, cutP).concat(neg.slice(0, cutN));
  const testIdx = pos.slice(cutP).concat(neg.slice(cutN));
  shuffle(trainIdx, rnd); shuffle(testIdx, rnd);

  function standardize(X: number[][]) {
    const d = X[0].length;
    const mean = new Array(d).fill(0), sd = new Array(d).fill(0);
    for (const i of trainIdx) for (let j = 0; j < d; j++) mean[j] += X[i][j];
    for (let j = 0; j < d; j++) mean[j] /= trainIdx.length;
    for (const i of trainIdx) for (let j = 0; j < d; j++) { const v = X[i][j] - mean[j]; sd[j] += v * v; }
    for (let j = 0; j < d; j++) sd[j] = Math.sqrt(sd[j] / trainIdx.length) || 1;
    const tr = trainIdx.map((i) => X[i].map((v, j) => (v - mean[j]) / sd[j]));
    const te = testIdx.map((i) => X[i].map((v, j) => (v - mean[j]) / sd[j]));
    return { tr, te, mean, sd };
  }

  const ytr = trainIdx.map((i) => Y[i]);
  const yte = testIdx.map((i) => Y[i]);

  function evaluate(name: string, X: number[][], featNames: string[]) {
    const { tr, te, sd } = standardize(X);
    const m = trainLogistic(tr, ytr, te, yte, 424242);
    const bf1 = bestF1Threshold(ytr, m.predTr);
    let tp = 0, fp = 0, tn = 0, fn = 0, ll = 0, brier = 0, acc = 0;
    for (let i = 0; i < yte.length; i++) {
      const p = Math.min(1 - 1e-12, Math.max(1e-12, m.predTe[i]));
      ll -= yte[i] * Math.log(p) + (1 - yte[i]) * Math.log(1 - p);
      brier += (m.predTe[i] - yte[i]) ** 2;
      const yh = m.predTe[i] >= bf1.thr ? 1 : 0;
      acc += yh === yte[i] ? 1 : 0;
      if (yh === 1 && yte[i] === 1) tp++;
      else if (yh === 1 && yte[i] === 0) fp++;
      else if (yh === 0 && yte[i] === 0) tn++;
      else fn++;
    }
    const prec = tp / (tp + fp || 1);
    const rec = tp / (tp + fn || 1);
    const f1 = (2 * prec * rec) / (prec + rec || 1);
    let acc50 = 0;
    for (let i = 0; i < yte.length; i++) acc50 += (m.predTe[i] >= 0.5 ? 1 : 0) === yte[i] ? 1 : 0;
    return {
      name, m, featNames, sd,
      auc: m.aucTe, acc: acc / yte.length, acc50: acc50 / yte.length,
      prec, rec, f1,
      ll: ll / yte.length, brier: brier / yte.length,
      thr: bf1.thr,
    };
  }

  const mA = evaluate("sieve", Xsieve, Q.map((q) => `q${q}`).concat("wscore", "llr_hit", "llr_full"));
  const mP = evaluate("sieve_pure", Xpure, Q.map((q) => `q${q}`));
  const mB = evaluate("factorization", Xbase, BASE);
  const mC = evaluate("combined", Xall, BASE.concat(Q.map((q) => `q${q}`), "wscore", "llr_hit", "llr_full"));

  // Controles: etiquetas barajadas (5 semillas) sobre el modelo combinado.
  const { tr: trC, te: teC, sd: sdC } = standardize(Xall);
  const ctrl: number[] = [];
  for (let s = 0; s < 5; s++) {
    const ysh = shuffle(ytr.slice(), mulberry32(1000 + s));
    const m = trainLogistic(trC, ysh, teC, yte, 5000 + s, 1e-3, 2500);
    ctrl.push(m.aucTe);
  }
  const ctrlMean = ctrl.reduce((a, b) => a + b, 0) / ctrl.length;
  const ctrlSd = Math.sqrt(ctrl.reduce((a, b) => a + (b - ctrlMean) ** 2, 0) / ctrl.length);

  // AUC de predictores individuales en test.
  const aucScore = auc(yte, testIdx.map((i) => score[i]));
  const aucWScore = auc(yte, testIdx.map((i) => wscore[i]));
  const aucLlrHit = auc(yte, testIdx.map((i) => llrHit[i]));
  const aucLlrFull = auc(yte, testIdx.map((i) => llrFull[i]));
  const aucOm = auc(yte, testIdx.map((i) => omsum[i]));
  const aucLogP = auc(yte, testIdx.map((i) => logPsum[i]));

  // Información mutua score <-> label (banda completa).
  const maxS = Math.max(...score);
  const joint = Array.from({ length: maxS + 1 }, () => [0, 0]);
  for (let i = 0; i < n; i++) joint[score[i]][Y[i]]++;
  let mi = 0;
  for (let s = 0; s <= maxS; s++) {
    const ns = joint[s][0] + joint[s][1];
    if (!ns) continue;
    for (let y = 0; y < 2; y++) {
      const nsy = joint[s][y];
      if (!nsy) continue;
      const p = nsy / n;
      const py = (y === 1 ? nPos : n - nPos) / n;
      mi += p * Math.log2(p / ((ns / n) * py));
    }
  }

  // Calibración del modelo combinado por deciles.
  const order = testIdx.map((_, i) => i).sort((a, b) => mC.m.predTe[a] - mC.m.predTe[b]);
  const calib = ["decile,mean_pred,observed,count"];
  for (let k = 0; k < 10; k++) {
    const lo = Math.floor((k * order.length) / 10);
    const hi = Math.floor(((k + 1) * order.length) / 10);
    let mp = 0, obs = 0;
    for (let t = lo; t < hi; t++) { mp += mC.m.predTe[order[t]]; obs += yte[order[t]]; }
    const c = hi - lo;
    calib.push(`${k + 1},${(mp / c).toFixed(6)},${(obs / c).toFixed(6)},${c}`);
  }
  fs.writeFileSync(path.join(DATA, "neighbor_calibration.csv"), calib.join("\n") + "\n");

  const results: [string, string][] = [
    ["n_band", String(n)],
    ["n_train", String(trainIdx.length)],
    ["n_test", String(testIdx.length)],
    ["base_rate", baseRate.toFixed(8)],
    ["majority_accuracy", (1 - baseRate).toFixed(8)],
    ["auc_sieve_walls", mA.auc.toFixed(8)],
    ["auc_sieve_pure_q", mP.auc.toFixed(8)],
    ["auc_factorization_walls", mB.auc.toFixed(8)],
    ["auc_combined", mC.auc.toFixed(8)],
    ["auc_score_only", aucScore.toFixed(8)],
    ["auc_weighted_score", aucWScore.toFixed(8)],
    ["auc_llr_hit", aucLlrHit.toFixed(8)],
    ["auc_llr_full", aucLlrFull.toFixed(8)],
    ["auc_Omega_sum_only", aucOm.toFixed(8)],
    ["auc_logP_sum_only", aucLogP.toFixed(8)],
    ["auc_shuffled_control_mean", ctrlMean.toFixed(8)],
    ["auc_shuffled_control_sd", ctrlSd.toFixed(8)],
    ["f1_threshold_combined", mC.thr.toFixed(4)],
    ["accuracy_combined_at_f1_thr", mC.acc.toFixed(8)],
    ["accuracy_combined_at_0.5", mC.acc50.toFixed(8)],
    ["precision_combined", mC.prec.toFixed(8)],
    ["recall_combined", mC.rec.toFixed(8)],
    ["f1_combined", mC.f1.toFixed(8)],
    ["log_loss_combined", mC.ll.toFixed(8)],
    ["brier_combined", mC.brier.toFixed(8)],
    ["mutual_info_bits_score_label", mi.toFixed(8)],
  ];
  fs.writeFileSync(
    path.join(DATA, "neighbor_ml_results.csv"),
    "metric,value\n" + results.map(([k, v]) => `${k},${v}`).join("\n") + "\n"
  );

  const coeffs = ["model,feature,coef_std"];
  mP.featNames.forEach((f, j) => coeffs.push(`sieve_pure,${f},${mP.m.w[j].toFixed(8)}`));
  mB.featNames.forEach((f, j) => coeffs.push(`factorization,${f},${mB.m.w[j].toFixed(8)}`));
  coeffs.push(`sieve_pure,bias,${mP.m.b.toFixed(8)}`);
  coeffs.push(`factorization,bias,${mB.m.b.toFixed(8)}`);
  fs.writeFileSync(path.join(DATA, "neighbor_ml_coeffs.csv"), coeffs.join("\n") + "\n");

  console.log("=== Fase 4: ML sobre adyacentes n-1, n+1 ===");
  console.log(`banda: ${n} candidatos (${nPos} primos, ${n - nPos} compuestos), base_rate=${baseRate.toFixed(6)}`);
  console.log(`AUC  A) criba en muros (13 primos) = ${mA.auc.toFixed(6)}`);
  console.log(`AUC  A') criba pura q5..q47       = ${mP.auc.toFixed(6)}`);
  console.log(`AUC  B) factorización/suavidad     = ${mB.auc.toFixed(6)}`);
  console.log(`AUC  C) combinado                  = ${mC.auc.toFixed(6)}`);
  console.log(`AUC     score de primos pequeños   = ${aucScore.toFixed(6)}`);
  console.log(`AUC     score ponderado 1/(q-2)    = ${aucWScore.toFixed(6)}`);
  console.log(`AUC     LLR solo aciertos          = ${aucLlrHit.toFixed(6)}`);
  console.log(`AUC     LLR completo (acierto/fallo)= ${aucLlrFull.toFixed(6)}`);
  console.log(`AUC     Omega_sum                  = ${aucOm.toFixed(6)}`);
  console.log(`AUC     logP_sum                   = ${aucLogP.toFixed(6)}`);
  console.log(`AUC  control etiquetas barajadas   = ${ctrlMean.toFixed(6)} ± ${ctrlSd.toFixed(6)}`);
  console.log(`combinado: thr=${mC.thr.toFixed(3)} acc=${mC.acc.toFixed(6)} (acc@0.5=${mC.acc50.toFixed(6)}) prec=${mC.prec.toFixed(6)} rec=${mC.rec.toFixed(6)} F1=${mC.f1.toFixed(6)}`);
  console.log(`log-loss=${mC.ll.toFixed(6)}  Brier=${mC.brier.toFixed(6)}  I(score;label)=${mi.toFixed(6)} bits`);
  console.log("coeficientes del modelo de criba pura (estandarizados):");
  mP.featNames
    .map((f, j) => [f, mP.m.w[j]] as [string, number])
    .sort((a, b) => Math.abs(b[1]) - Math.abs(a[1]))
    .forEach(([f, v]) => console.log(`  ${f.padEnd(10)} ${v >= 0 ? "+" : ""}${v.toFixed(4)}`));
}

main();
