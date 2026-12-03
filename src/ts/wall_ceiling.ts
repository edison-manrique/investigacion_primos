/*
 * wall_ceiling.ts — Fase 5: validación y techo de información de los muros.
 *
 * Lee las tres bandas independientes generadas por src/c/wall_ceiling.c
 * (A ≈ N/5, B ≈ N/2, C ≈ 4N/5), reconstruye los indicadores de criba
 * I_q(n) = 1[q | n-1 o q | n+1] y responde:
 *
 *   1. ¿Cómo crece el AUC del LLR de los muros al aumentar Qmax?
 *   2. ¿Se mantiene la señal al entrenar en una banda y probar en otra?
 *   3. ¿Cuánta información aporta cada primo q?
 *   4. ¿Qué tan lejos está el muro de una criba directa sobre n?
 *
 * Salidas:
 *   data/wall_ceiling_band_auc.csv    AUC por banda y Qmax
 *   data/wall_ceiling_cv.csv          validación cruzada within-band
 *   data/wall_ceiling_transfer.csv    entrenar en una banda, probar en otra
 *   data/wall_ceiling_calibration.csv calibración del logístico (Qmax=199)
 *   data/wall_ceiling_mi.csv          información mutua LLR <-> primalidad
 *   data/wall_ceiling_single_q.csv    AUC y tasas de acierto por primo q
 *   data/wall_ceiling_sindy.csv       curva AUC(Qmax) para SINDy
 *
 * Ejecutar desde la raíz:
 *   npx tsx src/ts/wall_ceiling.ts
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
    if (fs.existsSync(path.join(c, "wall_ceiling_band_a.csv"))) return c;
  }
  throw new Error("No se encontraron las bandas de la Fase 5. Ejecuta antes src/c/wall_ceiling.c");
}

const DATA = resolveDataDir();

function readCsv(file: string): { header: string[]; rows: string[][] } {
  const text = fs.readFileSync(path.join(DATA, file), "utf8").replace(/^\uFEFF/, "");
  const lines = text.split(/\r?\n/).filter((l) => l.trim().length > 0);
  return {
    header: lines[0].split(","),
    rows: lines.slice(1).map((l) => l.split(",")),
  };
}

function primesUpTo(n: number): number[] {
  const sieve = new Uint8Array(n + 1).fill(1);
  sieve[0] = sieve[1] = 0;
  for (let i = 2; i * i <= n; i++) {
    if (!sieve[i]) continue;
    for (let j = i * i; j <= n; j += i) sieve[j] = 0;
  }
  const out: number[] = [];
  for (let i = 5; i <= n; i++) if (sieve[i]) out.push(i);
  return out;
}

function auc(y: ArrayLike<number>, s: ArrayLike<number>, idx?: number[]): number {
  const order = idx ? idx.slice() : Array.from({ length: y.length }, (_, i) => i);
  order.sort((a, b) => s[a] - s[b]);
  let rank = 1, sumRanksPos = 0, nPos = 0;
  for (let i = 0; i < order.length; ) {
    let j = i + 1;
    while (j < order.length && s[order[j]] === s[order[i]]) j++;
    const avgRank = rank + (j - i - 1) / 2;
    for (let k = i; k < j; k++) if (y[order[k]] === 1) { sumRanksPos += avgRank; nPos++; }
    rank += j - i;
    i = j;
  }
  const nNeg = order.length - nPos;
  if (!nPos || !nNeg) return 0.5;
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

function mutualInformation(y: Uint8Array, score: Float64Array, bins = 20): number {
  const n = y.length;
  const sorted = Array.from(score).sort((a, b) => a - b);
  const edges: number[] = [];
  for (let b = 0; b <= bins; b++) {
    const p = Math.min(n - 1, Math.floor((b * n) / bins));
    edges.push(sorted[p]);
  }
  edges[0] = Math.min(edges[0], sorted[0]);
  edges[bins] = Math.max(edges[bins], sorted[n - 1]) + 1e-12;

  const joint = Array.from({ length: bins }, () => [0, 0]);
  for (let i = 0; i < n; i++) {
    let b = 0;
    while (b + 1 < bins && score[i] >= edges[b + 1]) b++;
    joint[b][y[i]]++;
  }
  let nPos = 0;
  for (let i = 0; i < n; i++) nPos += y[i];
  let mi = 0;
  for (let b = 0; b < bins; b++) {
    const nb = joint[b][0] + joint[b][1];
    if (!nb) continue;
    for (let c = 0; c < 2; c++) {
      const nbc = joint[b][c];
      if (!nbc) continue;
      const p = nbc / n;
      mi += p * Math.log2(p / ((nb / n) * ((c === 1 ? nPos : n - nPos) / n)));
    }
  }
  return mi;
}

const QCUT = [5, 13, 23, 47, 73, 97, 151, 199, 317, 499, 733, 997, 1499, 1999, 2903];
const QALL = primesUpTo(3000);
const BANDS = ["A", "B", "C"];

type Dataset = {
  n: Uint32Array;
  y: Uint8Array;
  spf: Uint32Array;
  band: Uint8Array;          // 0=A, 1=B, 2=C
  hit: Uint8Array[];         // hit[j][row] para QALL[j]
  llr: Float64Array[];       // llr[k][row] para QCUT[k]
  bandIdx: number[][];
};

function loadDataset(): Dataset {
  const ns: number[] = [], ys: number[] = [], spfs: number[] = [], bands: number[] = [];
  const names = ["wall_ceiling_band_a.csv", "wall_ceiling_band_b.csv", "wall_ceiling_band_c.csv"];
  for (let b = 0; b < names.length; b++) {
    const { header, rows } = readCsv(names[b]);
    const col: Record<string, number> = {};
    header.forEach((h, i) => (col[h] = i));
    for (const r of rows) {
      ns.push(Number(r[col["n"]]));
      ys.push(Number(r[col["label"]]));
      spfs.push(Number(r[col["spf"]]));
      bands.push(b);
    }
  }
  const total = ns.length;
  const n = Uint32Array.from(ns);
  const y = Uint8Array.from(ys);
  const spf = Uint32Array.from(spfs);
  const band = Uint8Array.from(bands);
  const bandIdx: number[][] = [[], [], []];
  for (let i = 0; i < total; i++) bandIdx[band[i]].push(i);

  const hit: Uint8Array[] = QALL.map(() => new Uint8Array(total));
  for (let i = 0; i < total; i++) {
    const x = n[i];
    for (let j = 0; j < QALL.length; j++) {
      const q = QALL[j];
      if ((x - 1) % q === 0 || (x + 1) % q === 0) hit[j][i] = 1;
    }
  }

  const cutIdx = QCUT.map((q) => QALL.indexOf(q));
  const wh = QALL.map((q) => Math.log(q / (q - 1)));
  const wm = QALL.map((q) => Math.log((q * (q - 3)) / ((q - 1) * (q - 2))));
  const llr: Float64Array[] = QCUT.map(() => new Float64Array(total));
  for (let i = 0; i < total; i++) {
    let s = 0, k = 0;
    for (let j = 0; j < QALL.length; j++) {
      s += hit[j][i] ? wh[j] : wm[j];
      if (k < QCUT.length && j === cutIdx[k]) { llr[k][i] = s; k++; }
    }
  }
  return { n, y, spf, band, hit, llr, bandIdx };
}

function subsetIdx(ds: Dataset, bandId: number): number[] {
  return ds.bandIdx[bandId];
}

/* Logístico por SGD disperso, sin materializar la matriz X. */
function trainTestLogistic(
  ds: Dataset, qmax: number, trainIdx: number[], testIdx: number[],
  seed: number, steps = 4000, batch = 256, l2 = 1e-3
) {
  const d = QALL.filter((q) => q <= qmax).length;
  const w = new Float64Array(d);
  let b = 0;
  const rnd = mulberry32(seed);
  for (let it = 0; it < steps; it++) {
    const lr = 0.08 / (1 + it / 1800);
    const gw = new Float64Array(d);
    let gb = 0;
    for (let k = 0; k < batch; k++) {
      const r = trainIdx[Math.floor(rnd() * trainIdx.length)];
      let z = b;
      for (let j = 0; j < d; j++) if (ds.hit[j][r]) z += w[j];
      const e = sigmoid(z) - ds.y[r];
      for (let j = 0; j < d; j++) if (ds.hit[j][r]) gw[j] += e;
      gb += e;
    }
    for (let j = 0; j < d; j++) w[j] -= lr * (gw[j] / batch + l2 * w[j]);
    b -= lr * (gb / batch);
  }
  const pred = new Float64Array(testIdx.length);
  for (let t = 0; t < testIdx.length; t++) {
    const r = testIdx[t];
    let z = b;
    for (let j = 0; j < d; j++) if (ds.hit[j][r]) z += w[j];
    pred[t] = sigmoid(z);
  }
  const yte = new Uint8Array(testIdx.length);
  for (let t = 0; t < testIdx.length; t++) yte[t] = ds.y[testIdx[t]];
  return { auc: auc(yte, pred), pred, yte, testIdx };
}

function main() {
  const ds = loadDataset();
  const total = ds.n.length;
  let nPos = 0;
  for (let i = 0; i < total; i++) nPos += ds.y[i];
  console.log(`=== Fase 5: techo de información de los muros ===`);
  console.log(`bandas: ${total} candidatos (${nPos} primos, ${total - nPos} compuestos)`);
  console.log(`QALL: ${QALL.length} primos hasta ${QALL[QALL.length - 1]}`);

  /* 1. AUC del LLR por banda y por Qmax. */
  const bandAuc: string[] = ["qmax,band,n,primes,auc_llr,auc_direct,frac_comp_small_factor"];
  for (let k = 0; k < QCUT.length; k++) {
    for (let b = 0; b < BANDS.length; b++) {
      const idx = subsetIdx(ds, b);
      const yb = new Uint8Array(idx.length);
      const sb = new Float64Array(idx.length);
      let nposB = 0;
      for (let t = 0; t < idx.length; t++) {
        yb[t] = ds.y[idx[t]];
        sb[t] = ds.llr[k][idx[t]];
        nposB += yb[t];
      }
      const a = auc(yb, sb);
      let compSmall = 0, ncompB = 0;
      for (let t = 0; t < idx.length; t++) {
        if (yb[t] === 1) continue;
        ncompB++;
        if (ds.spf[idx[t]] <= QCUT[k]) compSmall++;
      }
      const fracSmall = compSmall / ncompB;
      const aucDirect = 0.5 + 0.5 * fracSmall;
      bandAuc.push(`${QCUT[k]},${BANDS[b]},${idx.length},${nposB},${a.toFixed(8)},${aucDirect.toFixed(8)},${fracSmall.toFixed(8)}`);
    }
  }
  fs.writeFileSync(path.join(DATA, "wall_ceiling_band_auc.csv"), bandAuc.join("\n") + "\n");

  /* 2. Información mutua del LLR en la población agrupada. */
  const miRows: string[] = ["qmax,mi_bits,auc_pooled"];
  for (let k = 0; k < QCUT.length; k++) {
    const mi = mutualInformation(ds.y, ds.llr[k]);
    const a = auc(ds.y, ds.llr[k]);
    miRows.push(`${QCUT[k]},${mi.toFixed(8)},${a.toFixed(8)}`);
  }
  fs.writeFileSync(path.join(DATA, "wall_ceiling_mi.csv"), miRows.join("\n") + "\n");

  /* 3. AUC de cada primo q por separado (población agrupada). */
  const single: string[] = ["q,auc,p_hit_prime,p_hit_composite,delta_hit,weight_hit"];
  for (let j = 0; j < QALL.length; j++) {
    let hp = 0, hc = 0;
    for (let i = 0; i < total; i++) {
      if (!ds.hit[j][i]) continue;
      if (ds.y[i]) hp++; else hc++;
    }
    const ph = hp / nPos, pc = hc / (total - nPos);
    const a = auc(ds.y, ds.hit[j]);
    single.push(`${QALL[j]},${a.toFixed(8)},${ph.toFixed(10)},${pc.toFixed(10)},${(ph - pc).toFixed(10)},${Math.log(QALL[j] / (QALL[j] - 1)).toFixed(10)}`);
  }
  fs.writeFileSync(path.join(DATA, "wall_ceiling_single_q.csv"), single.join("\n") + "\n");

  /* 4. Transferencia entre bandas: entrenar en una, probar en otra. */
  const transfer: string[] = ["qmax,train,test,n_train,n_test,auc_logistic"];
  const qTransfer = [13, 47, 97, 199];
  const pairs: [number, number][] = [[0, 1], [1, 2], [0, 2], [2, 1]];
  for (const qmax of qTransfer) {
    for (const [tr, te] of pairs) {
      const m = trainTestLogistic(ds, qmax, subsetIdx(ds, tr), subsetIdx(ds, te), 9000 + qmax + tr * 10 + te);
      transfer.push(`${qmax},${BANDS[tr]},${BANDS[te]},${subsetIdx(ds, tr).length},${subsetIdx(ds, te).length},${m.auc.toFixed(8)}`);
      console.log(`transfer Qmax=${qmax} ${BANDS[tr]}->${BANDS[te]} AUC=${m.auc.toFixed(6)}`);
    }
  }
  fs.writeFileSync(path.join(DATA, "wall_ceiling_transfer.csv"), transfer.join("\n") + "\n");

  /* 5. Validación cruzada within-band (4 bloques contiguos de la banda B). */
  const cv: string[] = ["qmax,fold,auc_logistic"];
  const bIdx = subsetIdx(ds, 1);
  const foldSize = Math.floor(bIdx.length / 4);
  for (const qmax of [47, 97, 199]) {
    for (let f = 0; f < 4; f++) {
      const lo = f * foldSize;
      const hi = f === 3 ? bIdx.length : (f + 1) * foldSize;
      const te = bIdx.slice(lo, hi);
      const tr = bIdx.slice(0, lo).concat(bIdx.slice(hi));
      const m = trainTestLogistic(ds, qmax, tr, te, 7000 + qmax + f, 3000);
      cv.push(`${qmax},${f + 1},${m.auc.toFixed(8)}`);
    }
  }
  fs.writeFileSync(path.join(DATA, "wall_ceiling_cv.csv"), cv.join("\n") + "\n");

  /* 6. Calibración: Qmax=199, entrenar A, probar B. */
  const cal = trainTestLogistic(ds, 199, subsetIdx(ds, 0), subsetIdx(ds, 1), 123456, 5000);
  const order = Array.from({ length: cal.pred.length }, (_, i) => i).sort((a, b) => cal.pred[a] - cal.pred[b]);
  const calRows: string[] = ["decile,mean_pred,observed,count"];
  for (let d = 0; d < 10; d++) {
    const lo = Math.floor((d * order.length) / 10);
    const hi = Math.floor(((d + 1) * order.length) / 10);
    let mp = 0, obs = 0;
    for (let t = lo; t < hi; t++) { mp += cal.pred[order[t]]; obs += cal.yte[order[t]]; }
    const c = hi - lo;
    calRows.push(`${d + 1},${(mp / c).toFixed(6)},${(obs / c).toFixed(6)},${c}`);
  }
  fs.writeFileSync(path.join(DATA, "wall_ceiling_calibration.csv"), calRows.join("\n") + "\n");

  /* 7. Curva AUC(Qmax) para SINDy. */
  const glob = readCsv("wall_ceiling_global.csv");
  const gc: Record<string, number> = {};
  glob.header.forEach((h, i) => (gc[h] = i));
  const sindy: string[] = ["q,auc"];
  for (const r of glob.rows) sindy.push(`${r[gc["qmax"]]},${r[gc["auc_llr"]]}`);
  fs.writeFileSync(path.join(DATA, "wall_ceiling_sindy.csv"), sindy.join("\n") + "\n");

  /* Resumen. */
  console.log("AUC global (C) vs AUC agrupada (TS) en los cortes:");
  for (let k = 0; k < QCUT.length; k++) {
    const a = auc(ds.y, ds.llr[k]);
    console.log(`  Qmax=${String(QCUT[k]).padStart(4)}  AUC_TS=${a.toFixed(6)}`);
  }
  const top = single.slice(1, 11).map((l) => l.split(","));
  console.log("top primos por AUC individual:");
  for (const [q, a] of top) console.log(`  q=${q.padStart(4)}  AUC=${Number(a).toFixed(6)}`);
  console.log(`calibración Qmax=199 A->B: AUC=${cal.auc.toFixed(6)}`);
}

main();
