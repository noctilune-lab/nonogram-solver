// Nonogram solver: exact line solver (DP) + propagation + full probing + DFS.
// Deterministic: effort is bounded by a work counter (line solves), never by the clock.
import { mkdirSync, readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const I = process.env.MAKEFUN_INPUT_DIR ?? '/input';
const O = process.env.MAKEFUN_OUTPUT_DIR ?? '/output';

const NOISE = 0.1;
const PT = 600; // probe only when this few cells are unknown
const BPW = 8;
const SWEEPS = 1;
class Abort extends Error {}

class Solver {
  W: number;
  H: number;
  clues: number[][]; // rows 0..H-1, then cols H..H+W-1
  g: Uint8Array; // 0 unknown, 1 filled, 2 empty
  trail: Int32Array;
  tl = 0;
  queue: Int32Array;
  qh = 0;
  qn = 0;
  inq: Uint8Array;
  work = 0;
  limit = 0;
  F: Uint8Array;
  B: Uint8Array;
  line: Uint8Array;
  rev: Uint8Array;
  canF: Uint8Array;
  canE: Uint8Array;
  diff: Int32Array;
  nUnknown: number;
  dirty: Uint8Array;
  FC: Float64Array;
  BC: Float64Array;
  noise = 0;
  fresh = true;
  seed = 1;
  rnd(): number {
    let t = (this.seed = (this.seed + 0x6d2b79f5) | 0);
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  }
  bestIdx = -1;
  bestVal = 1;

  constructor(W: number, H: number, clues: number[][]) {
    this.W = W;
    this.H = H;
    this.clues = clues;
    this.g = new Uint8Array(W * H);
    this.trail = new Int32Array(W * H + 8);
    const L = H + W;
    this.queue = new Int32Array(L);
    this.inq = new Uint8Array(L);
    const m = Math.max(W, H);
    const k = Math.floor(m / 2) + 2;
    this.F = new Uint8Array((k + 2) * (m + 2));
    this.B = new Uint8Array((k + 2) * (m + 2));
    this.line = new Uint8Array(m);
    this.rev = new Uint8Array(m);
    this.canF = new Uint8Array(m);
    this.canE = new Uint8Array(m);
    this.diff = new Int32Array(m + 2);
    this.nUnknown = W * H;
    this.dirty = new Uint8Array(L).fill(1);
    this.Mr = new Float64Array(W * H).fill(0.5);
    this.Mc = new Float64Array(W * H).fill(0.5);
    this.pr = new Float64Array(m);
    this.rpr = new Float64Array(m);
    this.dd = new Float64Array(m + 2);
    this.ext = new Float64Array(m);
    this.FC = new Float64Array((k + 2) * (m + 2));
    this.BC = new Float64Array((k + 2) * (m + 2));
  }

  Mr!: Float64Array; // row -> cell message (prob filled)
  Mc!: Float64Array; // col -> cell message
  pr!: Float64Array;
  rpr!: Float64Array;
  dd!: Float64Array;
  ext!: Float64Array;

  PP = new Float64Array(160);
  ZZ = new Int32Array(160);
  QP = new Float64Array(160);
  QZ = new Int32Array(160);
  wfit(p: Float64Array, c: number[], n: number, T: Float64Array, rv: boolean) {
    const k = c.length;
    const w = n + 1;
    const PP = rv ? this.QP : this.PP, ZZ = rv ? this.QZ : this.ZZ;
    PP[0] = 1; ZZ[0] = 0;
    for (let i = 0; i < n; i++) {
      const x = p[i]!;
      if (x === 0) { PP[i + 1] = PP[i]!; ZZ[i + 1] = ZZ[i]! + 1; } else { PP[i + 1] = PP[i]! * x; ZZ[i + 1] = ZZ[i]!; }
    }
    T[0] = 1;
    for (let i = 1; i <= n; i++) T[i] = T[i - 1]! * (1 - p[i - 1]!);
    let S = 0;
    for (let q = 0; q < k; q++) S += c[q]! + 1;
    let cum = 0;
    for (let j = 1; j <= k; j++) {
      const cj = rv ? c[k - j]! : c[j - 1]!;
      cum += cj + 1;
      const lo = cum - 1;
      const hi = n - (S - cum);
      const o = j * w;
      const po = (j - 1) * w;
      for (let i = 0; i < lo; i++) T[o + i] = 0;
      for (let i = lo; i <= hi; i++) {
        let v = T[o + i - 1]! * (1 - p[i - 1]!);
        const st = i - cj;
        const bw = ZZ[i]! - ZZ[st]! > 0 ? 0 : PP[i]! / PP[st]!;
        if (bw > 0) v += bw * (st > 0 ? T[po + st - 1]! * (1 - p[st - 1]!) : j === 1 ? 1 : 0);
        T[o + i] = v;
      }
    }
  }

  // belief propagation step for line l: reads the crossing lines' messages, writes l's messages
  bp(l: number) {
    const { W, H, g } = this;
    const isRow = l < H;
    const n = isRow ? W : H;
    const c = this.clues[l]!;
    const k = c.length;
    const pr = this.pr, rp = this.rev as unknown as Float64Array;
    const R = this.rpr;
    const inM = isRow ? this.Mc : this.Mr;
    const outM = isRow ? this.Mr : this.Mc;
    for (let i = 0; i < n; i++) {
      const idx = isRow ? l * W + i : i * W + (l - H);
      const gv = g[idx]!;
      pr[i] = gv === 1 ? 1 : gv === 2 ? 0 : inM[idx]!;
    }
    let anyUnk = false;
    for (let i = 0; i < n; i++) { R[i] = pr[n - 1 - i]!; if (pr[i]! > 0 && pr[i]! < 1) anyUnk = true; }
    if (!anyUnk) return;
    void rp;
    const w = n + 1;
    const F = this.FC, B = this.BC;
    this.wfit(pr, c, n, F, false);
    this.wfit(R, c, n, B, true);
    const tot = F[k * w + n]!;
    const dd = this.dd;
    for (let i = 0; i <= n; i++) dd[i] = 0;
    if (tot > 0) {
      let S = 0;
      for (let q = 0; q < k; q++) S += c[q]! + 1;
      let cum = 0;
      for (let j = 0; j < k; j++) {
        const cj = c[j]!;
        const pMin = cum;
        cum += cj + 1;
        const pMax = n - (S - cum) - cj - 1 + 1;
        for (let p = pMin; p <= pMax; p++) {
          const e = p + cj;
          const pre = p > 0 ? F[j * w + p - 1]! * (1 - pr[p - 1]!) : j === 0 ? 1 : 0;
          if (pre === 0) continue;
          const suf = e < n ? (1 - pr[e]!) * B[(k - j - 1) * w + (n - e - 1)]! : j === k - 1 ? 1 : 0;
          if (suf === 0) continue;
          const bw = this.ZZ[e]! - this.ZZ[p]! > 0 ? 0 : this.PP[e]! / this.PP[p]!;
          if (bw === 0) continue;
          const wt = pre * suf * bw;
          dd[p]! += wt;
          dd[e]! -= wt;
        }
      }
    }
    let run = 0;
    for (let i = 0; i < n; i++) {
      run += dd[i]!;
      const idx = isRow ? l * W + i : i * W + (l - H);
      if (g[idx] !== 0) { outM[idx] = g[idx] === 1 ? 1 : 0; continue; }
      let m = tot > 0 ? run / tot : 0.5;
      m = Math.min(0.999999, Math.max(0.000001, m));
      const pi = Math.min(0.999, Math.max(0.001, pr[i]!));
      // extrinsic: divide out the prior
      const o = (m / (1 - m)) / (pi / (1 - pi));
      let e = o / (1 + o);
      e = Math.min(0.999, Math.max(0.001, e));
      outM[idx] = 0.5 * outM[idx]! + 0.5 * e;
    }
    this.work += BPW;
  }

  pick(): void {
    const { W, H } = this;
    const sweeps = this.fresh ? 3 : SWEEPS;
    if (this.fresh) this.dirty.fill(1);
    this.fresh = false;
    for (let sw = 0; sw < sweeps; sw++) {
      for (let l = 0; l < H + W; l++) this.bp(l);
    }
    this.dirty.fill(0);
    let best = -1, bv = 1, bs = -1;
    for (let idx = 0; idx < W * H; idx++) {
      if (this.g[idx] !== 0) continue;
      const a = this.Mr[idx]!, b = this.Mc[idx]!;
      const pf = a * b, pe = (1 - a) * (1 - b);
      const p = pf / (pf + pe);
      const sc = Math.abs(p - 0.5) + (this.noise > 0 ? this.noise * this.rnd() : 0);
      if (sc > bs) { bs = sc; best = idx; bv = p >= 0.5 ? 1 : 2; }
    }
    this.bestIdx = best;
    this.bestVal = bv;
  }

  push(l: number) {
    if (this.inq[l]) return;
    this.inq[l] = 1;
    this.queue[(this.qh + this.qn) % this.queue.length] = l;
    this.qn++;
  }

  clearQueue() {
    while (this.qn > 0) {
      this.inq[this.queue[this.qh]!] = 0;
      this.qh = (this.qh + 1) % this.queue.length;
      this.qn--;
    }
  }

  // T[j*(n+1)+i] = first j blocks of the clue (reversed if rv) fit in cells [0,i) of s
  fit(s: Uint8Array, c: number[], n: number, T: Uint8Array, rv: boolean) {
    const k = c.length;
    const w = n + 1;
    T[0] = 1;
    for (let i = 1; i <= n; i++) T[i] = T[i - 1]! && s[i - 1] !== 1 ? 1 : 0;
    for (let j = 1; j <= k; j++) {
      const cj = rv ? c[k - j]! : c[j - 1]!;
      const o = j * w;
      const po = (j - 1) * w;
      T[o] = 0;
      for (let i = 1; i <= n; i++) {
        let v = T[o + i - 1]! && s[i - 1] !== 1 ? 1 : 0;
        if (!v) {
          const st = i - cj;
          if (st >= 0) {
            let ok = true;
            for (let q = st; q < i; q++) if (s[q] === 2) { ok = false; break; }
            if (ok) {
              if (st > 0) v = s[st - 1] !== 1 && T[po + st - 1]! ? 1 : 0;
              else v = j === 1 ? 1 : 0;
            }
          }
        }
        T[o + i] = v;
      }
    }
  }

  solveLine(l: number): boolean {
    this.work++;
    const { W, H, g } = this;
    const isRow = l < H;
    const n = isRow ? W : H;
    const c = this.clues[l]!;
    const k = c.length;
    const s = this.line;
    const r = this.rev;
    if (isRow) {
      const b = l * W;
      for (let i = 0; i < n; i++) s[i] = g[b + i]!;
    } else {
      const x = l - H;
      for (let i = 0; i < n; i++) s[i] = g[i * W + x]!;
    }
    for (let i = 0; i < n; i++) r[i] = s[n - 1 - i]!;
    const w = n + 1;
    const F = this.F;
    const B = this.B;
    this.fit(s, c, n, F, false);
    if (!F[k * w + n]) return false;
    this.fit(r, c, n, B, true);
    const cf = this.canF;
    const ce = this.canE;
    const d = this.diff;
    for (let i = 0; i <= n; i++) d[i] = 0;
    for (let i = 0; i < n; i++) {
      let v = 0;
      if (s[i] !== 1) {
        for (let j = 0; j <= k; j++) {
          if (F[j * w + i] && B[(k - j) * w + (n - i - 1)]) { v = 1; break; }
        }
      }
      ce[i] = v;
    }
    for (let j = 0; j < k; j++) {
      const cj = c[j]!;
      for (let p = 0; p + cj <= n; p++) {
        const e = p + cj;
        if (p > 0) {
          if (s[p - 1] === 1 || !F[j * w + p - 1]) continue;
        } else if (j > 0) continue;
        if (e < n) {
          if (s[e] === 1 || !B[(k - j - 1) * w + (n - e - 1)]) continue;
        } else if (j < k - 1) continue;
        let ok = true;
        for (let q = p; q < e; q++) if (s[q] === 2) { ok = false; break; }
        if (!ok) continue;
        d[p]!++;
        d[e]!--;
      }
    }
    let run = 0;
    for (let i = 0; i < n; i++) {
      run += d[i]!;
      cf[i] = run > 0 ? 1 : 0;
    }
    for (let i = 0; i < n; i++) {
      if (s[i] !== 0) continue;
      let nv = 0;
      if (cf[i] && !ce[i]) nv = 1;
      else if (!cf[i] && ce[i]) nv = 2;
      else if (!cf[i] && !ce[i]) return false;
      if (nv) {
        if (isRow) this.set(l * W + i, nv, i + H);
        else this.set(i * W + (l - H), nv, i);
      }
    }
    return true;
  }

  touch(idx: number) {
    const y = (idx / this.W) | 0;
    this.dirty[y] = 1;
    this.dirty[this.H + idx - y * this.W] = 1;
  }

  set(idx: number, v: number, otherLine: number) {
    this.touch(idx);
    this.g[idx] = v;
    this.trail[this.tl++] = idx;
    this.nUnknown--;
    this.push(otherLine);
  }

  undo(to: number) {
    while (this.tl > to) {
      this.touch(this.trail[this.tl - 1]!);
      this.g[this.trail[--this.tl]!] = 0;
      this.nUnknown++;
    }
  }

  propagate(): boolean {
    while (this.qn > 0) {
      const l = this.queue[this.qh]!;
      this.qh = (this.qh + 1) % this.queue.length;
      this.qn--;
      this.inq[l] = 0;
      if (!this.solveLine(l)) {
        this.clearQueue();
        return false;
      }
    }
    return true;
  }

  assign(idx: number, v: number): boolean {
    const y = (idx / this.W) | 0;
    this.touch(idx);
    this.g[idx] = v;
    this.trail[this.tl++] = idx;
    this.nUnknown--;
    this.push(y);
    this.push(this.H + idx - y * this.W);
    return this.propagate();
  }

  // Full probing at the current node. false = contradiction. Sets bestIdx for branching.
  probe(): boolean {
    const N = this.W * this.H;
    const g = this.g;
    let changed = true;
    while (changed) {
      changed = false;
      this.bestIdx = -1;
      let bestScore = -1;
      for (let idx = 0; idx < N; idx++) {
        if (g[idx] !== 0) continue;
        if (this.work > this.limit) throw new Abort();
        const t0 = this.tl;
        const ok1 = this.assign(idx, 1);
        const list1: number[] = ok1 ? Array.from(this.trail.subarray(t0, this.tl)) : [];
        const vals1 = list1.map((q) => g[q]!);
        this.undo(t0);
        const ok2 = this.assign(idx, 2);
        if (!ok1 && !ok2) { this.undo(t0); return false; }
        if (!ok1 || !ok2) {
          if (!ok2) {
            this.undo(t0);
            if (!this.assign(idx, 1)) return false;
          } // else branch 2 survived and stays assigned
          changed = true;
          if (this.nUnknown === 0) return true;
          continue;
        }
        const n2 = this.tl - t0;
        const forced: number[] = [];
        for (let q = 0; q < list1.length; q++) {
          if (g[list1[q]!] === vals1[q]) forced.push(list1[q]!, vals1[q]!);
        }
        this.undo(t0);
        if (forced.length) {
          for (let q = 0; q < forced.length; q += 2) {
            const f = forced[q]!;
            if (g[f] === 0) {
              const y = (f / this.W) | 0;
              this.touch(f);
              g[f] = forced[q + 1]!;
              this.trail[this.tl++] = f;
              this.nUnknown--;
              this.push(y);
              this.push(this.H + f - y * this.W);
            }
          }
          if (!this.propagate()) return false;
          changed = true;
        } else {
          const n1 = list1.length;
          const sc = n1 * n2 + n1 + n2;
          if (sc > bestScore) {
            bestScore = sc;
            this.bestIdx = idx;
            this.bestVal = n1 >= n2 ? 1 : 2;
          }
        }
        if (this.nUnknown === 0) return true;
      }
    }
    return true;
  }

  dfs(): boolean {
    if (this.work > this.limit) throw new Abort();
    const t0 = this.tl;
    if (!this.propagate() || (this.nUnknown <= PT && !this.probe())) {
      this.undo(t0);
      return false;
    }
    if (this.nUnknown === 0) return true;
    this.pick();
    let idx = this.bestIdx;
    const v = this.bestVal;
    const t1 = this.tl;
    for (const val of [v, 3 - v]) {
      if (this.assign(idx, val) && this.dfs()) return true;
      this.undo(t1);
    }
    this.undo(t0);
    return false;
  }

  run(limit: number, round: number): boolean {
    this.limit = limit;
    this.seed = 12345 + round * 7919;
    this.noise = round === 0 ? 0 : NOISE;
    this.fresh = true;
    this.Mr.fill(0.5);
    this.Mc.fill(0.5);
    this.work = 0;
    this.g.fill(0);
    this.tl = 0;
    this.nUnknown = this.W * this.H;
    this.clearQueue();
    for (let l = 0; l < this.H + this.W; l++) this.push(l);
    try {
      return this.dfs();
    } catch (e) {
      if (e instanceof Abort) { this.clearQueue(); return false; }
      throw e;
    }
  }
}

function parse(text: string) {
  const lines = text.split('\n');
  const [W, H] = lines[0]!.split(' ').map(Number) as [number, number];
  const clues: number[][] = [];
  for (let i = 1; i <= H + W; i++) {
    clues.push(lines[i]!.trim().split(/\s+/).map(Number).filter((x) => x > 0));
  }
  return { W, H, clues };
}

const ids = readdirSync(I).sort();
const puz = ids.map((id) => parse(readFileSync(join(I, id, 'puzzle.txt'), 'utf8')));
const solvers = puz.map((p) => new Solver(p.W, p.H, p.clues));
const done: boolean[] = ids.map(() => false);
const order = ids.map((_, i) => i).sort((a, b) => puz[a]!.W * puz[a]!.H - puz[b]!.W * puz[b]!.H || a - b);
// Work (line solves / BP line updates) is the only budget: restarts with growing limits, small puzzles first.
let total = 0;
const CAP = 10000000;
const BASEW = 150000;
function luby(i: number): number {
  for (let k = 1; ; k++) {
    if (i === (1 << k) - 1) return 1 << (k - 1);
    if (i < (1 << k) - 1) return luby(i - (1 << (k - 1)) + 1);
  }
}
for (let round = 0; round < 400 && total < CAP; round++) {
  const budget = BASEW * luby(round + 1);
  for (const i of order) {
    if (done[i] || total >= CAP) continue;
    done[i] = solvers[i]!.run(Math.min(budget, CAP - total), round);
    total += solvers[i]!.work;
  }
  if (done.every((d) => d)) break;
}
ids.forEach((id, i) => {
  const { W, H } = puz[i]!;
  const g = solvers[i]!.g;
  const rows: string[] = [];
  for (let y = 0; y < H; y++) {
    let r = '';
    for (let x = 0; x < W; x++) r += g[y * W + x] === 1 ? '#' : '.';
    rows.push(r);
  }
  mkdirSync(join(O, id), { recursive: true });
  writeFileSync(join(O, id, 'solution.txt'), rows.join('\n') + '\n');
});
