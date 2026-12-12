/* Weighted least squares state estimation for the IEEE 14 bus case.
 * Browser port of src/se/{measurements,wls}.py - same equations, same data.
 * Loaded as a plain script in the page, and as a module under node for tests. */
(function (root) {
  "use strict";

  const D = (typeof SE_DATA !== "undefined") ? SE_DATA : require("./se-data.js");
  const N = D.buses.length;          // 14 buses
  const NSTATE = 2 * N - 1;          // 27 states: 13 angles + 14 magnitudes
  const SLACK = D.slack - 1;         // 0-based

  /* ---------- network ---------------------------------------------------- */

  function buildYbus() {
    const g = zeros(N, N), b = zeros(N, N);
    for (const br of D.branches) {
      const i = br.from - 1, j = br.to - 1;
      const den = br.r * br.r + br.x * br.x;
      const gs = br.r / den, bs = -br.x / den;   // series admittance
      const bc = br.b / 2;                       // half line charging
      const t = br.ratio, t2 = t * t;
      g[i][i] += gs / t2;  b[i][i] += (bs + bc) / t2;
      g[j][j] += gs;       b[j][j] += bs + bc;
      g[i][j] += -gs / t;  b[i][j] += -bs / t;
      g[j][i] += -gs / t;  b[j][i] += -bs / t;
    }
    for (const bus of D.buses) {
      const i = bus.bus - 1;
      g[i][i] += bus.gs / D.baseMVA;
      b[i][i] += bus.bs / D.baseMVA;
    }
    return { g, b };
  }

  const Y = buildYbus();

  function zeros(m, n) {
    return Array.from({ length: m }, () => new Float64Array(n));
  }

  /* ---------- state <-> physical quantities ------------------------------ */

  function unpack(x) {
    const vm = new Float64Array(N), va = new Float64Array(N);
    for (let i = 1; i < N; i++) va[i] = x[i - 1];
    va[SLACK] = 0;
    for (let i = 0; i < N; i++) vm[i] = x[N - 1 + i];
    return { vm, va };
  }

  function pack(vm, va) {
    const x = new Float64Array(NSTATE);
    for (let i = 1; i < N; i++) x[i - 1] = va[i];
    for (let i = 0; i < N; i++) x[N - 1 + i] = vm[i];
    return x;
  }

  function injections(vm, va) {
    const p = new Float64Array(N), q = new Float64Array(N);
    for (let i = 0; i < N; i++) {
      let pi = 0, qi = 0;
      for (let j = 0; j < N; j++) {
        const th = va[i] - va[j];
        const c = Math.cos(th), s = Math.sin(th);
        pi += vm[j] * (Y.g[i][j] * c + Y.b[i][j] * s);
        qi += vm[j] * (Y.g[i][j] * s - Y.b[i][j] * c);
      }
      p[i] = vm[i] * pi;
      q[i] = vm[i] * qi;
    }
    return { p, q };
  }

  function branchParams(index) {
    const br = D.branches[index - 1];
    const den = br.r * br.r + br.x * br.x;
    return { i: br.from - 1, j: br.to - 1, g: br.r / den, b: -br.x / den, bc: br.b / 2, t: br.ratio };
  }

  /* ---------- measurement model ------------------------------------------ */

  function predict(x, meas) {
    const { vm, va } = unpack(x);
    const inj = injections(vm, va);
    const out = new Float64Array(meas.length);
    for (let k = 0; k < meas.length; k++) {
      const m = meas[k];
      if (m.kind === "V") out[k] = vm[m.bus - 1];
      else if (m.kind === "P") out[k] = inj.p[m.bus - 1];
      else if (m.kind === "Q") out[k] = inj.q[m.bus - 1];
      else {
        const bp = branchParams(m.branch);
        const vi = vm[bp.i], vj = vm[bp.j];
        const th = va[bp.i] - va[bp.j], c = Math.cos(th), s = Math.sin(th);
        const { g, b, bc, t } = bp;
        if (m.kind === "Pf") out[k] = vi * vi * g / (t * t) - vi * vj / t * (g * c + b * s);
        else if (m.kind === "Qf") out[k] = -vi * vi * (b + bc) / (t * t) - vi * vj / t * (g * s - b * c);
        else if (m.kind === "Pt") out[k] = vj * vj * g - vi * vj / t * (g * c - b * s);
        else out[k] = -vj * vj * (b + bc) + vi * vj / t * (g * s + b * c);
      }
    }
    return out;
  }

  function jacobian(x, meas) {
    const { vm, va } = unpack(x);
    const inj = injections(vm, va);
    const h = zeros(meas.length, NSTATE);
    for (let k = 0; k < meas.length; k++) {
      const m = meas[k];
      const row = h[k];
      if (m.kind === "V") {
        row[N - 1 + m.bus - 1] = 1;
      } else if (m.kind === "P" || m.kind === "Q") {
        const i = m.bus - 1;
        for (let j = 0; j < N; j++) {
          if (j !== i) {
            const th = va[i] - va[j], c = Math.cos(th), s = Math.sin(th);
            const g = Y.g[i][j], b = Y.b[i][j];
            if (m.kind === "P") {
              if (j !== SLACK) row[j - 1] = vm[i] * vm[j] * (g * s - b * c);
              row[N - 1 + j] = vm[i] * (g * c + b * s);
            } else {
              if (j !== SLACK) row[j - 1] = -vm[i] * vm[j] * (g * c + b * s);
              row[N - 1 + j] = vm[i] * (g * s - b * c);
            }
          } else if (j !== SLACK) {
            if (m.kind === "P") row[j - 1] = -inj.q[i] - Y.b[i][i] * vm[i] * vm[i];
            else row[j - 1] = inj.p[i] - Y.g[i][i] * vm[i] * vm[i];
          }
        }
        if (m.kind === "P") row[N - 1 + i] = inj.p[i] / vm[i] + Y.g[i][i] * vm[i];
        else row[N - 1 + i] = inj.q[i] / vm[i] - Y.b[i][i] * vm[i];
      } else {
        const bp = branchParams(m.branch);
        const vi = vm[bp.i], vj = vm[bp.j];
        const th = va[bp.i] - va[bp.j], c = Math.cos(th), s = Math.sin(th);
        const { g, b, bc, t } = bp;
        let dpi, dvi, dvj;
        if (m.kind === "Pf") {
          dpi = vi * vj / t * (g * s - b * c);
          dvi = 2 * vi * g / (t * t) - vj / t * (g * c + b * s);
          dvj = -vi / t * (g * c + b * s);
        } else if (m.kind === "Qf") {
          dpi = -vi * vj / t * (g * c + b * s);
          dvi = -2 * vi * (b + bc) / (t * t) - vj / t * (g * s - b * c);
          dvj = -vi / t * (g * s - b * c);
        } else if (m.kind === "Pt") {
          dpi = vi * vj / t * (g * s + b * c);
          dvi = -vj / t * (g * c - b * s);
          dvj = 2 * vj * g - vi / t * (g * c - b * s);
        } else {
          dpi = vi * vj / t * (g * c - b * s);
          dvi = vj / t * (g * s + b * c);
          dvj = -2 * vj * (b + bc) + vi / t * (g * s + b * c);
        }
        if (bp.i !== SLACK) row[bp.i - 1] = dpi;
        if (bp.j !== SLACK) row[bp.j - 1] = -dpi;
        row[N - 1 + bp.i] = dvi;
        row[N - 1 + bp.j] = dvj;
      }
    }
    return h;
  }

  /* ---------- measurement sets ------------------------------------------ */

  function buildSet(key) {
    const spec = D.measurementSets[key];
    const meas = [];
    const push = (kind, extra, value, sigma) => meas.push(Object.assign({ kind, value, sigma }, extra));
    const addBus = (kind) => (b) => push(kind, { bus: b }, 0, D.sigma[kind]);
    spec.vBuses.forEach(addBus("V"));
    spec.injBuses.forEach(addBus("P"));
    spec.injBuses.forEach(addBus("Q"));
    for (const br of spec.flowBranches) {
      push("Pf", { branch: br }, 0, D.sigma.Pf);
      push("Qf", { branch: br }, 0, D.sigma.Qf);
    }
    return { key, name: spec.name, spec, items: meas };
  }

  /** Fill in the true values from the reference operating point. */
  function trueValues(set) {
    const vm = Float64Array.from(D.reference.vm);
    const va = Float64Array.from(D.reference.vaDeg.map((d) => d * Math.PI / 180));
    const x = pack(vm, va);
    const values = predict(x, set.items);
    return set.items.map((m, k) => Object.assign({}, m, { value: values[k] }));
  }

  /* ---------- random numbers (reproducible) ------------------------------ */

  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function gaussian(rnd) {
    let u = 0, v = 0;
    while (u === 0) u = rnd();
    while (v === 0) v = rnd();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }

  function noisyMeasurements(set, noiseScale, seed) {
    const rnd = mulberry32(seed);
    return trueValues(set).map((m) => Object.assign({}, m, {
      value: noiseScale === 0 ? m.value : m.value + gaussian(rnd) * m.sigma * noiseScale,
    }));
  }

  /* ---------- observability --------------------------------------------- */

  function columnScale(h) {
    const n = h[0].length, m = h.length, scale = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      let s = 0;
      for (let i = 0; i < m; i++) s += h[i][j] * h[i][j];
      scale[j] = Math.sqrt(s) || 1;
    }
    return scale;
  }

  /** Pivoted Gram-Schmidt: rank of H and the states that no measurement fixes. */
  function observability(h) {
    const m = h.length, n = h[0].length;
    const scale = columnScale(h);
    const cols = [];
    for (let j = 0; j < n; j++) {
      const c = new Float64Array(m);
      for (let i = 0; i < m; i++) c[i] = h[i][j] / scale[j];
      cols.push(c);
    }
    const basis = [], used = new Array(n).fill(false), dependent = [];
    for (let step = 0; step < n; step++) {
      let best = -1, bestNorm = -1, bestRes = null;
      for (let j = 0; j < n; j++) {
        if (used[j]) continue;
        const res = Float64Array.from(cols[j]);
        for (const q of basis) {
          let dot = 0;
          for (let i = 0; i < m; i++) dot += res[i] * q[i];
          for (let i = 0; i < m; i++) res[i] -= dot * q[i];
        }
        let nr = 0;
        for (let i = 0; i < m; i++) nr += res[i] * res[i];
        nr = Math.sqrt(nr);
        if (nr > bestNorm) { bestNorm = nr; best = j; bestRes = res; }
      }
      used[best] = true;
      if (bestNorm < 1e-8) { dependent.push(best); continue; }
      const q = Float64Array.from(bestRes);
      for (let i = 0; i < m; i++) q[i] /= bestNorm;
      basis.push(q);
    }
    const buses = new Set();
    for (const idx of dependent) {
      buses.add(idx < N - 1 ? idx + 2 : idx - (N - 1) + 1);
    }
    return {
      rank: basis.length,
      states: n,
      observable: basis.length === n,
      dependentStates: dependent.sort((a, b) => a - b),
      unobservableBuses: Array.from(buses).sort((a, b) => a - b),
    };
  }

  /* ---------- linear algebra -------------------------------------------- */

  function solve(A, rhs) {
    const n = A.length;
    const M = A.map((row, i) => Float64Array.from([...row, rhs[i]]));
    for (let col = 0; col < n; col++) {
      let piv = col;
      for (let r = col + 1; r < n; r++) if (Math.abs(M[r][col]) > Math.abs(M[piv][col])) piv = r;
      if (Math.abs(M[piv][col]) < 1e-14) return null;
      if (piv !== col) { const tmp = M[piv]; M[piv] = M[col]; M[col] = tmp; }
      const d = M[col][col];
      for (let c = col; c <= n; c++) M[col][c] /= d;
      for (let r = 0; r < n; r++) {
        if (r === col) continue;
        const f = M[r][col];
        if (f === 0) continue;
        for (let c = col; c <= n; c++) M[r][c] -= f * M[col][c];
      }
    }
    return M.map((row) => row[n]);
  }

  /* ---------- weighted least squares ------------------------------------ */

  function flatStart() {
    const x = new Float64Array(NSTATE);
    for (let i = 0; i < N; i++) x[N - 1 + i] = 1.0;
    return x;
  }

  function estimate(meas, opts) {
    const options = Object.assign({ tol: 1e-9, maxIter: 30 }, opts || {});
    const m = meas.length;
    const z = Float64Array.from(meas.map((d) => d.value));
    const w = Float64Array.from(meas.map((d) => 1 / (d.sigma * d.sigma)));

    const obs = observability(jacobian(flatStart(), meas));
    if (!obs.observable) return { observability: obs, observable: false };

    let x = flatStart();
    const history = [];
    let converged = false, iterations = 0;
    for (let it = 1; it <= options.maxIter; it++) {
      iterations = it;
      const hx = predict(x, meas);
      const r = new Float64Array(m);
      let J = 0;
      for (let k = 0; k < m; k++) { r[k] = z[k] - hx[k]; J += w[k] * r[k] * r[k]; }
      history.push(J);
      const h = jacobian(x, meas);
      const gain = zeros(NSTATE, NSTATE);
      const rhs = new Float64Array(NSTATE);
      for (let k = 0; k < m; k++) {
        const row = h[k], wk = w[k];
        for (let a = 0; a < NSTATE; a++) {
          const ha = row[a];
          if (ha === 0) continue;
          rhs[a] += wk * ha * r[k];
          for (let b = a; b < NSTATE; b++) gain[a][b] += wk * ha * row[b];
        }
      }
      for (let a = 0; a < NSTATE; a++) for (let b = 0; b < a; b++) gain[a][b] = gain[b][a];
      const dx = solve(gain, rhs);
      if (!dx) return { observability: obs, observable: true, converged: false, failed: true, iterations };
      let maxStep = 0;
      for (let a = 0; a < NSTATE; a++) {
        x[a] += dx[a];
        maxStep = Math.max(maxStep, Math.abs(dx[a]));
      }
      if (maxStep < options.tol) { converged = true; break; }
    }
    const hx = predict(x, meas);
    let J = 0;
    const residuals = new Float64Array(m);
    for (let k = 0; k < m; k++) {
      residuals[k] = (z[k] - hx[k]) / meas[k].sigma;
      J += residuals[k] * residuals[k];
    }
    history.push(J);
    const { vm, va } = unpack(x);
    return {
      observable: true,
      observability: obs,
      x, vm, va,
      converged,
      iterations,
      objective: J,
      history,
      residuals,
      maxNormalizedResidual: Math.max(...Array.from(residuals, Math.abs)),
    };
  }

  root.SEcore = {
    data: D, N, NSTATE, SLACK,
    buildYbus, unpack, pack, predict, jacobian, buildSet, trueValues,
    noisyMeasurements, observability, estimate, mulberry32, gaussian,
    referenceVm: Float64Array.from(D.reference.vm),
    referenceVa: Float64Array.from(D.reference.vaDeg.map((d) => d * Math.PI / 180)),
  };
  if (typeof module !== "undefined" && module.exports) module.exports = root.SEcore;
})(typeof globalThis !== "undefined" ? globalThis : this);
