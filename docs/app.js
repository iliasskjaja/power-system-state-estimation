/* UI for the state-estimation demo. All numbers come from se-core.js. */
(function () {
  "use strict";
  const C = window.SEcore, D = C.data;
  const NS = "http://www.w3.org/2000/svg";
  const COL = { ink: "#14202b", ref: "#8a94a0", est: "#0f6fb5", warn: "#b42318" };

  const X0 = -1.0, X1 = 10.6, Y1 = 8.7, SCALE = 56;
  const px = (x) => (x - X0) * SCALE + 8;
  const py = (y) => (Y1 - y) * SCALE + 6;
  const busXY = {};
  D.buses.forEach((b) => { busXY[b.bus] = { x: px(b.x), y: py(b.y) }; });

  function el(name, attrs) {
    const node = document.createElementNS(NS, name);
    for (const k in attrs) node.setAttribute(k, attrs[k]);
    return node;
  }

  function drawNetwork(set) {
    const svg = document.getElementById("network");
    svg.innerHTML = "";
    const measured = {
      V: new Set(set.spec.vBuses),
      inj: new Set(set.spec.injBuses),
      flow: new Set(set.spec.flowBranches),
    };
    for (const br of D.branches) {
      const a = busXY[br.from], b = busXY[br.to];
      if (br.ratio !== 1) {
        const dx = b.x - a.x, dy = b.y - a.y, L = Math.hypot(dx, dy);
        const ux = dx / L, uy = dy / L, r = 7.5;
        const cx = a.x + dx * 0.45, cy = a.y + dy * 0.45;
        svg.appendChild(el("line", { x1: a.x, y1: a.y, x2: cx - r * ux, y2: cy - r * uy, stroke: COL.ink, "stroke-width": 1.4 }));
        svg.appendChild(el("line", { x1: cx + r * ux, y1: cy + r * uy, x2: b.x, y2: b.y, stroke: COL.ink, "stroke-width": 1.4 }));
        svg.appendChild(el("circle", { cx: cx - r * ux, cy: cy - r * uy, r: r, fill: "none", stroke: COL.ink, "stroke-width": 1.3 }));
        svg.appendChild(el("circle", { cx: cx + r * ux, cy: cy + r * uy, r: r, fill: "none", stroke: COL.ink, "stroke-width": 1.3 }));
      } else {
        svg.appendChild(el("line", { x1: a.x, y1: a.y, x2: b.x, y2: b.y, stroke: COL.ink, "stroke-width": 1.4 }));
      }
      if (measured.flow.has(br.index)) {
        svg.appendChild(el("rect", { x: (a.x + b.x) / 2 - 4, y: (a.y + b.y) / 2 - 4, width: 8, height: 8, fill: COL.warn }));
      }
    }
    for (const b of D.buses) {
      const p = busXY[b.bus];
      const g = el("g", {});
      g.appendChild(el("circle", { cx: p.x, cy: p.y, r: 13, fill: "#fff", stroke: COL.ink, "stroke-width": 1.6 }));
      const label = el("text", { x: p.x, y: p.y + 4, "text-anchor": "middle", "font-size": 11.5, "font-weight": 600, fill: COL.ink });
      label.textContent = b.bus;
      g.appendChild(label);
      if (D.gens.includes(b.bus)) {
        g.appendChild(el("line", { x1: p.x - 8, y1: p.y - 19, x2: p.x + 8, y2: p.y - 19, stroke: COL.ink, "stroke-width": 1.8 }));
        g.appendChild(el("line", { x1: p.x, y1: p.y - 13, x2: p.x, y2: p.y - 19, stroke: COL.ink, "stroke-width": 1.4 }));
      }
      if (measured.V.has(b.bus)) {
        g.appendChild(el("polygon", { points: `${p.x + 15},${p.y + 13} ${p.x + 25},${p.y + 13} ${p.x + 20},${p.y + 22}`, fill: COL.est }));
      }
      if (measured.inj.has(b.bus)) {
        g.appendChild(el("polygon", { points: `${p.x - 26},${p.y - 18} ${p.x - 15},${p.y - 12} ${p.x - 26},${p.y - 6}`, fill: COL.warn }));
      }
      g.dataset.bus = b.bus;
      svg.appendChild(g);
    }
  }

  function chart(svgId, buses, ref, est, fmt) {
    const svg = document.getElementById(svgId);
    svg.innerHTML = "";
    const W = 520, H = 180, L = 46, R = 12, T = 12, B = 26;
    const values = ref.concat(est);
    let lo = Math.min(...values), hi = Math.max(...values);
    const pad = (hi - lo) * 0.18 || 0.01;
    lo -= pad; hi += pad;
    const x = (b) => L + (b - 1) * (W - L - R) / 13;
    const y = (v) => T + (hi - v) * (H - T - B) / (hi - lo);
    for (let i = 0; i <= 4; i++) {
      const v = lo + (hi - lo) * i / 4, yy = y(v);
      svg.appendChild(el("line", { x1: L, y1: yy, x2: W - R, y2: yy, stroke: "#e7ebef" }));
      const t = el("text", { x: L - 6, y: yy + 3.5, "text-anchor": "end", "font-size": 9.5, fill: "#5b6b7a" });
      t.textContent = fmt(v);
      svg.appendChild(t);
    }
    for (const b of buses) {
      const t = el("text", { x: x(b), y: H - 8, "text-anchor": "middle", "font-size": 9.5, fill: "#5b6b7a" });
      t.textContent = b;
      svg.appendChild(t);
    }
    const path = (arr, color, width, dash) => {
      let d = "";
      arr.forEach((v, i) => { d += (i ? " L" : "M") + x(buses[i]).toFixed(1) + " " + y(v).toFixed(1); });
      svg.appendChild(el("path", { d, fill: "none", stroke: color, "stroke-width": width, "stroke-dasharray": dash || "none", "stroke-linejoin": "round" }));
    };
    path(ref, COL.ref, 2.2);
    path(est, COL.est, 1.8, "5 4");
    buses.forEach((b, i) => {
      svg.appendChild(el("circle", { cx: x(b), cy: y(ref[i]), r: 2.6, fill: COL.ref }));
      svg.appendChild(el("circle", { cx: x(b), cy: y(est[i]), r: 2.4, fill: "#fff", stroke: COL.est, "stroke-width": 1.4 }));
    });
  }

  function convergence(svgId, history) {
    const svg = document.getElementById(svgId);
    svg.innerHTML = "";
    const W = 520, H = 150, L = 46, R = 12, T = 12, B = 24;
    const vals = history.map((v) => Math.max(v, 1e-12));
    const hi = Math.log10(Math.max(...vals)), lo = Math.min(-12, Math.log10(Math.min(...vals)));
    const x = (i) => L + i * (W - L - R) / Math.max(1, history.length - 1);
    const y = (v) => T + (hi - Math.log10(Math.max(v, 1e-12))) * (H - T - B) / (hi - lo);
    for (let e = Math.ceil(lo); e <= hi; e++) {
      const yy = y(Math.pow(10, e));
      svg.appendChild(el("line", { x1: L, y1: yy, x2: W - R, y2: yy, stroke: "#e7ebef" }));
      const t = el("text", { x: L - 6, y: yy + 3.5, "text-anchor": "end", "font-size": 9.5, fill: "#5b6b7a" });
      t.textContent = "1e" + e;
      svg.appendChild(t);
    }
    let d = "";
    vals.forEach((v, i) => { d += (i ? " L" : "M") + x(i).toFixed(1) + " " + y(v).toFixed(1); });
    svg.appendChild(el("path", { d, fill: "none", stroke: COL.est, "stroke-width": 1.8 }));
    vals.forEach((v, i) => svg.appendChild(el("circle", { cx: x(i), cy: y(v), r: 2.6, fill: COL.est })));
  }

  const buses = D.buses.map((b) => b.bus);
  const refVm = Array.from(C.referenceVm);
  const refVaDeg = D.reference.vaDeg;

  function run() {
    const key = document.getElementById("set").value;
    const noise = Number(document.getElementById("noise").value) / 100;
    const seed = Number(document.getElementById("seed").value) || 1;
    const set = C.buildSet(key);
    drawNetwork(set);

    const meas = C.noisyMeasurements(set, noise, seed);
    const res = C.estimate(meas, {});
    const status = document.getElementById("status");
    const metrics = document.getElementById("metrics");
    const tbody = document.querySelector("#busTable tbody");
    tbody.innerHTML = "";

    if (!res.observable) {
      const o = res.observability;
      status.className = "status bad";
      status.textContent = `Non observable : rang(Jacobien) = ${o.rank} sur ${o.states} états. ` +
        `Aucune mesure ne fixe les états des bus ${o.unobservableBuses.join(", ")}. Estimation refusée.`;
      metrics.innerHTML =
        `<div class="metric"><b>${o.rank}/${o.states}</b><span>rang du Jacobien</span></div>` +
        `<div class="metric"><b>${meas.length}</b><span>mesures</span></div>` +
        `<div class="metric"><b>${o.unobservableBuses.length}</b><span>bus non observables</span></div>` +
        `<div class="metric"><b>&mdash;</b><span>erreur</span></div>`;
      ["chartV", "chartA", "chartJ"].forEach((id) => { document.getElementById(id).innerHTML = ""; });
      document.querySelector(".charts").style.display = "none";
      document.getElementById("convNote").textContent = "";
      for (const b of buses) {
        const tr = document.createElement("tr");
        tr.className = res.observability.unobservableBuses.includes(b) ? "blind" : "";
        tr.innerHTML = `<td>${b}</td><td>${refVm[b - 1].toFixed(4)}</td><td>&mdash;</td><td>&mdash;</td>` +
          `<td>${refVaDeg[b - 1].toFixed(2)}</td><td>&mdash;</td><td>&mdash;</td>`;
        tbody.appendChild(tr);
      }
      return;
    }

    const estVm = Array.from(res.vm);
    const estVaDeg = Array.from(res.va, (a) => a * 180 / Math.PI);
    let maxDv = 0, maxDth = 0;
    for (let i = 0; i < 14; i++) {
      maxDv = Math.max(maxDv, Math.abs(estVm[i] - refVm[i]));
      maxDth = Math.max(maxDth, Math.abs(estVaDeg[i] - refVaDeg[i]));
    }
    const o = res.observability;
    document.querySelector(".charts").style.display = "";
    status.className = "status ok";
    status.textContent = `Observable : rang(Jacobien) = ${o.rank}/${o.states}, ` +
      `${meas.length} mesures pour ${o.states} états (redondance ${meas.length - o.states}). ` +
      `WLS convergé en ${res.iterations} itérations.`;
    metrics.innerHTML =
      `<div class="metric"><b>${(maxDv * 1e3).toFixed(2)}</b><span>erreur max |&Delta;V| [m pu]</span></div>` +
      `<div class="metric"><b>${maxDth.toFixed(3)}</b><span>erreur max |&Delta;&theta;| [&deg;]</span></div>` +
      `<div class="metric"><b>${res.objective.toFixed(1)}</b><span>J (résidus normalisés)</span></div>` +
      `<div class="metric"><b>${res.iterations}</b><span>itérations</span></div>`;

    chart("chartV", buses, refVm, estVm, (v) => v.toFixed(3));
    chart("chartA", buses, refVaDeg, estVaDeg, (v) => v.toFixed(1));
    convergence("chartJ", res.history);
    document.getElementById("convNote").textContent =
      `J décroît de ${res.history[0].toFixed(1)} à ${res.objective.toFixed(2)}. ` +
      `Degrés de liberté : ${meas.length - o.states}. Résidu normalisé max : ${res.maxNormalizedResidual.toFixed(2)} sigma.`;

    for (const b of buses) {
      const tr = document.createElement("tr");
      const dv = (estVm[b - 1] - refVm[b - 1]) * 1e3;
      const dth = estVaDeg[b - 1] - refVaDeg[b - 1];
      tr.innerHTML = `<td>${b}</td><td>${refVm[b - 1].toFixed(4)}</td><td>${estVm[b - 1].toFixed(4)}</td>` +
        `<td>${dv >= 0 ? "+" : ""}${dv.toFixed(2)}</td><td>${refVaDeg[b - 1].toFixed(2)}</td>` +
        `<td>${estVaDeg[b - 1].toFixed(2)}</td><td>${dth >= 0 ? "+" : ""}${dth.toFixed(3)}</td>`;
      tbody.appendChild(tr);
    }
  }

  const noiseInput = document.getElementById("noise");
  noiseInput.addEventListener("input", () => { document.getElementById("noiseOut").textContent = noiseInput.value + " %"; });
  document.getElementById("run").addEventListener("click", run);
  document.getElementById("set").addEventListener("change", run);
  document.getElementById("seed").addEventListener("change", run);
  noiseInput.addEventListener("change", run);
  run();
})();
