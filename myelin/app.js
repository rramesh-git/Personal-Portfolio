/* Myelin Transcriptome Clock - static front end over myelin_data.json */
"use strict";

const $ = (sel) => document.querySelector(sel);
const SVGNS = "http://www.w3.org/2000/svg";
const PALETTE = ["#ef4444", "#22d3ee", "#a3e635", "#fbbf24", "#a78bfa", "#34d399", "#f472b6", "#60a5fa", "#fb923c", "#e879f9"];

function svgEl(tag, attrs) {
  const e = document.createElementNS(SVGNS, tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  return e;
}

const D = { data: null };
const state = {
  gene: -1,           // -1 = panel mean, else index into meta.genes
  structs: new Set(), // active structure indexes
  netWin: 0,          // 0 = all ages, else window index+1
  netTh: 0.40,
  heatWin: 5,         // index into windows; default = last (adult)
  heatScope: "panel",
};

const DEFAULT_AC = ["M1C", "V1C", "CBC"]; // default regions: motor, visual, cerebellar cortex
let panelVals = []; // per-sample mean of the 15 panel genes

/* ---------- data access ---------- */
function geneValue(i, g) {
  return g === -1 ? panelVals[i] : D.data.samples[i][2 + g];
}
function structColor(sIdx) { return PALETTE[sIdx % PALETTE.length]; }
function ageLabel(mo) {
  if (mo < 9.3) return `${Math.round(mo / 0.7) || 1} pcw`;
  const post = mo - 9.3;
  return post < 24 ? `${post < 1 ? 0 : Math.round(post)} mo` : `${(post / 12).toFixed(post < 120 ? 0 : 0)} yr`;
}

/* ---------- tooltip ---------- */
const tip = $("#tooltip");
function showTip(evt, html) {
  tip.innerHTML = html;
  tip.style.display = "block";
  const pad = 14;
  let x = evt.clientX + pad, y = evt.clientY + pad;
  const r = tip.getBoundingClientRect();
  if (x + r.width > innerWidth - 8) x = evt.clientX - r.width - pad;
  if (y + r.height > innerHeight - 8) y = evt.clientY - r.height - pad;
  tip.style.left = x + "px";
  tip.style.top = y + "px";
}
function hideTip() { tip.style.display = "none"; }

/* ---------- controls ---------- */
function buildGeneSelect() {
  const sel = $("#geneSel");
  sel.innerHTML = "";
  const opt = (v, t) => { const o = document.createElement("option"); o.value = v; o.textContent = t; return o; };
  sel.appendChild(opt(-1, "Myelin panel (15-gene mean)"));
  const gp = document.createElement("optgroup"); gp.label = "Myelin panel genes";
  const gr = document.createElement("optgroup"); gr.label = "Most myelin-like (ranked)";
  D.data.meta.genes.forEach((g, i) => (g.panel ? gp : gr).appendChild(opt(i, g.sym)));
  sel.appendChild(gp); sel.appendChild(gr);
  sel.value = String(state.gene);
  sel.onchange = () => { state.gene = parseInt(sel.value, 10); renderTraj(); };
}
function buildStructChips() {
  const box = $("#structChips");
  box.innerHTML = "";
  D.data.meta.structures.forEach((st, i) => {
    const c = document.createElement("span");
    c.className = "chip" + (state.structs.has(i) ? " on" : "");
    c.textContent = st.acr;
    c.style.setProperty("--cc", structColor(i));
    c.title = st.name;
    c.onclick = () => {
      if (state.structs.has(i)) state.structs.delete(i); else state.structs.add(i);
      c.classList.toggle("on");
      updateAllBtn();
      renderTraj();
    };
    box.appendChild(c);
  });
}
function updateAllBtn() {
  const all = state.structs.size === D.data.meta.structures.length;
  $("#allBtn").textContent = all ? "default regions" : "all regions";
}
function buildAcrLegend() {
  const grid = $("#acrGrid");
  grid.innerHTML = "";
  D.data.meta.structures.forEach((st, i) => {
    const row = document.createElement("div");
    row.className = "acr-row";
    const dot = document.createElement("span");
    dot.className = "acr-dot";
    dot.style.background = structColor(i);
    const code = document.createElement("b");
    code.textContent = st.acr;
    const name = document.createElement("span");
    name.textContent = st.name;
    row.append(dot, code, name);
    grid.appendChild(row);
  });
}
function buildWindowSelects() {
  const wins = ["all ages (8 pcw\u201340 yr)"].concat(
    D.data.meta.windows.map((w) => `${w.label} (${w.lo < 9.3 ? "pre" : `${((w.lo - 9.3) / 12).toFixed(0)}\u2013${((w.hi - 9.3) / 12).toFixed(0)} yr`})`)
  );
  for (const [selId, key, cb] of [["#netWin", "netWin", () => renderNet()], ["#heatWin", "heatWin", () => renderHeat()]]) {
    const sel = $(selId);
    sel.innerHTML = "";
    wins.forEach((w, i) => { const o = document.createElement("option"); o.value = i; o.textContent = w; sel.appendChild(o); });
    sel.value = String(state[key]);
    sel.onchange = () => { state[key] = parseInt(sel.value, 10); cb(); };
  }
}

/* ---------- trajectory view ---------- */
const trajSvg = $("#trajSvg");
function renderTraj() {
  const M = D.data.meta;
  trajSvg.innerHTML = "";
  const W = 900, H = 440, L = 62, R = 26, T = 18, B = 46;
  const xMin = Math.log10(M.age_min_mo), xMax = Math.log10(M.age_max_mo);
  const x = (age) => L + ((Math.log10(age) - xMin) / (xMax - xMin)) * (W - L - R);

  const samples = D.data.samples.map((s, i) => ({ age: s[0], st: s[1], v: geneValue(i, state.gene) }));
  const active = samples.filter((s) => state.structs.has(s.st));
  let vLo = Infinity, vHi = -Infinity;
  for (const s of active) { if (s.v < vLo) vLo = s.v; if (s.v > vHi) vHi = s.v; }
  if (!isFinite(vLo)) { vLo = 0; vHi = 10; }
  const pad = (vHi - vLo) * 0.08 || 0.5;
  vLo -= pad; vHi += pad;
  const y = (v) => H - B - ((v - vLo) / (vHi - vLo)) * (H - T - B);

  // gridlines + y ticks
  const yStep = vHi - vLo > 6 ? 2 : 1;
  for (let v = Math.ceil(vLo); v <= vHi; v += yStep) {
    trajSvg.appendChild(svgEl("line", { x1: L, x2: W - R, y1: y(v), y2: y(v), class: "gridline" }));
    const t = svgEl("text", { x: L - 8, y: y(v) + 4, "text-anchor": "end", class: "axis" });
    t.textContent = v; trajSvg.appendChild(t);
  }
  // x ticks
  const ticks = [[1.85, "8 pcw"], [9.3, "birth"], [24, "2 yr"], [60, "5 yr"], [120, "10 yr"], [216, "18 yr"], [480, "40 yr"]];
  for (const [age, lab] of ticks) {
    if (age < M.age_min_mo || age > M.age_max_mo) continue;
    trajSvg.appendChild(svgEl("line", { x1: x(age), x2: x(age), y1: T, y2: H - B, class: "gridline" }));
    const t = svgEl("text", { x: x(age), y: H - B + 18, "text-anchor": "middle", class: "axis" });
    t.textContent = lab; trajSvg.appendChild(t);
  }
  // birth marker
  trajSvg.appendChild(svgEl("line", { x1: x(9.3), x2: x(9.3), y1: T, y2: H - B, stroke: "var(--muted)", "stroke-dasharray": "4 5", "stroke-opacity": 0.7 }));
  // axes labels
  const yl = svgEl("text", { x: 14, y: (T + H - B) / 2, class: "axis-label", transform: `rotate(-90 14 ${(T + H - B) / 2})`, "text-anchor": "middle" });
  yl.textContent = "log2 expression (RPKM+1)"; trajSvg.appendChild(yl);
  const xl = svgEl("text", { x: (L + W - R) / 2, y: H - 6, class: "axis-label", "text-anchor": "middle" });
  xl.textContent = "age (post-conception, log scale)"; trajSvg.appendChild(xl);
  trajSvg.appendChild(svgEl("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, class: "axis" }));

  const gName = state.gene === -1 ? "myelin panel mean" : M.genes[state.gene].sym;

  // bin means per structure
  const NB = M.bins || 18;
  const edges = [];
  for (let b = 0; b <= NB; b++) edges.push(Math.pow(10, xMin + (b / NB) * (xMax - xMin)));
  for (const sIdx of state.structs) {
    const color = structColor(sIdx);
    const pts = samples.filter((s) => s.st === sIdx);
    const binVals = new Array(NB).fill(null), binN = new Array(NB).fill(0);
    for (const s of pts) {
      let b = NB - 1;
      while (b > 0 && s.age < edges[b]) b--;
      binVals[b] = (binVals[b] || 0) + s.v; binN[b]++;
    }
    const path = [];
    for (let b = 0; b < NB; b++) {
      if (binN[b]) path.push(`${x(Math.sqrt(edges[b] * edges[b + 1])).toFixed(1)},${y(binVals[b] / binN[b]).toFixed(1)}`);
    }
    if (path.length > 1) trajSvg.appendChild(svgEl("polyline", { points: path.join(" "), fill: "none", stroke: color, "stroke-width": 2, "stroke-opacity": 0.9 }));
  }
  // dots on top
  const stName = (i) => `${M.structures[i].acr} (${M.structures[i].name})`;
  for (const s of active) {
    const c = svgEl("circle", { cx: x(s.age), cy: y(s.v), r: 3, fill: structColor(s.st), "fill-opacity": 0.55 });
    c.addEventListener("mouseenter", (e) => showTip(e, `<b>${gName}</b><br>${stName(s.st)}<br>age ${ageLabel(s.age)} &middot; log2 expr ${s.v.toFixed(2)}`));
    c.addEventListener("mouseleave", hideTip);
    trajSvg.appendChild(c);
  }
}

/* ---------- network view ---------- */
const netSvg = $("#netSvg");
function renderNet() {
  const M = D.data.meta;
  netSvg.innerHTML = "";
  const W = 900, H = 470, cx = W / 2, cy = H / 2 + 8, R = 155;
  const panelN = M.panel_size;
  const pos = [];
  for (let i = 0; i < panelN; i++) {
    const a = -Math.PI / 2 + (i / panelN) * 2 * Math.PI;
    pos.push([cx + R * Math.cos(a), cy + R * Math.sin(a)]);
  }
  const edges = D.data.network[state.netWin] || [];
  let drawn = 0;
  for (const [i, j, r] of edges) {
    if (Math.abs(r) < state.netTh) continue;
    drawn++;
    const [x1, y1] = pos[i], [x2, y2] = pos[j];
    const mx = (x1 + x2) / 2, my = (y1 + y2) / 2;
    const qx = mx + (cx - mx) * 0.22, qy = my + (cy - my) * 0.22;
    netSvg.appendChild(svgEl("path", {
      d: `M${x1} ${y1} Q${qx} ${qy} ${x2} ${y2}`,
      fill: "none",
      stroke: r > 0 ? "#ef4444" : "#14b8a6",
      "stroke-width": (0.8 + 3.6 * Math.abs(r)).toFixed(1),
      "stroke-opacity": 0.8,
    }));
  }
  for (let i = 0; i < panelN; i++) {
    const [x1, y1] = pos[i];
    const g = M.genes[i];
    const node = svgEl("g", { style: "cursor:pointer" });
    node.appendChild(svgEl("circle", { cx: x1, cy: y1, r: 8, fill: "var(--panel)", stroke: "var(--accent)", "stroke-width": 2 }));
    const right = x1 >= cx - 4;
    const t = svgEl("text", { x: x1 + (right ? 16 : -16), y: y1 + 4, "text-anchor": right ? "start" : "end", fill: "var(--text)", "font-size": 12, "font-weight": 600 });
    t.textContent = g.sym;
    node.appendChild(t);
    node.addEventListener("click", () => {
      state.gene = i;
      $("#geneSel").value = String(i);
      switchTab("traj");
      renderTraj();
    });
    node.addEventListener("mouseenter", (e) => showTip(e, `<b>${g.sym}</b> \u2014 ${g.name}`));
    node.addEventListener("mouseleave", hideTip);
    netSvg.appendChild(node);
  }
  $("#netCount").textContent = `${drawn} edges`;
}

/* ---------- heatmap view ---------- */
const heatSvg = $("#heatSvg");
function renderHeat() {
  const M = D.data.meta;
  heatSvg.innerHTML = "";
  const rows = state.heatScope === "panel"
    ? M.genes.map((g, i) => i).filter((i) => M.genes[i].panel)
    : M.genes.map((g, i) => i).filter((i) => M.genes[i].panel).concat(D.ranking.slice(0, 20).map((r) => r[0]));
  const win = state.heatWin === 0 ? null : M.windows[state.heatWin - 1];
  const inWin = (age) => win ? (age >= win.lo && age < win.hi) : true;

  // column order: adult panel mean, descending
  const adultWin = M.windows[M.windows.length - 1];
  const colScore = M.structures.map((st, s) => {
    let sum = 0, n = 0;
    D.data.samples.forEach((row, i) => {
      if (row[1] === s && row[0] >= adultWin.lo && row[0] < adultWin.hi) { sum += panelVals[i]; n++; }
    });
    return [s, n ? sum / n : -99];
  });
  colScore.sort((a, b) => b[1] - a[1]);
  const cols = colScore.map((x) => x[0]);

  const grid = rows.map((g) => cols.map((s) => {
    let sum = 0, n = 0;
    D.data.samples.forEach((row, i) => { if (row[1] === s && inWin(row[0])) { sum += geneValue(i, g); n++; } });
    return n ? sum / n : null;
  }));

  let lo = Infinity, hi = -Infinity;
  grid.forEach((r) => r.forEach((v) => { if (v != null) { if (v < lo) lo = v; if (v > hi) hi = v; } }));
  if (!isFinite(lo)) { lo = 0; hi = 1; }
  const dark = matchMedia("(prefers-color-scheme: dark)").matches;
  const from = dark ? [30, 30, 35] : [235, 235, 238];
  const to = dark ? [239, 68, 68] : [220, 38, 38];
  const color = (v) => {
    const f = (v - lo) / (hi - lo || 1);
    const c = from.map((a, i) => Math.round(a + (to[i] - a) * f));
    return `rgb(${c[0]},${c[1]},${c[2]})`;
  };

  const W = 940, colW = 28, rowH = 20, left = 78, top = 84;
  rows.forEach((g, ri) => {
    const t = svgEl("text", { x: left - 8, y: top + ri * rowH + 13, "text-anchor": "end", fill: "var(--text)", "font-size": 11, "font-weight": M.genes[g].panel ? 600 : 400 });
    t.textContent = M.genes[g].sym; heatSvg.appendChild(t);
    cols.forEach((s, ci) => {
      const v = grid[ri][ci];
      const rect = svgEl("rect", {
        x: left + ci * colW, y: top + ri * rowH, width: colW - 1, height: rowH - 1,
        fill: v == null ? "var(--bg)" : color(v),
      });
      if (v != null) {
        rect.addEventListener("mouseenter", (e) => showTip(e, `<b>${M.genes[g].sym}</b><br>${M.structures[s].acr} \u2014 ${M.structures[s].name}<br>mean log2 expr ${v.toFixed(2)}${win ? ` (${win.label})` : ""}`));
        rect.addEventListener("mouseleave", hideTip);
      }
      heatSvg.appendChild(rect);
    });
  });
  cols.forEach((s, ci) => {
    const t = svgEl("text", {
      x: left + ci * colW + colW / 2 - 4, y: top - 6,
      transform: `rotate(-70 ${left + ci * colW + colW / 2 - 4} ${top - 6})`,
      "text-anchor": "start", fill: "var(--muted)", "font-size": 10,
    });
    t.textContent = M.structures[s].acr; heatSvg.appendChild(t);
  });
}

/* ---------- ranking view ---------- */
function renderRank() {
  const M = D.data.meta;
  const tb = $("#rankTable tbody");
  tb.innerHTML = "";
  D.ranking.forEach(([gi, r], k) => {
    const g = M.genes[gi];
    const tr = document.createElement("tr");
    tr.className = "clickable";
    tr.innerHTML = `<td>${k + 1}</td><td><b>${g.sym}</b></td><td>${g.panel ? g.name : ""}</td>
      <td><span class="rbar"><i style="width:${(((r + 1) / 2) * 100).toFixed(0)}%"></i></span> ${r.toFixed(3)}</td>`;
    tr.onclick = () => { state.gene = gi; $("#geneSel").value = String(gi); switchTab("traj"); renderTraj(); };
    tb.appendChild(tr);
  });
}

/* ---------- tabs + boot ---------- */
function switchTab(name) {
  document.querySelectorAll("nav#tabs button").forEach((b) => b.classList.toggle("active", b.dataset.tab === name));
  document.querySelectorAll(".tab").forEach((s) => (s.hidden = s.id !== `tab-${name}`));
}
document.querySelectorAll("nav#tabs button").forEach((b) => b.addEventListener("click", () => switchTab(b.dataset.tab)));

(async function boot() {
  try {
    const r = await fetch("myelin_data.json");
    if (!r.ok) throw new Error(`HTTP ${r.status}`);
    D.data = await r.json();
    D.ranking = D.data.ranking;
  } catch (e) {
    $("#status").textContent = "failed to load data: " + e.message;
    return;
  }
  const M = D.data.meta;
  panelVals = D.data.samples.map((s) => {
    let sum = 0;
    for (let g = 0; g < M.panel_size; g++) sum += s[2 + g];
    return sum / M.panel_size;
  });
  // default structures: motor, visual, cerebellum
  M.structures.forEach((st, i) => { if (DEFAULT_AC.includes(st.acr)) state.structs.add(i); });
  buildGeneSelect();
  buildStructChips();
  buildAcrLegend();
  updateAllBtn();
  $("#allBtn").onclick = () => {
    const all = state.structs.size === M.structures.length;
    state.structs.clear();
    M.structures.forEach((st, i) => { if (!all || DEFAULT_AC.includes(st.acr)) state.structs.add(i); });
    buildStructChips();
    updateAllBtn();
    renderTraj();
  };
  buildWindowSelects();
  $("#panelBtn").onclick = () => { state.gene = -1; $("#geneSel").value = "-1"; renderTraj(); };
  $("#netTh").oninput = (e) => { state.netTh = parseFloat(e.target.value); renderNet(); };
  $("#heatScope").onchange = (e) => { state.heatScope = e.target.value; renderHeat(); };
  const kb = Math.round(JSON.stringify(D.data).length / 1024);
  $("#status").textContent =
    `${M.n_samples} samples \u00b7 ${M.n_donors} donors \u00b7 ${M.n_structures} structures \u00b7 ages 8 pcw\u201340 yr \u00b7 ${M.panel_size}-gene panel \u00b7 payload ${kb} KB \u00b7 data: BrainSpan`;
  renderTraj();
  renderNet();
  renderHeat();
  renderRank();
})();
