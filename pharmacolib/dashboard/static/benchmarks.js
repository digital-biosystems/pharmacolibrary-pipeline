// Periodic e-INFRA benchmark page: latest scores, trends, runs, and the start form.
"use strict";

const PALETTE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#7A5C99", "#4D4D4D",
                 "#B8860B", "#1B9E77"];
const $ = (id) => document.getElementById(id);
let DATA = null;

const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c]));
const fx = (x, nd = 3) => (typeof x === "number" ? x.toFixed(nd) : "—");
const kfmt = (n) => (typeof n !== "number" ? "—" : n >= 1e6 ? (n / 1e6).toFixed(2) + "M" : n >= 1e3 ? Math.round(n / 1e3) + "k" : String(n));
const hms = (s) => {                 // one unit everywhere: hours:minutes
  if (typeof s !== "number" || s <= 0) return "—";
  const m = Math.round(s / 60);
  return `${Math.floor(m / 60)}:${String(m % 60).padStart(2, "0")} h`;
};
const runLabel = (id) => (id || "").replace(/^(\d{4})(\d\d)(\d\d)T(\d\d)(\d\d)$/, "$1-$2-$3 $4:$5");

function colours() {
  const map = {};
  (DATA.models || []).forEach((m, i) => { map[m.model] = PALETTE[i % PALETTE.length]; });
  Object.keys(DATA.series["staged:pk"].f1 || {}).forEach((m) => {
    if (!map[m]) map[m] = PALETTE[Object.keys(map).length % PALETTE.length];
  });
  return map;
}

function renderForm() {
  const boxes = $("model-boxes");
  if (!boxes.dataset.filled) {
    boxes.innerHTML = (DATA.models || []).map((m) =>
      `<label><input type="checkbox" name="model" value="${esc(m.model)}" checked> ${esc(m.model)}` +
      (m.vision ? "" : ` <span class="muted small">(vision: ${esc(m.vision_model)})</span>`) + "</label>").join("");
    $("slots").innerHTML = Array.from({length: DATA.max_slots}, (_, i) =>
      `<option value="${i + 1}"${i === 0 ? " selected" : ""}>${i + 1}</option>`).join("");
    boxes.dataset.filled = "1";
  }
  const run = DATA.running;
  $("run-status").hidden = !run;
  $("run-button").disabled = !!run;
  if (run) $("run-status").textContent = `Running (pid ${run.pid}, logs/${run.log})\n` + (run.lines || []).join("\n");
}

function renderLatest() {
  const v = $("variant").value, d = $("domain").value;
  const rows = (DATA.latest || []).filter((r) => r.variant === v && r.domain === d)
    .sort((a, b) => (b.scored ? b.f1 : -1) - (a.scored ? a.f1 : -1));
  if (!rows.length) {
    $("latest-body").innerHTML = `<tr><td colspan="16" class="empty">No run recorded yet — start one above.</td></tr>`;
    return;
  }
  $("latest-body").innerHTML = rows.map((r) => {
    if (!r.scored) {
      return `<tr><th scope="row">${esc(r.model)}</th><td>${esc(runLabel(r.run_id))}</td>` +
             `<td colspan="8" class="muted">not scored (exit ${esc(r.exit)})</td>` +
             `<td colspan="2"></td><td><span class="badge failed">failed</span></td><td colspan="3"></td></tr>`;
    }
    const nv = (DATA.latest || []).find((x) => x.model === r.model && x.variant === "naive" && x.domain === d);
    const dp = typeof r.prev_f1 === "number" ? r.f1 - r.prev_f1 : null;
    const dcls = dp === null || Math.abs(dp) <= DATA.noise_f1 ? "" : dp > 0 ? "delta-up" : "delta-down";
    const verdictCls = r.verdict.replace(/\s+/g, "-");
    return `<tr><th scope="row">${esc(r.model)}</th><td>${esc(runLabel(r.run_id))}</td>` +
      `<td class="n">${r.TP}</td><td class="n">${r.FP}</td><td class="n">${r.FN}</td><td class="n">${r.TN}</td>` +
      `<td class="n">${fx(r.accuracy)}</td><td class="n">${fx(r.precision)}</td>` +
      `<td class="n"><b>${fx(r.f1)}</b></td><td class="n">${nv && nv.scored ? fx(nv.f1) : "—"}</td>` +
      `<td class="n">${trendCell(((DATA.series[`${v}:${d}`] || {}).f1 || {})[r.model] || [])}</td>` +
      `<td class="n ${dcls}">${dp === null ? "—" : (dp >= 0 ? "+" : "") + dp.toFixed(3)}</td>` +
      `<td><span class="badge ${esc(verdictCls)}">${esc(r.verdict)}</span></td>` +
      `<td class="n">${hms(r.elapsed_s)}</td><td class="n">${kfmt(r.tok_in)}</td><td class="n">${kfmt(r.tok_out)}</td></tr>`;
  }).join("");
}

// F1 over the runs as a tiny line plus ▲ / ▼ / ▬ against the previous run (±noise = the same)
function trendCell(points) {
  const vals = points.map((p) => p[1]).filter((x) => typeof x === "number");
  if (vals.length < 2) return `<span class="muted" title="only one run recorded so far">first run</span>`;
  const d = vals[vals.length - 1] - vals[vals.length - 2];
  const same = Math.abs(d) <= DATA.noise_f1;
  const mark = same ? "▬" : d > 0 ? "▲" : "▼", cls = same ? "muted" : d > 0 ? "delta-up" : "delta-down";
  const tail = vals.slice(-8), lo = Math.min(...tail), hi = Math.max(...tail);
  const mid = (lo + hi) / 2, span = Math.max(hi - lo, 0.1), W = 84, H = 18;
  const pts = tail.map((v, i) => `${(2 + (W - 4) * i / Math.max(tail.length - 1, 1)).toFixed(1)},${(2 + (H - 4) * (0.5 - (v - mid) / span)).toFixed(1)}`);
  const last = pts[pts.length - 1].split(",");
  return `<span class="${cls}" title="${same ? "same" : d > 0 ? "up" : "down"}: ${d >= 0 ? "+" : ""}${d.toFixed(3)} F1 against the previous run">` +
    `<svg width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img"><polyline fill="none" stroke="currentColor" stroke-width="1.5" points="${pts.join(" ")}"/>` +
    `<circle cx="${last[0]}" cy="${last[1]}" r="2" fill="currentColor"/></svg> ${mark}</span>`;
}

function svg(w, h, body) {
  return `<svg viewBox="0 0 ${w} ${h}" role="img" xmlns="http://www.w3.org/2000/svg">${body}</svg>`;
}

function renderTrend(col) {
  const v = $("variant").value, d = $("domain").value, metric = $("metric").value;
  $("trend-caption").textContent = $("metric").selectedOptions[0].textContent +
    ` · ${v} scholar · ${$("domain").selectedOptions[0].textContent}`;
  const ser = (DATA.series[`${v}:${d}`] || {})[metric] || {};
  const runIds = [...new Set(Object.values(ser).flat().map((p) => p[0]))].sort();
  if (!runIds.length) { $("trend-chart").innerHTML = `<div class="empty-chart">No runs yet.</div>`; return; }
  const W = 640, H = 280, L = 48, R = 12, T = 12, B = 46;
  const vals = Object.values(ser).flat().map((p) => p[1]).filter((x) => typeof x === "number");
  const unit = ["f1", "precision", "recall", "accuracy"].includes(metric);
  const ymax = unit ? 1 : Math.max(1, ...vals) * 1.08, ymin = 0;
  const x = (i) => runIds.length === 1 ? L + (W - L - R) / 2 : L + i * (W - L - R) / (runIds.length - 1);
  const y = (val) => T + (H - T - B) * (1 - (val - ymin) / (ymax - ymin));
  let body = "";
  for (let k = 0; k <= 4; k++) {
    const val = ymin + (ymax - ymin) * k / 4;
    body += `<line class="grid" x1="${L}" x2="${W - R}" y1="${y(val)}" y2="${y(val)}"/>` +
            `<text x="${L - 6}" y="${y(val) + 3}" text-anchor="end">${unit ? val.toFixed(2) : kfmt(Math.round(val))}</text>`;
  }
  // a run whose truth differs from the run before it gets a dashed marker
  const truthOf = Object.fromEntries((DATA.runs || []).map((r) => [r.run_id, (r.truth_hash || []).join(",")]));
  runIds.forEach((id, i) => {
    body += `<text x="${x(i)}" y="${H - B + 16}" text-anchor="middle">${esc(runLabel(id).slice(0, 10))}</text>`;
    if (i && truthOf[id] !== truthOf[runIds[i - 1]]) {
      body += `<line class="truth" x1="${x(i)}" x2="${x(i)}" y1="${T}" y2="${H - B}"><title>curated truth changed</title></line>`;
    }
  });
  for (const [model, pts] of Object.entries(ser)) {
    const xy = pts.filter((p) => typeof p[1] === "number").map((p) => [x(runIds.indexOf(p[0])), y(p[1]), p]);
    if (!xy.length) continue;
    if (xy.length > 1) body += `<polyline fill="none" stroke="${col[model]}" stroke-width="2" points="${xy.map((q) => q[0] + "," + q[1]).join(" ")}"/>`;
    body += xy.map((q) => `<circle cx="${q[0]}" cy="${q[1]}" r="3.5" fill="${col[model]}"><title>${esc(model)} · ${esc(runLabel(q[2][0]))} · ${unit ? fx(q[2][1]) : kfmt(q[2][1])}</title></circle>`).join("");
  }
  $("trend-chart").innerHTML = svg(W, H, body);
}

function renderCost(col) {
  const v = $("variant").value, d = $("domain").value;
  const rows = (DATA.latest || []).filter((r) => r.variant === v && r.domain === d && r.scored &&
    typeof r.f1 === "number" && typeof r.tok_in === "number");
  if (!rows.length) { $("cost-chart").innerHTML = `<div class="empty-chart">No runs yet.</div>`; return; }
  const W = 640, H = 280, L = 48, R = 16, T = 12, B = 34;
  const tot = (r) => (r.tok_in || 0) + (r.tok_out || 0);
  const xmax = Math.max(...rows.map(tot)) * 1.1;
  const x = (t) => L + (W - L - R) * t / xmax, y = (f) => T + (H - T - B) * (1 - f);
  let body = "";
  for (let k = 0; k <= 4; k++) {
    body += `<line class="grid" x1="${L}" x2="${W - R}" y1="${y(k / 4)}" y2="${y(k / 4)}"/>` +
            `<text x="${L - 6}" y="${y(k / 4) + 3}" text-anchor="end">${(k / 4).toFixed(2)}</text>` +
            `<text x="${x(xmax * k / 4)}" y="${H - B + 16}" text-anchor="middle">${kfmt(Math.round(xmax * k / 4))}</text>`;
  }
  body += rows.map((r) => `<circle cx="${x(tot(r))}" cy="${y(r.f1)}" r="5" fill="${col[r.model]}">` +
    `<title>${esc(r.model)} · F1 ${fx(r.f1)} · ${kfmt(tot(r))} tokens</title></circle>`).join("");
  $("cost-chart").innerHTML = svg(W, H, body);
}

function renderLegend(col) {
  $("legend").innerHTML = Object.entries(col).map(([m, c]) => `<span style="--c:${c}">${esc(m)}</span>`).join("");
}

function renderRuns() {
  const runs = (DATA.runs || []).slice().reverse();
  $("runs-body").innerHTML = runs.length ? runs.map((r) =>
    `<tr><td>${esc(r.run_id)}</td><td>${esc((r.date || "").slice(0, 16).replace("T", " "))}</td>` +
    `<td>${esc(r.models.join(", "))}</td><td>${r.failed.length ? `<span class="badge failed">${esc(r.failed.join(", "))}</span>` : "—"}</td>` +
    `<td><code>${esc(r.git_rev.join(", "))}</code></td><td><code>${esc(r.truth_hash.join(", "))}</code></td></tr>`).join("")
    : `<tr><td colspan="6" class="empty">No runs yet.</td></tr>`;
}

function render() {
  $("noise").textContent = DATA.noise_f1;
  const col = colours();
  renderForm(); renderLatest(); renderTrend(col); renderCost(col); renderLegend(col); renderRuns();
}

async function load() {
  const r = await fetch("/api/benchmarks", {cache: "no-store"});
  DATA = await r.json();
  render();
}

$("refresh").addEventListener("click", load);
for (const id of ["variant", "domain", "metric"]) $(id).addEventListener("change", () => DATA && render());
$("run-form").addEventListener("submit", async (ev) => {
  ev.preventDefault();
  const models = [...document.querySelectorAll('#model-boxes input[name="model"]:checked')].map((b) => b.value);
  if (!models.length) { $("run-msg").textContent = "Choose at least one model."; return; }
  $("run-button").disabled = true;
  const r = await fetch("/api/benchmarks/run", {method: "POST", headers: {"Content-Type": "application/json"},
    body: JSON.stringify({models, slots: Number($("slots").value), keep: $("keep").value})});
  const body = await r.json().catch(() => ({}));
  $("run-msg").textContent = r.ok ? `Started: ${body.command}` : `Not started: ${body.error || r.status}`;
  setTimeout(load, 3000);
});
load();
setInterval(() => { if (DATA && DATA.running) load(); }, 30000);
