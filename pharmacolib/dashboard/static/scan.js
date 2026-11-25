(() => {
  "use strict";
  const byId = id => document.getElementById(id);
  const escapeHtml = value => String(value ?? "").replace(/[&<>"']/g, ch => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
  })[ch]);
  const state = { resources: [], activeLog: null, drugTimer: null };

  const checked = name => document.querySelector(`input[name="${name}"]:checked`)?.value;

  function showSource() {
    const source = checked("source");
    document.querySelectorAll("[data-source]").forEach(el => { el.hidden = el.dataset.source !== source; });
  }

  async function suggestDrugs() {
    const q = byId("scan-drug").value.trim();
    if (q.length < 2) return;
    try {
      const response = await fetch(`/api/drugs?q=${encodeURIComponent(q)}`, { headers: { Accept: "application/json" } });
      const data = await response.json();
      byId("scan-drug-list").innerHTML = (data.drugs || []).map(name => `<option value="${escapeHtml(name)}"></option>`).join("");
    } catch (_) { /* suggestions are optional */ }
  }

  function renderResources() {
    const box = byId("scan-resources");
    const previous = checked("resource_id");
    if (!state.resources.length) {
      box.innerHTML = '<p class="muted">No e-INFRA CZ or Ollama Cloud resource is configured.</p>';
      return;
    }
    box.innerHTML = state.resources.map(r => {
      const free = r.ready ? `${r.available_slots} of ${r.capacity} slots free` : escapeHtml(r.note || "Unavailable");
      return `<label class="resource-card${r.ready ? "" : " unavailable"}">
        <input type="radio" name="resource_id" value="${escapeHtml(r.id)}" ${r.ready ? "" : "disabled"}>
        <span><strong>${escapeHtml(r.name)}</strong>
          <span class="slots">${free}${r.ready && r.available_slots === 0 ? " · the scan waits for a slot" : ""}</span></span>
      </label>`;
    }).join("");
    const pick = state.resources.find(r => r.id === previous && r.ready) || state.resources.find(r => r.ready);
    if (pick) box.querySelector(`input[value="${CSS.escape(pick.id)}"]`).checked = true;
    renderModels();
  }

  function renderModels() {
    const resource = state.resources.find(r => r.id === checked("resource_id"));
    const select = byId("scan-model");
    const note = byId("scan-model-note");
    if (!resource) { select.innerHTML = ""; note.textContent = ""; return; }
    const current = select.value;
    const models = resource.models.length ? resource.models : [resource.default_model];
    select.innerHTML = models.map(m => `<option value="${escapeHtml(m)}">${escapeHtml(m)}${m === resource.default_model ? " (default)" : ""}</option>`).join("");
    select.value = models.includes(current) ? current : resource.default_model;
    note.textContent = (resource.models.length ? "" : "The model list could not be read; only the default is offered. ")
      + `Table images are read by ${resource.vision_model}.`;
  }

  async function loadResources() {
    const response = await fetch("/api/scan/resources", { headers: { Accept: "application/json" } });
    const data = await response.json();
    state.resources = data.resources || [];
    renderResources();
  }

  const fmtTime = iso => iso ? new Date(iso).toLocaleString([], { dateStyle: "short", timeStyle: "short" }) : "";

  async function loadJobs() {
    const response = await fetch("/api/jobs", { headers: { Accept: "application/json" } });
    const data = await response.json();
    const jobs = (data.jobs || []).filter(job => job.kind === "paper").slice(0, 20);
    byId("scan-jobs").innerHTML = jobs.length ? jobs.map(job => `<tr>
        <td>${escapeHtml(job.target)}</td>
        <td>${escapeHtml(job.upload_name || "")}</td>
        <td>${escapeHtml(job.resource_name)}<div class="muted small">${escapeHtml(job.model)}</div></td>
        <td><span class="badge ${escapeHtml(job.status)}">${escapeHtml(job.status)}</span>
          ${job.queue_position ? `<div class="muted small">queue #${job.queue_position}</div>` : ""}
          ${job.message ? `<div class="muted small">${escapeHtml(job.message)}</div>` : ""}</td>
        <td>${escapeHtml(job.stage || "")}</td>
        <td>${escapeHtml(fmtTime(job.created_at))}</td>
        <td class="job-actions"><button type="button" data-log="${escapeHtml(job.id)}">Log</button></td>
      </tr>`).join("") : '<tr><td colspan="7" class="empty">No paper scans yet.</td></tr>';
  }

  async function loadHistory() {
    const response = await fetch("/api/scan/history", { headers: { Accept: "application/json" } });
    const data = await response.json();
    const rows = data.jobs || [];
    byId("scan-history").innerHTML = rows.length ? rows.map(job => {
      const pages = job.pages.length
        ? job.pages.map(p => `<a href="${escapeHtml(p.url)}" target="_blank" rel="noopener">${escapeHtml(p.kind)}: ${escapeHtml(p.name)}</a>`).join("<br>")
        : `<span class="muted small">${job.stem ? "no record extracted from this paper" : "paper not imported"}</span>`;
      const drug = job.drug_url ? `<a href="${escapeHtml(job.drug_url)}" target="_blank" rel="noopener">${escapeHtml(job.drug)}</a>` : escapeHtml(job.drug);
      return `<tr>
        <td>${escapeHtml(fmtTime(job.finished_at))}</td>
        <td>${drug}</td>
        <td>${escapeHtml(job.stem || "")}<div class="muted small">${escapeHtml(job.source)}: ${escapeHtml(job.input || "")}</div>
          ${job.import_note ? `<div class="muted small">${escapeHtml(job.import_note)}</div>` : ""}</td>
        <td>${escapeHtml(job.resource_name)}<div class="muted small">${escapeHtml(job.model)}</div></td>
        <td><span class="badge ${escapeHtml(job.status)}">${escapeHtml(job.status)}</span></td>
        <td>${pages}</td>
      </tr>`;
    }).join("") : '<tr><td colspan="6" class="empty">No finished paper scans yet.</td></tr>';
  }

  async function showLog(id) {
    state.activeLog = id;
    const pre = byId("scan-log");
    pre.hidden = false;
    try {
      const response = await fetch(`/api/jobs/${encodeURIComponent(id)}/log`, { headers: { Accept: "application/json" } });
      const data = await response.json();
      pre.textContent = response.ok ? (data.tail || "(empty log)") : (data.error || "Log not available");
      pre.scrollTop = pre.scrollHeight;
    } catch (error) { pre.textContent = error.message; }
  }

  function fail(text) {
    const message = byId("scan-message");
    message.className = "job-form-message error small";
    message.textContent = text;
  }

  async function submit(event) {
    event.preventDefault();
    const source = checked("source");
    const resource = state.resources.find(r => r.id === checked("resource_id"));
    const drug = byId("scan-drug").value.trim();
    if (!drug) return fail("Choose a drug.");
    if (!resource) return fail("Choose where to run the scan.");
    const form = new FormData();
    form.append("drug", drug);
    form.append("source", source);
    form.append("identifier", byId("scan-id").value.trim());
    form.append("record_name", byId("scan-name").value.trim());
    form.append("resource_id", resource.id);
    form.append("model", byId("scan-model").value);
    if (source === "pdf") {
      const file = byId("scan-file").files[0];
      if (!file) return fail("Choose a PDF file.");
      form.append("file", file);
    } else if (source === "link") {
      const link = byId("scan-link").value.trim();
      if (!link) return fail("Give a link, DOI or PMID.");
      form.append("link", link);
    } else {
      const text = byId("scan-text").value;
      if (text.trim().length < 200) return fail("Paste at least 200 characters.");
      form.append("text", text);
      form.append("text_kind", checked("text_kind"));
    }
    if (!window.confirm(`The paper text will be sent to ${resource.name} (${byId("scan-model").value}) for extraction. Continue?`)) {
      return fail("Not started; sending the paper was not approved.");
    }
    const button = byId("scan-start");
    const message = byId("scan-message");
    button.disabled = true;
    message.className = "muted small";
    message.textContent = "Adding to the queue…";
    try {
      const response = await fetch("/api/scan", { method: "POST", headers: { Accept: "application/json" }, body: form });
      const data = await response.json();
      if (!response.ok) throw new Error(data.error || `Start failed (${response.status})`);
      message.className = "job-form-message success small";
      message.textContent = `Queued for ${data.job.target} on ${data.job.resource_name}. It starts when a slot is free.`;
      byId("scan-file").value = ""; byId("scan-link").value = ""; byId("scan-text").value = ""; byId("scan-id").value = ""; byId("scan-name").value = "";
      await Promise.all([loadJobs(), loadResources()]);
      showLog(data.job.id);
    } catch (error) {
      fail(error.message);
    } finally {
      button.disabled = false;
    }
  }

  document.addEventListener("DOMContentLoaded", () => {
    document.querySelectorAll('input[name="source"]').forEach(el => el.addEventListener("change", showSource));
    byId("scan-resources").addEventListener("change", renderModels);
    byId("scan-drug").addEventListener("input", () => {
      clearTimeout(state.drugTimer);
      state.drugTimer = setTimeout(suggestDrugs, 200);
    });
    byId("scan-form").addEventListener("submit", submit);
    byId("scan-refresh").addEventListener("click", () => { loadJobs(); loadHistory(); loadResources(); });
    byId("scan-jobs").addEventListener("click", event => {
      const button = event.target.closest("[data-log]");
      if (button) showLog(button.dataset.log);
    });
    showSource();
    loadResources().catch(error => { byId("scan-resources").textContent = error.message; });
    loadJobs().catch(() => {});
    loadHistory().catch(() => {});
    setInterval(() => {
      loadJobs().catch(() => {});
      loadHistory().catch(() => {});
      if (state.activeLog) showLog(state.activeLog);
    }, 10000);
  });
})();
