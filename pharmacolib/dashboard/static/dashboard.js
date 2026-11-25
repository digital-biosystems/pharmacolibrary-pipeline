(() => {
  const byId = id => document.getElementById(id);
  const state = { groups: [], jobs: [], resources: [], rowSelections: {}, activeLog: "", activeJobLog: "" };

  const escapeHtml = value => String(value ?? "").replace(/[&<>"']/g, ch => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"
  })[ch]);

  function emitSummary(counts) {
    for (const [group, label] of Object.entries(counts)) {
      document.dispatchEvent(new CustomEvent("dbs-choice", {
        detail: { group, label: String(label), scope: "dashboard-groups" }
      }));
    }
  }

  function badge(status) {
    return `<span class="badge ${escapeHtml(status)}">${escapeHtml(String(status).replaceAll("_", " "))}</span>`;
  }

  function crosscheckCell(domains = {}) {
    const labels = [["pk", "PK"], ["pd", "PD"], ["pgx", "PGx"]];
    return `<div class="xcheck-domain-list">${labels.map(([key, label]) => {
      const item = domains[key] || { status: "not_done" };
      const words = { not_done: "not done", not_applicable: "n/a", finished: "done" };
      const counts = item.source === "kb"
        ? ` — from the drug folders: ${item.drugs_checked} of ${item.drugs_with_records} drugs with records have verdicts`
        : "";
      const title = `${label}: ${words[item.status] || item.status}${counts}`;
      return `<span class="xcheck-domain" title="${escapeHtml(title)}"><b>${label}</b>${badge(item.status)}</span>`;
    }).join("")}</div>`;
  }

  function renderGroups(groups) {
    const term = byId("group-search").value.trim().toLowerCase();
    const status = byId("status-filter").value;
    const visible = groups.filter(group => {
      if (status && group.status !== status) return false;
      const search = [group.label, ...(group.atc || []), group.current_drug, group.model, group.host]
        .filter(Boolean).join(" ").toLowerCase();
      return !term || search.includes(term);
    });
    const tbody = byId("groups-body");
    if (!visible.length) {
      tbody.innerHTML = '<tr><td colspan="9" class="empty">No groups match the current filters.</td></tr>';
    } else {
      tbody.innerHTML = visible.map(group => {
        const progress = group.current_index && group.current_total
          ? `${group.current_index}/${group.current_total}`
          : (group.processed !== null && group.processed !== undefined
            ? `${group.processed}/${group.total_drugs || group.drug_count}` : "—");
        const current = group.current_drug
          ? `<span>${escapeHtml(group.current_drug)}</span>${group.stage ? `<span class="muted small"> · ${escapeHtml(group.stage)}</span>` : ""}`
          : "—";
        const resource = [group.model, group.host].filter(Boolean).map(escapeHtml).join("<br>") || "—";
        const links = [
          group.scholar_log ? `<button type="button" data-log="${escapeHtml(group.scholar_log)}">pipeline</button>` : "",
          group.crosscheck_log ? `<button type="button" data-log="${escapeHtml(group.crosscheck_log)}">cross-check</button>` : ""
        ].filter(Boolean).join("");
        const selection = state.rowSelections[group.label] || {};
        const defaultResource = state.resources.find(resource => resource.enabled && resource.credentials_ready && resource.available !== false);
        const selectedResource = selection.resourceId || defaultResource?.id || "";
        const resourceOptions = state.resources.map(resource => {
          const ready = resource.enabled && resource.credentials_ready && resource.available !== false;
          const selected = resource.id === selectedResource ? "selected" : "";
          const slots = `${resource.slots_in_use ?? 0}/${resource.capacity ?? 1}`;
          return `<option value="${escapeHtml(resource.id)}" ${selected} ${ready ? "" : "disabled"}>${escapeHtml(resource.name)} · ${escapeHtml(slots)} slots${ready ? "" : " · unavailable"}</option>`;
        }).join("");
        return `<tr>
          <td>${escapeHtml(group.label)}<div class="muted small">${group.group_type === "ad_hoc_rerun" ? "ad-hoc rerun" : "ATC partition"}</div></td>
          <td>${escapeHtml((group.atc || []).join(", ") || "—")}</td>
          <td>${group.drug_count}</td>
          <td>${badge(group.status)}${group.attempts > 1 ? `<div class="muted small">attempt ${group.attempts}</div>` : ""}</td>
          <td>${escapeHtml(progress)}<div>${current}</div></td><td>${resource}</td>
          <td>${crosscheckCell(group.crosscheck_domains)}</td><td><div class="log-links">${links || "—"}</div></td>
          <td><div class="group-queue-control" data-group="${escapeHtml(group.label)}">
            <select aria-label="Workflow for ${escapeHtml(group.label)}" data-row-workflow>
              <option value="group" ${selection.workflow?.startsWith("crosscheck-") ? "" : "selected"}>Full pipeline</option>
              <option value="crosscheck-pk" ${selection.workflow === "crosscheck-pk" ? "selected" : ""}>popPK cross-check</option>
              <option value="crosscheck-pd" ${selection.workflow === "crosscheck-pd" ? "selected" : ""}>PD cross-check</option>
              <option value="crosscheck-pgx" ${selection.workflow === "crosscheck-pgx" ? "selected" : ""}>PGx cross-check</option>
              <option value="crosscheck-all" ${selection.workflow === "crosscheck-all" ? "selected" : ""}>All-domain cross-check</option>
            </select>
            <select aria-label="Resource for ${escapeHtml(group.label)}" data-row-resource>${resourceOptions}</select>
            <button type="button" data-add-group-job="${escapeHtml(group.label)}">Add job</button>
          </div></td>
        </tr>`;
      }).join("");
    }
    byId("group-count").textContent = `Showing ${visible.length} of ${groups.length} groups.`;
    tbody.querySelectorAll("[data-log]").forEach(button => {
      button.addEventListener("click", () => selectLog(button.dataset.log));
    });
  }

  function populateGroups() {
    const select = byId("group-target");
    const previous = select.value;
    select.innerHTML = state.groups.map(group =>
      `<option value="${escapeHtml(group.label)}">${escapeHtml(group.label)} · ${group.drug_count} drugs</option>`
    ).join("");
    if (state.groups.some(group => group.label === previous)) select.value = previous;
  }

  async function loadGroups() {
    const response = await fetch("/api/groups", { headers: { Accept: "application/json" } });
    if (!response.ok) throw new Error(`Group status request failed (${response.status})`);
    const data = await response.json();
    state.groups = data.groups || [];
    renderGroups(state.groups);
    populateGroups();
    const counts = Object.fromEntries(["running", "finished", "interrupted", "failing", "never_run"]
      .map(name => [name, state.groups.filter(group => group.status === name).length]));
    emitSummary({ total: state.groups.length, ...counts,
      attention: counts.interrupted + counts.failing });
    byId("updated-at").textContent = `Updated ${new Date(data.generated_at).toLocaleTimeString()}`;
  }

  async function loadResources() {
    const response = await fetch("/api/resources", { headers: { Accept: "application/json" } });
    const data = await response.json();
    if (!response.ok) throw new Error(data.error || `Resource request failed (${response.status})`);
    state.resources = data.resources || [];
    const select = byId("resource-select");
    const previous = select.value;
    select.innerHTML = state.resources.map(resource => {
      const ready = resource.enabled && resource.credentials_ready && resource.available !== false;
      const warning = resource.availability_note || resource.credential_warning || resource.credential_note || "";
      const description = `${resource.name} · ${resource.model} · ${resource.slots_in_use}/${resource.capacity} slots · ${resource.available_slots} free${ready ? "" : " · unavailable"}${resource.credential_warning ? " · check key permissions" : ""}`;
      return `<option value="${escapeHtml(resource.id)}" title="${escapeHtml(warning)}" ${ready ? "" : "disabled"}>${escapeHtml(description)}</option>`;
    }).join("");
    if (state.resources.some(resource => resource.id === previous && resource.enabled && resource.credentials_ready && resource.available !== false)) {
      select.value = previous;
    }
    if (!select.value) {
      const first = state.resources.find(resource => resource.enabled && resource.credentials_ready && resource.available !== false);
      if (first) select.value = first.id;
    }
    if (!state.resources.some(resource => resource.enabled && resource.credentials_ready && resource.available !== false)) {
      byId("job-form-message").textContent = "No resource is currently available. Endpoint checks repeat each minute; queued jobs remain saved.";
    }
    const tbody = byId("resources-body");
    tbody.innerHTML = state.resources.map(resource => {
      const claims = resource.claims || [];
      const slotState = resource.slots_in_use > resource.capacity ? "over-capacity"
        : resource.slots_in_use === resource.capacity ? "at-capacity" : "available";
      const availability = !resource.enabled ? "Disabled"
        : !resource.credentials_ready ? "Needs credentials"
          : resource.available === false ? (resource.health_state === "checking" ? "Checking endpoint" : "Offline · retrying")
          : slotState === "over-capacity" ? "Over capacity (parallel override)"
            : slotState === "at-capacity" ? "Full · new jobs queue" : "Available";
      const claimList = claims.length
        ? `<ul class="resource-claims">${claims.map(claim => `<li>${escapeHtml(claim.label)} · ${escapeHtml(claim.status)}</li>`).join("")}</ul>`
        : "—";
      return `<tr><td>${escapeHtml(resource.name)}</td>
        <td>${escapeHtml(resource.provider)}<div class="muted small">${escapeHtml(resource.model)}</div></td>
        <td>${resource.slots_in_use}/${resource.capacity} <span class="muted small">slot(s)</span><div class="muted small">${resource.available_slots} available</div></td>
        <td>${claimList}</td><td>${badge(!resource.enabled || !resource.credentials_ready || resource.available === false ? "interrupted"
          : slotState === "over-capacity" ? "failing"
            : slotState === "at-capacity" ? "incomplete" : "finished")} ${escapeHtml(availability)}</td></tr>`;
    }).join("") || '<tr><td colspan="5" class="empty">No resources are configured.</td></tr>';
    renderGroups(state.groups);
    updateJobForm();
  }

  async function loadLogs(keepSelection = true) {
    const selected = keepSelection ? (byId("log-select").value || state.activeLog) : "";
    const response = await fetch("/api/logs", { headers: { Accept: "application/json" } });
    if (!response.ok) throw new Error(`Log index request failed (${response.status})`);
    const data = await response.json();
    const select = byId("log-select");
    const logs = data.logs || [];
    select.innerHTML = logs.length ? logs.map(log =>
      `<option value="${escapeHtml(log.name)}">${escapeHtml(log.name)} · ${escapeHtml(log.status)}</option>`
    ).join("") : '<option value="">No recognized logs found</option>';
    if (logs.some(log => log.name === selected)) select.value = selected;
    if (select.value) await selectLog(select.value);
  }

  async function selectLog(name) {
    if (!name) return;
    state.activeLog = name;
    state.activeJobLog = "";
    const select = byId("log-select");
    if ([...select.options].some(option => option.value === name)) select.value = name;
    await showLog(`/api/logs/${encodeURIComponent(name)}`, name);
  }

  async function selectJobLog(id) {
    state.activeJobLog = id;
    state.activeLog = "";
    byId("log-title").textContent = `Dashboard job ${id.slice(0, 8)}`;
    await showLog(`/api/jobs/${encodeURIComponent(id)}/log`, `job ${id.slice(0, 8)}`);
  }

  async function showLog(url, title) {
    byId("log-title").textContent = title;
    try {
      const response = await fetch(url, { headers: { Accept: "application/json" } });
      const data = await response.json();
      if (!response.ok) throw new Error(data.error || `Log request failed (${response.status})`);
      byId("log-tail").textContent = data.tail || "(empty log)";
      byId("log-updated").textContent = `${data.status} · ${new Date(data.modified).toLocaleTimeString()}`;
      const view = byId("log-tail");
      view.scrollTop = view.scrollHeight;
    } catch (error) {
      byId("log-tail").textContent = error.message;
      byId("log-updated").textContent = "";
    }
  }

  function renderJobs(jobs) {
    state.jobs = jobs;
    const tbody = byId("jobs-body");
    if (!jobs.length) {
      tbody.innerHTML = '<tr><td colspan="6" class="empty">No jobs have been scheduled from this dashboard.</td></tr>';
      return;
    }
    tbody.innerHTML = jobs.map(job => {
      const started = job.started_at || job.created_at;
      const kindLabel = ({ group: "Full group pipeline", crosscheck: `Group cross-check (${(job.domains || []).join(", ")})`, drug: "Single-drug workflow", paper: `Paper PDF${job.upload_name ? ` (${job.upload_name})` : ""}` })[job.kind] || job.kind;
      const sourceLabel = job.source === "manual" ? "Manual script" : "Dashboard";
      const active = job.source !== "manual" && ["queued", "starting", "running", "stopping", "orphaned"].includes(job.status);
      const error = job.message ? `<div class="muted small">${escapeHtml(job.message)}</div>` : "";
      const progress = job.current_drug
        ? `<div class="muted small">${escapeHtml(job.current_index && job.current_total ? `${job.current_index}/${job.current_total} · ` : "")}${escapeHtml(job.current_drug)}${job.stage ? ` · ${escapeHtml(job.stage)}` : ""}</div>`
        : (job.stage ? `<div class="muted small">${escapeHtml(job.stage)}</div>` : "");
      return `<tr>
        <td>${started ? escapeHtml(new Date(started).toLocaleString()) : "—"}</td>
        <td>${escapeHtml(kindLabel)}<div class="muted small">${escapeHtml(sourceLabel)} · ${escapeHtml(job.id.slice(0, 12))}</div></td>
        <td>${escapeHtml(job.target)}${progress}${error}</td>
        <td>${escapeHtml(job.resource_name)}<div class="muted small">${escapeHtml(job.provider)} · ${escapeHtml(job.model)}</div>
          ${job.preferred_resource_id && job.preferred_resource_id !== job.resource_id ? `<div class="muted small">Preferred: ${escapeHtml(job.preferred_resource_name)}</div>` : ""}
          ${job.status === "queued" && job.allow_pool ? '<div class="muted small">Compatible pool allowed</div>' : ""}</td>
        <td>${badge(job.status)}${job.queue_position ? `<div class="muted small">Queue #${job.queue_position}</div>` : ""}</td>
        <td><div class="job-actions">${job.source === "manual"
          ? (job.log_name ? `<button type="button" data-log="${escapeHtml(job.log_name)}">View log</button>` : "")
          : `<button type="button" data-job-log="${escapeHtml(job.id)}">View log</button>`}
          ${active ? `<button type="button" class="stop" data-stop="${escapeHtml(job.id)}" ${job.status === "stopping" ? "disabled" : ""}>${job.status === "queued" ? "Cancel" : "Stop"}</button>` : ""}</div></td>
      </tr>`;
    }).join("");
    tbody.querySelectorAll("[data-job-log]").forEach(button => {
      button.addEventListener("click", () => selectJobLog(button.dataset.jobLog));
    });
    tbody.querySelectorAll("[data-log]").forEach(button => {
      button.addEventListener("click", () => selectLog(button.dataset.log));
    });
    tbody.querySelectorAll("[data-stop]").forEach(button => {
      button.addEventListener("click", () => stopJob(button.dataset.stop));
    });
  }

  async function loadJobs() {
    const response = await fetch("/api/jobs", { headers: { Accept: "application/json" } });
    const data = await response.json();
    if (!response.ok) throw new Error(data.error || `Job status request failed (${response.status})`);
    renderJobs(data.jobs || []);
  }

  async function schedulePayload(payload, button = byId("start-job")) {
    const selectedResource = state.resources.find(resource => resource.id === payload.resource_id);
    const message = byId("job-form-message");
    payload.allow_pool = payload.allow_pool ?? byId("job-pool").checked;
    const externalPool = selectedResource?.pool_eligible && payload.allow_pool;
    if (selectedResource?.external || externalPool) {
      const scope = payload.kind === "group" ? `ATC group ${payload.target}`
        : payload.kind === "crosscheck" ? `cross-check for ${payload.target}`
        : payload.kind === "paper" ? `the uploaded paper for ${payload.target}` : `single-drug workflow for ${payload.target}`;
      const destination = externalPool ? "a compatible worker/e-INFRA endpoint (including the external e-INFRA API)" : selectedResource.name;
      if (!window.confirm(`This job may send paper text and/or extraction data for ${scope} to ${destination}. Continue?`)) {
        message.className = "job-form-message error small";
        message.textContent = "Job not added; external data transfer was not approved.";
        return;
      }
    }
    message.className = "muted small";
    message.textContent = "Adding to queue…";
    button.disabled = true;
    try {
      const response = payload.kind === "paper" ? await postPaper(payload) : await postJob(payload);
      const data = await response.json();
      if (!response.ok) throw new Error(data.error || `Start failed (${response.status})`);
      message.className = "job-form-message success small";
      message.textContent = `Queued ${data.job.kind} for ${data.job.target}; preferred ${data.job.resource_name} (${data.job.id.slice(0, 8)}). Slots are checked every minute.`;
      await Promise.all([loadJobs(), loadGroups(), loadResources()]);
      selectJobLog(data.job.id);
    } catch (error) {
      message.className = "job-form-message error small";
      message.textContent = error.message;
    } finally {
      button.disabled = false;
    }
  }

  async function submitJob(event) {
    event.preventDefault();
    const kind = byId("job-kind").value;
    const byDrug = kind === "drug" || kind === "paper";
    const target = byDrug ? byId("drug-target").value.trim() : byId("group-target").value;
    const payload = { kind, target, resource_id: byId("resource-select").value };
    if (kind === "crosscheck") {
      payload.domains = [...document.querySelectorAll('input[name="domain"]:checked')].map(input => input.value);
    }
    if (byDrug) payload.xcheck = byId("drug-xcheck").checked;
    if (kind === "paper") {
      payload.file = byId("paper-file").files[0];
      payload.identifier = byId("paper-id").value.trim();
      if (!payload.file) {
        byId("job-form-message").className = "job-form-message error small";
        byId("job-form-message").textContent = "Choose a PDF file to upload.";
        return;
      }
    }
    await schedulePayload(payload);
    if (kind === "paper") { byId("paper-file").value = ""; byId("paper-id").value = ""; }
  }

  async function queueGroupFromRow(label, row, button) {
    const workflow = row.querySelector("[data-row-workflow]").value;
    const resourceId = row.querySelector("[data-row-resource]").value;
    const payload = { target: label, resource_id: resourceId };
    if (workflow === "group") {
      payload.kind = "group";
    } else {
      payload.kind = "crosscheck";
      const domain = workflow.replace("crosscheck-", "");
      payload.domains = domain === "all" ? ["pk", "pd", "pgx"] : [domain];
    }
    await schedulePayload(payload, button);
  }

  function postJob(payload) {
    return fetch("/api/jobs", {
      method: "POST", headers: { "Content-Type": "application/json", Accept: "application/json" },
      body: JSON.stringify(payload)
    });
  }

  function postPaper(payload) {
    const form = new FormData();
    form.append("file", payload.file);
    form.append("drug", payload.target);
    form.append("resource_id", payload.resource_id);
    form.append("xcheck", payload.xcheck ? "true" : "false");
    form.append("allow_pool", payload.allow_pool ? "true" : "false");
    form.append("identifier", payload.identifier || "");
    return fetch("/api/jobs/paper", { method: "POST", headers: { Accept: "application/json" }, body: form });
  }

  async function stopJob(id) {
    const queued = state.jobs.find(job => job.id === id)?.status === "queued";
    if (!window.confirm(queued ? `Cancel queued job ${id.slice(0, 8)}?` : `Send a graceful stop request to job ${id.slice(0, 8)}?`)) return;
    try {
      const response = await fetch(`/api/jobs/${encodeURIComponent(id)}/stop`, {
        method: "POST", headers: { "Content-Type": "application/json", Accept: "application/json" }, body: "{}"
      });
      const data = await response.json();
      if (!response.ok) throw new Error(data.error || `Stop failed (${response.status})`);
      byId("job-form-message").className = "job-form-message success small";
      byId("job-form-message").textContent = `Stop requested for job ${id.slice(0, 8)}.`;
      await Promise.all([loadJobs(), loadResources()]);
    } catch (error) {
      byId("job-form-message").className = "job-form-message error small";
      byId("job-form-message").textContent = error.message;
    }
  }

  function updateJobForm() {
    const kind = byId("job-kind").value;
    const byDrug = kind === "drug" || kind === "paper";
    byId("group-target-wrap").hidden = byDrug;
    byId("drug-target-wrap").hidden = !byDrug;
    byId("paper-file-wrap").hidden = kind !== "paper";
    byId("paper-id-wrap").hidden = kind !== "paper";
    byId("domain-fields").hidden = kind !== "crosscheck";
    byId("drug-xcheck-wrap").hidden = !byDrug;
    byId("start-job").textContent = "Add to queue";
    const selected = state.resources.find(resource => resource.id === byId("resource-select").value);
    const xcheck = byId("drug-xcheck");
    xcheck.disabled = Boolean(selected && !selected.in_run_xcheck);
    if (xcheck.disabled) xcheck.checked = false;
    const xcheckLabel = byId("drug-xcheck-wrap");
    xcheckLabel.title = xcheck.disabled
      ? "This resource profile has no second-reader model configured for in-run cross-checks."
      : "Use the configured second-reader model where available.";
  }

  async function refresh() {
    try {
      await Promise.all([loadGroups(), loadLogs(), loadResources(), loadJobs()]);
    } catch (error) {
      byId("updated-at").textContent = error.message;
    }
  }

  document.addEventListener("DOMContentLoaded", () => {
    byId("refresh").addEventListener("click", refresh);
    byId("refresh-logs").addEventListener("click", () => loadLogs());
    byId("refresh-jobs").addEventListener("click", loadJobs);
    byId("group-search").addEventListener("input", () => renderGroups(state.groups));
    byId("status-filter").addEventListener("change", () => renderGroups(state.groups));
    byId("log-select").addEventListener("change", event => selectLog(event.target.value));
    byId("job-kind").addEventListener("change", updateJobForm);
    byId("resource-select").addEventListener("change", updateJobForm);
    byId("job-form").addEventListener("submit", submitJob);
    byId("groups-body").addEventListener("change", event => {
      const rowControl = event.target.closest("[data-row-workflow], [data-row-resource]");
      if (!rowControl) return;
      const wrapper = rowControl.closest("[data-group]");
      if (!wrapper) return;
      const selection = state.rowSelections[wrapper.dataset.group] || {};
      if (rowControl.matches("[data-row-workflow]")) selection.workflow = rowControl.value;
      if (rowControl.matches("[data-row-resource]")) selection.resourceId = rowControl.value;
      state.rowSelections[wrapper.dataset.group] = selection;
    });
    byId("groups-body").addEventListener("click", event => {
      const button = event.target.closest("[data-add-group-job]");
      if (!button) return;
      const wrapper = button.closest("[data-group]");
      if (wrapper) queueGroupFromRow(button.dataset.addGroupJob, wrapper, button);
    });
    updateJobForm();
    refresh();
    window.setInterval(() => {
      loadGroups().catch(error => { byId("updated-at").textContent = error.message; });
      loadJobs().catch(error => { byId("updated-at").textContent = error.message; });
      loadResources().catch(error => { byId("updated-at").textContent = error.message; });
      if (state.activeLog) selectLog(state.activeLog);
      if (state.activeJobLog) selectJobLog(state.activeJobLog);
    }, 10000);
  });
})();
