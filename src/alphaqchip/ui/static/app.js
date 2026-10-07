"use strict";

/* AlphaQChip Discovery UI: intake, workload plan, evidence. No dependencies, no build.
   Every value from the server reaches the page through textContent (h() below). */

const TOKEN = document.querySelector('meta[name="aqc-token"]')?.content || "";
const main = document.getElementById("main");

const state = {
  options: null,
  form: null,
  preview: { command: "", designs: 0, error: "" },
  previewTimer: null,
  jobs: [],
  pollTimer: null,
  view: "",
  runs: new Map(),
  sort: { key: "circuit_threshold_scale", dir: -1 },
  dossierFilter: "all",
};

/* ------------------------------------------------------------------ helpers */
async function api(path, { method = "GET", body } = {}) {
  const headers = { "X-AQC-Token": TOKEN };
  if (body !== undefined) headers["Content-Type"] = "application/json";
  const res = await fetch(path, {
    method,
    headers,
    body: body === undefined ? undefined : JSON.stringify(body),
  });
  let data = null;
  try {
    data = await res.json();
  } catch (_) {
    data = null;
  }
  if (!res.ok) throw new Error((data && data.error) || `${res.status} ${res.statusText}`);
  return data;
}

function h(tag, attrs, ...children) {
  const el = document.createElement(tag);
  for (const [key, value] of Object.entries(attrs || {})) {
    if (value === null || value === undefined || value === false) continue;
    if (key === "class") el.className = value;
    else if (key === "style") el.style.cssText = value; // CSSOM: allowed by the strict CSP
    else if (key.startsWith("on") && typeof value === "function") el.addEventListener(key.slice(2), value);
    else if (value === true) el.setAttribute(key, "");
    else el.setAttribute(key, String(value));
  }
  for (const child of children.flat(Infinity)) {
    if (child === null || child === undefined || child === false) continue;
    el.append(child instanceof Node ? child : document.createTextNode(String(child)));
  }
  return el;
}

function fmt(x, digits = 3) {
  if (x === null || x === undefined || (typeof x === "number" && !Number.isFinite(x))) return "—";
  if (typeof x !== "number") return String(x);
  const a = Math.abs(x);
  if (a !== 0 && (a >= 1e5 || a < 1e-3)) return x.toExponential(2);
  if (a >= 1000) return Math.round(x).toLocaleString();
  return String(Number(x.toPrecision(digits)));
}

function when(iso) {
  if (!iso) return "—";
  return new Date(iso).toLocaleString(undefined, {
    day: "numeric",
    month: "short",
    hour: "2-digit",
    minute: "2-digit",
  });
}

function duration(seconds) {
  if (!Number.isFinite(seconds)) return "—";
  if (seconds < 90) return `${Math.max(1, Math.round(seconds))} s`;
  if (seconds < 5400) return `${Math.round(seconds / 60)} min`;
  return `${(seconds / 3600).toFixed(1)} h`;
}

function toast(message) {
  const el = h("div", { class: "toast", role: "status" }, message);
  document.body.append(el);
  setTimeout(() => el.remove(), 2200);
}

async function copy(text) {
  try {
    await navigator.clipboard.writeText(text);
    toast("Copied");
  } catch (_) {
    toast("Copy failed: select the text and copy it");
  }
}

function pill(text, cls, title) {
  return h("span", { class: `pill s-${cls}`, title }, text);
}

function section(title, ...content) {
  return h("section", { class: "stack", style: "gap:8px" }, h("h3", {}, title), ...content);
}

function commandLine(text) {
  return h(
    "div",
    { class: "row", style: "flex-wrap:nowrap" },
    h("code", { class: "command-line", style: "flex:1;min-width:0" }, text),
    h("button", { class: "btn small", type: "button", onclick: () => copy(text) }, "Copy"),
  );
}

function errorBanner(message) {
  return h("div", { class: "banner error", role: "alert" }, h("strong", {}, "Error"), h("span", {}, message));
}

/* ------------------------------------------------------------------ vocabulary */
const TASK_STATUS = {
  "run here": ["ok", "Runs here"],
  "run here (GPU)": ["ok", "Runs here on the GPU"],
  "to submit (HPC)": ["info", "Job to submit"],
  "to submit (QPU)": ["info", "QPU job to submit"],
  "needs HPC": ["warn", "Needs a cluster"],
  "needs GPU": ["warn", "Needs a GPU"],
  "to run elsewhere": ["warn", "Runs elsewhere"],
  "needs data": ["data", "Needs data"],
  "no backend": ["idle", "No backend yet"],
  "unavailable here": ["bad", "Unavailable here"],
};

const STATUS_HELP = {
  "run here": "Runs in the campaign process on this machine (plan-only campaigns skip it).",
  "run here (GPU)": "Runs on this machine's GPU.",
  "to submit (HPC)": "A job for the cluster: write its script, review it, submit it yourself.",
  "to submit (QPU)": "A job for a QPU backend.",
  "needs HPC": "Needs a SLURM cluster. Mark the cluster as available in the intake, or write the script anyway.",
  "needs GPU": "Needs a GPU; none is available here.",
  "to run elsewhere": "Runs outside this process.",
  "needs data": "No computation closes this gap: it needs a measurement or a literature value.",
  "no backend": "A QPU could address these gaps, but no QPU backend exists yet, so nothing runs.",
  "unavailable here": "The software this resolver needs is not installed here.",
};

const ASPECT_STATUS = {
  sourced: "ok",
  computed: "info",
  design: "accent",
  heuristic: "warn",
  toy: "bad",
  missing: "missing",
  "n/a": "idle",
};

const JOB_STATUS = {
  running: ["info", "Running"],
  finished: ["ok", "Finished"],
  failed: ["bad", "Failed"],
  cancelled: ["idle", "Cancelled"],
  lost: ["warn", "Lost (UI restarted)"],
};

const PRESET_COPY = {
  smoke: ["Smoke test", "Tiny end-to-end check of the whole chain, about a minute."],
  room_temperature: ["All platforms", "Toy and sourced platforms in every role assignment at 300 K."],
  real_data: ["Real data only", "Only platforms with sourced physics: NV⁻ in diamond and ¹⁵N@C60."],
};

const TARGET_COPY = {
  isolated_qubit: "Best isolated qubit",
  logical_qubit: "Best single logical qubit",
  scalable_architecture: "Best scalable architecture",
};

const RESOURCE_COPY = {
  CPU: "This machine: screen, dossiers, circuit-level QEC, CCE bath limits, layout.",
  GPU: "Layout-agent training and ML potentials.",
  HPC: "A SLURM cluster. Cluster tasks become job scripts; nothing is submitted for you.",
  "specialized accelerator": "No resolver uses one yet.",
  "external QPU": "Slot only: no backend yet.",
  "TSGP QPU": "Slot only: no backend yet.",
  "lab / literature": "Gaps no computation closes are listed as data needs.",
};

function taskStatus(status) {
  return TASK_STATUS[status] || ["idle", status];
}

async function options(refresh = false) {
  if (!state.options || refresh) state.options = await api("/api/options");
  return state.options;
}

/* ------------------------------------------------------------------ drawer + modal */
const drawer = document.getElementById("drawer");
const drawerBackdrop = document.getElementById("drawer-backdrop");
const modal = document.getElementById("modal");

function openDrawer(title, ...content) {
  document.getElementById("drawer-title").textContent = title;
  document.getElementById("drawer-body").replaceChildren(...content.flat());
  drawer.hidden = false;
  drawerBackdrop.hidden = false;
  drawer.setAttribute("aria-hidden", "false");
  document.getElementById("drawer-close").focus();
}

function setDrawerBody(...content) {
  document.getElementById("drawer-body").replaceChildren(...content.flat());
}

function closeDrawer() {
  drawer.hidden = true;
  drawerBackdrop.hidden = true;
  drawer.setAttribute("aria-hidden", "true");
}

function openModal(title, ...content) {
  document.getElementById("modal-title").textContent = title;
  document.getElementById("modal-body").replaceChildren(...content.flat());
  modal.hidden = false;
  document.getElementById("modal-close").focus();
}

function closeModal() {
  modal.hidden = true;
}

document.getElementById("drawer-close").addEventListener("click", closeDrawer);
drawerBackdrop.addEventListener("click", closeDrawer);
document.getElementById("modal-close").addEventListener("click", closeModal);
modal.addEventListener("click", (e) => {
  if (e.target === modal) closeModal();
});
document.addEventListener("keydown", (e) => {
  if (e.key !== "Escape") return;
  if (!modal.hidden) closeModal();
  else if (!drawer.hidden) closeDrawer();
});

/* ------------------------------------------------------------------ jobs (polling) */
async function refreshJobs() {
  try {
    state.jobs = await api("/api/jobs");
  } catch (_) {
    return;
  }
  const running = state.jobs.find((j) => j.status === "running");
  const indicator = document.getElementById("job-indicator");
  indicator.hidden = !running;
  if (running) {
    const last = running.log.lines.filter((l) => /^(screen|dossier|circuit_qec|cce_bath|layout):/.test(l)).pop();
    document.getElementById("job-indicator-text").textContent = last
      ? `Running · ${last.split(":")[0]}`
      : "Campaign running";
  }
  if (running && !state.pollTimer) state.pollTimer = setInterval(pollTick, 1500);
  if (!running && state.pollTimer) {
    clearInterval(state.pollTimer);
    state.pollTimer = null;
    if (state.view === "campaigns") renderCampaigns();
  }
}

async function pollTick() {
  await refreshJobs();
  if (state.view === "campaigns") {
    const holder = document.getElementById("jobs-card");
    if (holder) holder.replaceWith(jobsCard(state.jobs));
  }
}

/* ------------------------------------------------------------------ intake */
function formFor(opts, presetName) {
  const preset = opts.presets.find((p) => p.name === presetName) || opts.presets[0];
  const d = preset.defaults;
  return {
    preset: preset.name,
    action: "run",
    target: d.target,
    temperature_k: d.temperature_k,
    population: d.population,
    generations: d.generations,
    n_samples: d.n_samples,
    workers: d.workers,
    top_k: d.top_k,
    per_class: d.per_class,
    mode: d.mode,
    platforms: [...(d.platforms || [])],
    gpu: d.gpu,
    hpc: d.hpc,
    escalate_samples: d.escalate_samples,
    reuse_runs: [],
  };
}

function estimate() {
  const f = state.form;
  const opts = state.options;
  if (!f || !opts) return { designs: 0, seconds: NaN };
  if (f.reuse_runs.length) return { designs: 0, seconds: NaN };
  const designs = (f.population || 0) * ((f.generations || 0) + 1);
  const speedup = Math.min(f.workers || 1, 2); // proposal validation is serial (docs/discovery.md)
  let seconds = (designs * opts.seconds_per_design) / speedup;
  if (f.action === "run") seconds += (f.top_k || 0) * 10;
  return { designs, seconds };
}

function schedulePreview() {
  clearTimeout(state.previewTimer);
  state.previewTimer = setTimeout(updatePreview, 220);
}

async function updatePreview() {
  try {
    const out = await api("/api/campaigns/preview", { method: "POST", body: state.form });
    state.preview = { command: out.command, designs: out.designs, error: "" };
  } catch (e) {
    state.preview = { command: "", designs: 0, error: e.message };
  }
  renderLaunchBar();
}

function renderLaunchBar() {
  const bar = document.getElementById("launchbar");
  if (!bar) return;
  const { designs, seconds } = estimate();
  const busy = state.jobs.some((j) => j.status === "running");
  const error = state.preview.error;
  const est = state.form.reuse_runs.length
    ? "screen reused"
    : `≈ ${designs.toLocaleString()} designs · ≈ ${duration(seconds)}`;
  bar.replaceChildren(
    h(
      "div",
      { class: "launchbar-inner" },
      error
        ? h("div", { class: "banner error", style: "flex:1" }, error)
        : h("div", { class: "command", title: "The exact command the UI runs" }, state.preview.command || "…"),
      h("div", { class: "estimate" }, est, h("br"), busy ? "a campaign is running" : "on this machine"),
      h(
        "button",
        {
          class: "btn",
          type: "button",
          disabled: !state.preview.command,
          onclick: () => copy(state.preview.command),
        },
        "Copy",
      ),
      h(
        "button",
        {
          class: "btn primary",
          type: "button",
          id: "launch",
          disabled: Boolean(error) || busy || !state.preview.command,
          onclick: launch,
        },
        state.form.action === "plan" ? "Plan campaign" : "Launch campaign",
      ),
    ),
  );
}

async function launch() {
  const button = document.getElementById("launch");
  if (button) button.disabled = true;
  try {
    await api("/api/campaigns", { method: "POST", body: state.form });
    toast("Campaign started");
    await refreshJobs();
    location.hash = "#/campaigns";
  } catch (e) {
    state.preview.error = e.message;
    renderLaunchBar();
  }
}

function setForm(key, value, rerender = false) {
  state.form[key] = value;
  if (rerender) renderIntake(false);
  else {
    renderLaunchBar();
    schedulePreview();
  }
}

function numberField(label, key, { min, max, step = 1, hint } = {}) {
  const id = `f-${key}`;
  const input = h("input", {
    id,
    type: "number",
    min,
    max,
    step,
    value: state.form[key] ?? "",
    oninput: (e) => {
      const raw = e.target.value;
      const value = raw === "" ? null : Number(raw);
      const bad = value !== null && (value < min || value > max);
      e.target.setAttribute("aria-invalid", String(bad));
      setForm(key, value);
    },
  });
  return h(
    "div",
    { class: "field" },
    h("label", { for: id }, label),
    input,
    hint ? h("span", { class: "hint" }, hint) : null,
  );
}

function segmented(key, choices) {
  return h(
    "div",
    { class: "segmented", role: "group" },
    choices.map(([value, label]) =>
      h(
        "button",
        {
          type: "button",
          class: state.form[key] === value ? "on" : "",
          "aria-pressed": String(state.form[key] === value),
          onclick: () => setForm(key, value, true),
        },
        label,
      ),
    ),
  );
}

function questionCard(opts) {
  const f = state.form;
  const presets = opts.presets.map((p) => {
    const [title, text] = PRESET_COPY[p.name] || [p.name, p.description];
    const selected = f.preset === p.name;
    return h(
      "label",
      { class: `choice${selected ? " selected" : ""}` },
      h("input", {
        type: "radio",
        name: "preset",
        value: p.name,
        checked: selected,
        onchange: () => {
          const keep = { action: f.action, workers: f.workers, hpc: f.hpc, gpu: f.gpu };
          state.form = { ...formFor(opts, p.name), ...keep };
          renderIntake(false);
        },
      }),
      h("span", { class: "choice-title" }, title),
      h("span", { class: "choice-desc" }, text),
      h(
        "span",
        { class: "choice-meta" },
        `${p.search} · ${p.defaults.population}×${p.defaults.generations + 1}`,
      ),
    );
  });
  const target = h(
    "select",
    {
      id: "f-target",
      onchange: (e) => setForm("target", e.target.value),
    },
    opts.targets.map((t) => h("option", { value: t, selected: f.target === t }, TARGET_COPY[t] || t)),
  );
  return h(
    "div",
    { class: "card stack" },
    h("div", {}, h("h2", {}, "1 · Question"), h("p", { class: "hint" }, "Which design space, which goal, at what temperature.")),
    h("div", { class: "choices" }, presets),
    h(
      "div",
      { class: "fields" },
      h(
        "div",
        { class: "field", style: "grid-column: span 2" },
        h("label", { for: "f-target" }, "Optimisation target"),
        target,
        h("span", { class: "hint" }, "Objectives and constraints of the search (never a single winner)."),
      ),
      numberField("Operating temperature (K)", "temperature_k", { min: 200, max: 400, step: 1 }),
    ),
  );
}

function screenCard() {
  return h(
    "div",
    { class: "card stack" },
    h(
      "div",
      {},
      h("h2", {}, "2 · Screen"),
      h("p", { class: "hint" }, "NSGA-II over the design space. Designs ≈ population × (generations + 1)."),
    ),
    h(
      "div",
      { class: "fields" },
      numberField("Population", "population", { min: 12, max: 512 }),
      numberField("Generations", "generations", { min: 1, max: 200 }),
      numberField("Monte Carlo samples", "n_samples", { min: 16, max: 4096, hint: "per design" }),
      numberField("Workers", "workers", { min: 1, max: 8, hint: "more than 2 barely helps" }),
    ),
  );
}

function finalistsCard(opts) {
  const f = state.form;
  const chosen = new Set(f.platforms || []);
  const checks = opts.platforms.map((p) =>
    h(
      "label",
      { class: "check" },
      h("input", {
        type: "checkbox",
        checked: chosen.has(p.key),
        onchange: (e) => {
          const next = new Set(state.form.platforms || []);
          if (e.target.checked) next.add(p.key);
          else next.delete(p.key);
          setForm("platforms", opts.platforms.map((x) => x.key).filter((k) => next.has(k)));
        },
      }),
      h(
        "span",
        {},
        h("span", { class: "name" }, p.key, " "),
        p.sourced ? pill("sourced", "ok") : pill("toy", "bad"),
        h("span", { class: "sub", style: "display:block" }, p.name),
      ),
    ),
  );
  return h(
    "div",
    { class: "card stack" },
    h(
      "div",
      {},
      h("h2", {}, "4 · Finalists"),
      h("p", { class: "hint" }, "Chosen from constrained Pareto fronts, with diversity across role assignments."),
    ),
    h(
      "div",
      { class: "fields" },
      numberField("Finalists", "top_k", { min: 1, max: 50 }),
      numberField("Per role assignment", "per_class", { min: 1, max: 10 }),
      numberField("Samples per finalist", "escalate_samples", { min: 16, max: 4096 }),
      h(
        "div",
        { class: "field" },
        h("span", { class: "field-label" }, "Selection"),
        segmented("mode", [
          ["pareto", "Pareto fronts"],
          ["rank", "One ranking"],
        ]),
      ),
    ),
    h(
      "div",
      { class: "field" },
      h("span", { class: "field-label" }, "Limit finalists to these platforms"),
      h("span", { class: "hint" }, "None ticked: any platform. Toy platforms rest on placeholders and crowd out sourced ones in mixed screens."),
      h("div", { class: "checks" }, checks),
    ),
  );
}

function resourcesCard(opts) {
  const f = state.form;
  const items = opts.resources.map((r) => {
    let control = null;
    let disabled = false;
    if (r === "CPU") control = pill("always", "ok");
    else if (r === "GPU") {
      control = h(
        "select",
        { "aria-label": "GPU", style: "width:auto", onchange: (e) => setForm("gpu", e.target.value) },
        [
          ["auto", "auto"],
          ["yes", "yes"],
          ["no", "no"],
        ].map(([v, l]) => h("option", { value: v, selected: f.gpu === v }, l)),
      );
    } else if (r === "HPC") {
      control = h(
        "label",
        { class: "switch" },
        h("input", { type: "checkbox", checked: f.hpc, onchange: (e) => setForm("hpc", e.target.checked) }),
        "available",
      );
    } else if (r === "lab / literature") control = pill("always", "data");
    else {
      disabled = true;
      control = pill(r.includes("QPU") ? "no backend" : "unused", "idle");
    }
    return h(
      "div",
      { class: `resource${disabled ? " disabled" : ""}` },
      h("div", { class: "resource-top" }, h("span", { class: "resource-name" }, r), control),
      h("span", { class: "hint" }, RESOURCE_COPY[r] || ""),
    );
  });
  return h(
    "div",
    { class: "card stack" },
    h(
      "div",
      {},
      h("h2", {}, "3 · Resources"),
      h("p", { class: "hint" }, "What the workload planner may route work to."),
    ),
    h("div", { class: "resources" }, items),
  );
}

function actionCard(opts) {
  const f = state.form;
  const reuse = opts.search_runs.length
    ? h(
        "details",
        {},
        h("summary", { class: "small" }, `Reuse an earlier screen instead (${opts.search_runs.length} available)`),
        h(
          "div",
          { class: "stack", style: "margin-top:10px;gap:6px" },
          opts.search_runs.slice(0, 12).map((id) =>
            h(
              "label",
              { class: "check" },
              h("input", {
                type: "checkbox",
                checked: f.reuse_runs.includes(id),
                onchange: (e) => {
                  const next = new Set(state.form.reuse_runs);
                  if (e.target.checked) next.add(id);
                  else next.delete(id);
                  setForm("reuse_runs", [...next]);
                },
              }),
              h("span", { class: "mono small" }, id),
            ),
          ),
        ),
      )
    : null;
  return h(
    "div",
    { class: "card stack" },
    h("div", {}, h("h2", {}, "5 · Action")),
    segmented("action", [
      ["run", "Run: screen, dossiers and local resolvers"],
      ["plan", "Plan only: no resolver runs"],
    ]),
    h(
      "p",
      { class: "hint" },
      f.action === "run"
        ? "Local resolvers run on this machine: circuit-level QEC (Stim), CCE bath limits, layout verification. Cluster and QPU work is only planned."
        : "Screen, Pareto selection, dossiers and the workload plan; run the escalation later from the campaign page.",
    ),
    reuse,
  );
}

async function renderIntake(fetchOptions = true) {
  state.view = "intake";
  const opts = fetchOptions ? await options(true) : state.options;
  if (!state.form) state.form = formFor(opts, "smoke");
  const head = h(
    "div",
    { class: "page-head" },
    h(
      "div",
      {},
      h("h1", {}, "New campaign"),
      h(
        "p",
        { class: "lede" },
        "Describe the question. The engine screens the design space, picks finalists from Pareto fronts and escalates each one to the computation its evidence lacks; the rest is listed as jobs or data needs.",
      ),
    ),
  );
  main.replaceChildren(
    head,
    h(
      "div",
      { class: "stack" },
      questionCard(opts),
      h("div", { class: "grid-2" }, screenCard(), resourcesCard(opts)),
      finalistsCard(opts),
      actionCard(opts),
    ),
    h("div", { class: "launchbar", id: "launchbar" }),
  );
  renderLaunchBar();
  schedulePreview();
}

/* ------------------------------------------------------------------ campaigns */
function jobsCard(jobs) {
  const shown = jobs.slice(0, 4);
  if (!shown.length) return h("div", { id: "jobs-card" });
  const items = shown.map((job) => {
    const [cls, label] = JOB_STATUS[job.status] || ["idle", job.status];
    const active = job.status === "running" || job.status === "failed";
    const log = active
      ? h("pre", { class: "log mono" }, job.log.lines.join("\n") || "starting…")
      : null;
    const hidden = job.log.rejected_proposals
      ? h("span", { class: "hint" }, `${job.log.rejected_proposals.toLocaleString()} rejected proposals not shown`)
      : null;
    return h(
      "div",
      { class: "job" },
      h(
        "div",
        { class: "row" },
        pill(label, cls),
        h("span", { class: "small muted" }, `started ${when(job.started)}`),
        job.finished ? h("span", { class: "small muted" }, `· ended ${when(job.finished)}`) : null,
        h("span", { class: "spacer" }),
        job.status === "running"
          ? h(
              "button",
              {
                class: "btn small",
                type: "button",
                onclick: async () => {
                  await api(`/api/jobs/${job.id}/cancel`, { method: "POST" });
                  await refreshJobs();
                  renderCampaigns();
                },
              },
              "Cancel",
            )
          : null,
        job.run_id
          ? h("a", { class: "btn small primary", href: `#/run/${job.run_id}/plan` }, "Open results")
          : null,
      ),
      h("code", { class: "command-line small" }, job.command),
      log,
      hidden,
    );
  });
  const card = h(
    "div",
    { class: "card", id: "jobs-card" },
    h("div", { class: "card-head" }, h("h2", {}, "Jobs"), h("span", { class: "hint" }, "one campaign runs at a time")),
    items,
  );
  for (const pre of card.querySelectorAll("pre.log")) queueMicrotask(() => (pre.scrollTop = pre.scrollHeight));
  return card;
}

async function renderCampaigns() {
  state.view = "campaigns";
  const [jobs, campaigns] = await Promise.all([api("/api/jobs"), api("/api/campaigns")]);
  state.jobs = jobs;
  const rows = campaigns.map((c) =>
    h(
      "tr",
      {
        class: "clickable",
        tabindex: 0,
        onclick: () => (location.hash = `#/run/${c.id}/plan`),
        onkeydown: (e) => {
          if (e.key === "Enter") location.hash = `#/run/${c.id}/plan`;
        },
      },
      h("td", {}, when(c.created)),
      h("td", {}, h("span", { class: "design-name" }, c.name, h("span", { class: "sub" }, c.description))),
      h("td", {}, pill(c.action === "run" ? "run" : "plan only", c.action === "run" ? "ok" : "accent")),
      h("td", { class: "num" }, fmt(c.screen.evaluated)),
      h("td", { class: "num" }, fmt(c.screen.unique)),
      h("td", { class: "num" }, fmt(c.screen.feasible)),
      h("td", { class: "num" }, c.finalists),
      h("td", { class: "num" }, fmt(c.best_circuit_threshold_scale)),
      h("td", {}, c.contains_toy ? pill("contains toy", "bad") : pill("no toy inputs", "ok")),
    ),
  );
  const table = campaigns.length
    ? h(
        "div",
        { class: "table-wrap" },
        h(
          "table",
          {},
          h(
            "thead",
            {},
            h(
              "tr",
              {},
              h("th", {}, "Created"),
              h("th", {}, "Campaign"),
              h("th", {}, "Kind"),
              h("th", { class: "num" }, "Evaluations"),
              h("th", { class: "num" }, "Unique"),
              h("th", { class: "num" }, "Feasible"),
              h("th", { class: "num" }, "Finalists"),
              h("th", { class: "num", title: "> 1: below threshold; < 1: errors must shrink by its inverse" }, "Best circuit threshold scale"),
              h("th", {}, "Evidence"),
            ),
          ),
          h("tbody", {}, rows),
        ),
      )
    : h(
        "div",
        { class: "card empty" },
        h("p", {}, "No campaigns yet."),
        h("p", { style: "margin-top:10px" }, h("a", { class: "btn primary", href: "#/new" }, "Start one")),
      );
  main.replaceChildren(
    h(
      "div",
      { class: "page-head" },
      h("div", {}, h("h1", {}, "Campaigns"), h("p", { class: "lede" }, "Runs recorded in the results directory, newest first.")),
      h("a", { class: "btn primary", href: "#/new" }, "New campaign"),
    ),
    h("div", { class: "stack" }, jobsCard(jobs), table),
  );
}

/* ------------------------------------------------------------------ one campaign */
async function loadRun(id, refresh = false) {
  if (!state.runs.has(id) || refresh) state.runs.set(id, await api(`/api/runs/${encodeURIComponent(id)}`));
  return state.runs.get(id);
}

function bestScale(run) {
  const values = (run.finalists || [])
    .map((f) => f.metrics && f.metrics.circuit_threshold_scale)
    .filter((v) => typeof v === "number" && Number.isFinite(v));
  return values.length ? Math.max(...values) : null;
}

async function escalate(run) {
  const c = run.campaign || {};
  const presets = (state.options?.presets || []).map((p) => p.name);
  const body = {
    preset: presets.includes(c.name) ? c.name : "room_temperature",
    action: "run",
    top_k: c.select?.top_k,
    per_class: c.select?.per_class,
    mode: c.select?.mode,
    platforms: c.select?.platforms || [],
    escalate_samples: c.escalate?.n_samples,
    gpu: c.resources?.gpu || "auto",
    hpc: Boolean(c.resources?.hpc),
    reuse_runs: run.screen_run_ids,
  };
  try {
    await api("/api/campaigns", { method: "POST", body });
    toast("Escalation started");
    await refreshJobs();
    location.hash = "#/campaigns";
  } catch (e) {
    toast(e.message);
  }
}

async function renderRun(id, sub) {
  state.view = "run";
  await options();
  const run = await loadRun(id);
  const title = `${run.campaign?.name || "campaign"} campaign`;
  const stats = [
    [fmt(run.screen?.evaluated), "evaluations"],
    [fmt(run.screen?.unique), "unique designs"],
    [fmt(run.screen?.feasible), "feasible (all hard constraints)"],
    [String((run.finalists || []).length), "finalists"],
    [fmt(bestScale(run)), "best circuit threshold scale"],
  ].map(([v, l]) => h("div", { class: "stat" }, h("div", { class: "stat-value" }, v), h("div", { class: "stat-label" }, l)));
  const tabs = [
    ["plan", "Workload plan"],
    ["evidence", "Evidence"],
    ["report", "Report"],
  ].map(([key, label]) =>
    h("a", { href: `#/run/${id}/${key}`, class: sub === key ? "active" : "" }, label),
  );
  const canEscalate = run.action === "plan" && (run.screen_run_ids || []).length > 0;
  let body;
  if (sub === "evidence") body = renderEvidence(run);
  else if (sub === "report") body = h("pre", { class: "report mono" }, run.report || "No report.");
  else body = renderPlan(run);
  main.replaceChildren(
    h("div", { class: "crumbs" }, h("a", { href: "#/campaigns" }, "Campaigns"), " / ", run.id),
    h(
      "div",
      { class: "page-head" },
      h(
        "div",
        {},
        h("h1", {}, title, " ", pill(run.action === "run" ? "run" : "plan only", run.action === "run" ? "ok" : "accent")),
        h("p", { class: "lede" }, `${run.campaign?.description || ""} · ${when(run.created)}`),
      ),
      canEscalate
        ? h(
            "button",
            { class: "btn primary", type: "button", onclick: () => escalate(run) },
            "Run the escalation on this screen",
          )
        : null,
    ),
    run.contains_toy
      ? h(
          "div",
          { class: "banner toy" },
          h("strong", {}, "TOY / NOT EXPERIMENTAL DATA"),
          h("span", {}, "The finalists rest partly on toy inputs; each dossier shows which aspects are sourced, computed or toy."),
        )
      : null,
    h("div", { class: "stats" }, stats),
    h("nav", { class: "subtabs", "aria-label": "Campaign views" }, tabs),
    body,
  );
}

/* ------------------------------------------------------------------ plan view */
function renderPlan(run) {
  const tasks = run.tasks || [];
  const reps = state.options.representations;
  const ress = state.options.resources;
  const finalists = (run.finalists || []).length;
  const aspects = new Set(tasks.flatMap((t) => t.aspects || []));
  const byStatus = (pred) => tasks.filter((t) => pred(taskStatus(t.status)[0])).length;
  const flow = h(
    "div",
    { class: "flow", "aria-label": "Data to resources" },
    flowStep("Data", "Provenance", "database structures (OPTIMADE), literature values, toy placeholders"),
    h("div", { class: "flow-arrow" }, "→"),
    flowStep("Problem extraction", `${aspects.size} open aspects`, `critical gaps of ${finalists} finalists`),
    h("div", { class: "flow-arrow" }, "→"),
    flowStep("Representation", `${new Set(tasks.map((t) => t.representation)).size} kinds`, [...new Set(tasks.map((t) => t.representation))].join(" · ")),
    h("div", { class: "flow-arrow" }, "→"),
    flowStep(
      "Workload planner",
      `${tasks.length} tasks`,
      `${byStatus((c) => c === "ok")} here · ${byStatus((c) => c === "info" || c === "warn")} elsewhere · ${byStatus((c) => c === "data")} data`,
    ),
    h("div", { class: "flow-arrow" }, "→"),
    flowStep("Resources", `${new Set(tasks.map((t) => t.resource)).size} of ${ress.length}`, "CPU · GPU · HPC · accelerator · QPU · lab"),
  );
  const head = h(
    "thead",
    {},
    h(
      "tr",
      {},
      h("th", {}, "Representation ↓ / resource →"),
      ress.map((r) =>
        h("th", {}, r, h("span", { class: "count" }, `${tasks.filter((t) => t.resource === r).length || ""}`)),
      ),
    ),
  );
  const rows = reps.map((rep) =>
    h(
      "tr",
      {},
      h("th", { scope: "row" }, rep),
      ress.map((res) => {
        const here = tasks.filter((t) => t.representation === rep && t.resource === res);
        return h("td", { class: here.length ? "" : "empty-cell" }, here.map((t) => taskCard(run, t)));
      }),
    ),
  );
  const legend = h(
    "div",
    { class: "legend" },
    [
      ["ok", "runs here"],
      ["info", "job to submit"],
      ["warn", "needs a cluster or GPU"],
      ["data", "needs data"],
      ["idle", "no backend yet"],
      ["bad", "unavailable here"],
    ].map(([cls, label]) => pill(label, cls)),
  );
  return h(
    "div",
    {},
    flow,
    h("div", { class: "table-wrap" }, h("table", { class: "plan-grid" }, head, h("tbody", {}, rows))),
    legend,
  );
}

function flowStep(title, big, detail) {
  return h(
    "div",
    { class: "flow-step" },
    h("h3", {}, title),
    h("div", { class: "big" }, big),
    h("div", { class: "hint" }, detail),
  );
}

function shortTitle(task) {
  // "circuit-level QEC: Stim + ..." -> "circuit-level QEC"; the drawer shows the full title
  const title = task.title || task.resolver;
  return title.split(/[:(]/)[0].trim() || title;
}

function taskCard(run, task) {
  const [cls, label] = taskStatus(task.status);
  return h(
    "button",
    { class: `task s-${cls}`, type: "button", onclick: () => openTask(run, task) },
    h("span", { class: "task-title", title: task.title }, shortTitle(task)),
    h(
      "span",
      { class: "task-meta" },
      pill(label, cls),
      h("span", {}, `${(task.designs || []).length} designs`),
    ),
  );
}

function openTask(run, task) {
  const [cls, label] = taskStatus(task.status);
  const outcomes = (task.designs || []).map((design) => {
    const text = task.outcome && task.outcome[design];
    return h(
      "div",
      { class: "outcome" },
      h("span", { class: "who" }, design),
      text || (run.executed ? "No result." : "Not run: this campaign was a plan."),
    );
  });
  const cluster = Boolean(task.experiment);
  openDrawer(
    task.title || task.resolver,
    h(
      "div",
      { class: "row" },
      pill(label, cls),
      h("span", { class: "chip" }, task.representation),
      h("span", { class: "chip" }, task.resource),
    ),
    h("p", { class: "muted" }, STATUS_HELP[task.status] || ""),
    cluster
      ? h(
          "div",
          {},
          h(
            "button",
            { class: "btn primary", type: "button", onclick: () => writeScript(run, task) },
            task.resource === "HPC" ? "Write the job script" : "Write the cluster job script (GPU)",
          ),
          h(
            "p",
            { class: "hint", style: "margin-top:6px" },
            `SLURM experiment ${task.experiment}: writes an sbatch file under the results directory. Nothing is submitted.`,
          ),
        )
      : null,
    section("Closes these gaps", h("div", { class: "chips" }, (task.aspects || []).map((a) => h("span", { class: "chip" }, a)))),
    section("Cost", h("p", {}, task.cost || "—")),
    task.command ? section("Command", commandLine(task.command)) : null,
    section(`Designs (${(task.designs || []).length})`, outcomes),
  );
}

async function writeScript(run, task) {
  try {
    const out = await api(`/api/runs/${encodeURIComponent(run.id)}/tasks/${task.resolver}/script`, {
      method: "POST",
    });
    openModal(
      `Job script · ${out.experiment}`,
      h(
        "div",
        { class: "banner info" },
        h("strong", {}, "Not submitted."),
        h("span", {}, "Review the script, copy it to the cluster and submit it yourself."),
      ),
      h(
        "dl",
        { class: "kv" },
        h("dt", {}, "File"),
        h("dd", { class: "mono small" }, out.path),
        h("dt", {}, "Experiment"),
        h("dd", {}, out.experiment, " ", pill(out.status, out.status === "ready" ? "ok" : "warn")),
        out.notes.length ? [h("dt", {}, "Notes"), h("dd", {}, h("ul", { style: "margin:0;padding-left:18px" }, out.notes.map((n) => h("li", {}, n))))] : null,
      ),
      section("Submit with", commandLine(out.submit)),
      section("Script", h("pre", { class: "script mono" }, out.script)),
    );
  } catch (e) {
    toast(e.message);
  }
}

/* ------------------------------------------------------------------ evidence view */
const COLUMNS = [
  { key: "label", label: "Design" },
  { key: "front", label: "Front", num: true, title: "Constrained Pareto front of the screen (0 = best)" },
  { key: "p_eff_over_threshold", label: "p_eff / threshold", num: true, title: "Toy surface-code law: 1 = at threshold, lower is better" },
  { key: "circuit_threshold_scale", label: "Circuit threshold scale", num: true, title: "Stim + PyMatching: > 1 below threshold; < 1 every error rate must shrink by its inverse" },
  { key: "layout_p_eff_over_threshold", label: "With best lattice", num: true, title: "p_eff / threshold with layout crosstalk on the best lattice" },
  { key: "bath_T2_s", label: "¹³C-bath T2", num: true, title: "Nuclear-spin-bath limit by CCE on the database structure" },
  { key: "fraction", label: "Evidence", num: true, title: "Share of critical aspects that are sourced, computed or a design choice" },
];

function finalistRows(run) {
  return (run.finalists || []).map((f, i) => ({
    index: i + 1,
    label: f.label,
    candidate: f.candidate_name,
    front: f.front,
    p_eff_over_threshold: f.metrics?.p_eff_over_threshold,
    circuit_threshold_scale: f.metrics?.circuit_threshold_scale,
    layout_p_eff_over_threshold: f.metrics?.layout_p_eff_over_threshold,
    bath_T2_s: f.metrics?.bath_T2_s,
    fraction: f.metrics?.score,
    score: f.score || {},
    finalist: f,
  }));
}

function renderEvidence(run) {
  const rows = finalistRows(run);
  const { key, dir } = state.sort;
  rows.sort((a, b) => {
    const x = a[key];
    const y = b[key];
    const missing = (v) => v === null || v === undefined || (typeof v === "number" && !Number.isFinite(v));
    if (missing(x) && missing(y)) return a.index - b.index;
    if (missing(x)) return 1;
    if (missing(y)) return -1;
    return (x < y ? -1 : x > y ? 1 : 0) * dir;
  });
  const head = h(
    "tr",
    {},
    COLUMNS.map((c) =>
      h(
        "th",
        {
          class: `sortable${c.num ? " num" : ""}`,
          title: c.title,
          "aria-sort": state.sort.key === c.key ? (dir > 0 ? "ascending" : "descending") : "none",
          onclick: () => {
            state.sort = { key: c.key, dir: state.sort.key === c.key ? -state.sort.dir : 1 };
            renderRun(run.id, "evidence");
          },
        },
        c.label,
        state.sort.key === c.key ? (dir > 0 ? " ↑" : " ↓") : "",
      ),
    ),
  );
  const body = rows.map((r) =>
    h(
      "tr",
      {
        class: "clickable",
        tabindex: 0,
        onclick: () => openDossier(run, r),
        onkeydown: (e) => {
          if (e.key === "Enter") openDossier(run, r);
        },
      },
      h("td", {}, h("span", { class: "design-name" }, r.label)),
      h("td", { class: "num" }, fmt(r.front)),
      h("td", { class: "num" }, fmt(r.p_eff_over_threshold)),
      h("td", { class: "num" }, fmt(r.circuit_threshold_scale)),
      h("td", { class: "num" }, fmt(r.layout_p_eff_over_threshold)),
      h("td", { class: "num" }, r.bath_T2_s == null ? "—" : `${fmt(r.bath_T2_s * 1e3)} ms`),
      h(
        "td",
        { class: "num" },
        h(
          "div",
          { class: "score" },
          h("div", { class: "bar" }, h("span", { style: `width:${Math.round(100 * (r.fraction || 0))}%` })),
          h("span", {}, r.fraction == null ? "—" : `${Math.round(100 * r.fraction)} %`),
        ),
      ),
    ),
  );
  const needs = run.data_needs || [];
  const finalists = Math.max(1, (run.finalists || []).length);
  const needsCard = h(
    "div",
    { class: "card" },
    h(
      "div",
      { class: "card-head" },
      h("h2", {}, "Data needs"),
      h("span", { class: "hint" }, "gaps only a measurement or a literature value can close"),
    ),
    needs.length
      ? h(
          "div",
          { class: "needs" },
          needs.map((n) =>
            h(
              "div",
              { class: "need" },
              h("span", {}, n.title),
              h("div", { class: "bar" }, h("span", { style: `width:${Math.round((100 * n.designs) / finalists)}%` })),
              h("span", { class: "num small muted" }, `${n.designs}/${finalists}`),
            ),
          ),
        )
      : h("p", { class: "muted" }, "None recorded."),
  );
  return h(
    "div",
    { class: "stack" },
    h("div", { class: "table-wrap" }, h("table", {}, h("thead", {}, head), h("tbody", {}, body))),
    h("p", { class: "hint" }, "Click a design for its dossier. Rankings are trade-offs, not a winner; every number inherits the evidence status of its inputs."),
    needsCard,
  );
}

function dossierContent(run, row, dossier) {
  const s = dossier.score || {};
  const filter = state.dossierFilter;
  const weak = new Set(["toy", "missing", "heuristic"]);
  const aspects = (dossier.aspects || []).filter((a) => {
    if (filter === "critical") return a.critical;
    if (filter === "gaps") return a.critical && weak.has(a.status);
    return true;
  });
  const layers = [];
  for (const a of aspects) {
    let layer = layers.find((l) => l.name === a.layer);
    if (!layer) {
      layer = { name: a.layer, items: [] };
      layers.push(layer);
    }
    layer.items.push(a);
  }
  const results = (run.tasks || [])
    .filter((t) => t.outcome && t.outcome[row.label])
    .map((t) => h("div", { class: "outcome" }, h("span", { class: "who" }, t.title || t.resolver), t.outcome[row.label]));
  const filterButtons = [
    ["all", "All aspects"],
    ["critical", "Critical"],
    ["gaps", "Critical gaps"],
  ].map(([value, label]) =>
    h(
      "button",
      {
        type: "button",
        class: filter === value ? "on" : "",
        "aria-pressed": String(filter === value),
        onclick: () => {
          state.dossierFilter = value;
          setDrawerBody(dossierContent(run, row, dossier));
        },
      },
      label,
    ),
  );
  return [
    h("p", { class: "muted" }, dossier.name),
    h(
      "div",
      { class: "stats", style: "margin:0" },
      h("div", { class: "stat" }, h("div", { class: "stat-value" }, `${s.good ?? "—"}/${s.critical ?? "—"}`), h("div", { class: "stat-label" }, "critical aspects with evidence")),
      h("div", { class: "stat" }, h("div", { class: "stat-value" }, String(s.toy ?? "—")), h("div", { class: "stat-label" }, "toy")),
      h("div", { class: "stat" }, h("div", { class: "stat-value" }, String(s.missing ?? "—")), h("div", { class: "stat-label" }, "missing")),
    ),
    results.length ? section("Escalation results", results) : null,
    h("div", { class: "segmented", role: "group" }, filterButtons),
    layers.length
      ? layers.map((l) =>
          h(
            "div",
            { class: "layer" },
            h("h3", {}, l.name),
            l.items.map((a) =>
              h(
                "div",
                { class: "aspect" },
                h("div", {}, pill(a.status, ASPECT_STATUS[a.status] || "idle")),
                h(
                  "div",
                  {},
                  h("div", { class: "aspect-title" }, a.title, a.critical ? h("span", { class: "crit" }, "critical") : null),
                  a.value ? h("div", { class: "aspect-value" }, a.value) : null,
                  a.source || a.impact ? h("div", { class: "aspect-source" }, a.source || a.impact) : null,
                ),
              ),
            ),
          ),
        )
      : h("p", { class: "muted" }, "Nothing to show for this filter."),
  ];
}

async function openDossier(run, row) {
  openDrawer(row.label, h("p", { class: "loading" }, "Loading dossier…"));
  try {
    const dossier = await api(`/api/runs/${encodeURIComponent(run.id)}/dossiers/${row.index}`);
    setDrawerBody(dossierContent(run, row, dossier));
  } catch (e) {
    setDrawerBody(errorBanner(`No dossier: ${e.message}`));
  }
}

/* ------------------------------------------------------------------ decision engine */
const DOMAINS = [
  ["processor", "Processor design", "Quantum hardware R&D: which qubit architecture to build."],
  ["security", "Security services", "Quantum-safe readiness, key material, threat detection."],
  ["compute", "Compute", "Optimisation and linear algebra routed to CPU, GPU or QPU."],
];

const ROUTE_STATUS = {
  available: ["ok", "available"],
  "within the campaign": ["info", "inside the campaign"],
  "needs HPC": ["warn", "needs a cluster"],
  "needs data": ["data", "needs data"],
  "not needed": ["idle", "not needed"],
  "not applicable": ["idle", "not applicable"],
  "no backend": ["idle", "no backend"],
  infeasible: ["bad", "infeasible"],
  refused: ["bad", "refused"],
  "unavailable here": ["bad", "unavailable here"],
};

const RUN_STATUS = { running: ["info", "Running"], finished: ["ok", "Finished"], failed: ["bad", "Failed"] };

const HEADLINES = {
  "compute.maxcut": (r) =>
    r.expectation !== undefined
      ? [["⟨C⟩ / C*", fmt(r.ratio)], ["P(optimal cut)", fmt(r.p_optimal)], ["amplitudes simulated", fmt(r.amplitudes)]]
      : [["cut", fmt(r.cut)], ["approximation ratio", fmt(r.ratio)], ["reference", r.reference]],
  "compute.linsolve": (r) => [["relative residual", fmt(r["relative residual"])], ["GFLOP/s", fmt(r["GFLOP/s"])], ["device", r.device]],
  "security.pqc": (r) => [["verdict", r.verdict], ["margin", `${fmt(r["margin (years)"])} years`], ["replace with", r.recommendation]],
  "security.keys": (r) => [["health tests passed", `${r.passed} of ${r.of}`], ["bits drawn", fmt(r.bits)], ["SHA-256 fingerprint", `${String(r["sha256 fingerprint"]).slice(0, 16)}…`]],
  "security.anomaly": (r) => [["ROC AUC", fmt(r["ROC AUC"])], ["precision at k", fmt(r["precision at k"])], ["device", r.device]],
};

const HEADLINE_KEYS = {
  "compute.maxcut": ["cut", "ratio", "reference", "p_optimal", "amplitudes", "expectation"],
  "compute.linsolve": ["relative residual", "GFLOP/s", "device"],
  "security.pqc": ["verdict", "margin (years)", "recommendation"],
  "security.keys": ["passed", "of", "bits"],
  "security.anomaly": ["ROC AUC", "precision at k", "device"],
};

const engine = { catalog: null, selected: null, params: {}, decision: null, error: "", run: null, runPoll: null, decideTimer: null, deciding: false, recent: [] };

function fmtSeconds(s) {
  if (s === null || s === undefined || !Number.isFinite(s)) return "—";
  if (s < 1e-3) return "< 1 ms";
  if (s < 1) return `${Math.round(s * 1e3)} ms`;
  if (s < 120) return `${s.toFixed(1)} s`;
  return `${Math.round(s / 60)} min`;
}

function fmtValue(v) {
  if (typeof v === "boolean") return v ? "yes" : "no";
  if (typeof v === "number") return fmt(v, 4);
  if (Array.isArray(v)) return v.map((x) => (typeof x === "number" ? fmt(x, 3) : String(x))).join(", ");
  return v === null || v === undefined ? "—" : String(v);
}

function envStrip(env) {
  const items = [
    ["CPU", `${env.cpu_cores} cores`, "ok"],
    ["GPU", env.gpu ? env.gpu_name || env.gpu : "none found", env.gpu ? "ok" : "idle"],
    ["HPC", env.hpc ? "SLURM found" : "no cluster here", env.hpc ? "ok" : "idle"],
    ["Specialized accelerator", "none", "idle"],
    ["External QPU", env.qpu_backends.length ? env.qpu_backends.join(", ") : "no connector", "idle"],
    ["TSGP QPU", "no backend yet", "idle"],
    ["QPU emulator", "classical simulation, ≤ 18 qubits", "info"],
  ];
  return h(
    "div",
    { class: "env", "aria-label": "Resources on this machine" },
    items.map(([name, text, cls]) =>
      h("div", { class: `env-item s-${cls}` }, h("span", { class: "env-name" }, name), h("span", { class: "env-text" }, text)),
    ),
  );
}

function catalogView(cat) {
  return h(
    "div",
    { class: "catalog" },
    DOMAINS.map(([key, title, text]) =>
      h(
        "div",
        { class: "domain" },
        h("h3", {}, title),
        h("p", { class: "hint" }, text),
        cat.usecases
          .filter((u) => u.domain === key)
          .map((u) =>
            h(
              "a",
              { class: `usecase${engine.selected === u.id ? " selected" : ""}`, href: `#/engine/${u.id}` },
              h("span", { class: "usecase-title" }, u.title),
              h("span", { class: "usecase-summary" }, u.summary),
              h(
                "span",
                { class: "chips" },
                h("span", { class: "chip" }, u.representation),
                u.synthetic_data ? h("span", { class: "chip" }, "synthetic input") : null,
              ),
            ),
          ),
      ),
    ),
  );
}

function paramField(spec) {
  const id = `e-${spec.name}`;
  const value = engine.params[spec.name] ?? spec.default;
  let input;
  if (spec.kind === "choice") {
    input = h(
      "select",
      { id, onchange: (e) => setParam(spec.name, e.target.value) },
      spec.choices.map((c) => h("option", { value: c, selected: c === value }, c)),
    );
  } else if (spec.kind === "bool") {
    input = h(
      "label",
      { class: "switch" },
      h("input", { id, type: "checkbox", checked: Boolean(value), onchange: (e) => setParam(spec.name, e.target.checked) }),
      "yes",
    );
  } else {
    input = h("input", {
      id,
      type: "number",
      min: spec.minimum,
      max: spec.maximum,
      step: spec.kind === "int" ? 1 : "any",
      value,
      oninput: (e) => setParam(spec.name, e.target.value === "" ? null : Number(e.target.value)),
    });
  }
  return h(
    "div",
    { class: "field" },
    h("label", { for: id }, spec.label, spec.unit ? ` (${spec.unit})` : ""),
    input,
    spec.help ? h("span", { class: "hint" }, spec.help) : null,
  );
}

function setParam(name, value) {
  engine.params[name] = value;
  clearTimeout(engine.decideTimer);
  engine.decideTimer = setTimeout(decideNow, 450);
}

async function decideNow() {
  const uc = selectedUseCase();
  if (!uc) return;
  engine.deciding = true;
  renderDecisionArea();
  try {
    engine.decision = await api("/api/engine/decide", { method: "POST", body: { usecase: uc.id, params: engine.params } });
    engine.error = "";
  } catch (e) {
    engine.decision = null;
    engine.error = e.message;
  }
  engine.deciding = false;
  renderDecisionArea();
}

function selectedUseCase() {
  return engine.catalog?.usecases.find((u) => u.id === engine.selected) || null;
}

function decisionFlow(uc, d) {
  const chosen = d.routes.find((r) => r.id === d.chosen);
  const profile = Object.entries(d.profile).filter(([k]) => k !== "problem");
  const eligible = d.routes.filter((r) => r.eligible).length;
  const quantum = d.routes.filter((r) => r.quantum).length;
  const arrow = () => h("div", { class: "flow-arrow" }, "→");
  return h(
    "div",
    { class: "flow" },
    flowStep("Request", uc.title, Object.entries(d.params).map(([k, v]) => `${k} = ${fmtValue(v)}`).join(" · ")),
    arrow(),
    flowStep("Problem extraction", d.profile.problem || "—", profile.map(([k, v]) => `${k}: ${fmtValue(v)}`).join(" · ")),
    arrow(),
    flowStep("Representation", d.representation, "category of the TSGP diagram"),
    arrow(),
    flowStep("Workload planner", `${d.routes.length} routes`, `${eligible} eligible · ${quantum} quantum`),
    arrow(),
    flowStep("Decision", chosen ? chosen.resource : "refused", chosen ? chosen.method : "no route can serve this request"),
  );
}

function routesTable(uc, d) {
  const rows = d.routes.map((r) => {
    const [cls, label] = ROUTE_STATUS[r.status] || ["idle", r.status];
    const isChosen = r.id === d.chosen;
    const demo = r.emulates && r.status === "available";
    return h(
      "tr",
      { class: isChosen ? "chosen" : r.eligible ? "" : "muted" },
      h(
        "td",
        {},
        h("span", { class: "res" }, r.resource),
        r.emulates
          ? h("span", { class: "chip warn" }, `emulates ${r.emulates}`)
          : r.quantum
            ? h("span", { class: "chip" }, "QPU route")
            : null,
      ),
      h("td", {}, h("span", { class: "method" }, r.method), r.citation ? h("span", { class: "sub cite" }, r.citation) : null),
      h("td", {}, pill(label, cls)),
      h("td", { class: "num" }, fmtSeconds(r.seconds)),
      h("td", { class: "num" }, r.quality === null || r.quality === undefined ? "—" : fmt(r.quality)),
      h(
        "td",
        {},
        h("span", { class: "evidence" }, r.seconds === null && r.quality === null ? "—" : r.evidence),
        r.note ? h("span", { class: "sub" }, r.note) : null,
      ),
      h(
        "td",
        {},
        isChosen ? pill("chosen", "accent") : r.eligible ? pill("eligible", "ok") : h("span", { class: "reason" }, r.reason),
        demo
          ? h(
              "button",
              { class: "btn small demo-btn", type: "button", onclick: () => startRun(uc, r.id) },
              "Run as demonstration",
            )
          : null,
      ),
    );
  });
  return h(
    "div",
    { class: "table-wrap" },
    h(
      "table",
      { class: "routes" },
      h(
        "thead",
        {},
        h(
          "tr",
          {},
          h("th", {}, "Resource"),
          h("th", {}, "Method"),
          h("th", {}, "Status"),
          h("th", { class: "num" }, "Est. time"),
          h("th", { class: "num", title: uc.quality_label }, "Est. quality"),
          h("th", {}, "Evidence"),
          h("th", {}, "Decision"),
        ),
      ),
      h("tbody", {}, rows),
    ),
  );
}

function resultView(uc) {
  const run = engine.run;
  if (!run || run.usecase !== uc.id) return null;
  const [cls, label] = RUN_STATUS[run.status] || ["idle", run.status];
  const route = (run.decision?.routes || []).find((r) => r.id === run.route);
  const result = run.result || {};
  const headline = run.status === "finished" && HEADLINES[uc.id] ? HEADLINES[uc.id](result) : [];
  const skip = new Set(["seconds", ...(run.status === "finished" ? HEADLINE_KEYS[uc.id] || [] : [])]);
  const details = Object.entries(result).filter(([k]) => !skip.has(k));
  return h(
    "div",
    { class: "card stack", id: "engine-result" },
    h(
      "div",
      { class: "card-head" },
      h("h2", {}, "Result"),
      h("span", { class: "row" }, pill(label, cls), h("span", { class: "hint" }, `${run.method} · ${run.resource}`)),
    ),
    run.emulated
      ? h(
          "div",
          { class: "banner toy" },
          h("strong", {}, "Emulation."),
          h("span", {}, "A classical simulation on this machine's CPU of what a QPU would run. Not a QPU result."),
        )
      : null,
    uc.synthetic_data ? h("div", { class: "banner info" }, h("strong", {}, "Synthetic input."), h("span", {}, "Generated for the demonstration (TOY).")) : null,
    run.status === "running" ? h("p", { class: "loading" }, "Running…") : null,
    run.status === "failed" ? errorBanner(run.error || "the run failed") : null,
    headline.length
      ? h(
          "div",
          { class: "headline" },
          headline.map(([k, v]) => h("div", { class: "stat" }, h("div", { class: "stat-value small-value" }, fmtValue(v)), h("div", { class: "stat-label" }, k))),
        )
      : null,
    run.status === "finished"
      ? h(
          "dl",
          { class: "kv" },
          h("dt", {}, "time"),
          h("dd", {}, `measured ${fmtSeconds(result.seconds)} · estimated ${fmtSeconds(route?.seconds)}`),
          details.map(([k, v]) =>
            v && typeof v === "object" && !Array.isArray(v)
              ? [h("dt", {}, k), h("dd", {}, h("dl", { class: "kv inner" }, Object.entries(v).map(([a, b]) => [h("dt", {}, a), h("dd", {}, fmtValue(b))])))]
              : [h("dt", {}, k), h("dd", {}, fmtValue(v))],
          ),
        )
      : null,
    h("p", { class: "hint mono" }, `record: results/engine/runs/${run.id}.json`),
  );
}

function recentRunsView() {
  if (!engine.recent.length) return null;
  const rows = engine.recent.slice(0, 8).map((r) => {
    const [cls, label] = RUN_STATUS[r.status] || ["idle", r.status];
    return h(
      "tr",
      {},
      h("td", {}, when(r.started)),
      h("td", {}, r.title),
      h("td", {}, r.method, r.emulated ? h("span", { class: "chip warn" }, "emulated") : null),
      h("td", {}, r.resource),
      h("td", {}, pill(label, cls)),
      h("td", { class: "num" }, fmtSeconds(r.result?.seconds)),
    );
  });
  return h(
    "div",
    { class: "stack" },
    h("h3", {}, "Recent runs"),
    h(
      "div",
      { class: "table-wrap" },
      h(
        "table",
        {},
        h("thead", {}, h("tr", {}, h("th", {}, "Started"), h("th", {}, "Use case"), h("th", {}, "Route"), h("th", {}, "Resource"), h("th", {}, "Status"), h("th", { class: "num" }, "Measured"))),
        h("tbody", {}, rows),
      ),
    ),
  );
}

async function refreshRecent() {
  try {
    engine.recent = await api("/api/engine/runs");
  } catch (_) {
    engine.recent = [];
  }
  const holder = document.getElementById("engine-recent");
  if (holder) holder.replaceChildren(recentRunsView() || "");
}

async function startRun(uc, routeId) {
  if (uc.id === "processor.discovery") {
    location.hash = `#/new?preset=${encodeURIComponent(engine.params.preset || "real_data")}`;
    return;
  }
  try {
    engine.run = await api("/api/engine/runs", {
      method: "POST",
      body: { usecase: uc.id, params: engine.params, ...(routeId ? { route: routeId } : {}) },
    });
  } catch (e) {
    toast(e.message);
    return;
  }
  renderDecisionArea();
  document.getElementById("engine-result")?.scrollIntoView({ behavior: "smooth", block: "nearest" });
  clearInterval(engine.runPoll);
  engine.runPoll = setInterval(async () => {
    try {
      engine.run = await api(`/api/engine/runs/${engine.run.id}`);
    } catch (_) {
      return;
    }
    if (engine.run.status !== "running") {
      clearInterval(engine.runPoll);
      refreshRecent();
    }
    const holder = document.getElementById("engine-result");
    const next = resultView(uc);
    if (holder && next) holder.replaceWith(next);
  }, 600);
}

function renderDecisionArea() {
  const area = document.getElementById("engine-decision");
  const uc = selectedUseCase();
  if (!area || !uc) return;
  const d = engine.decision;
  const busy = engine.run && engine.run.status === "running";
  const parts = [];
  if (engine.error) parts.push(errorBanner(engine.error));
  if (engine.deciding && !d) parts.push(h("p", { class: "loading" }, "Measuring this machine and deciding…"));
  const explain = document.getElementById("engine-explain");
  if (explain) {
    explain.replaceChildren(
      ...(d && d.usecase === uc.id
        ? [h("h3", {}, "How the engine decided"), decisionFlow(uc, d), routesTable(uc, d)]
        : []),
    );
  }
  if (d && d.usecase === uc.id) {
    const chosen = d.routes.find((r) => r.id === d.chosen);
    parts.push(
      h(
        "div",
        { class: "card stack" },
        h(
          "div",
          { class: "card-head" },
          h("h2", {}, "Decision"),
          engine.deciding ? h("span", { class: "hint" }, "updating…") : h("span", { class: "hint" }, `decided ${when(d.created)}`),
        ),
        h("p", {}, d.rationale),
        h(
          "div",
          { class: "row" },
          h(
            "button",
            {
              class: "btn primary",
              type: "button",
              disabled: !chosen || busy,
              onclick: () => startRun(uc, null),
            },
            uc.id === "processor.discovery" ? "Open the campaign intake" : chosen ? `Run on ${chosen.resource}` : "No route to run",
          ),
          h("span", { class: "hint" }, "QPU routes run only after beating the classical baseline in an acceptance test; emulated routes are classical simulations."),
        ),
      ),
    );
  }
  parts.push(resultView(uc));
  area.replaceChildren(...parts.filter(Boolean));
}

async function renderEngine(id) {
  state.view = "engine";
  const cat = await (async () => {
    if (!engine.catalog) engine.catalog = await api("/api/engine/catalog");
    return engine.catalog;
  })();
  const uc = cat.usecases.find((u) => u.id === id) || null;
  if (uc && engine.selected !== uc.id) {
    engine.selected = uc.id;
    engine.params = Object.fromEntries(uc.params.map((p) => [p.name, p.default]));
    engine.decision = null;
    engine.error = "";
  }
  if (!uc) engine.selected = null;
  main.replaceChildren(
    h(
      "div",
      { class: "page-head" },
      h(
        "div",
        {},
        h("h1", {}, "TSGP decision engine"),
        h(
          "p",
          { class: "lede" },
          "A request is profiled, given a representation and routed to the resource that serves it best, with the evidence behind every estimate. Classical routes run on this machine; QPU routes run only after beating the classical baseline in an acceptance test, and emulated QPU routes are classical simulations shown for demonstration.",
        ),
      ),
    ),
    envStrip(cat.environment),
    catalogView(cat),
    uc
      ? h(
          "div",
          { class: "engine-grid" },
          h(
            "div",
            { class: "card stack" },
            h("div", {}, h("h2", {}, uc.title), h("p", { class: "hint" }, uc.summary)),
            h("div", { class: "stack", style: "gap:12px" }, uc.params.map(paramField)),
            h("p", { class: "hint" }, "Changing a value re-decides; CPU and GPU estimates are measured on this machine."),
          ),
          h("div", { class: "stack", id: "engine-decision" }),
        )
      : h("div", { class: "card empty" }, "Choose a use case above."),
    h("div", { id: "engine-explain", class: "stack", style: "margin-top:20px" }),
    h("div", { id: "engine-recent", class: "stack", style: "margin-top:20px" }),
  );
  if (uc) {
    renderDecisionArea();
    if (!engine.decision) decideNow();
  }
  refreshRecent();
}

/* ------------------------------------------------------------------ router */
async function route() {
  closeDrawer();
  closeModal();
  window.scrollTo(0, 0);
  clearInterval(engine.runPoll);
  const [path, query] = location.hash.replace(/^#\/?/, "").split("?");
  const [view, id, sub] = path.split("/");
  const nav = view === "run" ? "campaigns" : view || "engine";
  for (const a of document.querySelectorAll("[data-nav]")) {
    const active = a.dataset.nav === nav;
    a.classList.toggle("active", active);
    if (active) a.setAttribute("aria-current", "page");
    else a.removeAttribute("aria-current");
  }
  try {
    if (view === "run" && id) await renderRun(decodeURIComponent(id), sub || "plan");
    else if (view === "campaigns") await renderCampaigns();
    else if (view === "new") {
      const preset = new URLSearchParams(query || "").get("preset");
      if (preset) {
        const opts = await options(true);
        if (opts.presets.some((p) => p.name === preset)) state.form = formFor(opts, preset);
      }
      await renderIntake(!preset);
    } else await renderEngine(id ? decodeURIComponent(id) : null);
  } catch (e) {
    main.replaceChildren(errorBanner(e.message));
  }
  main.focus({ preventScroll: true });
}

window.addEventListener("hashchange", route);
refreshJobs();
route();
