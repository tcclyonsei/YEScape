const D2C_PARAMS = {
  pbe:     [1.78595387, 0.88511469, 2.32863362],
  pbe0:    [1.53360351, 0.78689150, 3.25641582],
  revpbe:  [1.80966761, 0.58558155, 2.71965468],
  revpbe0: [1.74590783, 0.40385673, 4.26818294],
  blyp:    [1.65244425, 0.56438878, 2.65715701],
  b3lyp:   [1.35513689, 0.41757850, 3.84594813],
  tpss:    [1.54044984, 0.69473318, 2.51512802],
  tpss0:   [1.50843498, 0.60162555, 3.65500533],
  scan:    [1.72616184, 0.06450398, 8.62911596],
  scan0:   [3.69655894, 0.16214976, 8.90158495],
  r2scan:  [0.02734375, 0.74707031, 3.34667969],
  r2scan0: [3.97877459, 0.75987648, 5.45977445],
  m06l:    [0.75781250, 0.81445313, 6.16992188],
  m06:     [1.30522230, 0.83568617, 4.37780185]
};

const D4_PARAMS = {
  pbe:     [0.95948085, 0.38574991, 4.80688534],
  pbe0:    [1.20065498, 0.40085597, 5.02928789],
  revpbe:  [1.74676530, 0.53634900, 3.07261485],
  revpbe0: [1.57185414, 0.38705966, 4.11028876],
  blyp:    [2.34076671, 0.44488865, 4.09330090],
  b3lyp:   [2.02929367, 0.40868035, 4.53807137],
  tpss:    [1.76596355, 0.42822303, 4.54257102],
  tpss0:   [1.62438102, 0.40329022, 4.80537871],
  scan:    [1.46126056, 0.62930855, 6.31284039],
  scan0:   [6.11870000, 0.37500000, 8.11240000],
  r2scan:  [0.60190000, 0.51560000, 5.77340000],
  r2scan0: [0.89920000, 0.47780000, 5.87790000],
  m06l:    [0.59493760, 0.71422359, 6.35314182],
  m06:     [0.16366729, 0.53456413, 6.06192174]
};

function updateD4Table() {
  const sel = document.getElementById("xcSelect");
  const out = document.getElementById("d4Result");
  if (!sel || !out) return;
  const xc = sel.value;
  const d2c = D2C_PARAMS[xc];
  const d4 = D4_PARAMS[xc];
  out.innerHTML = `
    <table style="margin:6px 0 0; font-size:12.2px;">
      <thead><tr><th>Scheme</th><th>s6</th><th>s8</th><th>a1</th><th>a2</th></tr></thead>
      <tbody>
        <tr><td><b>D²C</b> (HF)</td><td>1.0000</td><td>${d2c[0].toFixed(4)}</td><td>${d2c[1].toFixed(4)}</td><td>${d2c[2].toFixed(4)}</td></tr>
        <tr><td><b>D4</b> (SCF)</td><td>1.0000</td><td>${d4[0].toFixed(4)}</td><td>${d4[1].toFixed(4)}</td><td>${d4[2].toFixed(4)}</td></tr>
      </tbody>
    </table>
  `;
}

function updateTriageBand() {
  const inp = document.getElementById("sInput");
  const resEl = document.getElementById("triageBandResult");
  if (!inp || !resEl) return;
  const val = parseFloat(inp.value);
  if (isNaN(val) || val < 0) {
    resEl.innerHTML = `<span style="color:var(--text-muted)">Enter a non-negative sensitivity value S.</span>`;
    return;
  }
  let tier = "BE VERY CAUTIOUS", cls = "st-very", msg = "Likely density-sensitive; use HF-DFT / D²C-DFT / hybrid.";
  if (val < 1.0) {
    tier = "SAFE"; cls = "st-safe"; msg = "Standard self-consistent DFA is fine.";
  } else if (val < 2.0) {
    tier = "LIKELY SAFE"; cls = "st-likely"; msg = "Standard DFA is usually fine; check if borderline.";
  } else if (val < 4.0) {
    tier = "BE CAUTIOUS"; cls = "st-caut"; msg = "Run a quick HF-DFT or hybrid check.";
  }
  const flagged = val >= 2.0 ? "True (S >= 2.0)" : "False";
  resEl.innerHTML = `
    <div style="margin-bottom:6px;"><span class="status-pill ${cls}">${tier}</span> &nbsp; <code>flagged = ${flagged}</code></div>
    <div style="color:var(--text-muted); font-size:12.8px;">${msg}</div>
  `;
}

function toggleTheme() {
  document.body.classList.toggle("dark");
  const isDark = document.body.classList.contains("dark");
  const btn = document.getElementById("themeBtn");
  if (btn) btn.textContent = isDark ? "Light" : "Dark";
  try { localStorage.setItem("yescape_docs_theme", isDark ? "dark" : "light"); } catch(e) {}
}

function switchTab(btn, paneId) {
  const section = btn.closest(".doc-section") || document;
  section.querySelectorAll(".tab-btn").forEach(b => b.classList.remove("active"));
  section.querySelectorAll(".tab-pane").forEach(p => p.classList.remove("active"));
  btn.classList.add("active");
  const target = document.getElementById(paneId);
  if (target) target.classList.add("active");
}

function copyCode(btn) {
  const pre = btn.closest(".code-wrap").querySelector("pre");
  if (!pre) return;
  navigator.clipboard.writeText(pre.innerText).then(() => {
    const old = btn.textContent;
    btn.textContent = "Copied!";
    setTimeout(() => { btn.textContent = old; }, 1400);
  });
}

function filterDocs(q) {
  const term = q.trim().toLowerCase();
  document.querySelectorAll(".doc-section, .api-item").forEach(sec => {
    sec.style.display = (!term || sec.innerText.toLowerCase().includes(term)) ? "" : "none";
  });
}

(function initDocs() {
  try {
    const params = new URLSearchParams(window.location.search);
    if (params.get("embed") === "1") {
      document.body.classList.add("embed-mode");
    }
    if (localStorage.getItem("yescape_docs_theme") === "dark") {
      document.body.classList.add("dark");
      const btn = document.getElementById("themeBtn");
      if (btn) btn.textContent = "Light";
    }
  } catch(e) {}
  updateD4Table();
  updateTriageBand();
})();
