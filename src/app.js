const SAMPLE_FASTA = `>sequence_1 Human_Genome_Sample
ATGCGTACGTTAGCTAGCTAGGCTAACGT
>sequence_2 CRISPR_Target_Region
ATGCGTACGTTAGCTAGGCTAACGT
>sequence_3 Off_Target_Candidate
ATGCGTTCGTTAGCTAGCTAGGCTAACGT`;

const VALID_BASES_WITH_N = new Set(["A", "T", "G", "C", "N"]);
const VALID_BASES_STRICT = new Set(["A", "T", "G", "C"]);
const COMPLEMENT_MAP = { A: "T", T: "A", G: "C", C: "G", N: "N" };

const elements = {
  engineStatus: document.getElementById("engineStatus"),
  fastaInput: document.getElementById("fastaInput"),
  fastaFileInput: document.getElementById("fastaFileInput"),
  guideInput: document.getElementById("guideInput"),
  guideMeta: document.getElementById("guideMeta"),
  mismatchInput: document.getElementById("mismatchInput"),
  mismatchValue: document.getElementById("mismatchValue"),
  backendSelect: document.getElementById("backendSelect"),
  backendHint: document.getElementById("backendHint"),
  pamToggle: document.getElementById("pamToggle"),
  strandToggle: document.getElementById("strandToggle"),
  loadSampleBtn: document.getElementById("loadSampleBtn"),
  scanBtn: document.getElementById("scanBtn"),
  clearBtn: document.getElementById("clearBtn"),
  exportJsonBtn: document.getElementById("exportJsonBtn"),
  exportCsvBtn: document.getElementById("exportCsvBtn"),
  validationMessage: document.getElementById("validationMessage"),
  statSequences: document.getElementById("statSequences"),
  statBases: document.getElementById("statBases"),
  statGc: document.getElementById("statGc"),
  statCandidates: document.getElementById("statCandidates"),
  statRuntime: document.getElementById("statRuntime"),
  resultsMeta: document.getElementById("resultsMeta"),
  resultsFilter: document.getElementById("resultsFilter"),
  resultsContainer: document.getElementById("resultsContainer"),
  benchRecords: document.getElementById("benchRecords"),
  benchLength: document.getElementById("benchLength"),
  runBenchmarkBtn: document.getElementById("runBenchmarkBtn"),
  benchmarkResults: document.getElementById("benchmarkResults"),
};

let lastScanReport = null;
let serverHealth = null;

function normalizeSequence(sequence) {
  return sequence.replace(/\s+/g, "").toUpperCase();
}

function validateDna(sequence, allowN = true) {
  const normalized = normalizeSequence(sequence);
  if (!normalized) return false;
  const allowed = allowN ? VALID_BASES_WITH_N : VALID_BASES_STRICT;
  for (const base of normalized) {
    if (!allowed.has(base)) return false;
  }
  return true;
}

function gcContent(sequence) {
  const normalized = normalizeSequence(sequence);
  if (!normalized) return 0;
  let gc = 0;
  for (const base of normalized) {
    if (base === "G" || base === "C") gc += 1;
  }
  return (gc / normalized.length) * 100;
}

function reverseComplement(sequence) {
  const normalized = normalizeSequence(sequence);
  let out = "";
  for (let i = normalized.length - 1; i >= 0; i -= 1) {
    const b = normalized[i];
    out += COMPLEMENT_MAP[b] || b;
  }
  return out;
}

function parseFasta(text) {
  const lines = text.split(/\r?\n/);
  const records = [];
  let current = null;

  for (const rawLine of lines) {
    const line = rawLine.trim();
    if (!line) continue;

    if (line.startsWith(">")) {
      if (current) records.push(current);
      const header = line.slice(1).trim();
      const [id, ...rest] = header.split(/\s+/);
      current = {
        id: id || `sequence_${records.length + 1}`,
        description: rest.join(" "),
        sequence: "",
      };
    } else {
      if (!current) {
        current = { id: "sequence_1", description: "Raw sequence", sequence: "" };
      }
      current.sequence += normalizeSequence(line);
    }
  }

  if (current) records.push(current);
  return records;
}

function hasValidPam(pam) {
  if (!pam || pam.length !== 3) return false;
  const upper = pam.toUpperCase();
  return VALID_BASES_STRICT.has(upper[0]) && upper.slice(1) === "GG";
}

function computeSpecificityScore(guide, target, pamValid) {
  let totalWeight = 0;
  let penaltyWeight = 0;
  for (let i = 0; i < guide.length; i += 1) {
    const w = 1.0 + 1.5 * ((i + 1) / guide.length);
    totalWeight += w;
    if (guide[i] !== target[i]) {
      penaltyWeight += w;
    }
  }
  let score = totalWeight > 0 ? Math.max(0, 100 * (1 - penaltyWeight / totalWeight)) : 0;
  if (pamValid === false) {
    score *= 0.65;
  }
  return Number(score.toFixed(2));
}

function findCandidatesLocalSingle(sequence, guide, maxMismatches = 2, requirePam = false, strand = "+") {
  const ref = normalizeSequence(sequence);
  const g = normalizeSequence(guide);
  const limit = requirePam ? ref.length - g.length - 2 : ref.length - g.length + 1;
  if (limit <= 0) return [];

  const candidates = [];
  for (let start = 0; start < limit; start += 1) {
    const end = start + g.length;
    const target = ref.slice(start, end);
    const pam = end + 3 <= ref.length ? ref.slice(end, end + 3) : "";
    const pamValid = hasValidPam(pam);
    if (requirePam && !pamValid) continue;

    const mismatchPositions = [];
    for (let i = 0; i < g.length; i += 1) {
      if (g[i] !== target[i]) mismatchPositions.push(i);
    }
    const mismatches = mismatchPositions.length;
    if (mismatches <= maxMismatches) {
      candidates.push({
        start,
        end,
        strand,
        sequence: target,
        pam: pam || null,
        pam_valid: pamValid,
        mismatches,
        mismatch_positions: mismatchPositions,
        score: g.length - mismatches,
        specificity_score: computeSpecificityScore(g, target, pamValid),
      });
    }
  }
  return candidates;
}

function findCandidatesLocal(sequence, guide, maxMismatches = 2, requirePam = false, scanBothStrands = false) {
  const fwd = findCandidatesLocalSingle(sequence, guide, maxMismatches, requirePam, "+");
  if (!scanBothStrands) return fwd;

  const seqLen = normalizeSequence(sequence).length;
  const rcHits = findCandidatesLocalSingle(reverseComplement(sequence), guide, maxMismatches, requirePam, "-");
  const rev = rcHits.map((hit) => ({
    ...hit,
    start: seqLen - hit.end,
    end: seqLen - hit.start,
  }));
  return [...fwd, ...rev].sort((a, b) => a.start - b.start || (a.strand === "+" ? -1 : 1));
}

function runLocalScan(fastaText, guide, maxMismatches, requirePam, scanBothStrands) {
  const t0 = performance.now();
  const parsed = parseFasta(fastaText);
  if (parsed.length === 0) {
    throw new Error("No valid sequences were found in the FASTA input.");
  }

  let totalBases = 0;
  let gcWeighted = 0;
  let totalCandidates = 0;

  const records = parsed.map((rec) => {
    const isValid = validateDna(rec.sequence, true);
    const gc = Number(gcContent(rec.sequence).toFixed(2));
    const candidates = rec.sequence
      ? findCandidatesLocal(rec.sequence, guide, maxMismatches, requirePam, scanBothStrands)
      : [];

    totalBases += rec.sequence.length;
    gcWeighted += gc * rec.sequence.length;
    totalCandidates += candidates.length;

    return {
      ...rec,
      length: rec.sequence.length,
      is_valid: isValid,
      gc,
      candidates,
    };
  });

  const durationMs = Number((performance.now() - t0).toFixed(3));
  return {
    guide,
    guide_length: guide.length,
    guide_gc: Number(gcContent(guide).toFixed(2)),
    max_mismatches: maxMismatches,
    require_pam: requirePam,
    scan_both_strands: scanBothStrands,
    backend: "browser-js",
    totals: {
      sequences: records.length,
      bases: totalBases,
      avg_gc: totalBases > 0 ? Number((gcWeighted / totalBases).toFixed(2)) : 0,
      candidates: totalCandidates,
      duration_ms: durationMs,
    },
    records,
  };
}

function showValidationError(message) {
  elements.validationMessage.textContent = message;
  elements.validationMessage.classList.remove("hidden");
}

function clearValidationError() {
  elements.validationMessage.textContent = "";
  elements.validationMessage.classList.add("hidden");
}

function escapeHtml(value) {
  return String(value)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function renderColoredSequence(sequence, guide = null) {
  let html = "";
  for (let i = 0; i < sequence.length; i += 1) {
    const base = sequence[i];
    const baseClass = VALID_BASES_WITH_N.has(base) ? `base-${base}` : "";
    const mismatchClass = guide && guide[i] !== base ? " base-mismatch" : "";
    html += `<span class="${baseClass}${mismatchClass}">${escapeHtml(base)}</span>`;
  }
  return html;
}

function renderSequenceTrack(sequence, candidates) {
  const hitPositions = new Set();
  for (const candidate of candidates) {
    for (let pos = candidate.start; pos < candidate.end; pos += 1) {
      hitPositions.add(pos);
    }
  }

  let html = "";
  for (let i = 0; i < sequence.length; i += 1) {
    const base = sequence[i];
    const baseClass = VALID_BASES_WITH_N.has(base) ? `base-${base}` : "";
    const hitClass = hitPositions.has(i) ? " seq-hit" : "";
    html += `<span class="${baseClass}${hitClass}">${escapeHtml(base)}</span>`;
  }
  return html;
}

function updateGuideMeta() {
  const guide = normalizeSequence(elements.guideInput.value);
  const valid = guide.length === 0 || validateDna(guide, false);
  const gc = gcContent(guide).toFixed(1);
  elements.guideMeta.textContent = valid
    ? `Length: ${guide.length} bp · GC: ${gc}%`
    : "Guide contains invalid bases (use A, T, G, C only).";
  elements.guideMeta.style.color = valid ? "" : "var(--danger)";
}

function renderReport(report) {
  const { records, guide, totals, backend } = report;
  const filterText = (elements.resultsFilter.value || "").trim().toLowerCase();

  elements.statSequences.textContent = String(totals.sequences);
  elements.statBases.textContent = `${totals.bases} bp`;
  elements.statGc.textContent = `${Number(totals.avg_gc).toFixed(1)}%`;
  elements.statCandidates.textContent = String(totals.candidates);
  elements.statRuntime.textContent = backend
    ? `${backend.toUpperCase()} · ${Number(totals.duration_ms || 0).toFixed(2)} ms`
    : "Ready";

  elements.exportJsonBtn.disabled = records.length === 0;
  elements.exportCsvBtn.disabled = totals.candidates === 0;

  if (records.length === 0) {
    elements.resultsMeta.textContent = "Showing all records";
    elements.resultsContainer.innerHTML =
      '<div class="empty-state">No FASTA records found. Paste FASTA input or load <strong>sample.fasta</strong>.</div>';
    return;
  }

  const filteredRecords = records
    .map((item) => {
      if (!filterText) return item;
      const recordMatch =
        item.id.toLowerCase().includes(filterText) ||
        (item.description || "").toLowerCase().includes(filterText);
      const matchingCandidates = item.candidates.filter((c) => {
        const pamStr = (c.pam || "").toLowerCase();
        return (
          recordMatch ||
          c.sequence.toLowerCase().includes(filterText) ||
          pamStr.includes(filterText) ||
          (c.strand || "+").includes(filterText)
        );
      });
      if (!recordMatch && matchingCandidates.length === 0) {
        return null;
      }
      return {
        ...item,
        candidates: recordMatch ? item.candidates : matchingCandidates,
      };
    })
    .filter(Boolean);

  elements.resultsMeta.textContent = filterText
    ? `Showing ${filteredRecords.length} of ${records.length} record(s) matching "${filterText}"`
    : `Showing ${records.length} record(s)`;

  if (filteredRecords.length === 0) {
    elements.resultsContainer.innerHTML =
      '<div class="empty-state">No records or candidate hits match your current filter.</div>';
    return;
  }

  elements.resultsContainer.innerHTML = filteredRecords
    .map((item) => {
      const validBadge = item.is_valid
        ? '<span class="badge badge-valid">Valid DNA</span>'
        : '<span class="badge badge-invalid">Invalid Bases</span>';

      const rowsHtml = item.candidates.length
        ? `
          <div class="table-wrap">
            <table>
              <thead>
                <tr>
                  <th>Strand</th>
                  <th>Start</th>
                  <th>End</th>
                  <th>Window</th>
                  <th>3' PAM</th>
                  <th>Mismatches</th>
                  <th>Score</th>
                  <th>Specificity</th>
                </tr>
              </thead>
              <tbody>
                ${item.candidates
                  .map((c) => {
                    const strand = c.strand || "+";
                    const spec = Number(c.specificity_score ?? 100);
                    return `
                    <tr>
                      <td><span class="strand-badge ${strand === "-" ? "strand-rev" : ""}">${escapeHtml(strand)}</span></td>
                      <td>${c.start}</td>
                      <td>${c.end}</td>
                      <td class="mono">${renderColoredSequence(c.sequence, guide)}</td>
                      <td class="mono ${c.pam_valid ? "pam-valid" : "pam-none"}">
                        ${c.pam ? `${escapeHtml(c.pam)}${c.pam_valid ? " (NGG)" : ""}` : "—"}
                      </td>
                      <td>${c.mismatches}</td>
                      <td>${c.score}</td>
                      <td>
                        <div class="spec-meter">
                          <div class="spec-bar"><div class="spec-bar-fill" style="width:${Math.min(100, Math.max(0, spec))}%"></div></div>
                          <span>${spec.toFixed(1)}%</span>
                        </div>
                      </td>
                    </tr>`;
                  })
                  .join("")}
              </tbody>
            </table>
          </div>`
        : '<p class="field-hint">No candidate windows matched within the selected mismatch threshold.</p>';

      return `
        <article class="record-card">
          <div class="record-header">
            <div>
              <h3 class="record-title">${escapeHtml(item.id)}</h3>
              ${item.description ? `<span class="field-hint">${escapeHtml(item.description)}</span>` : ""}
            </div>
            <div class="badges">
              ${validBadge}
              <span class="badge">${item.sequence.length} bp</span>
              <span class="badge">GC ${Number(item.gc).toFixed(1)}%</span>
              <span class="badge">${item.candidates.length} match(es)</span>
            </div>
          </div>
          <div class="sequence-strip" title="Highlighted positions indicate matched windows">
            ${renderSequenceTrack(item.sequence, item.candidates)}
          </div>
          ${rowsHtml}
        </article>`;
    })
    .join("");
}

async function detectServerHealth() {
  if (window.location.protocol === "file:") {
    setOfflineMode("Browser Engine Ready (Offline Mode)");
    return;
  }

  try {
    const response = await fetch("/api/health", { cache: "no-store" });
    if (!response.ok) throw new Error("Health check failed");
    serverHealth = await response.json();

    const capabilities = [
      serverHealth.cuda_available ? "CUDA Ready" : "CPU Ready",
      serverHealth.dask_available ? "Dask Ready" : null,
    ]
      .filter(Boolean)
      .join(" · ");

    elements.engineStatus.textContent = `Python API Connected (${capabilities})`;
    elements.engineStatus.classList.remove("status-offline");
    elements.backendHint.textContent = serverHealth.cuda_available
      ? "NVIDIA CUDA GPU detected"
      : "CUDA unavailable; Auto routes to CPU engine";
  } catch {
    setOfflineMode("Browser Engine Ready (Offline Mode)");
  }
}

function setOfflineMode(label) {
  serverHealth = null;
  elements.engineStatus.textContent = label;
  elements.engineStatus.classList.add("status-offline");
  elements.backendHint.textContent = "Running in standalone browser mode (start `python main.py serve` for Python/CUDA/Dask)";
}

async function runScan() {
  clearValidationError();

  const fastaText = elements.fastaInput.value.trim();
  const guide = normalizeSequence(elements.guideInput.value);
  const maxMismatches = Number(elements.mismatchInput.value);
  const requirePam = elements.pamToggle.checked;
  const scanBothStrands = elements.strandToggle.checked;
  const backend = elements.backendSelect.value;

  if (!fastaText) {
    showValidationError("Please enter or upload at least one FASTA sequence.");
    return;
  }

  if (!guide) {
    showValidationError("Guide sequence cannot be empty.");
    return;
  }

  if (!validateDna(guide, false)) {
    showValidationError("Guide sequence must contain only A, T, G, and C.");
    return;
  }

  elements.scanBtn.disabled = true;
  try {
    if (serverHealth) {
      const response = await fetch("/api/scan", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          fasta: fastaText,
          guide,
          max_mismatches: maxMismatches,
          require_pam: requirePam,
          scan_both_strands: scanBothStrands,
          backend,
        }),
      });
      const payload = await response.json();
      if (!response.ok) {
        showValidationError(payload.error || "Scan request failed.");
        return;
      }
      lastScanReport = payload;
    } else {
      lastScanReport = runLocalScan(fastaText, guide, maxMismatches, requirePam, scanBothStrands);
    }

    renderReport(lastScanReport);
  } catch (err) {
    showValidationError(err.message || "Unexpected error while scanning.");
  } finally {
    elements.scanBtn.disabled = false;
  }
}

function renderBenchmarkReport(report) {
  const { config, results } = report;
  const maxTp = Math.max(
    1,
    ...results.map((r) => Number(r.throughput_bp_per_sec || 0))
  );

  elements.benchmarkResults.innerHTML = results
    .map((row) => {
      const tp = row.throughput_bp_per_sec || 0;
      const pct = row.status === "completed" ? Math.max(4, Math.round((tp / maxTp) * 100)) : 0;
      const detail =
        row.status === "completed"
          ? `${row.duration_ms.toFixed(2)} ms · ${Number(row.throughput_bp_per_sec).toLocaleString()} bp/s · ${row.candidates_found} hits${row.speedup_vs_cpu ? ` · ${row.speedup_vs_cpu}x` : ""}`
          : `${row.status.toUpperCase()}${row.reason ? ` — ${row.reason}` : ""}`;

      return `
        <div class="bench-row">
          <div class="bench-row-head">
            <strong>${escapeHtml(row.backend.toUpperCase())}</strong>
            <span class="field-hint">${escapeHtml(detail)}</span>
          </div>
          <div class="bench-track">
            <div class="bench-fill" style="width:${pct}%"></div>
          </div>
        </div>`;
    })
    .join("") + `<span class="field-hint">Workload: ${config.num_records} record(s) × ${config.sequence_length} bp (${config.total_bases.toLocaleString()} total bp)</span>`;
}

async function runBenchmark() {
  const numRecords = Math.max(1, Math.min(20, Number(elements.benchRecords.value) || 4));
  const sequenceLength = Math.max(100, Math.min(100000, Number(elements.benchLength.value) || 10000));
  const guide = normalizeSequence(elements.guideInput.value) || "ATGCGT";

  elements.runBenchmarkBtn.disabled = true;
  elements.benchmarkResults.innerHTML = '<div class="empty-state">Running benchmark...</div>';

  try {
    if (serverHealth) {
      const response = await fetch("/api/benchmark", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          num_records: numRecords,
          sequence_length: sequenceLength,
          guide,
          max_mismatches: Number(elements.mismatchInput.value),
          require_pam: elements.pamToggle.checked,
          include_dask: false,
        }),
      });
      const payload = await response.json();
      if (!response.ok) {
        elements.benchmarkResults.innerHTML = `<div class="alert">${escapeHtml(payload.error || "Benchmark failed.")}</div>`;
        return;
      }
      renderBenchmarkReport(payload);
    } else {
      const bases = ["A", "T", "G", "C"];
      const seq = Array.from({ length: sequenceLength }, (_, i) => bases[i % 4]).join("");
      const t0 = performance.now();
      let hits = 0;
      for (let i = 0; i < numRecords; i += 1) {
        hits += findCandidatesLocal(seq, guide, Number(elements.mismatchInput.value), elements.pamToggle.checked, false).length;
      }
      const elapsedSec = Math.max((performance.now() - t0) / 1000, 1e-6);
      const totalBases = numRecords * sequenceLength;
      renderBenchmarkReport({
        config: { num_records: numRecords, sequence_length: sequenceLength, total_bases: totalBases },
        results: [
          {
            backend: "browser-js",
            status: "completed",
            duration_ms: elapsedSec * 1000,
            throughput_bp_per_sec: Math.round(totalBases / elapsedSec),
            candidates_found: hits,
            speedup_vs_cpu: 1,
          },
        ],
      });
    }
  } finally {
    elements.runBenchmarkBtn.disabled = false;
  }
}

function downloadFile(filename, content, mimeType) {
  const blob = new Blob([content], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const link = document.createElement("a");
  link.href = url;
  link.download = filename;
  link.click();
  URL.revokeObjectURL(url);
}

elements.loadSampleBtn.addEventListener("click", async () => {
  if (serverHealth) {
    try {
      const response = await fetch("/api/sample");
      if (response.ok) {
        const data = await response.json();
        elements.fastaInput.value = data.fasta;
        runScan();
        return;
      }
    } catch {
      // Fall back to embedded sample
    }
  }
  elements.fastaInput.value = SAMPLE_FASTA;
  runScan();
});

elements.fastaFileInput.addEventListener("change", async (event) => {
  const file = event.target.files?.[0];
  if (!file) return;
  elements.fastaInput.value = await file.text();
  runScan();
  event.target.value = "";
});

elements.guideInput.addEventListener("input", updateGuideMeta);

elements.mismatchInput.addEventListener("input", () => {
  elements.mismatchValue.textContent = elements.mismatchInput.value;
});

elements.resultsFilter.addEventListener("input", () => {
  if (lastScanReport) {
    renderReport(lastScanReport);
  }
});

elements.scanBtn.addEventListener("click", runScan);
elements.runBenchmarkBtn.addEventListener("click", runBenchmark);

elements.clearBtn.addEventListener("click", () => {
  elements.fastaInput.value = "";
  elements.resultsFilter.value = "";
  lastScanReport = null;
  clearValidationError();
  renderReport({
    guide: "",
    backend: "",
    records: [],
    totals: { sequences: 0, bases: 0, avg_gc: 0, candidates: 0, duration_ms: 0 },
  });
});

elements.exportJsonBtn.addEventListener("click", () => {
  if (!lastScanReport) return;
  downloadFile(
    "geneweaver_results.json",
    JSON.stringify(lastScanReport, null, 2),
    "application/json"
  );
});

elements.exportCsvBtn.addEventListener("click", () => {
  if (!lastScanReport) return;
  const rows = ["sequence_id,strand,start,end,window,pam,pam_valid,mismatches,mismatch_positions,score,specificity_score"];
  for (const rec of lastScanReport.records) {
    for (const c of rec.candidates) {
      rows.push(
        [
          rec.id,
          c.strand || "+",
          c.start,
          c.end,
          c.sequence,
          c.pam ?? "",
          Boolean(c.pam_valid),
          c.mismatches,
          (c.mismatch_positions || []).join(";"),
          c.score,
          c.specificity_score ?? "",
        ].join(",")
      );
    }
  }
  downloadFile("geneweaver_results.csv", rows.join("\n"), "text/csv");
});

async function init() {
  elements.fastaInput.value = SAMPLE_FASTA;
  updateGuideMeta();
  await detectServerHealth();
  if (serverHealth) {
    try {
      const response = await fetch("/api/sample");
      if (response.ok) {
        const data = await response.json();
        elements.fastaInput.value = data.fasta;
      }
    } catch {
      // Keep embedded SAMPLE_FASTA
    }
  }
  await runScan();
}

init();
