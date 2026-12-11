const SAMPLE_FASTA = `>sequence_1 Human_Genome_Sample
ATGCGTACGTTAGCTAGCTAGGCTAACGT
>sequence_2 CRISPR_Target_Region
ATGCGTACGTTAGCTAGGCTAACGT
>sequence_3 Off_Target_Candidate
ATGCGTTCGTTAGCTAGCTAGGCTAACGT`;

const VALID_BASES_WITH_N = new Set(["A", "T", "G", "C", "N"]);
const VALID_BASES_STRICT = new Set(["A", "T", "G", "C"]);

const elements = {
  fastaInput: document.getElementById("fastaInput"),
  fastaFileInput: document.getElementById("fastaFileInput"),
  guideInput: document.getElementById("guideInput"),
  guideMeta: document.getElementById("guideMeta"),
  mismatchInput: document.getElementById("mismatchInput"),
  mismatchValue: document.getElementById("mismatchValue"),
  pamToggle: document.getElementById("pamToggle"),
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
  resultsContainer: document.getElementById("resultsContainer"),
};

let lastScanReport = null;

/**
 * Remove whitespace and convert a DNA sequence to uppercase.
 */
function normalizeSequence(sequence) {
  return sequence.replace(/\s+/g, "").toUpperCase();
}

/**
 * Validate whether a DNA sequence contains only valid bases.
 */
function validateDna(sequence, allowN = true) {
  const normalized = normalizeSequence(sequence);
  if (!normalized) return false;
  const allowed = allowN ? VALID_BASES_WITH_N : VALID_BASES_STRICT;
  for (const base of normalized) {
    if (!allowed.has(base)) return false;
  }
  return true;
}

/**
 * Compute GC percentage for a DNA sequence.
 */
function gcContent(sequence) {
  const normalized = normalizeSequence(sequence);
  if (!normalized) return 0;
  let gc = 0;
  for (const base of normalized) {
    if (base === "G" || base === "C") gc += 1;
  }
  return (gc / normalized.length) * 100;
}

/**
 * Parse FASTA formatted text into { id, description, sequence } records.
 */
function parseFasta(text) {
  const lines = text.split(/\r?\n/);
  const records = [];
  let current = null;

  for (const rawLine of lines) {
    const line = rawLine.trim();
    if (!line) continue;

    if (line.startsWith(">")) {
      if (current) {
        records.push(current);
      }
      const header = line.slice(1).trim();
      const [id, ...rest] = header.split(/\s+/);
      current = {
        id: id || `sequence_${records.length + 1}`,
        description: rest.join(" "),
        sequence: "",
      };
    } else {
      if (!current) {
        current = {
          id: "sequence_1",
          description: "Raw sequence",
          sequence: "",
        };
      }
      current.sequence += normalizeSequence(line);
    }
  }

  if (current) {
    records.push(current);
  }

  return records;
}

/**
 * Count base mismatches between two equal-length DNA strings.
 */
function countMismatches(seqA, seqB) {
  if (seqA.length !== seqB.length) {
    throw new Error("Sequences must have equal length.");
  }
  let mismatches = 0;
  for (let i = 0; i < seqA.length; i += 1) {
    if (seqA[i] !== seqB[i]) {
      mismatches += 1;
    }
  }
  return mismatches;
}

/**
 * Check whether a 3-base PAM matches NGG (N in A/T/G/C).
 */
function hasValidPam(pam) {
  if (!pam || pam.length !== 3) return false;
  const upper = pam.toUpperCase();
  return VALID_BASES_STRICT.has(upper[0]) && upper.slice(1) === "GG";
}

/**
 * Sliding-window CRISPR candidate scanner matching GeneWeaver's CPU/CUDA semantics.
 */
function findCandidates(sequence, guide, maxMismatches = 2, requirePam = false) {
  const ref = normalizeSequence(sequence);
  const g = normalizeSequence(guide);

  if (!g) {
    throw new Error("Guide sequence cannot be empty.");
  }
  if (maxMismatches < 0) {
    throw new Error("Maximum mismatches cannot be negative.");
  }

  const candidates = [];
  const limit = requirePam ? ref.length - g.length - 2 : ref.length - g.length + 1;

  for (let start = 0; start < limit; start += 1) {
    const end = start + g.length;
    const target = ref.slice(start, end);
    const pam = end + 3 <= ref.length ? ref.slice(end, end + 3) : "";
    const mismatches = countMismatches(g, target);

    if (mismatches <= maxMismatches) {
      const pamValid = hasValidPam(pam);
      if (requirePam && !pamValid) {
        continue;
      }
      candidates.push({
        start,
        end,
        sequence: target,
        pam: pam || null,
        pamValid,
        mismatches,
        score: g.length - mismatches,
      });
    }
  }

  return candidates;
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
  const { records, guide, totals } = report;

  elements.statSequences.textContent = String(totals.sequences);
  elements.statBases.textContent = `${totals.bases} bp`;
  elements.statGc.textContent = `${totals.avgGc.toFixed(1)}%`;
  elements.statCandidates.textContent = String(totals.candidates);

  elements.exportJsonBtn.disabled = records.length === 0;
  elements.exportCsvBtn.disabled = totals.candidates === 0;

  if (records.length === 0) {
    elements.resultsContainer.innerHTML =
      '<div class="empty-state">No FASTA records found. Paste FASTA input or load <strong>sample.fasta</strong>.</div>';
    return;
  }

  elements.resultsContainer.innerHTML = records
    .map((item) => {
      const validBadge = item.isValid
        ? '<span class="badge badge-valid">Valid DNA</span>'
        : '<span class="badge badge-invalid">Invalid Bases</span>';

      const rowsHtml = item.candidates.length
        ? `
          <div class="table-wrap">
            <table>
              <thead>
                <tr>
                  <th>Start</th>
                  <th>End</th>
                  <th>Window</th>
                  <th>3' PAM</th>
                  <th>Mismatches</th>
                  <th>Score</th>
                </tr>
              </thead>
              <tbody>
                ${item.candidates
                  .map(
                    (c) => `
                    <tr>
                      <td>${c.start}</td>
                      <td>${c.end}</td>
                      <td class="mono">${renderColoredSequence(c.sequence, guide)}</td>
                      <td class="mono ${c.pamValid ? "pam-valid" : "pam-none"}">
                        ${c.pam ? `${escapeHtml(c.pam)}${c.pamValid ? " (NGG)" : ""}` : "—"}
                      </td>
                      <td>${c.mismatches}</td>
                      <td>${c.score}</td>
                    </tr>`
                  )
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
              <span class="badge">GC ${item.gc.toFixed(1)}%</span>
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

function runScan() {
  clearValidationError();

  const fastaText = elements.fastaInput.value.trim();
  const guide = normalizeSequence(elements.guideInput.value);
  const maxMismatches = Number(elements.mismatchInput.value);
  const requirePam = elements.pamToggle.checked;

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

  const parsedRecords = parseFasta(fastaText);
  if (parsedRecords.length === 0) {
    showValidationError("No valid sequences were found in the FASTA input.");
    return;
  }

  let totalBases = 0;
  let gcWeightedSum = 0;
  let totalCandidates = 0;

  const analyzed = parsedRecords.map((rec) => {
    const isValid = validateDna(rec.sequence, true);
    const gc = gcContent(rec.sequence);
    const candidates = rec.sequence
      ? findCandidates(rec.sequence, guide, maxMismatches, requirePam)
      : [];

    totalBases += rec.sequence.length;
    gcWeightedSum += gc * rec.sequence.length;
    totalCandidates += candidates.length;

    return {
      ...rec,
      isValid,
      gc,
      candidates,
    };
  });

  lastScanReport = {
    guide,
    maxMismatches,
    requirePam,
    totals: {
      sequences: analyzed.length,
      bases: totalBases,
      avgGc: totalBases > 0 ? gcWeightedSum / totalBases : 0,
      candidates: totalCandidates,
    },
    records: analyzed,
  };

  renderReport(lastScanReport);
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

elements.loadSampleBtn.addEventListener("click", () => {
  elements.fastaInput.value = SAMPLE_FASTA;
  runScan();
});

elements.fastaFileInput.addEventListener("change", async (event) => {
  const file = event.target.files?.[0];
  if (!file) return;
  const text = await file.text();
  elements.fastaInput.value = text;
  runScan();
  event.target.value = "";
});

elements.guideInput.addEventListener("input", updateGuideMeta);

elements.mismatchInput.addEventListener("input", () => {
  elements.mismatchValue.textContent = elements.mismatchInput.value;
});

elements.scanBtn.addEventListener("click", runScan);

elements.clearBtn.addEventListener("click", () => {
  elements.fastaInput.value = "";
  lastScanReport = null;
  clearValidationError();
  renderReport({
    guide: "",
    records: [],
    totals: { sequences: 0, bases: 0, avgGc: 0, candidates: 0 },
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
  const rows = ["sequence_id,start,end,window,pam,pam_valid,mismatches,score"];
  for (const rec of lastScanReport.records) {
    for (const c of rec.candidates) {
      rows.push(
        [
          rec.id,
          c.start,
          c.end,
          c.sequence,
          c.pam ?? "",
          c.pamValid,
          c.mismatches,
          c.score,
        ].join(",")
      );
    }
  }
  downloadFile("geneweaver_results.csv", rows.join("\n"), "text/csv");
});

// Initialize with sample FASTA so the UI is immediately interactive
elements.fastaInput.value = SAMPLE_FASTA;
updateGuideMeta();
runScan();
