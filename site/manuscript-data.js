const fs = require("fs");
const path = require("path");

const PROJECT_ROOT = path.resolve(__dirname, "..");
const OUTPUTS_DIR = path.join(PROJECT_ROOT, "results", "outputs");

/*
 * TEP-DR4 manuscript data context.
 *
 * This module reads pipeline outputs from results/outputs/ and creates a
 * context object for placeholder injection into the HTML components.
 *
 * Until the Gaia DR4 data is released (2 December 2026) and the pipeline
 * is executed, all data files are absent and the context returns empty/null
 * values, allowing the site to build with placeholder content.
 */

function createManuscriptContext(options = {}) {
  const { writeArtifact = true } = options;

  // Check if any pipeline output exists
  const hasData = fs.existsSync(path.join(OUTPUTS_DIR, "003_screening_fit_summary.csv"));
  if (!hasData) {
    return {
      screening: null,
      modelComparison: {},
      environment: null,
      nullControls: {},
      subsetControls: {},
      screeningBins: [],
      injection: {},
      fineZ: [],
      chameleonFine: null,
      selfScreening: null,
      tripleSummary: [],
      pittSummary: [],
      normalization: [],
      mlr: [],
      lobo: [],
      matched: {},
      alphaSweep: [],
      eccentricity: [],
      spatial: [],
      quartiles: {},
      systematic: {},
      mond: {},
      epoch: {},
      solarSystem: {},
      exoplanet: {},
    };
  }

  // Pipeline output readers will be populated here as steps are implemented.
  // Structure mirrors TEP-WB with additional DR4-specific channels.
  const screening = readSingleRecord("003_screening_fit_summary.csv", { required: false });
  const modelComparison = indexBy(
    readCsvRecords("003_model_comparison.csv", { required: false }),
    "model",
  );
  const environment = readSingleRecord("005_environment_results.csv", { required: false });
  const mond = indexBy(readCsvRecords("011_mond_efe_comparison.csv", { required: false }), "model");

  return {
    screening,
    modelComparison,
    environment,
    nullControls: {},
    subsetControls: {},
    screeningBins: readCsvRecords("003_screening_test_results.csv", { required: false }),
    injection: {},
    fineZ: [],
    chameleonFine: null,
    selfScreening: null,
    tripleSummary: [],
    pittSummary: [],
    normalization: [],
    mlr: [],
    lobo: [],
    matched: {},
    alphaSweep: [],
    eccentricity: [],
    spatial: [],
    quartiles: {},
    systematic: {},
    mond,
    epoch: {},
    solarSystem: {},
    exoplanet: {},
  };
}

// --- Helper functions (shared with TEP-WB pattern) ---

function readCsvRecords(fileName, options = {}) {
  const { required = true } = options;
  const filePath = path.join(OUTPUTS_DIR, fileName);
  if (!fs.existsSync(filePath)) {
    if (required) {
      throw new Error(`Missing required output: ${fileName}`);
    }
    return [];
  }
  const raw = fs.readFileSync(filePath, "utf8").trim();
  if (!raw) return [];
  const lines = raw.split(/\r?\n/).filter(Boolean);
  if (lines.length === 0) return [];
  return lines.slice(1).map((line) => parseCsvLineToObject(line, lines[0]));
}

function readSingleRecord(fileName, options = {}) {
  const records = readCsvRecords(fileName, options);
  return records.length > 0 ? records[0] : null;
}

function parseCsvLineToObject(line, headerLine) {
  const headers = parseCsvLine(headerLine);
  const values = parseCsvLine(line);
  const obj = {};
  for (let i = 0; i < headers.length; i += 1) {
    obj[headers[i]] = values[i] || "";
  }
  return obj;
}

function parseCsvLine(line) {
  const cells = [];
  let current = "";
  let inQuotes = false;
  for (let i = 0; i < line.length; i += 1) {
    const ch = line[i];
    if (ch === '"') {
      if (inQuotes && line[i + 1] === '"') {
        current += '"';
        i += 1;
      } else {
        inQuotes = !inQuotes;
      }
    } else if (ch === "," && !inQuotes) {
      cells.push(current);
      current = "";
    } else {
      current += ch;
    }
  }
  cells.push(current);
  return cells;
}

function indexBy(records, key) {
  const map = {};
  for (const r of records) {
    if (r[key]) map[r[key]] = r;
  }
  return map;
}

function injectPlaceholders(template, context, options = {}) {
  // Pass-through: no placeholder injection until pipeline data is available.
  // When data becomes available, this will inject numerical values into HTML
  // using the {{section.key}} pattern established in TEP-WB.
  return template;
}

module.exports = {
  createManuscriptContext,
  injectPlaceholders,
};
