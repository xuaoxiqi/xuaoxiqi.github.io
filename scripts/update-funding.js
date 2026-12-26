const fs = require("fs");
const path = require("path");
const { execFileSync } = require("child_process");

const ROOT = path.resolve(__dirname, "..");
const CONFIG_PATH = path.join(ROOT, "data", "funding-projects.json");
const PUBLICATIONS_PATH = path.join(ROOT, "publications.html");
const RESEARCH_PATH = path.join(ROOT, "research.html");

const args = new Set(process.argv.slice(2));
const dryRun = args.has("--dry-run");
const verbose = args.has("--verbose");

const config = JSON.parse(fs.readFileSync(CONFIG_PATH, "utf8"));
const rankTokens = config.rankTokens || [];
const projects = config.projects || [];
const fundingBlockPattern =
  /([ \t]*)<!-- funding:auto:start\s+project=([^\s]+)\s+status=([^\s]+)\s*-->\r?\n[\s\S]*?\r?\n[ \t]*<!-- funding:auto:end -->/g;

function validateFundingConfiguration(html) {
  const projectIds = new Set(projects.map((project) => project.id));
  const tokenIds = new Set(rankTokens.map((token) => token.id));
  const issues = new Set();

  for (const project of projects) {
    const grantIds = project.grantIds || [project.id];
    if (grantIds.length === 0) {
      issues.add(`Project ${project.id} has no grantIds in data/funding-projects.json.`);
    }
    for (const grantId of grantIds) {
      if (!tokenIds.has(grantId)) {
        issues.add(`Project ${project.id}: grant ${grantId} is missing from rankTokens in data/funding-projects.json.`);
      }
    }
  }

  const blocks = [...html.matchAll(fundingBlockPattern)];
  if (blocks.length === 0) {
    issues.add("No valid funding:auto blocks found in research.html.");
  }
  const starts = html.match(/<!--\s*funding:auto:start\b/g) || [];
  const ends = html.match(/<!--\s*funding:auto:end\s*-->/g) || [];
  if (starts.length !== blocks.length || ends.length !== blocks.length) {
    issues.add("Malformed or unmatched funding:auto markers in research.html.");
  }
  for (const [, , projectId, status] of blocks) {
    if (!projectIds.has(projectId)) {
      issues.add(`research.html references project ${projectId}, which is missing from projects in data/funding-projects.json.`);
    }
    if (status !== "completed" && status !== "coming") {
      issues.add(`Project ${projectId}: unsupported funding status "${status}" in research.html.`);
    }
  }

  if (issues.size > 0) {
    throw new Error(`Funding configuration is incomplete:\n- ${[...issues].join("\n- ")}`);
  }
}

function escapeRegex(value) {
  return value.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
}

function defaultLabelFromStem(stem) {
  return stem.replace(/^\d+_/, "").replace(/_arXiv$/i, "");
}

function normalizeHref(href) {
  return href.replace(/^\.\//, "").replace(/\//g, path.sep);
}

function runPdftotext(pdfPath) {
  // Read down each column. With -layout a continuation at top right can precede its heading.
  return execFileSync(config.pdftotextCommand || "pdftotext", ["-enc", "UTF-8", pdfPath, "-"], {
    cwd: ROOT,
    encoding: "utf8",
    maxBuffer: 20 * 1024 * 1024,
    stdio: ["ignore", "pipe", "pipe"]
  }).normalize("NFKC");
}

function extractFundingText(text) {
  // Some PDFs space out the heading ("Acknowled gement s"). Ignore CRediT's "Funding acquisition".
  const markerPattern = /\b(?:Funding(?=[ \t]*[.:]|\s+Data\b|[ \t]*\r?\n)|Acknowled\s*ge?ment(?:\s*s)?\b)/gi;
  const markers = [...text.matchAll(markerPattern)];
  const stopPattern =
    /\b(?:Declaration of interests|Conflict of interest|Author ORCIDs|Data availability|Author declarations|Appendix|References|Supplementary materials)\b/i;
  return markers.map(({ index }, i) => {
    const end = Math.min(index + 3500, markers[i + 1]?.index ?? text.length);
    return text.slice(index, end).split(stopPattern, 1)[0];
  }).join("\n");
}

function findToken(text, token) {
  let best = null;
  for (const pattern of token.patterns || [token.id]) {
    const re = new RegExp(`(^|[^A-Za-z0-9])(${escapeRegex(pattern)})(?![A-Za-z0-9])`, "i");
    const match = re.exec(text);
    if (!match) continue;
    const index = match.index + match[1].length;
    if (best === null || index < best) best = index;
  }
  return best;
}

function extractFundingOrder(fundingText) {
  const hits = [];
  for (const token of rankTokens) {
    const index = findToken(fundingText, token);
    if (index !== null) hits.push({ id: token.id, index });
  }
  hits.sort((a, b) => a.index - b.index);

  const seen = new Set();
  return hits
    .filter((hit) => {
      if (seen.has(hit.id)) return false;
      seen.add(hit.id);
      return true;
    })
    .map((hit) => hit.id);
}

function publicationStatus(block, listTag) {
  // Match the published/submitted lists used by js/publications.js, not the PDF version.
  const venue = block.match(/<div class="pub-venue"[^>]*>([\s\S]*?)<\/div>/i)?.[1] || "";
  const text = venue.replace(/<[^>]+>/g, " ").replace(/&nbsp;/gi, " ");
  if (/\b(?:accepted|in\s+press)\b/i.test(text)) return "completed";
  if (/\b(?:submitted|under\s+review)\b/i.test(text)) return "coming";
  if (!listTag) return null;
  return listTag === "ol" ? "completed" : "coming";
}

function parsePublications() {
  const html = fs.readFileSync(PUBLICATIONS_PATH, "utf8").replace(/<!--[\s\S]*?-->/g, "");
  const listPattern = /<(ol|ul)\b[^>]*\bclass="pub-list\b[^"]*"[^>]*>([\s\S]*?)<\/\1>/g;
  const lists = Array.from(html.matchAll(listPattern), ([, tag, content]) => ({ tag, content }));
  if (!lists.length) lists.push({ content: html });
  const itemPattern = /<li class="pub-item\b[^"]*"[^>]*>([\s\S]*?)<\/li>/g;
  const candidatesByLabel = new Map();
  const readErrors = [];
  let withoutPdf = 0;
  let order = 0;

  function addCandidate(relativePdfPath, itemOrder, status) {
    const stem = path.basename(relativePdfPath, ".pdf");
    const label = defaultLabelFromStem(stem);
    const isArxiv = /_arXiv$/i.test(stem);
    const candidate = {
      label,
      isArxiv,
      status,
      relativePdfPath,
      absolutePdfPath: path.join(ROOT, relativePdfPath),
      order: itemOrder
    };
    const candidates = candidatesByLabel.get(label) || [];
    candidates.push(candidate);
    candidatesByLabel.set(label, candidates);
  }

  for (const { tag, content } of lists) {
    for (const [, block] of content.matchAll(itemPattern)) {
      const status = publicationStatus(block, tag);
      const itemOrder = order++;
      const links = [...block.matchAll(/<a\b[^>]*href="((?:\.\/)?publications\/[^"]+\.pdf)"/gi)];
      if (!links.length) withoutPdf++;
      for (const [, href] of links) {
        const relativePdfPath = normalizeHref(href);
        addCandidate(relativePdfPath, itemOrder, status);

        if (/_arXiv\.pdf$/i.test(relativePdfPath)) {
          const finalPdfPath = relativePdfPath.replace(/_arXiv\.pdf$/i, ".pdf");
          if (fs.existsSync(path.join(ROOT, finalPdfPath))) {
            addCandidate(finalPdfPath, itemOrder, status);
          }
        }
      }
    }
  }

  if (withoutPdf) {
    console.warn(`Skipped ${withoutPdf} publication(s) with no local PDF; funding not verified.`);
  }

  const entries = [];
  for (const [label, candidates] of candidatesByLabel.entries()) {
    candidates.sort((a, b) => a.order - b.order || Number(a.isArxiv) - Number(b.isArxiv));
    const chosen = candidates.find((candidate) => !candidate.isArxiv) || candidates[0];
    const status = candidates.some((candidate) => candidate.status === "completed")
      ? "completed"
      : chosen.status || (chosen.isArxiv ? "coming" : "completed");

    let fundingOrder = [];
    try {
      const pdfText = runPdftotext(chosen.absolutePdfPath);
      const fundingText = extractFundingText(pdfText);
      fundingOrder = extractFundingOrder(fundingText);
      const outside = extractFundingOrder(pdfText).filter(id => !fundingOrder.includes(id));
      if (outside.length) {
        console.warn(`${label}: check IDs outside funding sections (not counted): ${outside.join(", ")}`);
      }
      if (verbose) {
        console.log(`${label} [${status}, ${chosen.relativePdfPath}]: ${fundingOrder.join(", ") || "no funding tokens found"}`);
      }
    } catch (error) {
      const message = `${chosen.relativePdfPath}: ${error.message}`;
      console.warn(`Warning: failed to read ${message}`);
      readErrors.push(message);
    }

    if (fundingOrder.length > 0) {
      entries.push({
        label,
        status,
        fundingOrder,
        source: chosen.relativePdfPath,
        order: chosen.order
      });
    }
  }

  if (readErrors.length > 0) {
    throw new Error(`Failed to read ${readErrors.length} PDF(s):\n${readErrors.join("\n")}`);
  }

  return entries;
}

function projectRank(entry, project) {
  for (const grantId of project.grantIds || [project.id]) {
    const index = entry.fundingOrder.indexOf(grantId);
    if (index >= 0) return index + 1;
  }
  return null;
}

function sortEntries(entries, status) {
  const preferred = config.statusOrder?.[status] || [];
  const position = (label) => {
    const index = preferred.indexOf(label);
    return index === -1 ? Number.POSITIVE_INFINITY : index;
  };
  return [...entries].sort((a, b) => {
    const preferredDiff = position(a.label) - position(b.label);
    if (preferredDiff !== 0) return preferredDiff;
    return a.order - b.order;
  });
}

function buildProjectResults(entries) {
  const results = {};
  for (const project of projects) {
    results[project.id] = {};
    for (const entry of entries) {
      const rank = projectRank(entry, project);
      if (rank === null) continue;
      const statusEntries = results[project.id][entry.status] || [];
      statusEntries.push({ ...entry, rank });
      results[project.id][entry.status] = statusEntries;
    }
    for (const status of Object.keys(results[project.id])) {
      results[project.id][status] = sortEntries(results[project.id][status], status);
    }
  }
  return results;
}

function countSummary(entries) {
  if (entries.length === 0) return "0";
  const maxRank = Math.max(...entries.map((entry) => entry.rank));
  const counts = Array.from({ length: maxRank }, () => 0);
  for (const entry of entries) {
    counts[entry.rank - 1] += 1;
  }
  return counts.join("+");
}

function circledNumber(value) {
  // Unicode splits circled numbers into three ranges, ending at 50.
  if (value <= 20) return String.fromCodePoint(0x2460 + value - 1);
  if (value <= 35) return String.fromCodePoint(0x3251 + value - 21);
  if (value <= 50) return String.fromCodePoint(0x32b1 + value - 36);
  return `(${value})`;
}

function renderPaperLabel(label) {
  return label.replaceAll("&", "&amp;").replaceAll("<", "&lt;").replaceAll(">", "&gt;")
    .replace(/^[A-Za-z][A-Za-z0-9.-]*\d{4}(?=_|$)/, "<strong>$&</strong>");
}

function renderBlock(projectId, status, indent, results, eol = "\n") {
  const entries = results[projectId]?.[status] || [];
  const label = config.statusLabels?.[status] || `(${status})`;
  const labelPrefix = status === "coming" ? "<br>" : "";
  const unit = entries.length === 1 ? "paper" : "papers";
  const lines = [`${indent}${labelPrefix}${label} ${countSummary(entries)} ${unit}:${entries.length > 0 ? "<br>" : ""}`];
  if (entries.length > 0) {
    const total = entries.length;
    const items = entries
      .map((entry, index) => `${circledNumber(total - index)}&nbsp;${renderPaperLabel(entry.label)}_R${entry.rank}`)
      .join("; ");
    lines.push(`${indent}${items};`);
  }
  return lines.join(eol);
}

function updateResearch(results) {
  const html = fs.readFileSync(RESEARCH_PATH, "utf8");
  validateFundingConfiguration(html);
  const crlfCount = (html.match(/\r\n/g) || []).length;
  const lfOnlyCount = (html.match(/(?<!\r)\n/g) || []).length;
  const eol = crlfCount >= lfOnlyCount ? "\r\n" : "\n";
  let replacements = 0;
  let hasPapers = false;
  const updated = html.replace(fundingBlockPattern, (match, indent, projectId, status) => {
    replacements += 1;
    if (results[projectId]?.[status]?.length) hasPapers = true;
    return [
      `${indent}<!-- funding:auto:start project=${projectId} status=${status} -->`,
      renderBlock(projectId, status, indent, results, eol),
      `${indent}<!-- funding:auto:end -->`
    ].join(eol);
  });

  if (replacements === 0) {
    throw new Error("No funding:auto markers found in research.html.");
  }
  if (args.has("--require-matches") && !hasPapers) {
    throw new Error("No papers matched any funding block. Check publications.html, PDFs and grant IDs before publishing.");
  }

  if (!dryRun) {
    fs.writeFileSync(RESEARCH_PATH, updated, "utf8");
  }
  return replacements;
}

function printSummary(results) {
  for (const project of projects) {
    const statuses = results[project.id] || {};
    for (const status of Object.keys(statuses)) {
      const entries = statuses[status];
      if (entries.length === 0) continue;
      const detail = entries.map((entry) => `${entry.label}_R${entry.rank}`).join(", ");
      console.log(`${project.id} ${status}: ${countSummary(entries)} (${detail})`);
    }
  }
}

try {
  const supportedArgs = ["--dry-run", "--verbose", "--require-matches"];
  const unknownArgs = [...args].filter((arg) => !supportedArgs.includes(arg));
  if (unknownArgs.length > 0) {
    throw new Error(`Unknown argument(s): ${unknownArgs.join(", ")}. Supported options: ${supportedArgs.join(", ")}.`);
  }
  validateFundingConfiguration(fs.readFileSync(RESEARCH_PATH, "utf8"));
  const entries = parsePublications();
  const results = buildProjectResults(entries);
  const replacementCount = updateResearch(results);
  printSummary(results);
  console.log(`${dryRun ? "Checked" : "Updated"} ${replacementCount} funding block(s) in research.html.`);
} catch (error) {
  console.error(error.message);
  process.exitCode = 1;
}
