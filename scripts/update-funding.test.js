const assert = require("node:assert/strict");
const fs = require("node:fs");
const os = require("node:os");
const path = require("node:path");
const { spawnSync } = require("node:child_process");
const test = require("node:test");

const projectId = "12672289";
const defaultConfig = {
  pdftotextCommand: "missing-pdftotext-test-command",
  rankTokens: [{ id: projectId }],
  projects: [{ id: projectId, grantIds: [projectId] }],
  statusLabels: { completed: "(Completed)", coming: "(Coming..)" }
};
const researchHtml = [
  '<h4 class="project-title">Project title</h4>',
  '<div class="project-meta">RMB 530,000</div>',
  '<details class="project-publications">',
  '    <summary>Publications</summary>',
  '    <div class="project-target">(Target) 6-8 papers</div>',
  `    <!-- funding:auto:start project=${projectId} status=completed -->`,
  "    stale completed content",
  "    <!-- funding:auto:end -->",
  `    <!-- funding:auto:start project=${projectId} status=coming -->`,
  "    stale coming content",
  "    <!-- funding:auto:end -->",
  "</details>",
  ""
].join("\n");

function fixture(t, { config = defaultConfig, html = researchHtml } = {}) {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), "update-funding-test-"));
  t.after(() => {
    const resolved = fs.realpathSync(root);
    assert.equal(path.dirname(resolved), fs.realpathSync(os.tmpdir()));
    assert.ok(path.basename(resolved).startsWith("update-funding-test-"));
    fs.rmSync(resolved, { recursive: true, force: true });
  });
  fs.mkdirSync(path.join(root, "scripts"));
  fs.mkdirSync(path.join(root, "data"));
  for (const name of ["update-funding.js", "update-funding.ps1"]) {
    fs.copyFileSync(path.join(__dirname, name), path.join(root, "scripts", name));
  }
  fs.writeFileSync(path.join(root, "data", "funding-projects.json"), JSON.stringify(config));
  fs.writeFileSync(path.join(root, "publications.html"), "<ol></ol>");
  const researchPath = path.join(root, "research.html");
  fs.writeFileSync(researchPath, html);
  return {
    root,
    read: () => fs.readFileSync(researchPath, "utf8"),
    node: (...args) => spawnSync(process.execPath, [path.join(root, "scripts", "update-funding.js"), ...args], {
      cwd: os.tmpdir(), encoding: "utf8"
    }),
    powershell: (...args) => spawnSync("powershell.exe", [
      "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
      path.join(root, "scripts", "update-funding.ps1"), ...args
    ], { cwd: os.tmpdir(), encoding: "utf8" })
  };
}

function expectedEmptyResult(html) {
  return html.replace("stale completed content", "(Completed) 0 papers:")
    .replace("stale coming content", "<br>(Coming..) 0 papers:");
}

for (const [name, eol] of [["LF", "\n"], ["CRLF", "\r\n"]]) {
  test(`empty results preserve layout and ${name} line endings`, t => {
    const html = researchHtml.replace(/\n/g, eol);
    const env = fixture(t, { html });
    const result = env.node();
    assert.equal(result.status, 0, result.stderr);
    assert.equal(env.read(), expectedEmptyResult(html));
    assert.doesNotMatch(env.read(), /_R\d/);
    assert.match(result.stdout, /Updated 2 funding block/);
  });
}

test("dry-run reports blocks without changing research.html", t => {
  const env = fixture(t);
  const result = env.node("--dry-run", "--verbose");
  assert.equal(result.status, 0, result.stderr);
  assert.equal(env.read(), researchHtml);
  assert.match(result.stdout, /Checked 2 funding block/);
});

test("the Pages build fails without overwriting statistics when no papers match", t => {
  const env = fixture(t);
  const result = env.node("--require-matches");
  assert.equal(result.status, 1);
  assert.match(result.stderr, /No papers matched any funding block/);
  assert.equal(env.read(), researchHtml);
});

test("an unreadable PDF stops the Pages build before writing", t => {
  const env = fixture(t);
  fs.writeFileSync(path.join(env.root, "publications.html"),
    '<ol class="pub-list"><li class="pub-item"><a href="publications/missing.pdf">PDF</a></li></ol>');
  const result = env.node("--require-matches");
  assert.equal(result.status, 1);
  assert.match(result.stderr, /Failed to read 1 PDF/);
  assert.equal(env.read(), researchHtml);
});

function runPapers(t, html, files, options = {}) {
  const env = fixture(t, options);
  fs.writeFileSync(path.join(env.root, "publications.html"), html);
  fs.mkdirSync(path.join(env.root, "publications"));
  for (const name of files) {
    const text = options.texts?.[name] ?? "Acknowledgements: " + projectId;
    fs.writeFileSync(path.join(env.root, "publications", name), text);
  }
  // Use plain-text fixtures instead of depending on a PDF renderer or platform-specific shell.
  const stub = path.join(env.root, "mock-pdftotext.cjs");
  fs.writeFileSync(stub, `require("node:child_process").execFileSync = (_, args) => {
    if (args.includes("-layout")) throw new Error("Expected reading order for multicolumn PDFs");
    return require("node:fs").readFileSync(args.at(-2), "utf8");
  };`);
  const result = spawnSync(process.execPath, ["--require", stub, "scripts/update-funding.js", "--verbose", "--require-matches"],
    { cwd: env.root, encoding: "utf8" });
  assert.equal(result.status, 0, result.stderr);
  return { html: env.read(), log: result.stdout, warnings: result.stderr };
}

test("grant aliases share one rank and external grants count before project IDs", t => {
  const config = JSON.parse(fs.readFileSync(path.join(__dirname, "../data/funding-projects.json"), "utf8"));
  const blocks = ["D5000200570", "614220119030103", "2023QNRC001"]
    .map(id => researchHtml.replaceAll(projectId, id)).join("");
  const texts = {
    "Old.pdf": "ACKNOWLEDGMENTS\n11902268 and 11772259, G2019KY05101 and 3102019PJ002.",
    "New.pdf": "Acknowled gement s\n11902268, 51906044\n\fChina (Grant No. D5000200570).",
    "Both.pdf": "Funding. G2019KY05101, D5000200570.\nAcknowledgements: 2023QNRC001",
    "Postdoc.pdf": "Funding. 12125204, 12388101, 2021M702077, 2023QNRC001.\nReferences",
    "Lab.pdf": "Acknowledgments\n51906044 and 11902268, GC300502-39, 614220119030103."
  };
  const files = Object.keys(texts);
  const items = files.map(name => `<li class="pub-item"><a href="publications/${name}">PDF</a></li>`);
  const { html, warnings } = runPapers(t, `<ol class="pub-list">${items.join("")}</ol>`, files,
    { config, html: blocks, texts });
  assert.equal(warnings, "");
  assert.match(html, /1\+0\+2 papers:<br>\s+③&nbsp;Old_R3; ②&nbsp;New_R3; ①&nbsp;Both_R1;/);
  assert.match(html, /0\+1\+0\+1 papers:<br>\s+②&nbsp;Both_R2; ①&nbsp;Postdoc_R4;/);
  assert.match(html, /0\+0\+0\+1 paper:<br>\s+①&nbsp;Lab_R4;/);
});

test("IDs outside funding sections and papers without local PDFs are flagged, not counted", t => {
  const { html, warnings } = runPapers(t, `<ol class="pub-list">
    <li class="pub-item"><a href="publications/Real.pdf">PDF</a></li>
    <li class="pub-item"><a href="publications/Body.pdf">PDF</a></li>
    <li class="pub-item"><a href="publications/Ref.pdf">PDF</a></li>
    <li class="pub-item">Submitted</li>
  </ol>`, ["Real.pdf", "Body.pdf", "Ref.pdf"], { texts: {
    "Body.pdf": "Background: " + projectId,
    "Ref.pdf": "Funding: none.\nReferences\n" + projectId
  } });
  assert.match(html, /1 paper:<br>\s+①&nbsp;Real_R1;/);
  assert.doesNotMatch(html, /Body_R|Ref_R/);
  assert.match(warnings, /Body: .*outside funding sections/);
  assert.match(warnings, /Ref: .*outside funding sections/);
  assert.match(warnings, /Skipped 1 publication/);
});

test("publication status takes precedence over the linked PDF format", t => {
  const { html } = runPapers(t, `
    <ul class="pub-list">
      <li class="pub-item recent"><div class="pub-venue"><i>Under review</i></div>
        <a href="./publications/Review.pdf">PDF</a></li>
      <li class="pub-item"><div class="pub-title">Accepted trajectories</div>
        <a href="./publications/Preprint_arXiv.pdf">PDF</a></li>
      <li class="pub-item"><div class="pub-venue">Journal, <i>accepted for publication</i>.
        <div><a href="./publications/Accepted_arXiv.pdf">PDF</a></div></div></li>
    </ul>
    <ol class="pub-list" reversed>
      <li class="pub-item"><a href="./publications/Published_arXiv.pdf">PDF</a></li>
    </ol>`, ["Review.pdf", "Preprint_arXiv.pdf", "Accepted_arXiv.pdf", "Published_arXiv.pdf"]);
  assert.match(html, /\(Completed\) 2 papers:<br>\s+②&nbsp;Accepted_R1; ①&nbsp;Published_R1;/);
  assert.match(html, /\(Coming\.\.\) 2 papers:<br>\s+②&nbsp;Review_R1; ①&nbsp;Preprint_R1;/);
});

test("project lists number papers in reverse and emphasize only the journal and year", t => {
  const files = Array.from({ length: 21 }, (_, i) => `IJHMT2023_Study${i + 1}.pdf`);
  const items = files.map(file => `<li class="pub-item"><a href="publications/${file}">PDF</a></li>`);
  const { html } = runPapers(t, `<ol class="pub-list">${items.join("")}</ol>`, files);
  assert.ok(html.includes("㉑&nbsp;<strong>IJHMT2023</strong>_Study1_R1; ⑳&nbsp;<strong>IJHMT2023</strong>_Study2_R1;"));
  assert.ok(html.includes("①&nbsp;<strong>IJHMT2023</strong>_Study21_R1;"));
  assert.match(html, /\(Coming\.\.\) 0 papers:/);
});

test("a final PDF is preferred and a duplicate preprint counts only once", t => {
  const { html, log } = runPapers(t, `
    <ul class="pub-list"><li class="pub-item"><a href="./publications/Paper_arXiv.pdf">PDF</a></li></ul>
    <ol class="pub-list"><li class="pub-item"><a href="./publications/Paper_arXiv.pdf">PDF</a></li></ol>`,
    ["Paper_arXiv.pdf", "Paper.pdf"]);
  assert.match(log, /Paper \[completed, .*Paper\.pdf\]/);
  assert.match(html, /\(Completed\) 1 paper:<br>\s+①&nbsp;Paper_R1;/);
  assert.match(html, /\(Coming\.\.\) 0 papers:/);
});

const invalidCases = [
  {
    name: "project missing from configuration",
    config: { ...defaultConfig, projects: [] },
    error: /12672289.*missing from projects/
  },
  {
    name: "grant missing from rankTokens",
    config: { ...defaultConfig, rankTokens: [] },
    error: /12672289.*missing from rankTokens/
  },
  {
    name: "project has an empty grantIds list",
    config: { ...defaultConfig, projects: [{ id: projectId, grantIds: [] }] },
    error: /12672289 has no grantIds/
  },
  {
    name: "unknown status",
    html: researchHtml.replace("status=coming", "status=pending"),
    error: /unsupported funding status "pending"/
  },
  {
    name: "unmatched block marker",
    html: researchHtml.replace("<!-- funding:auto:end -->", ""),
    error: /Malformed or unmatched/
  }
];

for (const scenario of invalidCases) {
  test(`${scenario.name} fails before PDF processing or writes`, t => {
    const env = fixture(t, scenario);
    // A missing PDF must not mask the earlier configuration error.
    fs.writeFileSync(path.join(env.root, "publications.html"),
      '<!-- Paper --><li class="pub-item"><a href="./publications/missing.pdf">PDF</a></li>');
    const before = env.read();
    const result = env.node();
    assert.equal(result.status, 1);
    assert.match(result.stderr, scenario.error);
    assert.doesNotMatch(result.stderr, /failed to read|ENOENT/);
    assert.equal(env.read(), before);
  });
}

test("unknown command options do not trigger an update", t => {
  const env = fixture(t);
  const result = env.node("--dryrun");
  assert.equal(result.status, 1);
  assert.match(result.stderr, /Unknown argument/);
  assert.equal(env.read(), researchHtml);
});

test("PowerShell forwards flags and uses the same empty-result behavior", { skip: process.platform !== "win32" }, t => {
  const env = fixture(t);
  const dry = env.powershell("-DryRun", "-Verbose");
  assert.equal(dry.status, 0, dry.stderr);
  assert.match(dry.stdout, /Checked 2 funding block/);
  assert.equal(env.read(), researchHtml);
  const write = env.powershell();
  assert.equal(write.status, 0, write.stderr);
  assert.equal(write.stderr, "");
  assert.equal(env.read(), expectedEmptyResult(researchHtml));
});

test("PowerShell returns Node's failure exit code without writing", { skip: process.platform !== "win32" }, t => {
  const env = fixture(t, { config: { ...defaultConfig, projects: [] } });
  const result = env.powershell();
  assert.equal(result.status, 1);
  assert.match(result.stderr, /12672289.*missing from projects/);
  assert.equal(env.read(), researchHtml);
});
