## Thermal Soaring Animation

Publish only the interactive HTML files in the repository root. Use one
Beijing time stamp for the two language versions.

- `Thermal_Soaring_en-YYYY-MM-DD-HHmm.html`
- `Thermal_Soaring_zh-YYYY-MM-DD-HHmm.html`

For example, use `Thermal_Soaring_en-2026-12-12-1402.html` for the English
animation. Keep both HTML files free of YAML front matter. Jekyll embeds the
newest English animation on `research.html` and links the Chinese version
when it has the same time stamp. Remove superseded files when publishing.

The local `_/preview-research.cjs` preview also discovers versions on each page
request, so refreshing the page picks up newly added files. Opening the raw
Research HTML directly with `file://` does not render Liquid templates.

## Funding Statistics

GitHub Pages refreshes the project publication counts and lists **before every
Jekyll build**. Push the updated `publications.html` and any new PDFs under
`publications/` together. Each paper needs a link to a local PDF containing its
funding acknowledgements; DOI and external arXiv links alone are not scanned.
For an existing paper, changing its status in `publications.html` is enough.

The workflow runs `node scripts/update-funding.js --require-matches` on the
build copy of `research.html`. It never commits generated results back to Git.
If no papers match any marked block, the build stops rather than publishing
all-zero statistics. Individual projects can still have zero papers. Check
**Sync Research project publications** in the Pages workflow log for details.

To preview or refresh the local source manually, run these commands from the repository root.
Node.js and `pdftotext` must be available on `PATH`; `pdftotextCommand` in
`data/funding-projects.json` can also specify the executable's absolute path.

```powershell
# Check the results without changing research.html.
node scripts/update-funding.js --dry-run

# Show the funding IDs detected in each PDF.
node scripts/update-funding.js --dry-run --verbose

# Write the updated counts and publication lists.
node scripts/update-funding.js
```

The PowerShell entry point delegates to the same Node.js script and returns its
exit code. The existing parameters remain supported:

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File scripts/update-funding.ps1 -DryRun
powershell.exe -NoProfile -ExecutionPolicy Bypass -File scripts/update-funding.ps1 -DryRun -Verbose
powershell.exe -NoProfile -ExecutionPolicy Bypass -File scripts/update-funding.ps1
```

Only the content between `funding:auto:start` and `funding:auto:end` comments is
regenerated. Project titles, funding amounts, targets and page layout are preserved.
An empty result is rendered as `0 papers`, without a placeholder publication.

- Status comes from `publications.html`: a venue marked accepted or in press
  counts as `completed`, even if only an `_arXiv.pdf` is available. Submitted or
  under-review papers count as `coming`. Otherwise the Published list
  (`ol.pub-list`) and Submitted list (`ul.pub-list`) determine the status.
  Only when both signals are absent does the script fall back to the filename
  (`_arXiv.pdf` means `coming`). Publication status is not checked online.
- A matching final PDF is preferred over the arXiv version for reading funding
  acknowledgements. Both versions together count as one paper per matching project.
- Publication labels come from the PDF filename, without its numeric prefix or
  `_arXiv` suffix. Renaming a PDF changes its generated label on the next run.
  Each list counts down with circled numbers and bolds only the journal and
  year (for example, ① **IJHMT2023**\_MultiGPUThermal\_R3).
- The script reads PDFs in column reading order and combines Funding and
  Acknowledgements sections. IDs found only outside those sections are reported
  for review, not counted. The log also reports publications without local PDFs;
  `0 papers` means no verified matches, not necessarily no submitted manuscripts.
- `R1`, `R2`, etc. follow the first occurrence of each recognized grant in the
  acknowledgements. For example, `1+4+2` means one first-ranked, four second-ranked
  and two third-ranked acknowledgements. Include external grants such as
  `2021M702077` in `rankTokens` even if they have no project card. A new grant
  not yet in `rankTokens` cannot contribute to the rank.
- For two numbers identifying one grant, put both under one token's `patterns`
  and use its canonical ID in `projects` and the page markers. For example,
  `G2019KY05101` and `D5000200570` both match `D5000200570`. A paper mentioning
  both counts once, at their earliest position, without shifting later ranks.
- Missing project configuration, missing ranking tokens, invalid markers or PDF
  extraction failures stop the update with a nonzero exit code before any write.

To add a project, add its recognized funding IDs to `rankTokens` and its project
entry to `projects` in `data/funding-projects.json`. Each project's `grantIds` must
refer to IDs in `rankTokens` (omitting `grantIds` uses the project ID). Add the
corresponding `completed` and/or `coming` blocks to its research-page entry:

```html
<!-- funding:auto:start project=GRANT_ID status=completed -->
(Completed) 0 papers:
<!-- funding:auto:end -->
<!-- funding:auto:start project=GRANT_ID status=coming -->
<br>(Coming..) 0 papers:
<!-- funding:auto:end -->
```

Run the focused regression checks with `node --test scripts/update-funding.test.js`.

## News Archives

News content is maintained in `_data/news.json` and rendered by `news.html`.
Each event has one story card with a `reports` array. Add reports there, then run
the command below. Each original report is downloaded and packaged into its own
verified ZIP under `news-backups`; only its lightweight cover remains outside
the package:

```powershell
node scripts/archive-news.js
```

Force-refresh every cold archive and its downloaded images:

```powershell
node scripts/archive-news.js --refresh
```

Cover selection follows the original webpage metadata (`og:image`), matching the cover chosen by WeChat. A substantial static body image is used only when the page does not provide cover metadata. For source pages with neither cover metadata nor article images, use a clearly editorial text cover rather than a site header or unrelated image. The HUST seminar announcements are examples.

For an explicitly chosen body image, set a positive, one-based `cover_index` on
that report. This choice takes priority over page metadata on refresh. If that
image cannot be downloaded, the refresh fails and retains the existing cover.
For a specific image link, set `cover_url` instead; it takes priority over both
`cover_index` and page metadata. The image is still downloaded to the local
cover file, and a failed download retains the existing cover.

Generate a labeled sheet for visual review with:

```powershell
powershell.exe -ExecutionPolicy Bypass -File scripts/build-news-cover-audit.ps1 -OutputPath news-cover-audit.png
```

Restore one story temporarily when its original link becomes unavailable:

```powershell
powershell.exe -ExecutionPolicy Bypass -File scripts/restore-news-archive.ps1 -Slug ARTICLE-SLUG
```

Running `node scripts/archive-news.js` again repackages any restored story. Package metadata and SHA-256 checksums are recorded in `news-backups/manifest.json`.

The `news-backups` directory stays in the website source repository but is excluded from the generated Jekyll site, so cold archives do not add weight to normal page delivery.

A story has `title`, `category`, `summary`, and one or more `reports`. Each report
retains its original `title`, `source`, `date`, ISO `datetime`, `url`, local
`image`, and unique `archive` slug. Optional `label` distinguishes reports from
the same publisher. `source_note` identifies a platform without counting it as
a separate source (for example, CSTAM's 澎湃号·政务 account).

The first report supplies the story's cover and main link. Each story is dated
by its earliest report, and stories are stored in reverse chronological order
using that date. Additional reports keep their own publication dates and links.
Stories about distinct events remain separate even when their research topics
overlap. Merging cards does not merge or delete source ZIPs.

For PDF reports, set `pdf_page` to the page number in the URL's `#page=N`
fragment. Initial capture and refresh use Poppler's `pdftoppm` to render the
cited page. The ZIP stores the entire PDF. The 2022 CSTAM annual report uses
the file's January 2, 2024 upload date.

When an original URL stops working, keep it in `url` and set `local_copy` to
`true` after placing a verified, readable copy in
`news-archive/restored/<archive>.html`. Keep the original URL on that page and
use permanent image paths. Routine repacking leaves this subdirectory intact.

The hero calculates Stories, Reports, Sources (unique source names across all
reports), and Archive span from this data. Archive and cover-audit scripts use
the same file. Report ZIP names and restore commands remain unchanged.

The Paper articles use the page's structured article body and configured `pic`
cover; its generic platform `og:image` icon is not an article cover. Run the
archive parser checks with `node --test scripts/archive-news.test.js`.
