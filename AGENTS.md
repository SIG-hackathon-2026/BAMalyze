# AGENTS.md – BAMalyze design guidelines

The HTML report is the **visual source of truth**: [src/bamalyze/templates/report.html](src/bamalyze/templates/report.html) (HTML + CSS + vanilla JS in one file, data injected as JSON by [report.py](src/bamalyze/report.py)). New UI must look like it was always part of that page. When in doubt, copy the nearest existing component rather than inventing one.

## 1. Principles

- **Self-contained and offline.** One HTML file; no CDN, no web fonts, no images, no JS/CSS frameworks or chart libraries, no build step. Do not add frontend dependencies. **Single exception: igv.js** for the genome viewer (§5), vendored as `src/bamalyze/vendor/igv.min.js` (MIT, `IGV-LICENSE`) and inlined by `render_html` via `__IGV_JS__`, never loaded from a CDN. Update it by replacing that file (and the version in the `Instellingen` row and README). Charts are hand-built SVG via the helpers `el()`, `txt()`, `niceTicks()`, `xyChart()`, `makeTable()`, `miniStats()`, `statusChip()`, `bullet()`, `showTip()`.
- **Scientific clarity over decoration.** Flat, quiet, data-first. No gradients, no shadows (except the tooltip), no animation, no 3D, no pie charts, no decorative icons. Units must always be clear: tiles, mini-stats, tooltips, chart labels and QC values show the unit with the number (`×`, `%`, `bp/kb/Mb/Gb`); in tables the unit may follow from the column instead (lengths and positions in bp, depth columns in ×, `≥X×` columns in %), so cells show plain formatted numbers.
- **Visual hierarchy:** page title (22px) → key-figure tiles (26px values) → cards (15px headings) with a muted description (12.5px) → controls → chart/table → legend/note. Most important metrics first; details and settings last (`Instellingen` card is last).
- **Data-driven rendering.** Python computes the statistics and puts them in the JSON payload. The template formats and draws, and may derive *display series* from the payload: the cumulative-coverage curve and histogram bin grouping from `hist`, axis ranges (99th-percentile cap of the depth axis), the p99 clipping of the track chart, and thinning of overlapping labels. New statistics belong in Python; new display series preferably in [visualization.py](src/bamalyze/visualization.py) (§6). Build DOM with `createElement` + `textContent` (never `innerHTML` with data). Keep the `<`, `>`, `&` escaping in `render_html`.
- **Language:** all UI text is **Dutch** (`<html lang="nl">`). Numbers in text, tiles, tables and tooltips are formatted with `nf()`/`pf()`/`bp()` (`nl-NL` locale, `–` for null); position axes use `posFmt()`. Axis tick labels may be plain `value + unit` (e.g. `v + "×"`, `v + "%"`), as in the coverage, histogram and track charts; these ticks have no thousands separator. Keep QC status words `PASS/WARN/FAIL` in English.

## 2. Colour (CSS variables only)

Never hard-code colours in new rules or JS; use the `:root` variables. Light is default; dark applies via `prefers-color-scheme` **and** `[data-theme="dark"]`. **Any theme-dependent variable must be defined in all three blocks** (light `:root`, the media-query block, `:root[data-theme="dark"]`). A variable with the same value in both themes (currently only the status fills `--st-good/--st-warn/--st-crit`) is defined once, in the light `:root`, and inherited by the dark themes.

Existing literal colours that are allowed: the status-icon glyphs (`#fff`, and `#0b0b0b` on WARN) and the tooltip shadow `rgba(0,0,0,.14)`. Do not add others.

| Variable | Light | Dark | Use |
|---|---|---|---|
| `--page` | `#f9f9f9` | `#0b0b0b` | page background |
| `--surface` | `#ffffff` | `#191919` | cards, tiles, tables, tooltip, controls |
| `--ink` | `#191919` | `#efefef` | primary text, values |
| `--ink-2` | `#666666` | `#9c9c9c` | secondary text, labels, axis text |
| `--grid` / `--axis` | `#e7e7e7` / `#c2c2c2` | `#303030` / `#474747` | gridlines & row dividers / axes, input borders |
| `--border` | `rgba(11,11,11,.10)` | `rgba(255,255,255,.10)` | card/tile/table borders |
| `--series`, `--series-fill`, `--series-hover` | `#257de0`, `rgba(37,125,224,.14)`, `#1b64be` | `#338ced`, `rgba(51,140,237,.20)`, `#6aabf1` | the single data colour (lines, areas, bars, links, hover) |
| `--ref` | `#f47230` | `#e76624` | reference/mean lines (dashed) only |
| `--good` / `--bad` | `#006c10` / `#c22e2f` | `#53c556` / `#eb6263` | text colour: fully covered (`td.full`) / low value (`td.lo`) |
| `--warn-bg` | `#fff4d6` | `#3a2f10` | `.alert` background |
| `--st-good` / `--st-warn` / `--st-crit` | `#0aac23` / `#fbb315` / `#dc3c3d` | same | status icon fills |
| `--z-pass` / `--z-warn` / `--z-fail` | green .16 / amber .30 / red .18 alpha | .22 / .26 / .26 | translucent QC zones |

Semantics: **blue = data**, **orange dashed = reference/average**, **green/amber/red = QC status or threshold quality only**. Do not use green/amber/red for decoration or as extra series colours. Never convey meaning by colour alone (status always has icon glyph + text; low values are also bold).
For multi-series charts (not yet present) keep `--series` as the primary and add new variables for further series in all three theme blocks, distinguishing also by line style (dash) and legend.

## 3. Typography

- Font stack: `system-ui, -apple-system, "Segoe UI", sans-serif`; base `14px/1.45` on `body`. Numbers in tables/charts use `font-variant-numeric: tabular-nums`.
- Sizes/weights in use: h1 22px/650 · tile value 26px/650 · mini-stat value 19px/650 · card `h2` 15px/650 · body 14px · table 12.5px · desc 12.5px · `dl.meta` 12.5px · `.sub`, `.controls`, `.qcsum`, alert 13px · tile/mini labels, legend, `.zlegend`, `.note`, `.thr`, tooltip, `.btn` 12px (mini sub 11.5px) · chart text and status-icon glyph 11px · tooltip value 14px/650 · `th` 600 · status text 600 · `.st.NA` 500 · status-icon glyph 800. Use weights 500/600/650 (800 only for the status glyph); do not introduce other sizes without need.
- Labels (`.k`, `.s`, `.desc`, `dt`) are `--ink-2`; values are `--ink`. Long text uses `overflow-wrap: anywhere`.

## 4. Layout, spacing, responsiveness

- `main`: `max-width: 1180px; margin: 0 auto; padding: 28px 16px 48px`. Single column of full-width cards; pair related small cards in `.grid2` (2 equal columns, `gap: 16px`, collapses to 1 column at `max-width: 860px`).
- `.tiles`: `grid; repeat(auto-fit, minmax(150px, 1fr)); gap: 12px; margin: 22px 0`. `.mini`: `repeat(auto-fit, minmax(118px, 1fr)); gap: 14px 16px`. Prefer `auto-fit/minmax` grids over media queries.
- Spacing scale in use: 2/4/5/6/8/10/12/14/16/18/20/22/28/48 px (5px only for `.zlegend` swatch spacing, 48px only for the bottom padding of `main`). Cards stack with `margin-bottom: 16px`; `.card` has `min-width: 0` (needed so charts/tables shrink in grids).
- Radii: card/tile 10px · table wrapper/alert/tooltip 8px · inputs/buttons 6px · bar tops ≤4px · legend swatches 2px · bullet-chart value bar 1px · status icon 50% (circle). Line-shaped legend keys (`.zlegend i.val`, `i.med`) have radius 0.
- Must work from ~320px to wide desktop; wide tables scroll inside `.tablewrap`, never the page. Below ~330px the key-figure tiles stack in one column; that is accepted. Responsive charts are re-drawn on resize (debounced 120ms through `drawAll()`) and use `viewBox` with width from `host.clientWidth` (min 280). Register any new responsive chart in `drawAll()`. Fixed-size inline charts inside table cells (the 240px `bullet()`) are drawn once and are not registered.
- Elements hidden when not applicable use the `hidden` attribute (`[hidden]{display:none!important}`), e.g. `#qcCard`, `#regionCard`, `#contigBarCard`.

## 5. Components (reuse these)

- **Card:** `<section class="card"><h2>…</h2><p class="desc">…</p>[.controls][content][.legend|.zlegend][.note]</section>`. Background `--surface`, `1px solid --border`, radius 10px, padding `16px 18px`.
- **Tile (`.tile` > `.k` / `.v` / `.s`)** for headline numbers; **`.mini` > div(`.k`,`.v`,`.s`)** for stat groups inside cards. Create them via `tile()` / `miniStats()`.
- **Controls (`.controls`)**: flex row, gap `10px 18px`, 13px `--ink-2`; native `<select>` and checkbox inside `<label>`; `.btn` for buttons (12px, `--axis` border, radius 6px). Keep native form elements, keep labels visible.
- **Table:** use `makeTable(table, cols, rows, initialSort, onRow)` inside `.tablewrap` (`max-height: 560px`, scrolls both ways, 1px `--border`, radius 8px). Cols: `{h, title, num, v, f, cls}`. Numeric columns right-aligned, first column left-aligned and sticky, header sticky/clickable with `aria-sort` ▲/▼ (new numeric sorts default descending). 12.5px, cell padding `6px 10px`, row divider `1px --grid`, `white-space: nowrap` (use `td.thr` for wrapped text). Threshold-percentage cells use `pctCls`: `full` (≥99.995%, `--good`) and `lo` (<90%, `--bad`, bold). `≥X×` columns get a `title` explaining them; other headers (`SD`, `Gem. depth`, `Doel-bp`, …) do not need one. Exception: a table whose cells contain components (status chips, bullet charts) and whose row order is fixed, like the qc.watch table, is built directly with `createElement` without sorting (header cells with `cursor: default`). Optional `onRow(row)` makes rows clickable (class `click`, `tabindex=0`, Enter also triggers it); used to open a region in the genome viewer.
- **Definition list `dl.meta`** (`max-content 1fr`, gap `4px 16px`, 12.5px) for key/value settings.
- **Alert `.alert`**: `--warn-bg` background, radius 8px, padding `8px 12px`, 13px – for warnings only (no separate error/info styles exist; add one only with theme variables in all three blocks).
- **Tooltip `#tip`** (single fixed element): `showTip(ev, value, lines)` / `hideTip()`. Bold 14px value, then 12px `--ink-2` lines; max-width 280px. Attach to `pointermove`, hide on `pointerleave`.
- **Link `a`:** `--series` colour with the browser's default underline; external links `target="_blank" rel="noopener"`. In light mode this is 4.1:1 contrast; that is accepted for links because the underline also marks them (see §8.4).
- **Genome viewer (`#igvCard`)**: igv.js inside `.igv` (radius 8px, `--viewer-bg`; IGV draws its own light UI, so `--viewer-bg` stays white in dark mode). Reference = contig names/lengths from the BAM header (`format: "chromsizes"`), no FASTA. Jump to a locus only via `igvGoTo(contig, start, end)` (1-based, inclusive); spans over 30 kb open on the middle 10 kb, because IGV only draws reads below ~30 kb. Alignments are embedded by default: [igv.py](src/bamalyze/igv.py) builds a slimmed-down BAM (only position, CIGAR, flags, MAPQ, mate fields and read name of reads that pass the depth read filters; no sequences, qualities or tags) and `D.igv.embedded` carries it base64-encoded with its index. This is the one accepted exception to compact payloads; it is capped by `--igv-max-mb` (default 25 MB), above which `D.igv.embedded` is `null` and `D.igv.note` says why. The user can always load a BAM by drag & drop on the card or the file input; the report never fetches local files itself. Create the browser with `loadDefaultGenomes: false`, otherwise igv.js requests genome lists from igv.org. With `--no-igv` `D.igv` is `null`: the card stays `hidden`, igv.js is not inlined, and IGV hints/click handlers are not attached, so guard any new IGV feature with `D.igv`. Do not restyle IGV's internal UI.
- **Notes (`.note`)**: 12px `--ink-2`, `margin-top: 8px` for caveats under a component.

## 6. Charts and visualisations

Use `xyChart(host, opts)` for line/area (`type` omitted) and bar charts (`type:"bar"`), or follow the horizontal-bar pattern in `drawContigBars()`. Options: `x, y, xMin, xMax, yMax, xFmt, yFmt, xTitle, yTitle, tip, ref:{y,label}, marks:[{x,y,label}], height, barW, aria`.

- Wrapper `<div class="chart" id="…">`; SVG is `width:100%`, default height **260px** (track chart 280px). Margins `l:52 r:16 t:14 b:40`.
- Classes (inside `.chart`): `.gridl` (`--grid`, 1px), `.axisl` (`--axis`, 1px; the zero line and tick marks), `.line` (`--series`, 2px, round joins), `.area` (`--series-fill`), `.bar` / `.bar.hl` (`--series` / `--series-hover`, rounded top corners ≤4px), `.ref` (`--ref`, 1.5px, dash `5 4`), `.reflabel`/`.lbl` (`--ink`, 600, with 4px `--surface` halo via `paint-order: stroke`), `.cross`, `.dot` (r=4, 2px `--surface` ring). Axis text is 11px `--ink-2`, tabular-nums; y labels right-aligned 8px left of the axis, x labels centred 16px below.
- Axes: horizontal gridlines only for vertical charts; always start y at 0; ticks via `niceTicks` (≈5 on y, one per ~90px on x); axis titles (`xTitle`, rotated `yTitle`) in the same 11px muted text. Units in tick labels (`50%`, `30×`, `Mb`/`kb` via `posFmt`).
- Legend: `.legend` (12px `--ink-2`, gap 16px) with `<i>` swatch: solid 2px `--series` line, `.ref` dashed `--ref`. Only needed when more than one encoding appears; single series is explained by the card `.desc`.
- Interactivity: crosshair + dot + tooltip on hover (transparent hit `rect` with `tabindex=0`); bars highlight with `.hl`; clicking a contig bar jumps to the track chart. These chart interactions are pointer-only (see §8.4). Give every `<svg>` `role="img"` and a Dutch `aria-label`. Missing data (`null`) breaks the line (gap), it is never drawn as 0; an isolated non-null point between gaps is drawn as a dot (`r=2`, `--series`). Clipped outliers must be disclosed (checkbox "Pieken afkappen (p99)" + tooltip "(afgekapt in grafiek)").
- **Bullet chart (`bullet(row)`, 240×26)**: QC zones `.zone-pass|warn|fail` (rects y=6, h=14), sample value = solid 3px `--ink` bar, species median = dashed `--ink-2` line; explained by `.zlegend` (swatches 14×10, radius 2px). Reuse for any "value vs. acceptable range" view.
- Add new charts as a card with `.chart` host, call from `drawAll()`, and preferably prepare the series in [visualization.py](src/bamalyze/visualization.py); light display-only derivations in the template are fine (§1). Keep payloads compact: values computed in Python are rounded to ≤2 decimals (`round_or_none`), reference values from qc.watch (medians, min/max, thresholds) are passed through as published.

## 7. QC status indicators

Rendered only through `statusChip(status)` → `<span class="st PASS|WARN|FAIL|NA"><span class="ic">…</span>TEXT</span>`:

| Status | Icon | Icon background | Notes |
|---|---|---|---|
| PASS | `✓` | `--st-good` `#0aac23`, white glyph | |
| WARN | `!` | `--st-warn` `#fbb315`, **dark** glyph `#0b0b0b` | amber needs dark text for contrast |
| FAIL | `✕` | `--st-crit` `#dc3c3d`, white glyph | |
| UNKNOWN / no status | none | none; `.st.NA`, `--ink-2`, weight 500, text `n.v.t.` | use for metrics without thresholds/value; do not invent another colour |

Icon: 18px circle, 11px/800 glyph, `aria-hidden`; text is 600 weight and carries the meaning. Status order everywhere: PASS, WARN, FAIL (summary line `.qcsum` shows counts per status). Threshold text format: `FAIL < x · WARN < x · WARN > x · FAIL > x`. Zone colours in bullet charts must match status semantics (`--z-pass/warn/fail`). The backend only emits `PASS/WARN/FAIL` or `None` ([qcwatch.py](src/bamalyze/qcwatch.py)); if an explicit `UNKNOWN` is ever added, map it to the `NA` look in `statusChip`.

## 8. Implementation checklist for new features

1. Treat the existing report as the reference; open `data/Ecoli.coverage.html` or generate a report and compare side by side in **light and dark** mode, at ~360px and ~1180px width.
2. Reuse existing classes/variables/helpers (§2–§7). Extend CSS only inside the existing `<style>` block, next to related rules, using variables and the existing spacing/radius/size values. Inline `style` is allowed only for: one-off spacing (`margin-bottom:14px`), tooltip positioning, small per-element tweaks set from JS (`cursor`, `text-align`), and colours given as a theme variable (`background:var(--z-warn)` on `.zlegend` swatches, `fill: var(--series)`). Never put a literal colour value in an inline style.
3. Backend → `pipeline.py` / `stats.py`, JSON via `report.py::build_report_data`, display in `report.html`. Keep the template free of Python-side logic and the Python free of HTML/CSS.
4. Keep it accessible: ≥4.5:1 text contrast in both themes (links in `--series` are the accepted exception at 4.1:1 in light mode, §5), native form controls for settings (`<select>`, checkbox, links: keyboard-operable), `aria-label` on charts and `aria-sort` on sortable headers, no colour-only encoding, `title` on `≥X×` threshold headers. Current, accepted limitation: chart tooltips, table sorting and the contig-bar jump are pointer-only. Chart hit areas are focusable (`tabindex=0`) but show nothing on focus, and table headers are not focusable. New features should not depend on hover alone for information that is not also visible elsewhere.
5. Keep it scientifically honest: show units and denominators ("van de genoombasen"), state definitions in the `Instellingen` card (`dl.meta`) or a `.note`, show `–` for missing data, never silently clip or smooth data.
6. Do not add dependencies, external requests, fonts, or a JS framework (igv.js is the only allowed exception, see §1); the report must stay a single offline file.
7. Add/adjust tests in `tests/test_report.py` / `tests/test_visualization.py` for data changes and run `uv run pytest`.
