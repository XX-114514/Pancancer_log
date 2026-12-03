# README reorganization and English default homepage

- **Time:** 2026-12-03 16:14–16:30 Melbourne (UTC+11), 05:14–05:30 UTC, 13:14–13:30 UTC+8
- **Request:** The user asked for the README to be reorganized and the English homepage made the default, then asked for a direct push.
- **Starting state:** main at `54b3003` with a clean worktree. `README.md` was the Chinese homepage. Its top 73 lines held 29 dated progress entries above the `# PanCancer` title, mixing `##` headings and blockquotes in non-monotonic date order. `README.en.md` was the English homepage, and its top had only the 2026-11-05 overview and audit notes.

## Changes

- `README.md` is now the English default homepage. It has a title and language links, a "Start here" entry list, and a "Recent progress" table grouped by research line (WEHI R4, ccRCC, V4 breast vascular line, V7 annotation). The 0906 narrative body from the former `README.en.md` follows unchanged.
- `README.zh-CN.md` (new) is the Chinese homepage with the same structure, a Chinese progress table, and the former Chinese 0906 body unchanged.
- `docs/homepage/UPDATES.md` (new) holds all 29 progress entries moved from the old Chinese README top. The wording is kept verbatim. Entries are grouped by research line, sorted newest first within each group, and use uniform `### date · title` headings. Relative links were rewritten for the new location.
- `README.en.md` is kept as a short pointer to `README.md`, so existing links (for example in `logs/daily/2026/2026-11-03_homepage-english-translation.md`) still resolve. The file was not deleted.
- Back-links were updated:
  - Chinese companion pages `docs/homepage/0[1-7]_*.md` → `README.zh-CN.md`
  - English pages `docs/homepage/*.en.md` → `README.md`
  - `README_20261026_CM02.md` → `README.zh-CN.md`, and `README_20261026_CM02.en.md` → `README.md`

## Interpretation choices

- The "关键组成空间推进" entry had no date in its title. It was assigned 2026-11-07 because its linked report sits under `inventories/analysis/2026-11-07/`.
- The two 2026-11-09 ccRCC entries share one report link. They appear as a single row in the homepage tables, and both originals remain in `UPDATES.md`.
- The English one-line summaries were written from the Chinese originals. They keep the key numbers and the not-validated qualifiers, but the author should review the English wording.

## Verification

- Every relative link in `README.md`, `README.zh-CN.md` and `docs/homepage/UPDATES.md` resolves to an existing path.
- Every homepage section anchor used by the homepages and the companion pages (both languages) matches a heading.
- `UPDATES.md` contains 29 entries, the same count as the original top block.
- `bash scripts/validate_repository.sh`: 0 errors, 1 warning. The warning is a pre-existing path flag in `inventories/analysis/2026-10-13/spectra_program_reference_provenance_v1.json`, a file this task did not touch.

## Not changed

No scientific content, status, run record or release was edited. `STATUS.md`, `ROADMAP.md` and `TODO.md` are untouched.

## Commit message

`docs: make English README the default homepage and move dated updates to docs/homepage/UPDATES.md`
