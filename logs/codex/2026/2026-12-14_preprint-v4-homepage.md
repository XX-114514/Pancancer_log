# Bilingual preprint homepage

2026-12-14 03:08 UTC / 11:08 UTC+8 · Documentation review and implementation.

The requested project introduction follows the corrected 29 November v4 manuscript. The previous bilingual homepage narrated the September analysis. Existing local checkouts diverged and contained edits. After a sandbox DNS failure, git fetch obtained main 16cdea22. An isolated local clone based on that commit preserves both checkouts and links the previous pages by commit.

Reviewed README, status, roadmap, tasks, workflow guidance, release notes, November provenance and December follow-up records. Compared both manuscripts with the companion tables. English DOCX SHA256 8783ee604c3b2690d87ce6b8809f5530555c2da41958067922c7db850b89fb88.

Changed README.md and README.zh-CN.md and added public figures and summary TSVs under assets/publication/preprint-v4. Python zipfile, XML and csv checks matched all seven embedded PNGs to the companion figures and all six main tables cell by cell. Checked widths, local links, anchors and totals for S2 and S3. Quoted final empty fields in S2 to preserve column counts through whitespace checks. git diff --cached --check passed. No individual records, fitted models or analysis reruns. Later UMAP work is linked separately.

Next check the remote commit after ordinary push. External publication status and browser rendering remain unverified. Suggested commit message — Present the corrected PanCancer preprint in both READMEs.
