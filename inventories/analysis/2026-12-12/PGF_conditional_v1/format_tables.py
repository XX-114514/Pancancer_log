from pathlib import Path
for file in Path('.').glob('*.tsv'):
    if file.name in ['PGF_sources.tsv','FLT1_sources.tsv','models.tsv','composition.tsv','lineages.tsv']:
        rows=file.read_text().splitlines()
        file.write_text(''.join('\t'.join(v or 'NA' for v in row.split('\t'))+'\n' for row in rows))
