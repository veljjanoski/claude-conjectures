# Independent re-runs of Claude Conjectures

Independent computational checks of entries in Anthropic's
[Claude Conjectures](https://conjectures.claude.com/) catalog of untested
biology hypotheses. Each one re-runs the published analysis from public data
and reports what reproduces and what does not.

This repository is not affiliated with Anthropic. I am a software engineer,
not a biologist: the counts are reproducible, the interpretation is for people
who know the biology.

| Conjecture | Claim | Result | Folder |
|---|---|---|---|
| [#153](https://conjectures.claude.com/genome-gazing/153) | A diatom genome lost TA dinucleotides across two-fifths of its length | Headline reproduces (35.6% vs 36%); the scar is also CG-depleted | [cc153/](cc153/) |
| [#266](https://conjectures.claude.com/genome-gazing/266) | Spacers between divergent bacterial genes change length by whole turns of the DNA helix | Pattern found again in 10,717 sister-species pairs; the page's three criteria are met; the excess is 0.13 against the page's 0.18–0.20 | [cc266/](cc266/) |

## Layout

One folder per conjecture, named `cc<number>`. Each has its own README with
findings, limitations and exact commands to reproduce, plus:

- `scripts/` — the analysis code
- `results/` — the output tables
- `data/_listing/` — the listing that defines which public inputs were used

Downloaded genomes are not stored here; each folder's scripts fetch them.

The analyses were scripted with AI assistance (Claude Code).

Author: Daniel Veljjanoski. Code and result tables are released under the
[MIT License](LICENSE). The genome assemblies are NCBI's and are not included.
