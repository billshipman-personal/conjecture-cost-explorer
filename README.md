# Conjecture Cost Explorer

**What would it actually cost to test each conjecture in [Claude Conjectures](https://conjectures.claude.com)?**

Anthropic published 270 candidate biology discoveries, each listing the public data
behind it. What no entry tells you is **how much data that is**. The accessions are
buried in prose, with no sizes, no platforms, no totals. A lab choosing between two
conjectures can't see that one needs 2 MB of genome assemblies and another needs
3.1 TB of sequencing reads.

This tool joins that up: conjecture → accessions → ENA → real byte counts.

Independent project. Not affiliated with or endorsed by Anthropic.

![The Conjecture Cost Explorer: stat tiles, a bar chart of conjectures by compute
tier, and a sortable table of all 270 with their resolved data volumes.](docs/screenshot.png)

---

## Quick start

```bash
python3 resolve.py all       # fetch catalog, resolve sizes, build output
open index.html              # works straight from disk, no server needed
```

No dependencies beyond the Python standard library. No API keys.

The resolve step makes a few thousand polite API calls and takes ~30–60 minutes.
**It is fully resumable** — every response is cached on disk, so interrupting it
costs nothing and re-running picks up where it stopped.

```bash
python3 resolve.py fetch-catalog   # download the 270 conjecture pages
python3 resolve.py resolve         # query ENA for sizes (resumable)
python3 resolve.py build           # emit catalog.json + catalog.js
```

## The two numbers

Each conjecture gets a floor and a ceiling, and the difference matters enormously:

| | meaning |
|---|---|
| **Data (named)** | only the runs the conjecture actually names — the realistic figure |
| **If whole projects** | every run in every BioProject it cites — a worst case |

Conjecture 110 names **2 runs** inside a BioProject holding **2,403**. Its floor is
14.1 GB; its ceiling is 14.2 TB. A tool that reported only the ceiling would tell a
lab to budget for a cluster when a laptop would do. Trust the first column; read the
second as the upper bound if you genuinely need whole projects.

## Tiers

Conjectures are binned by their floor, so you can filter to what your hardware can do:

- `laptop (assemblies only)` — no sequencing reads cited at all
- `laptop` — under 5 GB
- `workstation` — under 100 GB
- `cluster` — above that
- `wet-lab / specialist` — cites mass-spectrometry repositories

**Those two cutoffs are a convention, not a measurement.** 5 GB and 100 GB are
round numbers chosen to separate "download it now" from "plan for it" from "you
need a scheduler" — reasonable, but arguable, and they drive the headline chart.
So they are editable in the viewer, next to the chart they define; the counts
update live and your choice persists. If you disagree with them, change them
rather than mentally correcting every row.

## Known limits

Stated plainly, because a cost tool that overstates its own accuracy is worse than none:

- **ENA covers sequencing reads.** Genome assemblies, GEO series and proteomics
  repositories (PRIDE, MassIVE) have no comparable size API, so those use documented
  per-unit estimates and are **order-of-magnitude only**. See `FALLBACK` in `resolve.py`.
- **ENA does not mirror all of SRA**, so `resolve` falls back to NCBI for runs ENA
  has no size for (phase 3). Those sizes are **a different measure**: NCBI reports
  `total_size`, the SRA archive object, where ENA reports `fastq_bytes`, the gzipped
  FASTQ download. Same order of magnitude, not interchangeable. Records carry
  `src: "ncbi"` and the viewer says which conjectures use them.
- **A project with no reads is not a missing project.** `PRJNA797519` (conjecture 65)
  holds 312 assemblies and zero SRA runs, so 0 B of sequencing data is the right
  answer for it. `ncbi_checked.json` records which accessions were checked and came
  back genuinely empty, so the viewer can tell "no reads" from "not looked up yet".
- **Accessions are parsed from prose** with regexes. Well-formed accessions are caught
  reliably; a dataset referred to only in words is not caught at all.
- **Size is not difficulty.** A 2 MB assembly question can be far harder than a 200 GB
  read-counting one. This measures bytes, not intellectual difficulty, and it is no
  guide to whether a conjecture is worth testing.
- **A cited project is not a required project.** Hence the floor/ceiling split above.

## How it works

1. Reads the catalog from the site's JSON endpoints (`/data/index.json`, then each
   conjecture's `page.json`).
2. Extracts accessions from the `data` and `evidence` blocks — runs, projects, studies,
   samples, assemblies, GEO series, proteomics.
3. Resolves sizes via the ENA `filereport` API, **projects first**: one project call
   returns all of its runs, so most of the ~6,600 cited runs never need an individual
   lookup. That optimisation is most of the runtime saving.
4. Emits `catalog.json` (for data use) and `catalog.js` (for the viewer).

## Files

| file | what it is |
|---|---|
| `resolve.py` | the whole pipeline — fetch, resolve, build |
| `index.html` | static viewer; no framework, no build step |
| `catalog.json` | the output, for your own analysis |
| `cache/` | one cached API response per accession; delete to force a refresh |

## Licence

MIT. The underlying conjectures are Anthropic's and remain theirs; this tool only
measures publicly listed dataset sizes.
