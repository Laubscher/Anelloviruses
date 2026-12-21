# SCANellome 2026.2

Run these commands from the repository root on `dev` with the repository's Python environment. Use `python3 -m pip install -e '.[all,test]'` if the dependencies are missing.

## Branches

- `dev` remains the default for development, candidate state, annotations, the candidate interface and candidate trees.
- Create `main` from the last upstream `dev` commit before installing the changes. Promote validated commits by fast-forward only. The first promotion transfers the updated public workflow to `main`.
- Genus publication and public trees run from `main`. A change to the workflow alone does not publish data. Historical `Source-dev` markers remain readable alongside `Source-main`.
- Existing releases, tags, `db_Anellovirus` and `gh-pages` retain their names. The combined Primates release still has its separate publication procedure.

## Inventory

```bash
python3 -m scanellome_db survey --genbank --check
python3 -m scanellome_db survey --genbank --limit 25
```

The first command counts new accession roots without downloading records. The second retrieves up to 25 new records. Repeat for another batch or omit the limit for the remaining inventory. Set `NCBI_EMAIL` to your contact email. The survey covers the full family, including unclassified records. The regular genus update is unchanged.

The local ledger is cumulative across completed initial batches in `work/2026.2/survey/`. Keep that directory between runs. Every accession is checked against the source register, current data, FASTAs, candidates and earlier survey batches before host resolution. A version change alone does not create a new accession. Run from the same working copy to reuse the local history.

For an offline batch, use `python3 -m scanellome_db survey --input batch.tsv`. Include the columns `accession`, `host`, `genus` and either `sequence` (whole record) or `orf1` (complete sequence with stop). Leave an unknown field empty. Only local host names are resolved in offline mode.

The complete ORF1 minimum including the terminal stop is 1,500 nt for lemur hosts or records without a characterized genus, and 1,800 nt otherwise. Host status and sequence quality are independent. A primate record without a usable ORF1 remains in the ledger. No manual host reviews are generated.

## Genus evidence

No genus identity cutoff is presumed. For an explicit trial with a chosen minimum percentage, set `GENUS_PERCENT` in the shell and use one of these forms.

```bash
python3 -m scanellome_db survey --genbank --limit 25 --genus-identity "${GENUS_PERCENT:?set GENUS_PERCENT}"
python3 -m scanellome_db survey --rescore "${BATCH:?set BATCH to a saved batch directory}" --genus-identity "${GENUS_PERCENT:?set GENUS_PERCENT}"
```

The comparison uses the project's protein-guided nucleotide identity against eligible representatives of every catalogue genus. The panel manifest records versions, checksums and omitted ineligible references. Each usable query is assessed across the entire panel. The inclusive trial threshold is independent of species assignment. The nearest reference is descriptive. No genus or species is assigned by this command.

- `KEEP` covers primate hosts, including those without a match, and any host with a positive signal.
- `OUT` requires a confirmed non-primate host and a completed negative comparison. Technical failures, missing evidence and incomplete ORF1s cannot cause an exclusion.
- `PENDING` keeps unresolved cases separate without opening a host review.

Each completed batch has a ledger, a summary with counts, separate TSVs for unclassified, pending and excluded records, and FASTAs for usable retained and pending ORF1s. Re-scoring produces a new audit folder, reuses the original host decisions and leaves that batch intact. A local ledger entry is not a release decision.

`registry_out.tsv` is a delta containing only exclusions. **Never replace the primary registry with this file.** Adding `--record-out` to a comparison explicitly records only confirmed exclusions in `src/accessions.tsv` and refreshes `src/accessions.json`. Without that option the main register stays unchanged. The command creates no commits, releases or tags.

## Group matrices and phylogeny

```bash
python3 -m scanellome_db.screening.clusters --genus beta --group G --scope representatives
python3 -m scanellome_db.screening.clusters --genus beta --group K --scope all
python3 -m scanellome_db.screening.preclassify --genus beta --scope representatives --tree results.json --out work/beta-order.tsv
```

The first two commands estimate pair counts. For a calculation, add `--run --identity PERCENT --max-pairs BUDGET` with explicit values. The persistent SQLite matrix in `work/2026.2/clusters/` is keyed by sequence content and comparison method. Runs preserve existing representatives, report direct within-species coverage and flag cross-species links. Proposed assignments stay separate from production candidates. The identity metric differs from CD-HIT.

The third command accepts a nucleotide IQ-TREE candidate result. Optionally supply `--fasta` with the exact tree input and labelled references for additional query tips, and repeat `--query ACCESSION` to restrict the report. It ranks groups without using a tip's own label. Missing or stale trees, ties and absent tips fall back to the exhaustive order. This step does not place absent sequences.

Run the targeted checks with `python3 -m pytest -q tests/test_*2026_2.py tests/test_public_jobs.py`.
