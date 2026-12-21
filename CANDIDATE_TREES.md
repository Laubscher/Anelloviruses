# Comparing candidate trees

The interactive trees under `candidates/` can display two independently inferred IQ-TREE 2 topologies for the same candidate. Published release trees under `phylogeny/`, FASTA releases and curation decisions are unchanged. Previously generated pages remain readable until rebuilt. An interface refresh alone cannot infer an additional topology.

## Rebuilding existing candidates on dev

For the first rollout choose **SCANellome - rebuild candidate trees by genus** in Actions, select `dev` and choose a scope.

| Scope | Independent pipelines |
| --- | --- |
| `all` | The three major genera and all six small genera |
| `major` | Alpha, Beta and Gamma |
| `small` | He, Sade, Yod, Lamed, Mem and Samek |

Each genus publishes as soon as its own required pairs are complete and its committed state is still current. Writers take turns using the existing Pages publication lock. A paused calculation for one genus leaves the other pipelines free to finish.

For a single genus use **SCANellome - candidate trees** on `dev` with `run_id=current` and select the genus. This exports the committed snapshot without running the database update. On this workflow, selecting `genus=all` produces one batch with a shared publication gate. A numeric `run_id` replays a successful database or annotation producer for the genera in its artifact. The same validation runs automatically after successful producers on `dev`.

## Reviewing the result

- Open a group, a full tree or a small genus and select **NT** or **AA**. The other topology can open in a second tab. Direct links support `?molecule=nt` and `?molecule=aa`. The initial NT view is a display preference. Neither topology decides the classification.
- The group and species filters carry over between topologies. Use Methods for model details and downloads. Newick preserves the selected inference before midpoint rooting. The Auspice JSON uses the displayed topology.
- Group and small-genus pages retain both shared alignment downloads and compute branch changes separately for each topology. Full trees remain lightweight and expose their alignments in the corresponding whole-genus pair artifact in Actions.
- Group checks report which topology produced an alert. Eligible pending cases retain their existing display rules on the full tree and stay out of the group check. The same candidate annotations and exemplar markers appear in both views.

## Representative alignments

After a paired build, **Candidates** offers **AA** and **NT** downloads per genus. The two FASTA files use the representative headers and order for this candidate version. The publisher selects those rows from the shared genus alignment, removes columns containing only gaps across representatives, and removes the corresponding triplets together. NT is the codon projection used for inference, excluding confirmed terminal stops. The original FASTA stays available separately.

The page shows the included count and links to the snapshot if a representative could not enter the alignment. The links appear together only after both files pass verification. Separate group alignments are never concatenated.

## Ignored reviews

A committed Ignore hides a pending no-hit or multiple-species tip from both full candidate trees for that genus and version. Restore makes it eligible again. The review record and existing integrated sequences are preserved. The review-change workflow rebuilds the affected genus only when a tip actually changes. Both inference and publication check the same list. A local unsaved choice in the browser does not rebuild shared trees.

## Execution and recovery

Each group, eligible whole genus and small genus has a separate workflow call. One MAFFT protein alignment and its codon projection feed parallel nucleotide and protein jobs. The models are GTR+F+G4 and LG+F+G4 respectively, with seed 20261219, 1,000 SH-aLRT and 1,000 ultrafast bootstrap replicates. Each pair is checked for matching tips, codons, input, settings, hashes and branch supports. Fewer than four accessions yield an explicit unavailable status. Publication checks the current candidate again and omits superseded results.

An inference job reserves time for checkpoint upload before the runner timeout. When a job reports a pause, use **Re-run failed jobs** on the same run. A compatible cached IQ-TREE checkpoint permits continuation. Cache eviction, changed inputs or settings can require recomputation. MAFFT starts over after an interrupted alignment. Completed sibling artifacts are retained for 14 days. If those expire, start a new build for the affected genus.

The candidate site path uses `scanellome_db.dual_jobs`. The older standalone preview command and separate IQ-TREE archive workflows remain available for their original uses.
