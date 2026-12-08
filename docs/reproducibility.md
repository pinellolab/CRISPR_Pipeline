# Verify a published result

Start with the figure or table you want to check. Find its source data,
plotting script and run identifier in the publication's data and code
availability records. For a panel drawn from several runs, keep one record
per run. If you only want to inspect results, start with the
[public dashboard examples](output-gallery.md).

**The examples on this site are setup templates.** They follow the current
software and omit external inputs. A successful installation, a dashboard
screenshot or a matching version label cannot establish which code and data
produced a particular panel.

## What the examples cover

| Example | Starting material provided | What to verify separately |
|---|---|---|
| Gasperini at-scale | Configuration, samplesheet and metadata based on a November 2026 run | The study-specific set of comparisons, evaluation files and figure sources are separate. |
| Replogle K562 essential | Day-6 input records from a checkpoint | A checkpoint precedes inference. Locate the final run and any separate reference data used for a comparison. |
| Gary Hon WTC11 | Metadata and file identifiers for one benchmark dataset | Check permissions for the linked IGVF and Synapse records. The other benchmark datasets require their own run records. |

[Downloads and access notes](examples.md) describe the external files.
Use the [archive checksums](examples.md#verify-your-download) to confirm
that a ZIP matches the website build you saved. Its source revision
identifies the example package. The analysis revision comes from the run.

## Find the exact revision

1. Open the archived `full_run_config.json` or
   `pipeline_info/pipeline_manifest.config`. Match the run name and full
   Git commit against the publication record. See the
   [provenance fields](output.md#pipeline-information).
2. For a resumed analysis, also locate the parent
   [checkpoint and manifest](preinference_checkpoint_user_guide.md).
   Keep the original and continuation settings separate.
3. If the record only has a label such as `1.1.0`, an abbreviated hash or
   `unavailable`, ask for the full revision. Several commits share the
   same declared version. The current branch can change.

In a **fresh clone**, substitute the full published Git hash for
`FULL_COMMIT`. The last two commands should print that hash and an empty
working-tree status, respectively.

```bash
git clone https://github.com/pinellolab/CRISPR_Pipeline.git
cd CRISPR_Pipeline
git checkout --detach FULL_COMMIT
git rev-parse HEAD
git status --porcelain
```

Use the documentation, configuration and plugin from that checkout.
If Git cannot find the revision, check the repository URL in the run record
and ask for the archived source. Record the Nextflow version and actual
container digests where available. A mutable image tag can resolve to
different software later.

## Compare the evidence

| Goal | Evidence to check | What can still be missing |
|---|---|---|
| Redraw a panel | Source table, plotting code revision, environment and panel identifier | A PDF or screenshot does not supply the values or plotting code. |
| Verify an output | Original checksum, [table keys and columns](output.md#analysis-table-columns), [MuData fields](mudata_schema.md) and [QC definitions](qc_outputs.md) | A file can exist even when an optional result was never produced. Distinguish exclusions and missing values from valid results. |
| Repeat a run | Original input identifiers and checksums, resolved parameters, launch command, reference versions, overrides and software revisions | The last config file alone can omit settings. A protected landing page can be visible even if its downloads require permission. |

For a numerical comparison, join rows on the documented keys before
comparing values. Check the counts of requested, retained and excluded
records and the positions of missing values. Use the tolerances specified by
the study. Report any mismatch with the exact revision and affected artifact.

Before sharing run records, review them for credentials, private storage
addresses, commands and identifying paths. Redact sensitive information in
a **separate copy** and record any resulting checksum changes.
