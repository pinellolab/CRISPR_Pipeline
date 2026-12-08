# Gary Hon WTC11 TF perturbation benchmark

This example follows `main`. Its configuration declares **v1.1.0**, but the
Git tag `v1.1.0` predates the example. Keep the full commit used to package
the example separate from the original study revision. See the
[reproducibility guide](https://pinellolab.github.io/CRISPR_Pipeline/reproducibility/).

The input and settings come from the completed
October 2026 full-depth TF benchmark `garyhondataset_dashboard_calibration_20261022_01`.
The samplesheet covers three measurement sets with RNA, guide, and hashtag
libraries. Separate HTO metadata maps the captured hashtags to samples.

**Access required.** The ZIP includes metadata and a file manifest. Anonymous
requests for the three IGVF records and the Synapse result package currently
return HTTP 403. Check [IGVF access instructions](https://data.igvf.org/help/general-help/accessing-unreleased-data/)
before attempting to retrieve the inputs. The [results gallery](https://pinellolab.github.io/CRISPR_Pipeline/output-gallery/)
can be viewed without an account.

- IGVF measurement sets [IGVFDS6244NAXC](https://data.igvf.org/measurement-sets/IGVFDS6244NAXC/),
  [IGVFDS8721BKRO](https://data.igvf.org/measurement-sets/IGVFDS8721BKRO/) and
  [IGVFDS9613DDRB](https://data.igvf.org/measurement-sets/IGVFDS9613DDRB/).
- `fastq_accessions.csv` gives IGVF identifiers, download URLs, sizes and
  MD5 checksums. Keep the accession-based FASTQ filenames.
- Supply barcode allowlist `IGVFFI9487JPEN.tsv` from the IGVF record.
  Expected MD5 is `f62a276e262fdd85262a889d0f48556b`.
- [Completed benchmark package](https://www.synapse.org/Synapse:syn78349990).

Use the localization and launch commands in the
[examples guide](https://pinellolab.github.io/CRISPR_Pipeline/examples/).
