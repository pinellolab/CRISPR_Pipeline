"""Fail CI if a dependency silently removes tests from the CPU suite."""
import sys
from xml.etree import ElementTree as ET


def optional_skip(case, skipped):
    name = case.get("name", "")
    if case.get("classname") == "tests.test_flash_seqspec_interval":
        return name.endswith("[torch]") and skipped.get("message") == "torch is not installed"
    return (
        name == "tests.test_guide_effect_strategy_is_shared"
        and skipped.get("message") == "collection skipped"
        and "No module named 'perturbo'" in (skipped.text or "")
    )


def check(paths):
    problems = []
    tested = set()
    count = 0
    for path in paths:
        for case in ET.parse(path).iter("testcase"):
            name = case.get("name", "")
            skipped = case.find("skipped")
            if skipped is not None:
                if not optional_skip(case, skipped):
                    problems.append(f"Unexpected skip in {name} {skipped.get('message')}")
            elif case.find("failure") is not None or case.find("error") is not None:
                problems.append(f"Unsuccessful test {name}")
            else:
                count += 1
                tested.add(name)
    # These entry points must run even if discovery or selection changes.
    required = {
        "test_uniperturb_identity_and_stable_urls",
        "test_rendered_site_links",
        "test_example_downloads_ignore_checkout_metadata",
        "test_generated_catalogs_match_committed_files",
        "test_pipeline_manifest_separates_version_commit_and_branch",
        "test_published_analysis_table_columns",
        "test_published_catalog_columns",
        "test_package_preserves_original_samplesheet[csv]",
        "test_package_preserves_original_samplesheet[tsv]",
        "test_package_preserves_original_samplesheet[direct-csv]",
        "test_package_preserves_original_samplesheet[direct-tsv]",
        "test_nextflow_resolves_the_parameters",
        "test_the_r_driver_passes_its_own_checks",
        "test_supported_release_methods_match_workflow_and_r_entry_points",
        "test_both_processes_are_driven_by_the_resolution_not_by_the_raw_params",
        "test_single_chunk_preserves_full_hdf5",
        "test_mixed_and_duplicate_records",
        "test_post_concat_qc_violins_use_single_color_beyond_40_measurement_sets",
    }
    problems.extend(f"Missing required test {name}" for name in sorted(required - tested))
    if problems:
        raise SystemExit("\n".join(problems))
    print(f"Verified {count} passing tests and no unexpected skips.")


if __name__ == "__main__":
    check(sys.argv[1:])
