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
        "test_package_preserves_original_samplesheet[csv]",
        "test_package_preserves_original_samplesheet[tsv]",
        "test_package_preserves_original_samplesheet[direct-csv]",
        "test_package_preserves_original_samplesheet[direct-tsv]",
        "test_nextflow_resolves_the_parameters",
        "test_the_r_driver_passes_its_own_checks",
        "test_summary_separates_tested_guides_from_reported_pairs",
        "test_on_target_outputs_match_the_pre_fix_snapshot",
        "test_mixed_and_duplicate_records",
        "test_post_concat_qc_violins_use_single_color_beyond_40_measurement_sets",
    }
    problems.extend(f"Missing required test {name}" for name in sorted(required - tested))
    if problems:
        raise SystemExit("\n".join(problems))
    print(f"Verified {count} passing tests and no unexpected skips.")


if __name__ == "__main__":
    check(sys.argv[1:])
