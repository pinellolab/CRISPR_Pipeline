import importlib.util
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).parents[1]


def load_script(name):
    path = ROOT / "bin" / name
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


EMBEDDING_QC = load_script("postconcat_embedding_qc.py")


class FakeArgs:
    batch_key = "batch"


def test_pre_and_post_clone_use_independent_raw_sources():
    workflow = (ROOT/'workflows/crispr_pipeline/main.nf').read_text()
    assert "embedding_before_clone(qualified_mudata, 'before_clone', file(" in workflow
    assert 'remove_clonal_cells(qualified_mudata)' in workflow
    assert "embedding_after_clone(mudata_before_hto, 'after_clone', file(" in workflow
    assert 'remove_clonal_cells(BeforeEmbedding.filtered_mudata)' not in workflow


def test_cell_cycle_markers_are_staged_as_a_process_input():
    module = (ROOT/"modules/local/postconcat_embedding_qc/main.nf").read_text()
    workflow = (ROOT/"workflows/crispr_pipeline/main.nf").read_text()
    assert "path cell_cycle_genes" in module
    assert "--cell-cycle-genes ${cell_cycle_genes}" in module
    assert "${projectDir}/assets/cell_cycle/regev_lab_cell_cycle_genes.txt" in workflow


def test_counts_not_normalized_in_place():
    script = (ROOT/'bin/postconcat_embedding_qc.py').read_text()
    assert 'sc.pp.normalize_total(temp, target_sum=None)' in script
    assert "sp.csr_matrix(raw.X, dtype=np.float32).copy()" in script
    assert 'filtered.write_h5mu(args.output)' in script
    assert 'temp.write' not in script
    assert 'faceted_measurement_pca(temp, args)' in script
    assert "result['cell_cycle'] = score_cell_cycle(temp, args)" in script
    assert "result['leiden'] = run_leiden_sweep(temp, args)" in script
    assert "temp.obs[[args.batch_key] + keys].to_csv" in script

def test_concat_defers_filters():
    script = (ROOT/'bin/concat_preprocessed_rna.py').read_text()
    assert script.index('if args.defer_global_qc:') < script.index('mito_keep =')


def test_embedding_color_keys_includes_clone_annotations_when_present():
    obs_with_clones = pd.DataFrame(
        {
            "batch": ["a"],
            "total_counts": [1],
            "n_genes_by_counts": [1],
            "pct_counts_mt": [1],
            "n_guides_assigned": [1],
            "is_clonal": [True],
            "clone_size": [2],
        }
    )
    keys = EMBEDDING_QC.embedding_color_keys(FakeArgs(), obs_with_clones)
    assert "is_clonal" in keys
    assert "clone_size" in keys

    obs_without_clones = obs_with_clones.drop(columns=["is_clonal", "clone_size"])
    keys_without = EMBEDDING_QC.embedding_color_keys(FakeArgs(), obs_without_clones)
    assert "is_clonal" not in keys_without
    assert "clone_size" not in keys_without
