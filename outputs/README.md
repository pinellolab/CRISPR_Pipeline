# Output format reference

The [analysis tables](../docs/output.md#analysis-table-columns),
[catalog tables](../docs/output.md#catalog-columns) and
[MuData dictionary](../docs/mudata_schema.md#result-columns) describe this
checkout. Match the documentation revision to the commit that produced
your files.

`per_element_output_field_annotations.xlsx` is a historical workbook.
It predates the current four analysis tables and two catalogs. Its
`cis_per_element` and `trans_per_element` tabs correspond to the local
and global element tables, respectively. The old catalog tab lacks the
local PerTurbo metric group and other current fields.

| Historical output field | Current result field |
|---|---|
| `element_id` | `genomic_element_id` |
| `element_type` | `genomic_element_type` |
| `element_chr` | `genomic_element_chr` |
| `element_start` | `genomic_element_start` |
| `element_end` | `genomic_element_end` |
| `element_name` | `genomic_element_name` |

The older workbook labels significance columns `sceptre_log10_p_value`
and `perturbo_log10_p_value`. The current fields are `sceptre_negLog10p`
and `perturbo_negLog10p`. Verify the sign and transformation against the
raw p-values before comparing historical files. In the current catalogs,
`perturbo_cis_*` holds local results and `perturbo_*` holds global results.
The analysis tables use `perturbo_*` in both scopes.
