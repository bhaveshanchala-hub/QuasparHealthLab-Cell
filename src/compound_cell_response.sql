-- Published concentrations and responses for one compound in one cell model.
-- $compound is the published treatment name.
-- $cell_row is cell_line.row_name (the matrix row id), after resolving
-- a DepMap id, CCLE name, or unique CCLE prefix such as MCF7.
-- Response text is the published log-fold-change token. Null means the
-- matrix entry was missing. GSE191092 is a different assay and is excluded.
SELECT
    a.assay_id,
    a.source,
    a.doi,
    c.row_name AS cell_row_name,
    c.depmap_id,
    c.ccle_name,
    c.passed_str_profiling,
    c.primary_tissue,
    c.secondary_tissue,
    c.tertiary_tissue,
    t.name AS compound_name,
    t.broad_id,
    t.smiles,
    t.screen_id,
    t.compound_plate,
    t.column_name,
    t.dose AS concentration,
    a.concentration_unit,
    a.exposure_time,
    a.exposure_time_unit,
    a.control,
    m.response_text AS response,
    a.response_unit,
    t.moa,
    t.target,
    t."disease.area" AS disease_area,
    t.indication,
    t.phase
FROM measurement AS m
JOIN treatment AS t
    ON t.column_name = m.matrix_column_id
JOIN cell_line AS c
    ON c.row_name = m.matrix_row_id
JOIN assay AS a
    ON a.assay_id = m.assay_id
WHERE m.assay_id = 'prism_repurposing_secondary_19q4'
    AND t.name = $compound
    AND c.row_name = $cell_row
ORDER BY CAST(concentration AS DOUBLE), t.screen_id, t.broad_id, t.compound_plate, t.column_name
