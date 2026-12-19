# Model diagram templates

This directory is the version-controlled diagram resource for the engineering/export
and documentation pipeline. Keep these files in this repository, not solely in a
generated knowledgebase cache.

## Resources

- `PK_1C.svg`, `PK_1C_enteral.svg`: one-compartment PK.
- `PK_2C.svg`, `PK_2C_enteral.svg`: two-compartment PK.
- `PK_3C.svg`, `PK_3C_enteral.svg`: three-compartment PK.
- `PK_3M_3C.svg`, `PK_3M_9C.svg`: parent–metabolite PK.
- `PK_3M_3C.bindings.json`, `PK_3M_9C.bindings.json`: component-to-template parameter
  mappings for record-specific labels and units.

The SVGs originate from OMEdit exports. The binding maps are reconstructed from the
corresponding Modelica template declarations, not inferred from extracted drug records.
Commit graphics and binding-map updates together.

## Rendering

`pharmacolib.export.diagram.for_record()` reads the
`data/_templates/svg` cache when available, otherwise these shipped resources. It substitutes
the model's published parameters into a copy; source templates remain unchanged.
OpenModelica is not required for this substitution or for ordinary docs regeneration.

An optional cache can be populated from the shipped resources:

```bash
python -m pharmacolib.export.diagram --templates
```

The cache location is `data/_templates/svg` in the repository (`paths.TEMPLATES_SVG`), so it
does not depend on the configured knowledgebase. It is generated data, ignored by Git, not the
only copy of the templates.

## Updating templates

Export the template diagram from OMEdit to the matching `.svg` file here. For a
parent–metabolite template, refresh its bindings from the same library revision:

```python
import json
from pharmacolib.export.diagram import AUTHORED_DIR, template_bindings

name = "PK_3M_3C"  # or PK_3M_9C
bindings = template_bindings(name, lib="/path/to/Pharmacolibrary/package.mo")
(AUTHORED_DIR / f"{name}.bindings.json").write_text(
    json.dumps(bindings, indent=1, sort_keys=True) + "\n", encoding="utf-8")
```

Validate with `test/test_docs_diagram_fallback.py`. The tests cover cache-free rendering,
record-specific values, figure generation, and scoped refresh without changing model data.
