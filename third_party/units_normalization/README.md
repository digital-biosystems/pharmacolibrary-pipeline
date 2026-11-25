original https://github.com/v-smith/PKTab_Parser_and_RE commit e4fc7793de8f92bd849d5b1fde5ca42c669bdbaa

## Local patches (before integration)

Applied to `units_normalisation.py` on top of upstream:

1. **Spelled-out compound units** — added milligram/milliliter/nanogram/… synonyms and made
   the unglue fallback consume a maximal letter run (never shred an unknown word into
   `[li]·[mi]`). `microgram per milliliter` → `[µg] / [ml]`.
2. **Multiplication operators** — `*`,`×`, spaced `x`, … → `·` before tokenising; residual
   operator tokens stripped after cancellation. `mg*h/l` → `[[h] · [mg]] / [l]` (no `[.]`).
3. **ASCII micro forms** — `ug`→µg, `ul`→µl, `uM`/`um`→µM.
4. Verified idempotent + correct on the extraction corpus's unit instances (`l/h`, `1/h`,
   `ng·h/mL`, `µg/mL`, `mL/min/kg`, …).
5. **Dimension layer** — added `unit_dimension(raw)` (`l/h`→`volume/time`,
   `ng·h/mL`→`(mass*time)/volume`): the *dimensional-validation* companion to the
   *equality* function `standardise_unit_string()`. Use it for the ontology `units` check.
6. **Stdlib-only core** — `pandas` import is lazy (only the optional `sample_units_*`
   helpers need it); `standardise_unit_string`/`normalise_unit_with_split`/`unit_dimension`
   need only `re`.

Do NOT feed ontology *dimension templates* (`volume/time`) to `standardise_unit_string`;
those are dimensions, compared via `unit_dimension()` / the interpret Step-8 map.

