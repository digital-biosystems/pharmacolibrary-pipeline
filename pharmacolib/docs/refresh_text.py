"""Refresh known documentation boilerplate without rebuilding scientific artifacts.

python -m pharmacolib.docs.refresh_text --docs-dir ../pharmacolibrary-docs
Add --write to apply changes. Source quotations, estimates, links and simulator inputs
are preserved. Future builds use the revised wording in build.py and ledger.py.
"""
from __future__ import annotations

import argparse
import html
from pathlib import Path
import re

from pharmacolib import paths
from pharmacolib.docs import build, ledger


HEADINGS = {
    "What this record describes": "Record summary",
    "Downloadable models": "Model downloads",
    "Molecules and molar masses": "Molecular properties",
    "Full text wanted": "Full-text requests",
}

SUMMARIES = {
    "Column legend — what each column means": "Parameter definitions",
    "Check legend — what each column means": "Validation definitions",
    "Cross-check legend": "Cross-check definitions",
    "What the PGx columns mean": "PGx field definitions",
}

TILE_LABELS = {
    "read ATC drugs / read non-ATC drugs / read toxins": "Processed: ATC / non-ATC / toxins",
    "read: ATC drugs / non-ATC drugs / toxins": "Processed: ATC / non-ATC / toxins",
    "papers for these drugs": "Literature",
    "papers with full text": "Full-text availability",
    "where the full text came from": "Full-text sources",
    "drugs by domain": "Domain coverage",
    "records by species (top 4)": "Species distribution (top 4)",
    "if all wanted PDFs were read (estimate)": "Projected full-text yield",
}


def _legend(match):
    block = match.group()
    summary_match = re.search(r"<summary>(.*?)</summary>", block, re.S)
    if not summary_match:
        return block
    summary = html.unescape(summary_match[1])
    if summary.startswith("Badge legend") or summary in (
        "What the badges above mean", "Status and cross-check definitions",
    ):
        return "\n".join(build._badge_legend()).rstrip()
    if summary.startswith("What the PGx badges mean") or summary == "PGx evidence and model availability":
        return "\n".join(build._pgx_badge_legend()).rstrip()
    if summary not in SUMMARIES and summary not in SUMMARIES.values():
        return block
    title = SUMMARIES.get(summary, summary)
    block = block.replace(summary_match.group(), f"<summary>{title}</summary>", 1)
    definitions = dict(build._PLACEHOLDERS)
    if "Validation" in title:
        definitions.update(build._VALIDATION_LEGEND)
    elif "Cross-check" in title:
        definitions.update(build._XC_LEGEND)
    elif "Parameter" in title:
        definitions.update(build._PARAM_LEGEND)
    elif "PGx" in title:
        definitions.update(build._PGX_FIELD_LEGEND)

    def cell(m):
        key = html.unescape(m[2])
        return m[1] + html.escape(definitions[key], quote=False) + m[4] if key in definitions else m.group()

    block = re.sub(r"(<tr><td><code>(.*?)</code></td><td>)(.*?)(</td></tr>)", cell, block, flags=re.S)
    block = block.replace("<th>column</th><th>what it holds</th>", "<th>Field</th><th>Definition</th>")
    return block


def refresh(text: str) -> str:
    # Protect source-derived About sections and fenced source code before editing boilerplate.
    protected = []

    def protect(match):
        value = match.group()
        # Retain line boundaries so the following generated heading remains matchable.
        suffix = "\n" if value.endswith("\n") else ""
        protected.append(value[:-1] if suffix else value)
        return f"\x00PRESERVED_{len(protected) - 1}\x00" + suffix

    text = re.sub(r"^## About\n.*?(?=^## |^---\s*$|\Z)", protect, text, flags=re.S | re.M)
    text = re.sub(r"^(```|~~~)[^\n]*\n.*?^\1[^\n]*(?:\n|$)", protect, text, flags=re.S | re.M)
    for old, new in HEADINGS.items():
        text = re.sub(r"^## " + re.escape(old) + r"$", "## " + new, text, flags=re.M)
    text = re.sub(r'<details class=[\"\'](?:legend|pk-legend)[\"\']>.*?</details>', _legend, text, flags=re.S)
    text = re.sub(r"<details>\s*<summary>(?:How to read these columns|Ledger definitions)</summary>.*?</details>",
                  lambda _: ledger._NOTES.strip(), text, flags=re.S)
    text = re.sub(
        r"^> The molar mass each model uses to convert mass to molar concentration.*?(?=\n\n)",
        "> Molar masses support mass–molar conversion and metabolite stoichiometry. Sources: "
        "DrugBank (parent), reported values or identity-matched PubChem entries (metabolites).",
        text, flags=re.S | re.M,
    )
    text = re.sub(
        r"^_(\d+) paper\(s\) judged relevant from the abstract, with no full text on disk.*?extraction\._",
        lambda m: f"_{m[1]} abstract-screened relevant papers lack full text. Retrieve via the DOI, "
        "save to `papers/` as `&lt;save as&gt;.pdf`, and rerun extraction._", text, flags=re.S | re.M,
    )
    text = re.sub(
        r"^Where this drug is handled,.*?\[Sites & interactions\]\(([^)]+)\).*?(?=\n\n)",
        lambda m: "Tissue mappings from DrugBank molecular actors and paper-derived PGx genes. "
        f"Compare drugs in [Sites & interactions]({m[1]}).", text, flags=re.S | re.M,
    )
    text = re.sub(r"<p>Each archive holds the model source,.*?</p>",
                  "<p>Archives contain model source, a simulation script, and execution instructions.</p>", text, flags=re.S)
    text = re.sub(r"<p>No bundles have been generated for this record yet\..*?</p>",
                  "<p>No model archives available.</p>", text, flags=re.S)

    def fmi(m):
        fm = re.search(r"<code>([^<]+\.fmu)</code>", m.group())
        if not fm:
            return m.group()
        return (f"<p><b>FMI requires two downloads:</b> the record-specific parameters/driver archive "
                f"and the shared <code>{fm[1]}</code>. Place the FMU beside the script "
                f"or specify <code>--fmu PATH</code>.</p>")

    text = re.sub(r"<p><b>FMI is two downloads\.</b>.*?</p>", fmi, text, flags=re.S)
    text = re.sub(r"<figcaption>Model diagram \(Modelica\) using Pharmacolibrary(.*?) components, rendered by OpenModelica(.*?)\.</figcaption>",
                  r"<figcaption>Modelica diagram · Pharmacolibrary\1 · OpenModelica\2.</figcaption>", text, flags=re.S)

    def simulation(m):
        files = re.search(r"Template `([^`]+)` · parameters `([^`]+)` · controls `([^`]+)`", m.group())
        if not files:
            return m.group()
        return ("<sub>WebAssembly simulation using extracted parameters. The reference check compares "
                "the browser peak with the recorded FMPy result and is disabled after parameter edits. "
                f"Template `{files[1]}` · parameters `{files[2]}` · controls `{files[3]}`. "
                "*Simulator value* denotes a template default, not an extracted estimate.</sub>")

    text = re.sub(r"<sub>Runs this record's model in the browser as WebAssembly\..*?</sub>", simulation, text, flags=re.S)
    text = re.sub(r"first reading `([^`]+)` — the numbers on this page are its, whatever the readers say",
                  r"Primary extraction: `\1`; retained regardless of cross-check verdict.", text)
    text = re.sub(r"<summary>(\d+) field\(s\) a reader read differently</summary>",
                  lambda m: f"<summary>{m[1]} field {'discrepancy' if m[1] == '1' else 'discrepancies'}</summary>", text)
    text = re.sub(r"_Every reader agrees on every compared field of this ([^_]+)\._",
                  r"_All readers agree on the compared fields of this \1._", text)
    text = text.replace('<span class="pk-missing">not generated yet</span>', '<span class="pk-missing">unavailable</span>')
    text = text.replace("<summary>Cross-check legend</summary>", "<summary>Cross-check definitions</summary>")
    for old, new in TILE_LABELS.items():
        text = text.replace(f"<i>{old}</i>", f"<i>{new}</i>")
    def tile(m):
        label, value, caption = m[1], m[2], m[3]
        if label == "Processed: ATC / non-ATC / toxins":
            caption = re.sub(r" with (?:at least one|a) popPK, PD or PGx record$", " with ≥1 popPK/PD/PGx record", caption)
        elif label == "Literature":
            caption = caption.replace(" judged relevant to PK/PD/PGx ", " PK/PD/PGx-relevant papers ")
        elif label == "Full-text availability":
            caption = caption.replace(" had an abstract only", " abstract-only papers")
        elif label == "Full-text sources":
            caption = "GROBID-parsed PDFs · publisher JATS XML"
        elif label == "Domain coverage":
            caption = "Drugs with popPK · PD · PGx records"
        elif label == "Projected full-text yield":
            caption = "Requested PDFs · expected additional records · observed record-yield rate"
        return f'<div class="tile"><i>{label}</i><b>{value}</b><em>{caption}</em></div>'
    text = re.sub(r'<div class="tile"><i>(.*?)</i><b>(.*?)</b><em>(.*?)</em></div>', tile, text)
    text = re.sub(r"(<i>LLM tokens</i><b>[0-9.]+M) read(</b><em>[0-9.]+M) written back(</em>)",
                  r"\1 input\2 output · cross-checks included\3", text)
    text = re.sub(r"<p class=\"pnote\"><a href=\"#/ledger/?\">Full extraction ledger.*?</a></p>",
                  '<p class="pnote"><a href="#/ledger/">Extraction ledger by panel and run group →</a></p>', text)
    text = text.replace("<td>simulatable means</td>", "<td>simulation criterion</td>")
    text = text.replace("<td>runnable shapes</td>", "<td>supported structures</td>")
    text = text.replace("<td>carries a clearance and a volume</td>", "<td>Clearance and volume available</td>")
    text = text.replace("<td>shifts a named PK parameter</td>", "<td>Named PK parameter modified</td>")
    for i, value in enumerate(protected):
        text = text.replace(f"\x00PRESERVED_{i}\x00", value)
    return text


def scientific_content(text: str) -> tuple:
    """Content invariants checked before an editorial refresh is written."""
    body = re.sub(r'<details class=[\"\'](?:legend|pk-legend)[\"\']>.*?</details>', "", text, flags=re.S)
    return (
        re.findall(r"^\|.*$", body, re.M),
        re.findall(r"^## About\n.*?(?=^## |^---\s*$|\Z)", text, re.S | re.M),
        re.findall(r"<dbs-fmusim\b[^>]*>", text),
        re.findall(r"<img\b[^>]*>", text),
        re.findall(r"^```[^\n]*\n.*?^```[^\n]*(?:\n|$)", text, re.S | re.M),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--docs-dir", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    root = args.docs_dir or paths.docs_dir()
    pages = [root / "README.md"]
    pages += sorted((root / "ledger").glob("*.md"))   # the sharded ledger (overview + shards)
    pages += sorted((root / "review").glob("*.md"))
    pages.append(root / "ledger.md")                  # its generated stub, for old links
    pages.append(root / "review.md")
    pages += sorted((root / "drugs").glob("*/*.md"))
    pages += sorted((root / "atc").glob("*.md"))
    changed = 0
    for page in pages:
        if not page.is_file():
            continue
        before = page.read_text(encoding="utf-8")
        after = refresh(before)
        if scientific_content(before) != scientific_content(after):
            raise ValueError(f"Editorial refresh would alter scientific content: {page}")
        if after != before:
            if args.write:
                page.write_text(after, encoding="utf-8")
            changed += 1
    print(f"{'Updated' if args.write else 'Would update'} {changed} pages; scientific artifacts were not rebuilt")


if __name__ == "__main__":
    main()
