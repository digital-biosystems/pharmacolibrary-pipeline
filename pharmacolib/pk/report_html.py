#!/usr/bin/env python3
"""
pk/report_html.py — render pk.report_extraction rows as a standalone HTML page.

Self-contained by necessity: an Artifact is served under a strict CSP, so the stylesheet is
inline here rather than in a .css file next to it. One layout rule is deliberate: the tables
span the full window (`.wrap` is not width-capped and `.scroll` owns no scrollbar), so a wide
table makes the BROWSER scroll instead of a small bar inside the page. The header and the
summary tiles span it too, matching the tables they introduce; only the closing footnotes keep
a capped measure, being the one block read as continuous prose.

Used through `pk.report_extraction --html out.html`.
"""
from __future__ import annotations

import html
import pathlib


PANEL_NOTE = {
    "ddd": "the ground-truth panel — the only drugs with curated truth; overlaps the others",
    "dbs": "drugs of interest",
    "dph": "diverse PGx / ATC panel",
    "dse": "incretin / GLP-1 class",
}


def _panel_note(panel: str) -> str:
    """A curated panel's blurb, or — for a 'dg-*' run group — the ATC classes it covers, read
    from the group registry so the label is not the only thing identifying it."""
    if panel in PANEL_NOTE:
        return PANEL_NOTE[panel]
    try:
        from pharmacolib.drug_groups import load_registry
        atc = (load_registry().get(panel) or {}).get("atc") or []
    except Exception:
        atc = []
    return (f"ATC run group · {', '.join(atc)}" if atc else "ATC run group")


def _i(r, k):
    v = r.get(k)
    if v in (None, "", "None"):
        return 0
    return int(float(v))


def _f(r, k):
    v = r.get(k)
    if v in (None, "", "None"):
        return None
    return float(v)


def read_benchmarks(root=None) -> list[dict]:
    """Every benchmark tag's popPK regression report — the same numbers
    scripts/eval/benchmark-regression-all.sh prints, read from the JSON it wrote."""
    import json
    from pharmacolib import paths
    out = []
    for rep in sorted(pathlib.Path(root or paths.benchmark_root()).glob("*/regression.json")):
        try:
            d = json.loads(rep.read_text(encoding="utf-8"))
        except Exception:
            continue
        if not (d.get("total") or {}).get("drugs"):
            continue
        base = ((d.get("baseline") or {}) or {}).get("accuracy")
        acc = (d["total"] or {}).get("accuracy")
        d["_baseline"] = base
        d["_verdict"] = ("no baseline" if base is None else
                         "regressed" if (acc is not None and acc < base - 1e-3) else "ok")
        out.append(d)
    return sorted(out, key=lambda r: (r["total"].get("accuracy") or -1), reverse=True)


def _pct(x):
    return f"{x:.3f}" if isinstance(x, (int, float)) else '<span class="nil">—</span>'


def _mins(sec):
    if not isinstance(sec, (int, float)) or sec <= 0:
        return '<span class="nil">—</span>'
    h, m = divmod(int(sec) // 60, 60)
    return f"{h}:{m:02d}" if h else f"0:{m:02d}"


def benchmark_sections(reports: list[dict]) -> str:
    """Two tables: every tag against the same curated truth, then the leader per drug."""
    if not reports:
        return ""
    rowsh = []
    for r in reports:
        t = r["total"]
        cls = {"ok": "ok", "regressed": "bad", "no baseline": "mut"}[r["_verdict"]]
        rowsh.append(f"""<tr>
  <th scope="row">{html.escape(r['tag'])}</th>
  <td class="n">{t.get('drugs', 0)}</td>
  <td class="n"><b class="ok">{t.get('TP', 0)}</b></td>
  <td class="n"><b class="bad">{t.get('FP', 0)}</b></td>
  <td class="n"><b class="bad">{t.get('FN', 0)}</b></td>
  <td class="n">{t.get('TN', 0)}</td>
  <td class="n">{_pct(t.get('precision'))}</td>
  <td class="n">{_pct(t.get('recall'))}</td>
  <td class="n"><b>{_pct(t.get('accuracy'))}</b></td>
  <td class="n">{_pct(t.get('f1'))}</td>
  <td class="n">{_mins(r.get('elapsed_s'))}</td>
  <td class="n"><span class="{cls}">{r['_verdict']}</span>{
      '' if r['_baseline'] is None else f' <span class="nil">({r["_baseline"]:.3f})</span>'}</td>
</tr>""")
    best = reports[0]
    brows = []
    for d in best.get("drugs", []):
        brows.append(f"""<tr>
  <th scope="row">{html.escape(d.get('drug', ''))}</th>
  <td class="n">{d.get('papers', 0)}</td>
  <td class="n"><b class="ok">{d.get('TP', 0)}</b></td>
  <td class="n"><b class="bad">{d.get('FP', 0)}</b></td>
  <td class="n"><b class="bad">{d.get('FN', 0)}</b></td>
  <td class="n">{d.get('TN', 0)}</td>
  <td class="n">{_pct(d.get('precision'))}</td>
  <td class="n">{_pct(d.get('recall'))}</td>
  <td class="n"><b>{_pct(d.get('accuracy'))}</b></td>
  <td class="n">{_pct(d.get('f1'))}</td>
</tr>""")
    bt = best["total"]
    return f"""<section class="panel">
  <h2>benchmark<span class="pnote">every model tag scored against the same curated truth
  (data/truth) · popPK · {len(reports)} tags</span></h2>
  <div class="scroll"><table>
    <thead><tr>
      <th scope="col">tag</th><th scope="col">drugs</th><th scope="col">TP</th><th scope="col">FP</th>
      <th scope="col">FN</th><th scope="col">TN</th><th scope="col">prec</th><th scope="col">recall</th>
      <th scope="col">acc</th><th scope="col">F1</th><th scope="col">time<br><span class="sub">h:mm</span></th>
      <th scope="col">vs baseline</th>
    </tr></thead>
    <tbody>{''.join(rowsh)}</tbody>
  </table></div>
</section>
<section class="panel">
  <h2>{html.escape(best['tag'])}<span class="pnote">the leading tag, per drug ·
  extraction {html.escape(str(best.get('kb_root', '')))}</span></h2>
  <div class="scroll"><table>
    <thead><tr>
      <th scope="col">drug</th><th scope="col">papers</th><th scope="col">TP</th><th scope="col">FP</th>
      <th scope="col">FN</th><th scope="col">TN</th><th scope="col">prec</th><th scope="col">recall</th>
      <th scope="col">acc</th><th scope="col">F1</th>
    </tr></thead>
    <tbody>{''.join(brows)}</tbody>
    <tfoot><tr>
      <th scope="row">total</th>
      <td class="n">{bt.get('papers', 0)}</td>
      <td class="n">{bt.get('TP', 0)}</td><td class="n">{bt.get('FP', 0)}</td>
      <td class="n">{bt.get('FN', 0)}</td><td class="n">{bt.get('TN', 0)}</td>
      <td class="n">{_pct(bt.get('precision'))}</td><td class="n">{_pct(bt.get('recall'))}</td>
      <td class="n">{_pct(bt.get('accuracy'))}</td><td class="n">{_pct(bt.get('f1'))}</td>
    </tr></tfoot>
  </table></div>
</section>
"""


def _stamp(benchmark_root) -> str:
    """When this page was built and from what — a page with no date cannot be told apart from a
    stale copy of itself, which is exactly what a pinned share link shows."""
    import datetime
    import pathlib as _p
    from pharmacolib import paths as _paths
    reps = sorted(_p.Path(benchmark_root or _paths.benchmark_root()).glob("*/regression.json"),
                  key=lambda f: f.stat().st_mtime, reverse=True)
    bench = (datetime.datetime.fromtimestamp(reps[0].stat().st_mtime).strftime("%Y-%m-%d %H:%M")
             if reps else "—")
    return (f"built {datetime.datetime.now().strftime('%Y-%m-%d %H:%M')} from "
            f"<code>{html.escape(str(_paths.kb_root()))}</code> · benchmark scores as of {bench}")


def _srcline(T, dom: str) -> str:
    """'N full text' — full text being GROBID + JATS + pdftext, the three that are a document."""
    full = T(f"src_{dom}_grobid") + T(f"src_{dom}_jats") + T(f"src_{dom}_pdftext")
    return f"{full:,} full text"


def _srcsub(T, dom: str) -> str:
    """The rest of the split, abstract-only first because it is the interesting number: it is
    what a paper yields when only its abstract was ever obtained."""
    abs_ = T(f"src_{dom}_abstract_only")
    nop = T(f"src_{dom}_nopaper")
    bits = [f"{abs_:,} abstract-only"]
    if nop:
        bits.append(f"{nop:,} no paper (guideline)")
    bits.append(f"{T(f'src_{dom}_grobid'):,} GROBID · {T(f'src_{dom}_jats'):,} JATS · "
                f"{T(f'src_{dom}_pdftext'):,} PDF text")
    return " · ".join(bits)


def _avg_time(run, F) -> str:
    """Mean extraction wall-clock per drug. Runs longer than a day are excluded, for the same
    reason the time column flags them: the file times from started_at to its last write, so an
    interrupted-and-resumed run records the gap rather than the work, and a handful of those
    would drag a mean far more than they drag a total."""
    xs = [F(r, "elapsed_s") for r in run if F(r, "elapsed_s") and F(r, "elapsed_s") <= 24 * 3600]
    if not xs:
        return '<span class="nil">—</span>'
    m = sum(xs) / len(xs)
    h, rem = divmod(int(m), 3600)
    return f"{h}:{rem // 60:02d}:{rem % 60:02d}"


def _run_state_note(panel: str) -> str:
    """' · still running (5/16)' for a group whose sweep has not finished, else ''.

    A run group's row is read off the KB as it stands, so a group still working through its
    drugs shows the yield of the drugs done SO FAR. Without saying so, an unfinished group is
    indistinguishable from one that finished and found little — the same confusion the
    benchmark reports carry a `partial` flag for.
    """
    try:
        from pharmacolib.pk import run_state
        st = run_state.state(panel)
    except Exception:
        return ""
    status = str(st.get("status") or "")
    if status == "running":
        return ' · <b class="warn">still running</b>'
    if status == "interrupted":
        return ' · <b class="warn">interrupted</b> — partial'
    return ""


def write_html(rows: list[dict], out_path, benchmark_root=None) -> str:
    """Write the ledger page for *rows* (drug rows plus the per-panel TOTAL rows),
    followed by the benchmark tables read from benchmark_root."""
    bench_html = benchmark_sections(read_benchmarks(benchmark_root))
    stamp = _stamp(benchmark_root)
    I, F = _i, _f

    def _plainhms(sec):
        if not sec or sec <= 0: return '<span class="nil">—</span>'
        h, rem = divmod(int(sec), 3600); m, s = divmod(rem, 60)
        return f"{h}:{m:02d}:{s:02d}"


    def hms(sec):
        if not sec or sec <= 0: return '<span class="nil">—</span>'
        h, rem = divmod(int(sec), 3600); m, s = divmod(rem, 60)
        t = f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"
        if sec > 24*3600:
            return f'<span class="suspect" title="longer than a day — the run was interrupted and resumed, so this spans the gap">{t}</span>'
        return t

    def num(v):
        return f"{v:,}" if v else ('0' if v == 0 else '<span class="nil">—</span>')

    def bar(parts):
        total = sum(v for _, v, _ in parts)
        if not total: return '<div class="bar empty"></div>'
        seg = "".join(
            f'<span class="seg {cls}" style="width:{100*v/total:.4f}%" title="{lab}: {v}"></span>'
            for lab, v, cls in parts if v)
        return f'<div class="bar">{seg}</div>'

    _EU = {
        "authorised_eu_central":
            ("authorised", "ok", "EMA lists at least one authorised product"),
        "withdrawn_eu_central":
            ("withdrawn", "bad", "was centrally authorised; every EMA product is now "
                                 "withdrawn, revoked, lapsed, expired or suspended"),
        "never_authorised_eu_central":
            ("never auth.", "mut", "EMA recorded only a refusal, a withdrawn application "
                                   "or an opinion — it never reached the market centrally"),
        "not_centrally_authorised":
            ("not central", "nil", "no entry in EMA's CENTRALISED register. Most EU drugs "
                                   "are authorised nationally and are absent from it, so "
                                   "this is not a claim that the drug is obsolete"),
    }

    def notescell(r):
        """What the drug is, whether it is still marketed, and why a zero in a domain column
        is an outcome rather than a gap. Shared with the site's ledger through note_chips, so
        the two pages cannot disagree."""
        from pharmacolib.pk.report_extraction import note_chips
        chips = note_chips(r)
        if not chips:
            return '<span class="nil">-</span>'
        return " ".join(f'<span class="chip {k}">{html.escape(t)}</span>' for t, k in chips)


    def gapcell(r):
        """pk/pd/pgx gap-fill. PGx is '—', not 0: its records carry no parameter list and the
        secondary pool has no PGx domain, so the count could never be non-zero."""
        def v(k, cls):
            n = I(r, k)
            return f'<b class="{cls}">{n}</b>' if n else '<span class="nil">0</span>'
        return (f'{v("pk_gapfill", "ok")}<i class="sl">/</i>{v("pd_gapfill", "ok")}'
                f'<i class="sl">/</i><span class="nil">—</span>')


    def triad(e, r, o):
        return (f'<span class="tri"><b class="ok">{e}</b><i>/</i><b class="bad">{r}</b>'
                f'<i>/</i><b class="mut">{o}</b></span>')

    sections = []
    known = ("ddd", "dbs", "dph", "dse")
    extra = sorted({r.get("panel") for r in rows if r.get("panel") not in known and r.get("panel")})
    present = [p for p in known + tuple(extra) if any(r.get("panel") == p for r in rows)]
    for panel in present:
        prs = [r for r in rows if r["panel"] == panel and r["drug"] != "TOTAL"]
        tot = next((r for r in rows if r["panel"] == panel and r["drug"] == "TOTAL"), None)
        body = []
        for r in prs:
            ft = [("GROBID", I(r,"grobid"), "s1"), ("JATS", I(r,"jats"), "s2"),
                  ("PDF text", I(r,"pdftext"), "s3"), ("abstract only", I(r,"abstract_only"), "s4")]
            ac = [("open access", I(r,"oa"), "s2"), ("not open access", I(r,"non_oa"), "s5"),
                  ("no PDF", I(r,"no_pdf"), "s4")]
            papers, rel = I(r,"papers"), I(r,"relevant")
            body.append(f"""<tr>
      <th scope="row">{html.escape(r['drug'])}</th>
      <td class="n">{'<span class="mut" title="the run reused this drug\'s cached records and made no LLM call">cached</span>' if r.get('reused_cache') in ('True','true',True) else hms(F(r,'elapsed_s'))}</td>
      <td class="n">{papers}<i class="sl">/</i><b>{rel}</b></td>
      <td class="mix">{bar(ft)}<span class="mixnum">{I(r,'grobid')}<i>/</i>{I(r,'jats')}<i>/</i>{I(r,'pdftext')}<i>/</i>{I(r,'abstract_only')}</span></td>
      <td class="mix">{bar(ac)}<span class="mixnum">{I(r,'oa')}<i>/</i>{I(r,'non_oa')}<i>/</i>{I(r,'no_pdf')}</span></td>
      <td class="n">{triad(I(r,'poppk_extracted'), I(r,'poppk_rejected'), I(r,'poppk_other'))}</td>
      <td class="n">{triad(I(r,'pd_extracted'), I(r,'pd_rejected'), I(r,'pd_other'))}</td>
      <td class="n">{triad(I(r,'pgx_extracted'), I(r,'pgx_rejected'), I(r,'pgx_other'))}</td>
      <td class="n">{I(r,'supp_nonmem')}<i class="sl">/</i>{I(r,'supp_other')}</td>
      <td class="n">{I(r,'review_papers')}<i class="sl">/</i>{I(r,'review_records')}</td>
      <td class="n">{I(r,'pk_review_models') or '<span class="nil">0</span>'}</td>
      <td class="n">{gapcell(r)}</td>
      <td class="n">{'<span class="mut">cached</span>' if r.get('reused_cache') in ('True','true',True) else f"{num(I(r,'tokens_in'))}<i class='sl'>/</i>{num(I(r,'tokens_out'))}"}</td>
      <td class="notes">{notescell(r)}</td>
    </tr>""")
        foot = ""
        if tot:
            ft = [("GROBID", I(tot,"grobid"), "s1"), ("JATS", I(tot,"jats"), "s2"),
                  ("PDF text", I(tot,"pdftext"), "s3"), ("abstract only", I(tot,"abstract_only"), "s4")]
            ac = [("open access", I(tot,"oa"), "s2"), ("not open access", I(tot,"non_oa"), "s5"),
                  ("no PDF", I(tot,"no_pdf"), "s4")]
            foot = f"""<tfoot><tr>
      <th scope="row">total</th>
      <td class="n">{hms(F(tot,'elapsed_s')) if F(tot,'elapsed_s') and F(tot,'elapsed_s') <= 24*3600 else _plainhms(F(tot,'elapsed_s'))}</td>
      <td class="n">{I(tot,'papers')}<i class="sl">/</i><b>{I(tot,'relevant')}</b></td>
      <td class="mix">{bar(ft)}<span class="mixnum">{I(tot,'grobid')}<i>/</i>{I(tot,'jats')}<i>/</i>{I(tot,'pdftext')}<i>/</i>{I(tot,'abstract_only')}</span></td>
      <td class="mix">{bar(ac)}<span class="mixnum">{I(tot,'oa')}<i>/</i>{I(tot,'non_oa')}<i>/</i>{I(tot,'no_pdf')}</span></td>
      <td class="n">{triad(I(tot,'poppk_extracted'), I(tot,'poppk_rejected'), I(tot,'poppk_other'))}</td>
      <td class="n">{triad(I(tot,'pd_extracted'), I(tot,'pd_rejected'), I(tot,'pd_other'))}</td>
      <td class="n">{triad(I(tot,'pgx_extracted'), I(tot,'pgx_rejected'), I(tot,'pgx_other'))}</td>
      <td class="n">{I(tot,'supp_nonmem')}<i class="sl">/</i>{I(tot,'supp_other')}</td>
      <td class="n">{I(tot,'review_papers')}<i class="sl">/</i>{I(tot,'review_records')}</td>
      <td class="n">{I(tot,'pk_review_models')}</td>
      <td class="n">{gapcell(tot)}</td>
      <td class="n">{num(I(tot,'tokens_in'))}<i class="sl">/</i>{num(I(tot,'tokens_out'))}</td>
      <td class="n"><span class="nil">—</span></td>
    </tr></tfoot>"""
        # A 'dg-*' ATC run group collapses; the four curated panels stay open. There are ~400
        # groups in the registry and the report grows one section per group that has run, so
        # without this the curated panels — the ones actually being compared — get pushed
        # below a wall of tables. The group's yield is in the summary, so it stays scannable
        # closed.
        grp = str(panel).startswith("dg-")
        y = (f'<span class="pyield">{I(tot,"poppk_extracted")} popPK · '
             f'{I(tot,"pd_extracted")} PD · {I(tot,"pgx_extracted")} PGx</span>') if grp and tot else ""
        open_tag = (f'<details class="panel grp"><summary><span class="plabel">{panel}</span>'
                    f'<span class="pnote">{_panel_note(panel)} · {len(prs)} drugs'
                    f'{_run_state_note(panel)}</span>{y}</summary>'
                    if grp else
                    f'<section class="panel"><h2>{panel}'
                    f'<span class="pnote">{_panel_note(panel)} · {len(prs)} drugs</span></h2>')
        close_tag = "</details>" if grp else "</section>"
        sections.append(f"""{open_tag}
      <div class="scroll"><table>
        <thead><tr>
          <th scope="col">drug</th><th scope="col">time</th><th scope="col">papers<i>/</i>relevant</th>
          <th scope="col">full text</th><th scope="col">access</th>
          <th scope="col">popPK<br><span class="sub">ext/rej/other</span></th>
          <th scope="col">PD<br><span class="sub">ext/rej/other</span></th>
          <th scope="col">PGx<br><span class="sub">ext/rej/other</span></th>
          <th scope="col">suppl.<br><span class="sub">NONMEM/other</span></th>
          <th scope="col">review sec.<br><span class="sub">papers/records</span></th>
          <th scope="col">built<br><span class="sub">models</span></th>
          <th scope="col">gap-fill<br><span class="sub">pk/pd/pgx</span></th>
          <th scope="col">tokens<br><span class="sub">in/out</span></th>
            <th scope="col">notes</th>
        </tr></thead>
        <tbody>{''.join(body)}</tbody>{foot}
      </table></div>
    {close_tag}""")

    drug_rows = [r for r in rows if r["drug"] != "TOTAL"]   # the CSV carries a TOTAL row per panel
    # DEDUPED by drug for the summary tiles. A drug in more than one panel appears once per
    # panel — clopidogrel is in both ddd and dph — and the per-panel tables are right to show
    # it in each, but a tile is a statement about the corpus, so counting it twice inflates
    # every figure. (Caught by a tile reporting more abstract-only popPK records over 260
    # drugs than the whole 23,688-drug KB actually contains.)
    _seen: set = set()
    tile_rows = [r for r in drug_rows
                 if not (r["drug"] in _seen or _seen.add(r["drug"]))]
    T = lambda k: sum(I(r, k) for r in tile_rows)
    run = [r for r in tile_rows if F(r, "elapsed_s")]
    from pharmacolib.pk.report_extraction import coverage_stats
    cov = coverage_stats(tile_rows)
    timed = [r for r in run if F(r, "elapsed_s") <= 24 * 3600]
    over_day = len(run) - len(timed)
    hours = sum(F(r, "elapsed_s") for r in timed) / 3600
    tiles = [
        ("papers for these drugs", f"{T('papers'):,}",
         f"{T('relevant'):,} judged relevant to PK/PD/PGx ({100*T('relevant')/max(T('papers'),1):.0f}%)"),
        ("papers with full text", f"{T('grobid')+T('jats')+T('pdftext'):,}",
         f"{T('abstract_only'):,} had an abstract only"),
        ("where the full text came from", f"{T('grobid'):,} · {T('jats'):,}",
         "PDF parsed (GROBID) · publisher XML (JATS)"),
        ("LLM tokens", f"{T('tokens_in')/1e6:.1f}M input",
         f"{T('tokens_out')/1e6:.2f}M output · cross-checks included"),
        ("time spent extracting", f"{hours:,.0f} h",
         f"wall clock, summed over {len(timed):,} drug runs"
         + (f" · {over_day} run(s) over 24 h left out as stalled" if over_day else "")),
        ("drugs by domain", " · ".join(str(cov["by_domain"][d]) for d in ("poppk", "pd", "pgx")),
         "with popPK · PD · PGx records"),
        # Where the extracted records actually came FROM. The columns above say how many papers
        # arrived as full text and how many records were extracted, but never which produced
        # which — so a source that yields almost nothing is invisible.
        ("popPK records by source", _srcline(T, "pk"), _srcsub(T, "pk")),
        ("PD records by source", _srcline(T, "pd"), _srcsub(T, "pd")),
        ("PGx records by source", _srcline(T, "pgx"), _srcsub(T, "pgx")),
        ("records with a supplement behind them",
         f"{T('supp_pk_nonmem')+T('supp_pd_nonmem')+T('supp_pgx_nonmem'):,} NONMEM",
         f"{T('supp_pk_other')+T('supp_pd_other')+T('supp_pgx_other'):,} other supplement · "
         f"{T('supp_pk_none')+T('supp_pd_none')+T('supp_pgx_none'):,} none"),
        ("average run per drug", _avg_time(run, F),
         f"across the {len(run):,} drugs with a recorded duration"),
    ]
    tilehtml = "".join(
        f'<div class="tile"><span class="tl">{html.escape(l)}</span><strong>{v}</strong><span class="ts">{html.escape(s)}</span></div>'
        for l, v, s in tiles)

    # The corpus inventory reads every interpret cache, so a failure here must not cost the
    # whole page — the per-drug tables are the part that cannot be recomputed elsewhere.
    try:
        from pharmacolib.pk.report_extraction import corpus_stats
        corpus_html = corpus_block(corpus_stats())
    except Exception as e:
        print(f"[report] corpus inventory skipped ({type(e).__name__}: {e})")
        corpus_html = ""

    pathlib.Path(out_path).write_text(f"""<title>Extraction Ledger</title>
    <link rel="preconnect" href="https://fonts.googleapis.com">
    <link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
    <link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Newsreader:opsz,wght@6..72,400;6..72,600&family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&display=swap">
    <style>
    :root {{
      --ground:#F4F6F5; --surface:#FFFFFF; --ink:#141D1B; --muted:#5D6D69; --faint:#8B9994;
      --rule:#DBE3E0; --rule-soft:#EAEFED; --accent:#186A55; --accent-soft:#E4F0EB;
      --ok:#2C7A57; --bad:#A8452F; --warn:#96690C; --s1:#186A55; --s2:#6FB49B; --s3:#C9A227; --s4:#C8D2CF; --s5:#B08A6A;
    }}
    @media (prefers-color-scheme: dark) {{
      :root:not([data-theme="light"]) {{
        --ground:#0E1614; --surface:#151F1C; --ink:#E6EDEA; --muted:#9AAAA5; --faint:#748480;
        --rule:#27332F; --rule-soft:#1D2926; --accent:#5FC3A4; --accent-soft:#17302A;
        --ok:#63BE94; --bad:#E08A72; --warn:#D9AA4C; --s1:#5FC3A4; --s2:#2F7E67; --s3:#B99329; --s4:#2A3733; --s5:#8A6A50;
      }}
    }}
    :root[data-theme="dark"] {{
      --ground:#0E1614; --surface:#151F1C; --ink:#E6EDEA; --muted:#9AAAA5; --faint:#748480;
      --rule:#27332F; --rule-soft:#1D2926; --accent:#5FC3A4; --accent-soft:#17302A;
      --ok:#63BE94; --bad:#E08A72; --warn:#D9AA4C; --s1:#5FC3A4; --s2:#2F7E67; --s3:#B99329; --s4:#2A3733; --s5:#8A6A50;
    }}
    * {{ box-sizing:border-box; }}
    body {{ margin:0; background:var(--ground); color:var(--ink);
      font-family:"IBM Plex Sans",system-ui,-apple-system,Segoe UI,sans-serif; font-size:15px; line-height:1.55; }}
    .wrap {{ max-width:none; margin:0; padding:56px 28px 88px; display:flex; flex-direction:column; gap:38px; }}
    /* The header prose and the summary tiles span the window, like the tables below them;
       only the footnotes keep a capped measure. */
    header, .tiles {{ max-width:none; }}
    .notes {{ max-width:1180px; }}
    header h1 {{ font-family:Newsreader,Georgia,serif; font-weight:600; font-size:clamp(30px,4vw,44px);
      line-height:1.1; margin:0 0 10px; text-wrap:balance; letter-spacing:-0.01em; }}
    header p {{ margin:0; color:var(--muted); }}
    .stamp {{ margin-top:10px; font-family:"IBM Plex Mono",monospace; font-size:11.5px;
      color:var(--faint); }}
    .stamp code {{ color:var(--muted); }}
    .eyebrow {{ font-family:"IBM Plex Mono",monospace; font-size:11px; letter-spacing:.14em;
      text-transform:uppercase; color:var(--accent); margin:0 0 14px; }}
    .tiles {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(180px,1fr)); gap:1px;
      background:var(--rule); border:1px solid var(--rule); border-radius:3px; overflow:hidden; }}
    .tile {{ background:var(--surface); padding:16px 18px; display:flex; flex-direction:column; gap:3px; }}
    .tile .tl {{ font-family:"IBM Plex Mono",monospace; font-size:10.5px; letter-spacing:.1em;
      text-transform:uppercase; color:var(--faint); }}
    .tile strong {{ font-family:Newsreader,Georgia,serif; font-size:26px; font-weight:600;
      font-variant-numeric:tabular-nums; }}
    .tile .ts {{ font-size:12.5px; color:var(--muted); }}
    .panel h2 {{ font-family:"IBM Plex Mono",monospace; font-size:13px; letter-spacing:.16em;
      text-transform:uppercase; color:var(--accent); margin:0 0 12px; display:flex; gap:14px;
      align-items:baseline; flex-wrap:wrap; }}
    .pnote {{ font-family:"IBM Plex Sans",sans-serif; font-size:12.5px; letter-spacing:0;
      text-transform:none; color:var(--muted); }}
    /* No inner scroller: the table spans the window and the BROWSER scrolls if it cannot fit. */
    .scroll {{ overflow:visible; border:1px solid var(--rule); border-radius:3px; background:var(--surface); }}
    table {{ border-collapse:collapse; width:100%; min-width:max-content; font-size:13px; }}
    thead th {{ text-align:left; vertical-align:bottom; padding:11px 12px; font-weight:600; font-size:11.5px;
      color:var(--muted); border-bottom:1px solid var(--rule); white-space:nowrap; background:var(--surface); }}
    thead th i {{ color:var(--faint); font-style:normal; }}
    .sub {{ font-family:"IBM Plex Mono",monospace; font-size:10px; letter-spacing:.06em; color:var(--faint); font-weight:400; }}
    tbody th {{ text-align:left; font-weight:500; padding:9px 12px; white-space:nowrap; }}
    tbody td {{ padding:9px 12px; border-top:1px solid var(--rule-soft); vertical-align:middle; }}
    tbody th {{ border-top:1px solid var(--rule-soft); }}
    tbody tr:hover th, tbody tr:hover td {{ background:var(--accent-soft); }}
    .n {{ font-family:"IBM Plex Mono",monospace; font-variant-numeric:tabular-nums; white-space:nowrap; }}
    .sl, .tri i {{ color:var(--faint); font-style:normal; padding:0 1px; }}
    .nil {{ color:var(--faint); }}
    .suspect {{ color:var(--warn); border-bottom:1px dotted currentColor; cursor:help; }}
    .tri b {{ font-weight:500; }}
    .ok {{ color:var(--ok); }} .bad {{ color:var(--bad); }} .mut {{ color:var(--faint); }}
    .mix {{ min-width:126px; }}
    .bar {{ display:flex; height:6px; border-radius:2px; overflow:hidden; background:var(--rule-soft); }}
    .bar.empty {{ opacity:.5; }}
    .seg {{ display:block; height:100%; }}
    .s1{{background:var(--s1)}} .s2{{background:var(--s2)}} .s3{{background:var(--s3)}}
    .s4{{background:var(--s4)}} .s5{{background:var(--s5)}}
    .mixnum {{ display:block; margin-top:4px; font-family:"IBM Plex Mono",monospace; font-size:11px;
      font-variant-numeric:tabular-nums; color:var(--muted); }}
    .mixnum i {{ color:var(--faint); font-style:normal; }}
    tfoot th, tfoot td {{ border-top:2px solid var(--rule); background:var(--surface);
      font-weight:600; padding:11px 12px; }}
    tfoot th {{ text-align:left; font-family:"IBM Plex Mono",monospace; font-size:11px;
      letter-spacing:.1em; text-transform:uppercase; color:var(--accent); }}
    tbody tr:hover th, tbody tr:hover td {{ background:var(--accent-soft); }}
    .notes {{ border-top:1px solid var(--rule); padding-top:26px; display:grid;
      grid-template-columns:repeat(auto-fit,minmax(270px,1fr)); gap:22px 34px; }}
    .notes h3 {{ font-family:"IBM Plex Mono",monospace; font-size:11px; letter-spacing:.12em;
      text-transform:uppercase; color:var(--accent); margin:0 0 6px; }}
    .notes p {{ margin:0; font-size:13px; color:var(--muted); }}
    .notes code {{ font-family:"IBM Plex Mono",monospace; font-size:12px; color:var(--ink); }}
    .key {{ display:flex; gap:14px; flex-wrap:wrap; margin-top:8px; }}
    .key span {{ display:flex; align-items:center; gap:6px; font-size:12px; color:var(--muted); }}
    .key i {{ width:11px; height:11px; border-radius:2px; display:block; }}
    details.panel.grp {{ border-top:1px solid var(--rule); margin:0; padding:2px 0; }}
    details.panel.grp[open] {{ padding-bottom:18px; }}
    details.panel.grp > summary {{ cursor:pointer; list-style:none; padding:10px 2px;
      display:flex; gap:12px; align-items:baseline; flex-wrap:wrap; }}
    details.panel.grp > summary::-webkit-details-marker {{ display:none; }}
    /* The literal glyph, not a CSS hex escape. This stylesheet sits inside a Python
       f-string, so a CSS escape written with a single backslash is read by Python FIRST,
       as an octal escape, and the browser then receives a control character followed by
       the leftover hex digits — which is what rendered here instead of a triangle. The
       file is written with encoding="utf-8", so the character itself is safe. */
    .cstats {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(260px,1fr)); gap:14px;
      margin:14px 0 6px; }}
    .cbox {{ background:var(--surface); border:1px solid var(--rule); border-radius:6px; padding:12px 14px; }}
    .cbox h3 {{ margin:0 0 8px; font-size:13px; letter-spacing:.06em; text-transform:uppercase;
      color:var(--muted); }}
    .cnum {{ display:flex; align-items:baseline; gap:8px; margin-bottom:2px; }}
    .cnum b {{ font-size:22px; font-family:"IBM Plex Mono",monospace; }}
    .cnum span {{ font-size:11px; color:var(--muted); }}
    .cbox table {{ width:100%; margin-top:10px; font-size:11.5px; border-collapse:collapse; }}
    .cbox td {{ padding:3px 0; vertical-align:top; border-top:1px solid var(--rule-soft); }}
    .cbox td:first-child {{ color:var(--muted); white-space:nowrap; padding-right:10px; }}
    .chip {{ display:inline-block; padding:1px 6px; margin:0 3px 2px 0; border-radius:9px;
      font-size:10px; line-height:1.5; white-space:nowrap; background:rgba(128,128,128,.12); }}
    .chip.ok {{ color:var(--ok); }} .chip.bad {{ color:var(--bad); }}
    .chip.warn {{ color:var(--warn); }} .chip.mut {{ color:var(--faint); }}
    td.notes {{ white-space:normal; min-width:180px; }}
    details.panel.grp > summary::before {{ content:"▸"; color:var(--faint);
      display:inline-block; width:1em; transition:transform .12s ease; }}
    details.panel.grp[open] > summary::before {{ transform:rotate(90deg); }}
    details.panel.grp .plabel {{ font-weight:600; font-family:"IBM Plex Mono",ui-monospace,monospace; }}
    details.panel.grp .pyield {{ margin-left:auto; color:var(--muted);
      font-variant-numeric:tabular-nums; font-size:13px; }}
    </style>
    <div class="wrap">
    <header>
      <p class="eyebrow">pharmacolibrary · knowledge base</p>
      <h1>What the extraction actually produced</h1>
      <p>One row per drug. Each row says what literature the knowledge base holds for that drug, where the
      full text came from, what the three extraction domains &mdash; popPK, PD and PGx &mdash; made of it, and
      what the run cost in time and tokens. Every figure is read straight off the KB artifacts: no LLM call
      and no network, so the same inputs always produce the same page.</p>
      <p>Drugs appear in the groups they were run in. The curated panels come first &mdash;
      <code>ddd</code>, the ground-truth set scored against hand-authored truth; <code>dbs</code>, drugs of
      interest; <code>dph</code>, a diverse PGx/ATC panel; <code>dse</code>, the GLP-1 class &mdash; followed by
      each <code>dg-*</code> ATC run group, collapsed, in the order the corpus was worked through. A drug in
      more than one group is counted once in each, so panel totals overlap and deliberately do not sum to a
      corpus total. The tiles below deduplicate, and describe only the drugs on this page &mdash; not the whole
      knowledge base.</p>
      <p>An extracted count is what the pipeline <em>produced</em>, not what is <em>correct</em>. Whether those
      numbers match the source papers is a separate question, answered for the <code>ddd</code> panel alone by
      the regression scores, and per model by the benchmark tables at the foot of this page.</p>
      <p class="stamp">{stamp}</p>
    </header>
    <div class="tiles">{tilehtml}</div>
    {corpus_html}
    {''.join(sections)}
    {bench_html}
    <section class="notes">
      <div>
        <h3>time</h3>
        <p><code>_token_usage.yaml</code> <code>elapsed_s</code> for that drug's most recent agent run. A value marked in amber
        spans more than a day: the file times from <code>started_at</code> to its last write, so an interrupted-and-resumed
        run records the gap, not the work.</p>
      </div>
      <div>
        <h3>papers / relevant</h3>
        <p>Papers known to the KB (one <code>{{stem}}_metadata.yaml</code> each) against those any domain's relevance pass
        scored relevant — the set the screens then work on.</p>
      </div>
      <div>
        <h3>full text</h3>
        <p>Decided by the cached TEI: <b>JATS</b> is the publisher's OA XML converted to TEI, <b>GROBID</b> is TEI parsed
        from the PDF, <b>PDF text</b> is the pdfplumber fallback with no TEI, and <b>abstract only</b> means no full text
        was ever obtained.</p>
        <div class="key">
          <span><i class="s1"></i>GROBID</span><span><i class="s2"></i>JATS</span>
          <span><i class="s3"></i>PDF text</span><span><i class="s4"></i>abstract only</span>
        </div>
      </div>
      <div>
        <h3>access</h3>
        <p>Inferred from the download <em>route</em> in each paper's metadata, not a licence lookup: Europe PMC, Unpaywall,
        OpenAlex, CORE and Semantic Scholar count as open; publisher-direct and the configured fallback mirror do not;
        the rest never yielded a PDF.</p>
        <div class="key">
          <span><i class="s2"></i>open access</span><span><i class="s5"></i>not open</span><span><i class="s4"></i>no PDF</span>
        </div>
      </div>
      <div>
        <h3>supplementary</h3>
        <p>Papers carrying supplementary material, split by whether its text holds NONMEM control-stream markers
        (<code>$PROBLEM</code>, <code>$THETA</code>, <code>$OMEGA</code>) — a runnable model rather than prose.</p>
      </div>
      <div>
        <h3>review secondary / gap-fill</h3>
        <p><b>Review sec.</b> is the secondary reference pool in <code>_review_params.yaml</code> — parameters restated by
        review, PK-descriptive and PD-descriptive papers, counted as papers-with-records over total records. They are
        someone else's numbers, never a fitted model. <b>Built</b> counts whole models assembled out of that pool
        (popPK only). <b>Gap-fill</b> counts values injected into a PRIMARY record that lacked them, per domain; each one
        names the paper it came from (<code>source: Brown_1992:review</code>). PGx reads <b>—</b> rather than 0: its
        records carry no parameter list and the pool has no PGx domain, so the count could never be non-zero. The gap
        between pool and gap-fill is the point — the pool is what was harvested, gap-fill is what was consumed.</p>
      </div>
      <div>
        <h3>benchmark</h3>
        <p>Each tag is one model's run over the <code>ddd</code> panel, scored against the same curated truth in
        <code>data/truth</code> — the numbers <code>scripts/eval/benchmark-regression-all.sh</code>
        prints, read from the <code>regression.json</code> each run wrote. <b>vs baseline</b> compares against that
        tag's ACCEPTED score (<code>regression_baseline.json</code>), not its last run, so a regression cannot
        quietly become the new normal. The second table breaks the leading tag down per drug.</p>
      </div>
      <div>
        <h3>popPK / PD / PGx</h3>
        <p>Each domain's validate cache, counted as extracted / rejected / other. <b class="ok">Extracted</b> survived
        validation; <b class="bad">rejected</b> was thrown out by a blocking check; <b class="mut">other</b> is everything
        still provisional — evidence-only, routed to review, or a guideline lookup.</p>
      </div>
    </section>
    </div>
    """, encoding="utf-8")
    return str(out_path)


def corpus_block(c: dict) -> str:
    """The corpus inventory: what the extraction contains, and how much of it can be run.

    Extracted and SIMULATABLE are shown together everywhere. A record counts as extracted
    when the pipeline accepted it; it is simulatable only when it carries the parameters a
    model needs — a clearance and a volume for popPK, a potency with an Emax (or a turnover
    rate) for PD, a named target parameter for PGx. For PD those differ twenty-fold, and
    reporting only the first would overstate what a reader can actually use.
    """
    def pct(n, d):
        return f"{100.0 * n / d:.1f}%" if d else "—"

    def mix(counter, n=4):
        top = sorted(counter.items(), key=lambda kv: -kv[1])[:n]
        return " · ".join(f"{html.escape(str(k))} {v}" for k, v in top) or "—"

    pk, pd, pgx = c["pk"], c["pd"], c["pgx"]
    cards = [
        ("popPK", pk["total"], pk["simulatable"],
         [("topology", mix(pk["topology"])),
          ("parameterisation", mix(pk["parameterization"], 2)),
          ("with a covariate equation", f'{pk["covariates"]} ({pct(pk["covariates"], pk["total"])})'),
          ("simulatable means", "carries a clearance and a volume")]),
        ("PD", pd["total"], pd["simulatable"],
         [("model family", mix(pd["family"])),
          ("driver", mix(pd["driver"], 3)),
          ("tier", mix(pd["tier"], 2)),
          ("simulatable means",
           f'sigmoid-Emax {pd["emax_runnable"]} · turnover {pd["turnover_runnable"]}'
           f' · effect-compartment {pd["effect_cmt"]}')]),
        ("PGx", pgx["total"], pgx["targets_pk"],
         [("mechanism", mix(pgx["mechanism"], 3)),
          ("genes covered", str(pgx["gene_count"])),
          ("simulatable means", "shifts a named PK parameter")]),
    ]
    out = ['<section class="panel"><h2>Corpus inventory'
           '<span class="pnote">what was extracted, and how much of it can be run</span></h2>',
           '<div class="cstats">']
    for name, total, usable, rows in cards:
        body = "".join(f'<tr><td>{html.escape(k)}</td><td>{v}</td></tr>' for k, v in rows)
        out.append(
            f'<div class="cbox"><h3>{name}</h3>'
            f'<div class="cnum"><b>{total:,}</b><span>extracted</span></div>'
            f'<div class="cnum"><b class="ok">{usable:,}</b>'
            f'<span>simulatable · {pct(usable, total)}</span></div>'
            f'<table>{body}</table></div>')
    out.append("</div></section>")
    return "\n".join(out)
