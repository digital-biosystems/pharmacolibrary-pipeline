"""The Query chat's "simulate" answers: a regimen read from the question (pk-ask.js parseRegimen),
the record's model run for it (pk-sim.js, the FMI loop of scripts/docs/check-wasm-fmu.mjs) on
the compiled template in the site's assets/fmu, under Node."""
import json
import math
import shutil
import sqlite3
import subprocess
from pathlib import Path

import pytest

from pharmacolib.export import sqlite as ex
from pharmacolib.paths import docs_dir

ROOT = Path(__file__).resolve().parents[1]
EVAL = ROOT / "test" / "query_eval.js"
KB = ROOT / "test" / "fixtures" / "sim"
PARAMS = KB / "drugs" / "drug_tolvaptan" / "models" / "fmu_params" / "Tolvaptan_Lanke2019_reference_params.json"

# The page's scripts live in the site repository (paths.docs_dir(): PHARMACOLIB_DOCS_DIR, default
# ../pharmacolibrary-docs); without a site checkout there is nothing to run.
SITE = docs_dir()
pytestmark = [
    pytest.mark.skipif(shutil.which("node") is None, reason="node not installed"),
    pytest.mark.skipif(not (SITE / "assets" / "js" / "pk-ask.js").is_file(),
                       reason=f"no site checkout with assets/js/pk-ask.js at {SITE}"),
]


def node(js: str):
    out = subprocess.run(["node", "-e", js], capture_output=True, text=True, check=True, cwd=SITE)
    return json.loads(out.stdout)


@pytest.mark.parametrize("q, want", [
    ("final concentration of tolvaptan taken 120mg daily after 1 week",
     {"dose_mg": 120, "interval_h": 24, "duration_h": 168, "quantity": "final"}),
    ("simulate metformin 500 mg twice daily for 3 days",
     {"dose_mg": 500, "interval_h": 12, "duration_h": 72}),
    ("tolvaptan 60 mg every 12 hours plasma level at day 5",
     {"dose_mg": 60, "interval_h": 12, "duration_h": 120}),
    ("peak concentration after a single dose of 0.5 g", {"dose_mg": 500, "single": True, "quantity": "peak"}),
    ("trough of 250 mcg q8h for two weeks", {"dose_mg": 0.25, "interval_h": 8, "duration_h": 336, "quantity": "trough"}),
    ("level after 10 doses of 20 mg once a day", {"dose_mg": 20, "interval_h": 24, "duration_h": 240}),
    ("concentration after 3 months of 10 mg daily", {"duration_h": 672, "capped_from_h": 2160}),
])
def test_the_regimen_is_read_from_the_words(q, want):
    r = node(f"const a=require('./assets/js/pk-ask.js');process.stdout.write(JSON.stringify(a.parseRegimen({json.dumps(q)})))")
    assert {k: r.get(k) for k in want} == want


def test_no_dose_interval_or_horizon_is_no_regimen():
    assert node("process.stdout.write(JSON.stringify(require('./assets/js/pk-ask.js').parseRegimen('clearance of tolvaptan')))") is None


def test_the_records_own_regimen_reproduces_its_reference_peak():
    # pk-sim.js against FMPy's reference_peaks, as check-wasm-fmu.mjs checks dbs-fmusim
    r = node(f"""
      const s=require('./assets/js/pk-sim.js'), fs=require('fs');
      const p=JSON.parse(fs.readFileSync({json.dumps(str(PARAMS))}));
      const meta=JSON.parse(fs.readFileSync('assets/fmu/'+p.template+'.vr.json'));
      require('./assets/fmu/'+p.template+'.js')({{print(){{}},printErr(){{}}}}).then(M=>{{
        const o=p.observables[0], res=s.run(M,meta,p);
        process.stdout.write(JSON.stringify({{peak:res.peak[o], ref:p.reference_peaks[o]}}));
      }});""")
    assert r["peak"] == pytest.approx(r["ref"], rel=1e-3)


def test_widen_takes_a_tenth_of_the_steps_and_stays_close():
    # the home page's demo tile runs at opts.widen=10; everyone else keeps the exact grid
    r = node(f"""
      const s=require('./assets/js/pk-sim.js'), fs=require('fs');
      const p=JSON.parse(fs.readFileSync({json.dumps(str(PARAMS))}));
      const meta=JSON.parse(fs.readFileSync('assets/fmu/'+p.template+'.vr.json'));
      require('./assets/fmu/'+p.template+'.js')({{print(){{}},printErr(){{}}}}).then(M=>{{
        const o=p.observables[0];
        const reg=s.withRegimen(p,meta,{{dose_mg:30,interval_h:24,duration_h:120}});
        const a=s.run(M,meta,reg), b=s.run(M,meta,reg,{{widen:10}});
        process.stdout.write(JSON.stringify({{a:a.peak[o], b:b.peak[o], na:a.n, nb:b.n}}));
      }});""")
    assert r["nb"] == pytest.approx(r["na"] / 10, rel=0.05)
    assert r["b"] == pytest.approx(r["a"], rel=0.02)


@pytest.fixture(scope="module")
def db(tmp_path_factory):
    p = tmp_path_factory.mktemp("sim") / "kb.sqlite"
    c = sqlite3.connect(p)
    c.executescript(ex.SCHEMA)
    c.execute("INSERT INTO drug VALUES ('drug_tolvaptan','tolvaptan','C03XA01',0)")
    c.execute("INSERT INTO paper (stem, drug_slug, title, year) VALUES ('Lanke_2019','drug_tolvaptan','t',2019)")
    c.execute("INSERT INTO record (id, drug_slug, stem, domain, population, status, model_id) VALUES "
              "(1,'drug_tolvaptan','Lanke_2019','pk','adults with ADPKD','extracted','Tolvaptan_Lanke2019_reference')")
    c.commit()
    c.close()
    return p


def ask(db, q):
    opts = {"engine": "none", "simulate": {"kb": str(KB)}}
    out = subprocess.run(["node", str(EVAL), str(db), json.dumps(opts)], input=json.dumps([q]),
                         capture_output=True, text=True, check=True, cwd=ROOT)
    a = json.loads(out.stdout)[0]
    assert a["error"] is None, a["error"]
    return a


def test_a_week_of_daily_doses_matches_superposition(db):
    a = ask(db, "What is final concentration of tolvaptan taken 120mg daily after 1 week")
    assert a["intent"] == "simulate"
    run = a["sim"]["runs"][0]
    assert run["model"] == "Tolvaptan_Lanke2019_reference" and run["doses"] == 7 and run["stop_h"] == 168
    # one compartment, first-order absorption: the sum over the 7 doses (each a 10-minute pulse,
    # taken here as a bolus at its middle) at t = 168 h
    p = json.loads(PARAMS.read_text())["parameters"]
    V, k, ka, F, D = p["VdPerKg"] * p["weight"], p["Cl"] / (p["VdPerKg"] * p["weight"]), p["ka"], p["F"], 120e-6
    t = 168 * 3600
    c = sum(F * D * ka / (V * (ka - k)) * (math.exp(-k * (t - ti)) - math.exp(-ka * (t - ti)))
            for ti in (60 + 300 + 86400 * i for i in range(7)))
    assert run["final"] == pytest.approx(c, rel=0.01)
    assert "7 doses" in a["summary"] and "simulated for 1 week" in a["summary"]
    assert f"{run['final'] * 1e3:.3g}" in a["summary"]


def test_a_simulation_question_is_not_sent_to_the_model_planner(db):
    a = ask(db, "simulate tolvaptan 30 mg once daily for 3 days")
    assert a["intent"] == "simulate" and a["by"] == "keywords"


def test_repeated_doses_deliver_their_mass():
    # the templates hold every dose after the first one communication step too long; the
    # runner's grid walks each pulse in adminDuration/1000 steps (12 s steps gave 854.4 mg)
    r = node(f"""
      const s=require('./assets/js/pk-sim.js'), fs=require('fs');
      const p=JSON.parse(fs.readFileSync({json.dumps(str(PARAMS))}));
      const meta=JSON.parse(fs.readFileSync('assets/fmu/'+p.template+'.vr.json'));
      require('./assets/fmu/'+p.template+'.js')({{print(){{}},printErr(){{}}}}).then(M=>{{
        const q=s.withRegimen(p,meta,{{dose_mg:120,interval_h:24,duration_h:168}});
        q.observables=['periodicDose.TotalCumulativeMass'];
        process.stdout.write(JSON.stringify(s.run(M,meta,q).final['periodicDose.TotalCumulativeMass']*1e6));
      }});""")
    assert r == pytest.approx(7 * 120, rel=2e-3)
