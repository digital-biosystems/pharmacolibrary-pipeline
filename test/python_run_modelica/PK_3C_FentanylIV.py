from OMPython import ModelicaSystem  # high-level API

# Path to your .mo file and model name inside it
mo_file = "PK_3C_FentanylIV.mo"
model_name = "PK_3C_FentanylIV"  # or just "YourModel" if top-level
import os
pharmacolibrary = [os.environ["PHARMACOLIBRARY_MO"]]  # path to the Pharmacolibrary package.mo

mod = ModelicaSystem(mo_file, model_name,pharmacolibrary)  # third arg if extra libs needed
res = mod.simulate(
    simargs={"startTime":0,"stopTime":86400,"stepSize":173.146,"tolerance":1e-06}
)
# Access results
t = mod.getSolutions("time")
y = mod.getSolutions("central.C")

# getSolutions returns a list of arrays (one per requested variable)
t = t[0]
y = y[0]

import matplotlib.pyplot as plt

plt.plot(t, y)
plt.xlabel("time")
plt.ylabel("C")
plt.title("C vs time")
plt.grid(True)
plt.tight_layout()
plt.savefig("PK_3C_FentanylIV.png", dpi=150)   # or .pdf / .svg

# Store simulation results as JSON
import json

result = {
    "series": {
        "name": model_name,
        "points": [{"x": float(xi), "y": float(yi)} for xi, yi in zip(t, y)],
    }
}
with open("PK_3C_FentanylIV.json", "w", encoding="utf-8") as f:
    json.dump(result, f, indent=2)

