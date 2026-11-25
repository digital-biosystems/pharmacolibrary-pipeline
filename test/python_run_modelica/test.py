from OMPython import ModelicaSystem  # high-level API

# Path to your .mo file and model name inside it
mo_file = "testmodel.mo"
model_name = "testmodel"  # or just "YourModel" if top-level

mod = ModelicaSystem(mo_file, model_name)  # third arg if extra libs needed
res = mod.simulate(
    simargs={"startTime":0,"stopTime":186400,"stepSize":173.146,"tolerance":1e-06}
)
# Access results
t = mod.getSolutions("time")
y = mod.getSolutions("C")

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
plt.savefig("testmodel.png", dpi=150)   # or .pdf / .svg

