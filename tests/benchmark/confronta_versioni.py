import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv("compare_slap.csv")
df = df[df["time_ms"] != "time_ms"].copy()
df["lib"] = df["lib"].astype(str).str.strip()
df["n"] = pd.to_numeric(df["n"])
df["time_ms"] = pd.to_numeric(df["time_ms"])

libs = df["lib"].unique().tolist()
print("Versioni trovate nel CSV:", libs)

if len(libs) < 2:
    raise ValueError(
        f"Nel CSV c'è una sola etichetta ({libs}). "
        "Controlla che bench_v1 e bench_v2 scrivano nomi diversi nella colonna 'lib'."
    )

v1, v2 = libs[0], libs[1]

piv = df.pivot_table(index=["op", "n"], columns="lib", values="time_ms")
piv[f"speedup ({v1}/{v2})"] = piv[v1] / piv[v2]
piv["delta_%"] = (piv[v2] - piv[v1]) / piv[v1] * 100
print(piv.round(4))

styles = {
    v1: {"color": "#707070", "linestyle": "--", "marker": "s"},  # grigio, tratteggiato, quadrati
    v2: {"color": "#000000", "linestyle": "-",  "marker": "o"},  # nero, continuo, cerchi
}

ops = df["op"].unique()
fig, axes = plt.subplots(2, 3, figsize=(15, 8))
for ax, op in zip(axes.flat, ops):
    sub = df[df["op"] == op]
    for lib, grp in sub.groupby("lib"):
        st = styles.get(lib, {"color": "#444444", "linestyle": ":", "marker": "^"})
        ax.loglog(grp["n"], grp["time_ms"], linewidth=2, label=lib, **st)
    ax.set_title(op)
    ax.set_xlabel("N")
    ax.set_ylabel("Tempo mediano (ms)")
    ax.grid(True, which="both", linestyle="--", color="#cccccc", alpha=0.7)
    ax.legend()

plt.tight_layout()
plt.savefig("slap_v1_vs_v2.png", dpi=150)
plt.show()