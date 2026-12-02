import os
# Fissa 1 thread per un confronto equo col codice C single-thread
# (puoi rimuovere queste 3 righe o salvarle con etichetta "NumPy-MT" per il confronto multi-thread)
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import linalg as sp_la
from scipy.sparse.linalg import cg as sp_cg
import inspect
cg_tol_kw = "rtol" if "rtol" in inspect.signature(sp_cg).parameters else "tol"


def time_median(fn, reps):
    fn()  # warm-up
    times = []
    for _ in range(reps):
        t0 = time.perf_counter()
        res = fn()
        times.append((time.perf_counter() - t0) * 1e3)
    return float(np.median(times)), res


def run_python_benchmarks(sizes, label="NumPy/SciPy (1T)"):
    rng = np.random.default_rng(42)
    rows = []

    for n in sizes:
        reps = 31 if n <= 50 else (11 if n <= 150 else 5)
        A = rng.uniform(-1.0, 1.0, size=(n, n))
        B = rng.uniform(-1.0, 1.0, size=(n, n))
        SPD = B.T @ B + n * np.eye(n)
        b = rng.uniform(-1.0, 1.0, size=n)
        norm_b = np.linalg.norm(b)

        # 1. MATMUL
        t_ms, _ = time_median(lambda: A @ B, reps)
        rows.append((label, "matmul", n, t_ms, 0.0))

        # 2. LUP + SOLVE
        t_ms, x = time_median(lambda: sp_la.lu_solve(sp_la.lu_factor(A), b), reps)
        err = np.linalg.norm(A @ x - b) / norm_b
        rows.append((label, "lup_solve", n, t_ms, err))

        # 3. CHOLESKY + SOLVE
        t_ms, x = time_median(lambda: sp_la.cho_solve(sp_la.cho_factor(SPD, lower=True), b), reps)
        err = np.linalg.norm(SPD @ x - b) / norm_b
        rows.append((label, "chol_solve", n, t_ms, err))

        # 4. CONJUGATE GRADIENT
        t_ms, (x, _) = time_median(lambda: sp_cg(SPD, b, tol=1e-14, maxiter=2 * n), reps)
        err = np.linalg.norm(SPD @ x - b) / norm_b
        rows.append((label, "cg_solve", n, t_ms, err))

        # 5. QR
        t_ms, _ = time_median(lambda: np.linalg.qr(A), reps)
        rows.append((label, "qr", n, t_ms, 0.0))

        # 6. SVD
        if n <= 150:
            svd_reps = 9 if n <= 50 else 3
            t_ms, _ = time_median(lambda: np.linalg.svd(A, full_matrices=False), svd_reps)
            rows.append((label, "svd", n, t_ms, 0.0))

    return pd.DataFrame(rows, columns=["lib", "op", "n", "time_ms", "rel_err"])


def plot_results(df):
    ops = ["matmul", "lup_solve", "chol_solve", "cg_solve", "qr", "svd"]
    titles = {
        "matmul": "Matrix Multiply (A * B)",
        "lup_solve": "LU + Solve",
        "chol_solve": "Cholesky + Solve (SPD)",
        "cg_solve": "Conjugate Gradient (SPD)",
        "qr": "QR Decomposition",
        "svd": "Thin SVD",
    }

    # --- Grafico 1: Tempi (scala log-log) ---
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    for ax, op in zip(axes.flat, ops):
        sub = df[df["op"] == op]
        for lib, grp in sub.groupby("lib"):
            ax.loglog(grp["n"], grp["time_ms"], marker="o", linewidth=2, label=lib)
        ax.set_title(titles[op])
        ax.set_xlabel("Dimensione N")
        ax.set_ylabel("Tempo mediano (ms)")
        ax.grid(True, which="both", linestyle="--", alpha=0.4)
        ax.legend()

    plt.tight_layout()
    plt.savefig("bench_times.png", dpi=150)

    # --- Grafico 2: Errore relativo sui solver ---
    solver_ops = ["lup_solve", "chol_solve", "cg_solve"]
    fig2, axes2 = plt.subplots(1, 3, figsize=(15, 4.5))
    for ax, op in zip(axes2.flat, solver_ops):
        sub = df[(df["op"] == op) & (df["rel_err"] > 0)]
        for lib, grp in sub.groupby("lib"):
            ax.semilogy(grp["n"], grp["rel_err"], marker="s", linewidth=2, label=lib)
        ax.set_title(f"Errore relativo — {titles[op]}")
        ax.set_xlabel("Dimensione N")
        ax.set_ylabel(r"$\|Ax - b\|_2 / \|b\|_2$")
        ax.grid(True, which="both", linestyle="--", alpha=0.4)
        ax.legend()

    plt.tight_layout()
    plt.savefig("bench_accuracy.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    # df_slap = pd.read_csv("results_slap.csv")
    df_slap = pd.read_csv("compare_slap.csv")
    sizes = sorted(df_slap["n"].unique().tolist())

    df_py = run_python_benchmarks(sizes)
    df_all = pd.concat([df_slap, df_py], ignore_index=True)
    df_all.to_csv("results_all.csv", index=False)

    # Stampa tabella di speedup (SLAP / NumPy)
    piv = df_all.pivot_table(index=["op", "n"], columns="lib", values="time_ms")
    piv["ratio (SLAP/NumPy)"] = piv["SLAP"] / piv["NumPy/SciPy (1T)"]
    print(piv.round(4))

    plot_results(df_all)