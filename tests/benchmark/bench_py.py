'''
    python bench_py.py > results_py.csv
'''
import os

# Obbligatorio PRIMA di importare numpy per forzare il single-thread
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time
import statistics
import numpy as np


def measure_ms(fn, warmup=3, runs=15):
    for _ in range(warmup):
        fn()
    times = []
    for _ in range(runs):
        t0 = time.perf_counter()
        fn()
        t1 = time.perf_counter()
        times.append((t1 - t0) * 1000.0)
    return statistics.median(times)


def pure_python_matmul(A, B):
    n = len(A)
    # Trasposta di B per non penalizzare inutilmente l'accesso per colonne
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt] for row in A]


def make_diagonally_dominant(N, rng):
    A = rng.uniform(-1.0, 1.0, size=(N, N)).astype(np.float64)
    A[np.arange(N), np.arange(N)] += N  # Garantisce invertibilità e buon condizionamento
    return A


def main():
    print("library,operation,N,median_ms")
    rng = np.random.default_rng(42)

    sizes = [4, 8, 16, 32, 64, 128, 256, 512]

    for N in sizes:
        # Più ripetizioni sulle matrici piccole per ridurre il rumore del timer
        runs = 200 if N <= 16 else (50 if N <= 64 else (15 if N <= 256 else 5))

        A = make_diagonally_dominant(N, rng)
        B = make_diagonally_dominant(N, rng)
        b = rng.uniform(-1.0, 1.0, size=(N,)).astype(np.float64)

        # --- NumPy (BLAS / LAPACK) ---
        t_matvec = measure_ms(lambda: A @ b, warmup=5, runs=runs)
        print(f"NumPy,MATVEC,{N},{t_matvec:.6f}")

        t_gemm = measure_ms(lambda: A @ B, warmup=5, runs=runs)
        print(f"NumPy,GEMM,{N},{t_gemm:.6f}")

        t_solve = measure_ms(lambda: np.linalg.solve(A, b), warmup=5, runs=runs)
        print(f"NumPy,SOLVE,{N},{t_solve:.6f}")

        t_inv = measure_ms(lambda: np.linalg.inv(A), warmup=5, runs=runs)
        print(f"NumPy,INV,{N},{t_inv:.6f}")

        # --- Python puro (solo fino a N=64 per tempi ragionevoli) ---
        if N <= 64:
            A_list = A.tolist()
            B_list = B.tolist()
            py_runs = 20 if N <= 16 else 5
            t_py = measure_ms(lambda: pure_python_matmul(A_list, B_list), warmup=1, runs=py_runs)
            print(f"PythonPure,GEMM,{N},{t_py:.6f}")


if __name__ == "__main__":
    main()