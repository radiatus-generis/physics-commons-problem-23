import ctypes, json, sys, time, numpy as np
from scipy.optimize import minimize
lib = ctypes.CDLL("./kissing_c.so")
dp = ctypes.POINTER(ctypes.c_double)
lib.kiss_energy_grad.restype = ctypes.c_double
lib.kiss_energy_grad.argtypes = [ctypes.c_int, ctypes.c_int, dp, ctypes.c_double, dp]
def f(x, n, D, c):
    g = np.empty_like(x)
    e = lib.kiss_energy_grad(n, D, x.ctypes.data_as(dp), c, g.ctypes.data_as(dp))
    return e, g
def run(D, extra, budget, seed=0):
    base = np.array(json.load(open("submission/kissing.json"))[str(D)]["vectors"], float)
    base /= np.linalg.norm(base, axis=1)[:, None]
    rng = np.random.default_rng(seed); t0 = time.time(); best = 1e9; trial = 0
    while time.time() - t0 < budget:
        X = np.vstack([base, rng.normal(size=(extra, D))]) ; X += 0.02*rng.normal(size=X.shape)
        n = len(X)
        for c in (0.51, 0.505, 0.5):
            r = minimize(f, X.ravel(), args=(n, D, c), jac=True, method="L-BFGS-B", options={"maxiter": 3000, "ftol": 1e-16, "gtol": 1e-12})
            X = r.x.reshape(n, D); X /= np.linalg.norm(X, axis=1)[:, None]
        G = X @ X.T; np.fill_diagonal(G, -1); mx = G.max(); best = min(best, r.fun); trial += 1
        print(f"D={D} N={n} trial={trial} E={r.fun:.3e} maxip={mx:.6f}", flush=True)
        if mx <= 0.5 + 1e-12: np.save(f"scratch/found_{D}_{n}.npy", X); print("FOUND (needs exact snapping)"); return
    print("no zero-energy config found; best E", best)
if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]))
