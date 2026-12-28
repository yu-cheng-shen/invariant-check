"""InvariantCheck: positivity and conservation-invariant monitoring for adaptive RK integration."""
import numpy as np
from scipy.integrate._ivp.rk import RK45, select_initial_step

# Dormand-Prince 5(4) FSAL tableau (from SciPy constants)
_A = np.zeros((7,7)); _A[:6,:5] = RK45.A; _A[6,:6] = RK45.B
_B = np.zeros(7); _B[:6] = RK45.B
_BH = _B - RK45.E
_C = _A.sum(axis=1)

class InvariantMonitor:
    """Wrap adaptive Dormand-Prince 5(4) stepping with admissibility checks.

    strategy: 'none' (no checks), 'reject' (reject/shrink steps violating
    positivity or invariant-drift bounds), 'clip' (clip negatives to zero
    after each accepted step; included to quantify its damage).
    invariants: list of vectors c with c^T y = const.
    """
    def __init__(self, positivity=True, invariants=None, strategy='reject',
                 pos_tol=0.0, drift_tol=1e-8, rtol=1e-6, atol=1e-9):
        self.positivity = positivity
        self.invariants = [np.asarray(c, float) for c in (invariants or [])]
        self.strategy = strategy
        self.pos_tol = pos_tol; self.drift_tol = drift_tol
        self.rtol = rtol; self.atol = atol

    def solve(self, fun, t0, t1, y0, h0=None):
        y = np.asarray(y0, float).copy(); t = float(t0)
        inv0 = [float(c @ y) for c in self.invariants]
        nfev = 0
        def f(tt, yy):
            nonlocal nfev; nfev += 1
            return np.asarray(fun(tt, yy), float)
        k1 = f(t, y)
        h = h0 if h0 else select_initial_step(f, t, y, k1, 1, 4, self.rtol, self.atol)
        ts, ys = [t], [y.copy()]
        accepted = rejected = inv_rejected = 0
        min_comp = float(np.min(y)); max_drift = 0.0; violations = 0
        prev_enorm = None
        while t < t1 - 1e-14:
            h = min(h, t1 - t)
            K = np.zeros((7, len(y))); K[0] = k1
            for i in range(1, 7):
                K[i] = f(t + _C[i]*h, y + h*(_A[i,:i] @ K[:i]))
            ynew = y + h*(_B @ K); yhat = y + h*(_BH @ K)
            err = ynew - yhat
            scale = self.atol + self.rtol*np.maximum(np.abs(y), np.abs(ynew))
            enorm = float(np.sqrt(np.mean((err/scale)**2)))
            if not np.isfinite(enorm) or not np.all(np.isfinite(ynew)):
                rejected += 1; h *= 0.25; prev_enorm = None
                if h < 1e-15: raise RuntimeError('step underflow')
                continue
            # admissibility check
            bad = False
            if self.strategy == 'reject' and enorm <= 1.0:
                if self.positivity and np.min(ynew) < -self.pos_tol:
                    bad = True
                for c, v0 in zip(self.invariants, inv0):
                    if abs(float(c @ ynew) - v0) > self.drift_tol:
                        bad = True
            if bad:
                inv_rejected += 1; rejected += 1; violations += 1
                h *= 0.5; prev_enorm = None
                if h < 1e-15: raise RuntimeError('step underflow')
                continue
            if enorm <= 1.0 or h <= 1e-14:
                clipped = False
                if self.strategy == 'clip' and self.positivity:
                    if np.min(ynew) < 0: violations += 1; clipped = True
                    ynew = np.maximum(ynew, 0.0)
                elif self.positivity and np.min(ynew) < -self.pos_tol:
                    violations += 1
                t = t + h; y = ynew; accepted += 1
                ts.append(t); ys.append(y.copy())
                min_comp = min(min_comp, float(np.min(y)))
                for c, v0 in zip(self.invariants, inv0):
                    max_drift = max(max_drift, abs(float(c @ y) - v0))
                if t >= t1 - 1e-14: break
                k1 = K[-1] if not clipped else f(t, y)
            else:
                rejected += 1
            factor = 10.0 if enorm == 0 else 0.9*enorm**(-0.7/5)
            if prev_enorm: factor *= prev_enorm**(0.4/5)
            prev_enorm = enorm if enorm > 0 else prev_enorm
            h *= min(10.0, max(0.2, factor))
            if accepted + rejected > 5000000: raise RuntimeError('too many steps')
        return dict(t=np.array(ts), y=np.array(ys), yend=y, nfev=nfev,
                    accepted=accepted, rejected=rejected,
                    invariant_rejections=inv_rejected, violations=violations,
                    min_component=min_comp, max_invariant_drift=max_drift)
