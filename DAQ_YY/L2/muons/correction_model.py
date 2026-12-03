"""
correction_model.py  -  the measurement model of a two-layer paddle track and its physical correction (L2 muons)

What a hit of a paddle read at both ends measures (u = position along the paddle from its centre, positive
towards the A end; v = signal speed; cA, cB = the channels' cable delays; eA, eB = the timing errors):
    tA = tau + (L/2 - u) / v + cA + eA          tB = tau + (L/2 + u) / v + cB + eB
    u_meas = u - (v/2) (eA - eB)                 (L1: the point along the paddle)
    t_meas = tau + (cA + cB)/2 + (eA + eB)/2     (L1: the crossing time, no cable constants applied)
One pair of end-time errors moves both the point and the time. Two ways to share a paddle's error between its ends:
    "equal"   sigma_A = sigma_B: the position error and the time error are independent
    "height"  sigma_end^2 = k sqrt(G)^(+-1) / h_end (photon statistics; G = gain_A / gain_B; h = pulse height):
              the far end has fewer photons and the larger error, so a point measured beyond an end got there
              mostly through the far end's error, which also moved the time:  E[dt | du] = rho du,
              rho = -(sA^2 - sB^2) / (v (sA^2 + sB^2)),  Var(dt | du) = sA^2 sB^2 / (sA^2 + sB^2)
Either way sigma_u = scale x rel: rel = 1 ("equal") or (v/2) sqrt(sqrt(G)/hA + 1/(sqrt(G) hB)) ("height"); each
paddle's scale is fitted from the run (how far the measured points leak past the paddle's ends), with a small share
b of points that carry no position (bad timing: spread evenly over the selected range).

What a track can be (the only physics used): both crossing points inside their paddles, and |1/beta| = |kappa| >= 1
(nothing is faster than light; kappa < 0: the particle went up, middle layer first). The time of flight is
    tof = kappa s / c + o_middle - o_top + (dt_middle - dt_top)
with s the path between the two crossing points and o one time constant per paddle (cables), fitted for the run.
The timing error has a Gaussian core (each paddle's scale lam x its hits' predicted time error) and a tail (share eps, width w x
the core), both fitted from the run: the early side of the time of flight shows it (no speed can fill it).

Priors (what each track's true values are expected to look like):
    flat       every allowed value equally likely: u uniform along the paddle, kappa uniform on the grid
               (-4..-1 and 1..4); its algorithm (MPB) was removed on 2026-12-01, flat_speed() is kept
    unfolded   the run's own true distributions, unfolded with the resolution: along each paddle a smooth density
               (exp of a quadratic: a tilt and a bump, the acceptance of two-layer tracks), the speeds a free
               distribution on the kappa grid; fitted by maximum likelihood with the cable constants and the
               timing core and tail (L-BFGS on the whole likelihood)
Estimates per track:
    unfolded: the posterior mean (and spread) of the points, the path, the zenith and kappa, never set by hand or
         clipped: the best value for each track under its prior
    map: the triple-goal estimate (Shen & Louis 1998, JRSS B 60, 455): the posterior means' order, spread over the
         posterior-expected distribution, so the corrected histogram keeps the unfolded shape
    ECP (edge cell projection) and ESC (edge square correction): no posterior, a fixed rule per paddle on the measured
         points (edge_cell_projection, EdgeSquareMap); their 1/beta is the time of flight over the moved points' path
"""

import math

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import expit, logsumexp

C_CM_PER_NS = 29.9792458
MUON_MASS = 105.658                                    # MeV
SQ2PI = math.sqrt(2.0 * math.pi)


def ke_of_kappa(kappa):
    """Kinetic energy (MeV) of a muon with 1/beta = kappa."""
    return MUON_MASS * (1.0 / math.sqrt(1.0 - 1.0 / (kappa * kappa)) - 1.0)


SPLITS = ("equal", "height")
SPLIT_TEXT = {"equal": "equal ends", "height": "split by pulse height"}
_DOWN = np.concatenate([np.arange(1.0, 1.2, 0.02), np.arange(1.2, 2.0, 0.05), np.arange(2.0, 4.0001, 0.2)])
_UP = np.array([1.0, 1.025, 1.05, 1.1, 1.15, 1.2, 1.3, 1.4, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0])
KAPPA_GRID = np.round(np.concatenate([-_UP[::-1], _DOWN]), 6)     # the flat prior's grid
UP_GRID = np.round(-_UP[::-1], 6)                                   # going up: -4 .. -1
TAIL_GRID = np.array([1.5, 1.6, 1.7, 1.8, 2.0, 2.2, 2.5, 3.0, 3.5, 4.0])   # the slow tail: where the resolution
                                                                    # separates it from the bulk (>= 2 sigma)
FIXED_GRID = np.concatenate([UP_GRID, TAIL_GRID])
N_COMPONENTS = len(UP_GRID) + 1 + len(TAIL_GRID)                    # going up | the bulk | the slow tail
BULK_MAX = 1.2                                                      # the bulk's speed: 1 <= kappa_bulk <= 1.2
KAPPA_SLOW = TAIL_GRID[0] - 1e-6                                    # an estimate in the slow tail: 1/beta >= 1.5
KAPPA_SLOW_TRUE = BULK_MAX                                          # the tail holds the muons slower than ~1.2: the
                                                                    # resolution cannot place them closer (simulation)
SLOW_TEXT = f"in the slow tail (truly slower than about 1/beta = {BULK_MAX:g}, below ~{ke_of_kappa(BULK_MAX):.0f} MeV)"
NODES = 12                                             # quantile nodes per point (12 x 12 per track)
BACKGROUND_MAX = 0.05                                  # largest share of points without position content
ECP_BAND = 4.0                                         # cm: ECP moves the points within this of a paddle end
ESC_SIGMAS = 3.0                                       # ESC's window: each end +- this x the edge's fitted sigma


def kappa_of_ke(t_mev):
    """1/beta of a muon of kinetic energy t (MeV)."""
    g = 1.0 + t_mev / MUON_MASS
    return 1.0 / math.sqrt(1.0 - 1.0 / (g * g))




def grid_spacing(grid):
    """Width that each grid point stands for (half the distance to each neighbour on its own side of 0)."""
    out = np.empty(len(grid))
    for side in (grid < 0, grid > 0):
        g = grid[side]
        edges = np.concatenate([[g[0]], 0.5 * (g[1:] + g[:-1]), [g[-1]]])
        out[side] = np.maximum(np.diff(edges), 1e-3)
    return out


def flat_speed(grid=KAPPA_GRID):
    w = grid_spacing(grid)
    return w / w.sum()


# =====================================================================
# geometry
# =====================================================================

class Geometry:
    """The paddles as arrays indexed by paddle id (the setup's paddle index)."""

    def __init__(self, names, layer, x, y, z, along_x, a_sign, length, width):
        self.names = list(names)
        self.layer = np.asarray(layer, dtype=np.int64)
        self.x, self.y, self.z = (np.asarray(a, dtype=np.float64) for a in (x, y, z))
        self.along_x = np.asarray(along_x, dtype=bool)
        self.a_sign = np.asarray(a_sign, dtype=np.float64)
        self.length = np.asarray(length, dtype=np.float64)
        self.width = np.asarray(width, dtype=np.float64)

    def __len__(self):
        return len(self.names)

    def point(self, pid, u):
        """(x, y, z) of the points u along the paddles pid; u is (n,) or (n, k)."""
        u = np.asarray(u, dtype=np.float64)
        shape = (len(pid),) + (1,) * (u.ndim - 1)
        ax, a = self.along_x[pid].reshape(shape), self.a_sign[pid].reshape(shape)
        x0, y0, z0 = (q[pid].reshape(shape) for q in (self.x, self.y, self.z))
        zero = 0.0 * u
        return np.where(ax, x0 + a * u, x0 + zero), np.where(ax, y0 + zero, y0 + a * u), z0 + zero


def path_and_zenith(geom, pid_t, u_t, pid_m, u_m):
    """Path (cm) and zenith (deg) between the points u_t on the top paddles and u_m on the middle paddles."""
    xt, yt, zt = geom.point(pid_t, u_t)
    xm, ym, zm = geom.point(pid_m, u_m)
    dx, dy, dz = xt - xm, yt - ym, zt - zm
    return np.sqrt(dx * dx + dy * dy + dz * dz), np.degrees(np.arctan2(np.hypot(dx, dy), dz))


def edge_cell_projection(u, half, band=ECP_BAND):
    """ECP: the points from `band` inside a paddle end to `band` beyond it are mapped linearly onto the last `band`
    inside (8 cm -> 4 cm: end - band stays, the end goes to end - band/2, end + band to the end); points further beyond
    go to the end; the rest of the paddle is not moved. u: points from the paddle centre, half: half its length (cm)."""
    u = np.asarray(u, dtype=np.float64)
    a = np.abs(u)
    lo = np.asarray(half, dtype=np.float64) - band
    return np.sign(u) * np.where(a <= lo, a, np.minimum(lo + 0.5 * (a - lo), half))


class EdgeSquareMap:
    """ESC of one paddle: at each end, the hits from w = n_sigma x sigma inside the end outwards (the edge fit's window
    and everything beyond) keep their order and are spread evenly over the last w inside, so their histogram is
    square: flat up to the end, empty beyond. A fixed rank map built from the hits u given here (cm from the centre);
    other hits are mapped through it (interpolated); the rest of the paddle is not moved."""

    def __init__(self, u, half, sigma, n_sigma=ESC_SIGMAS):
        self.half = float(half)
        self.w = min(n_sigma * float(sigma), self.half)
        self.n_sigma, self.sigma = n_sigma, float(sigma)
        u = np.asarray(u, dtype=np.float64)
        lo = self.half - self.w
        self.ends = []                                  # per end (+, -): its hits' distance from the centre, sorted
        for side in (1.0, -1.0):
            a = np.sort(side * u[side * u >= lo])
            self.ends.append((side, np.concatenate([[lo], a]),
                              np.concatenate([[0.0], (np.arange(len(a)) + 0.5) / max(len(a), 1)])))

    def __call__(self, u):
        u = np.asarray(u, dtype=np.float64)
        out = u.copy()
        lo = self.half - self.w
        for side, xs, qs in self.ends:
            a = side * u
            m = a >= lo
            if m.any() and len(xs) > 1:
                out[m] = side * (lo + self.w * np.interp(a[m], xs, qs))
        return out


# =====================================================================
# resolution of one hit
# =====================================================================

def relative_sigma(split, v, sqrt_g, h_a, h_b):
    """rel of sigma_u = scale x rel for each hit."""
    if split == "equal":
        return np.ones_like(np.asarray(h_a, dtype=np.float64))
    return 0.5 * v * np.sqrt(sqrt_g / h_a + 1.0 / (sqrt_g * h_b))


def hit_errors(split, scale, v, sqrt_g, h_a, h_b):
    """Per hit: sigma_u (cm), rho (ns/cm), vcond = Var(dt | du) (ns^2), sigma_A^2 and sigma_B^2 (ns^2)."""
    h_a = np.asarray(h_a, dtype=np.float64)
    h_b = np.asarray(h_b, dtype=np.float64)
    if split == "equal":
        sa2 = sb2 = 2.0 * scale ** 2 / v ** 2 + 0.0 * h_a
    else:
        sa2 = scale ** 2 * sqrt_g / h_a
        sb2 = scale ** 2 / (sqrt_g * h_b)
    tot = sa2 + sb2
    return 0.5 * v * np.sqrt(tot), -(sa2 - sb2) / (v * tot), sa2 * sb2 / tot, sa2, sb2


# =====================================================================
# positions along a paddle
# =====================================================================

class PositionPrior:
    """True density along one paddle, f(u) ~ exp(c1 x + c2 x^2) on -L/2..L/2 (x = 2u/L), and the share b of measured
    points that carry no position (spread evenly over the selected range `span`)."""

    def __init__(self, length, span, n_cells=80):
        self.length = float(length)
        self.span = float(span)
        self.du = self.length / n_cells
        self.grid = -0.5 * self.length + (np.arange(n_cells) + 0.5) * self.du
        x = self.grid / (0.5 * self.length)
        self.basis = np.stack([x, x * x], axis=1)
        self.c = np.zeros(2)                            # zero = flat
        self.b = 0.0
        self.scale = None
        self.loglik = None
        self.n = 0
        self.at_bound = False

    def density(self, c=None):
        eta = self.basis @ (self.c if c is None else c)
        f = np.exp(eta - eta.max())
        return f / (f.sum() * self.du)

    def flat(self):
        q = PositionPrior.__new__(PositionPrior)
        q.__dict__.update(self.__dict__)
        q.c = np.zeros_like(self.c)
        return q

    def kernel(self, u, sigma):
        """(n, cells): Gaussian density of measuring u from each cell centre, times the cell width."""
        s = np.asarray(sigma, dtype=np.float64)[:, None]
        z = (np.asarray(u, dtype=np.float64)[:, None] - self.grid[None, :]) / s
        return np.exp(-0.5 * z * z) / (SQ2PI * s) * self.du

    def measured_density(self, u, sigma):
        """Density of the measured points under this prior: (1 - b) (f x Gauss) + b / span."""
        return (1.0 - self.b) * (self.kernel(u, sigma) @ self.density()) + self.b / self.span

    def posterior(self, u, sigma):
        """Each hit's posterior over the cells (rows sum to 1)."""
        f = self.density()
        w = f[None, :] * ((1.0 - self.b) * self.kernel(u, sigma) + self.b * self.du / self.span)
        return w / w.sum(axis=1, keepdims=True)


def fit_position_prior(u, rel, length, span, scale0, ridge=1e-4):
    """The paddle's true density and its resolution scale, by maximum likelihood of the measured points: the scale
    profiled (bounded 0.5-1.6 x scale0), the density and the share b fitted inside."""
    pp = PositionPrior(length, span)
    u = np.asarray(u, dtype=np.float64)
    rel = np.asarray(rel, dtype=np.float64)
    nb = len(pp.c)
    state = {"p": np.zeros(nb + 1)}

    def inner(scale):
        K = pp.kernel(u, scale * rel)

        def fun(p):
            c, b = p[:nb], p[nb]
            f = pp.density(c)
            kf = K @ f
            prob = (1.0 - b) * kf + b / span
            ll = np.sum(np.log(np.maximum(prob, 1e-300)))
            bbar = (f * pp.du) @ pp.basis
            num = (K * f[None, :]) @ (pp.basis - bbar[None, :])
            gc = (1.0 - b) * np.sum(num / prob[:, None], axis=0)
            gb = np.sum((1.0 / span - kf) / prob)
            return -ll + ridge * np.sum(c * c), -np.concatenate([gc - 2 * ridge * c, [gb]])

        bounds = [(-8.0, 8.0)] * nb + [(0.0, BACKGROUND_MAX)]
        res = minimize(fun, state["p"], jac=True, method="L-BFGS-B", bounds=bounds,
                       options={"maxiter": 500, "ftol": 1e-13, "gtol": 1e-8})
        state["p"] = res.x
        return res.fun, res.x

    lo, hi = math.log(0.5 * scale0), math.log(1.6 * scale0)
    out = minimize_scalar(lambda ls: inner(math.exp(ls))[0], bounds=(lo, hi), method="bounded",
                          options={"xatol": 2e-4})
    nll, p = inner(math.exp(out.x))
    pp.c, pp.b, pp.scale = p[:nb], float(p[nb]), math.exp(out.x)
    pp.loglik = -float(nll - ridge * np.sum(p[:nb] ** 2))
    pp.n = len(u)
    pp.at_bound = min(abs(out.x - lo), abs(out.x - hi)) < 1e-3
    return pp


def quantile_nodes(w, grid, du, k=NODES):
    """k equal-probability points of each row's posterior (piecewise-constant within the cells): (n, k)."""
    cdf = np.cumsum(w, axis=1)
    qs = (np.arange(k) + 0.5) / k
    idx = np.minimum((cdf[:, :, None] < qs[None, None, :]).sum(axis=1), w.shape[1] - 1)      # (n, k)
    below = np.where(idx > 0, np.take_along_axis(cdf, np.maximum(idx - 1, 0), axis=1), 0.0)
    cell = np.take_along_axis(w, idx, axis=1)
    frac = np.clip((qs[None, :] - below) / np.maximum(cell, 1e-300), 0.0, 1.0)
    return grid[idx] - 0.5 * du + frac * du


class LayerPoints:
    """Posterior of one layer's points: each track's mean, spread and quantile nodes, from the paddles' priors."""

    def __init__(self, pid, u_meas, sigma_u, priors):
        n = len(pid)
        self.mean = np.full(n, np.nan)
        self.sd = np.full(n, np.nan)
        self.nodes = np.full((n, NODES), np.nan)
        for p, pp in priors.items():
            sel = pid == p
            if not sel.any():
                continue
            w = pp.posterior(u_meas[sel], sigma_u[sel])
            m = w @ pp.grid
            self.mean[sel] = m
            self.sd[sel] = np.sqrt(np.maximum(w @ (pp.grid ** 2) - m * m, 0.0) + pp.du ** 2 / 12.0)
            self.nodes[sel] = quantile_nodes(w, pp.grid, pp.du)


# =====================================================================
# speed: each track's path and time shift from its point posteriors, and the fit of the speed distribution
# =====================================================================

class TrackModel:
    """Everything the speed fit needs of each track, from its two layers' point posteriors (no time used)."""

    def __init__(self, geom, pid_t, pid_m, um_t, um_m, nodes_t, nodes_m, rho_t, rho_m, vc_t, vc_m, tof):
        self.geom, self.pid_t, self.pid_m = geom, pid_t, pid_m
        self.um_t, self.um_m, self.nodes_t, self.nodes_m = um_t, um_m, nodes_t, nodes_m
        self.rho_t, self.rho_m, self.vc_t, self.vc_m, self.vc = rho_t, rho_m, vc_t, vc_m, vc_t + vc_m
        self.tof = tof
        n = len(tof)
        self.m_mean, self.b_mean = np.empty(n), np.empty(n)
        self.m_var, self.mb_cov, self.b_var = np.empty(n), np.empty(n), np.empty(n)
        for lo in range(0, n, 4000):
            sl = slice(lo, min(n, lo + 4000))
            m, b = self.node_values(sl)[:2]
            m, b = m.reshape(len(m), -1), b.reshape(len(b), -1)
            self.m_mean[sl], self.b_mean[sl] = m.mean(1), b.mean(1)
            self.m_var[sl] = m.var(1)
            self.b_var[sl] = b.var(1)
            self.mb_cov[sl] = ((m - m.mean(1, keepdims=True)) * (b - b.mean(1, keepdims=True))).mean(1)
        self._grid = None

    def node_values(self, sl):
        """For the tracks sl and every node pair (top node i, middle node j): path time m = s / c (ns), time shift
        b = rho_m du_m - rho_t du_t (ns), path s (cm) and zenith (deg); arrays (n, NODES, NODES)."""
        pt, pm = self.pid_t[sl], self.pid_m[sl]
        xt, yt, zt = self.geom.point(pt, self.nodes_t[sl])
        xm, ym, zm = self.geom.point(pm, self.nodes_m[sl])
        dx = xt[:, :, None] - xm[:, None, :]
        dy = yt[:, :, None] - ym[:, None, :]
        dz = zt[:, :, None] - zm[:, None, :]
        s = np.sqrt(dx * dx + dy * dy + dz * dz)
        theta = np.degrees(np.arctan2(np.hypot(dx, dy), dz))
        b = (self.rho_m[sl, None, None] * (self.um_m[sl, None] - self.nodes_m[sl])[:, None, :]
             - self.rho_t[sl, None, None] * (self.um_t[sl, None] - self.nodes_t[sl])[:, :, None])
        return s / C_CM_PER_NS, b, s, theta

    def pair_offset(self, o):
        return o[self.pid_m] - o[self.pid_t]

    def hit_var(self, lam):
        """Each track's time-of-flight variance from its two hits, with each paddle's timing scale lam."""
        return lam[self.pid_t] ** 2 * self.vc_t + lam[self.pid_m] ** 2 * self.vc_m

    def prepare(self, grid):
        """The parts of each track's likelihood that do not change in the fit, on the kappa grid: the mean
        A = kappa m + b and the path's share of the variance B = Var(kappa m + b) over the nodes."""
        if self._grid is not None and np.array_equal(self._grid, grid):
            return
        kap = grid[None, :]
        self.A = kap * self.m_mean[:, None] + self.b_mean[:, None]
        self.B = kap * kap * self.m_var[:, None] + 2 * kap * self.mb_cov[:, None] + self.b_var[:, None]
        self._grid = np.array(grid)


class SpeedFit:
    """The speed fit: the main peak's speed (kappa_bulk, one value: the resolution cannot see a spread inside it) and
    the free weights g on grid (going up | the bulk | the slow tail), cable constants o, each paddle's timing scale
    lam (time-of-flight core / the hits' predicted error), tail share eps and width w, log-likelihood, and the
    common level of the cable constants (middle - top)."""

    def __init__(self, kb, g, o, lam, eps, w, loglik, top, middle, iterations=0, fixed=()):
        self.kappa_bulk = float(kb)
        self.grid = effective_grid(kb)
        self.g, self.o = g, o
        self.lam, self.eps, self.w, self.loglik = np.asarray(lam, dtype=np.float64), eps, w, loglik
        self.lam_median = float(np.median(self.lam))
        self.common = float(np.mean(o[middle]) - np.mean(o[top]))
        self.iterations, self.fixed = iterations, tuple(fixed)
        self.profile = None
        self.common_err = (None, None)
        self.o_err = np.full(len(o), np.nan)
        self.starts = None

    def share(self, lo=None, hi=None):
        sel = np.ones(len(self.grid), dtype=bool)
        if lo is not None:
            sel &= self.grid >= lo
        if hi is not None:
            sel &= self.grid <= hi
        return float(self.g[sel].sum())


def effective_grid(kb):
    return np.concatenate([UP_GRID, [kb], TAIL_GRID])


class _Offsets:
    """The cable constants from free parameters: sum over the top paddles = 0 (only differences count), and the
    middle paddles' mean = `common` when that is fixed."""

    def __init__(self, n_pad, top, middle, common=None):
        self.n_pad, self.top, self.middle, self.common = n_pad, np.asarray(top), np.asarray(middle), common
        cols = []
        for k in range(len(self.top) - 1):              # top: o_k = t_k, o_last = -sum t
            c = np.zeros(n_pad)
            c[self.top[k]] = 1.0
            c[self.top[-1]] = -1.0
            cols.append(c)
        if common is None:
            for p in self.middle:
                c = np.zeros(n_pad)
                c[p] = 1.0
                cols.append(c)
        else:
            for k in range(len(self.middle) - 1):
                c = np.zeros(n_pad)
                c[self.middle[k]] = 1.0
                c[self.middle[-1]] = -1.0
                cols.append(c)
        self.P = np.array(cols).T                         # (n_pad, n_free)
        self.base = np.zeros(n_pad)
        if common is not None:
            self.base[self.middle] = common

    def free(self, o):
        return np.linalg.lstsq(self.P, o - self.base, rcond=None)[0]

    def full(self, theta):
        return self.base + self.P @ theta


def _logit(p):
    p = min(max(float(p), 1e-12), 1.0 - 1e-12)
    return math.log(p / (1.0 - p))


def _kb_of(t):
    return 1.0 + (BULK_MAX - 1.0) * float(expit(t))


def _theta_of_kb(kb):
    return _logit((min(max(kb, 1.0), BULK_MAX) - 1.0) / (BULK_MAX - 1.0))


def _unpack(theta, spec):
    i = 0
    nc = N_COMPONENTS
    if spec["fit_g"]:
        a = theta[i:i + nc]
        i += nc
    else:
        a = spec["a0"]
    if spec["fit_kb"]:
        tb = theta[i]
        i += 1
    else:
        tb = spec["tb0"]
    no = spec["off"].P.shape[1]
    if spec["fit_o"]:
        o = spec["off"].full(theta[i:i + no])
        i += no
    else:
        o = spec["o0"]
    npd = spec["n_pad"]
    lam = np.exp(theta[i:i + npd])
    eps = float(expit(theta[i + npd]))
    w = 1.0 + math.exp(theta[i + npd + 1])
    return a, tb, o, lam, eps, w


def _columns(tm, kb):
    """A (mean) and B (path variance) of every track for the components [up grid | the bulk at kb | tail grid]."""
    tm.prepare(FIXED_GRID)
    ab = kb * tm.m_mean + tm.b_mean
    bb = kb * kb * tm.m_var + 2 * kb * tm.mb_cov + tm.b_var
    nu = len(UP_GRID)
    A = np.concatenate([tm.A[:, :nu], ab[:, None], tm.A[:, nu:]], axis=1)
    B = np.concatenate([tm.B[:, :nu], bb[:, None], tm.B[:, nu:]], axis=1)
    return A, B


CHUNK_TRACKS = 200000      # the likelihood is summed over pieces of this many tracks (memory: ~13 temporary
                           # arrays of tracks x components each); a set this small or smaller is one piece


def _objective_piece(sl, tm, kb, o, lam, eps, w, lg, n_o, npd):
    """The tracks sl's part of the log-likelihood and of its gradient's sums: (loglik, summed responsibilities,
    d/d kappa_bulk, d/d cable constants, d/d timing scales, d/d tail share, d/d tail width before its factor)."""
    tm.prepare(FIXED_GRID)
    nu = len(UP_GRID)
    m_mean, m_var, mb_cov = tm.m_mean[sl], tm.m_var[sl], tm.mb_cov[sl]
    ab = kb * m_mean + tm.b_mean[sl]
    bb = kb * kb * m_var + 2 * kb * mb_cov + tm.b_var[sl]
    A = np.concatenate([tm.A[sl, :nu], ab[:, None], tm.A[sl, nu:]], axis=1)
    B = np.concatenate([tm.B[sl, :nu], bb[:, None], tm.B[sl, nu:]], axis=1)
    pid_t, pid_m = tm.pid_t[sl], tm.pid_m[sl]
    vc_t, vc_m = tm.vc_t[sl], tm.vc_m[sl]
    hv = (lam[pid_t] ** 2 * vc_t + lam[pid_m] ** 2 * vc_m)[:, None]
    vco = hv + B
    vtl = w * w * hv + B
    res = (tm.tof[sl] - (o[pid_m] - o[pid_t]))[:, None] - A
    r2 = res * res
    lc = -0.5 * (np.log(2 * np.pi * vco) + r2 / vco) + math.log(max(1.0 - eps, 1e-300)) + lg[None, :]
    lt = -0.5 * (np.log(2 * np.pi * vtl) + r2 / vtl) + math.log(max(eps, 1e-300)) + lg[None, :]
    mx = np.maximum(lc.max(axis=1), lt.max(axis=1))[:, None]
    pc, pt = np.exp(lc - mx), np.exp(lt - mx)
    tot = pc.sum(axis=1) + pt.sum(axis=1)
    ll = float(np.sum(mx[:, 0] + np.log(tot)))
    rc, rt = pc / tot[:, None], pt / tot[:, None]
    hc = rc * (-0.5) * (1.0 / vco - r2 / (vco * vco))
    ht = rt * (-0.5) * (1.0 / vtl - r2 / (vtl * vtl))
    dmu = rc * res / vco + rt * res / vtl                    # d loglik / d mean, per track and component
    jb = nu
    dkb = np.sum(dmu[:, jb] * m_mean + (hc[:, jb] + ht[:, jb]) * (2 * kb * m_var + 2 * mb_cov))
    q = dmu.sum(axis=1)
    go = np.bincount(pid_m, q, minlength=n_o) - np.bincount(pid_t, q, minlength=n_o)
    fac = hc.sum(axis=1) + w * w * ht.sum(axis=1)
    glam = (np.bincount(pid_t, fac * 2 * lam[pid_t] ** 2 * vc_t, minlength=npd) +
            np.bincount(pid_m, fac * 2 * lam[pid_m] ** 2 * vc_m, minlength=npd))
    return (ll, (rc + rt).sum(axis=0), dkb, go, glam, np.sum(rt * (1.0 - eps) - rc * eps),
            np.sum(ht.sum(axis=1) * 2 * w * hv[:, 0]))


def _objective(theta, tm, spec):
    """Minus the log-likelihood of the times of flight and its gradient, summed over pieces of CHUNK_TRACKS tracks
    (the memory stays bounded however many runs are joined)."""
    a, tb, o, lam, eps, w = _unpack(theta, spec)
    kb = _kb_of(tb)
    lg = a - logsumexp(a)
    g = np.exp(lg)
    n = len(tm.tof)
    npd = spec["n_pad"]
    acc = None
    for lo in range(0, n, CHUNK_TRACKS):
        part = _objective_piece(slice(lo, min(n, lo + CHUNK_TRACKS)), tm, kb, o, lam, eps, w, lg, len(o), npd)
        acc = list(part) if acc is None else [x + y for x, y in zip(acc, part)]
    ll, rr, dkb, go, glam, geps, gw = acc
    grads = []
    if spec["fit_g"]:
        grads.append(rr - n * g)
    if spec["fit_kb"]:
        s = float(expit(tb))
        grads.append(np.array([dkb * (BULK_MAX - 1.0) * s * (1.0 - s)]))
    if spec["fit_o"]:
        grads.append(spec["off"].P.T @ go)
    grads.append(glam)
    grads.append(np.array([geps, gw * (w - 1.0)]))
    return -ll, -np.concatenate(grads)


def _bounds(spec):
    b = []
    if spec["fit_g"]:
        b += [(-40.0, 40.0)] * N_COMPONENTS
    if spec["fit_kb"]:
        b += [(-25.0, 25.0)]
    if spec["fit_o"]:
        b += [(-5.0, 5.0)] * spec["off"].P.shape[1]
    b += [(math.log(0.3), math.log(3.0))] * spec["n_pad"] + [(-25.0, 0.0), (math.log(0.05), math.log(40.0))]
    return b


def start_weights(share=0.97):
    """A starting speed distribution: `share` in the bulk, the rest spread evenly over the other components."""
    g = np.full(N_COMPONENTS, (1.0 - share) / (N_COMPONENTS - 1))
    g[len(UP_GRID)] = share
    return g


def fit_speed(tm, n_pad, top, middle, start=None, common=None, fix_offsets=False, o0=None, bulk=1.0, iters=3000):
    """Maximum likelihood of the times of flight: the bulk speed, the weights of the other speeds, the cable
    constants (unless fix_offsets: then o0, default 0), each paddle's timing scale lam, the tail share eps and width w.
    common fixes the cable constants' common level (mean middle - mean top). start: an earlier SpeedFit; without
    one the fit starts with the bulk at kappa = `bulk` and the level that puts the median track there (a starting
    point only: fit_speed_best compares several)."""
    off = _Offsets(n_pad, top, middle, common)
    if start is not None:
        g0, kb0, o_start = start.g, start.kappa_bulk, start.o.copy()
        lam0, eps0, w0 = start.lam, start.eps, start.w
    else:
        g0, kb0, o_start, lam0, eps0, w0 = start_weights(), bulk, np.zeros(n_pad), np.ones(n_pad), 0.01, 4.0
        if not fix_offsets:
            o_start[middle] = float(np.median(tm.tof - bulk * tm.m_mean - tm.b_mean))
    if fix_offsets:
        o_start = np.zeros(n_pad) if o0 is None else np.asarray(o0, dtype=np.float64)
    elif common is not None:
        o_start[middle] += common - np.mean(o_start[middle])
    spec = {"fit_g": True, "fit_kb": True, "fit_o": not fix_offsets, "off": off, "o0": o_start if fix_offsets else None,
            "n_pad": n_pad}
    parts = [np.log(np.maximum(g0, 1e-12)), [min(max(_theta_of_kb(kb0), -20.0), 20.0)]]
    if spec["fit_o"]:
        parts.append(off.free(o_start))
    parts.append(np.log(np.clip(np.broadcast_to(np.asarray(lam0, dtype=np.float64), (n_pad,)), 0.31, 2.9)))
    parts.append([max(_logit(eps0), -20.0), math.log(min(max(w0 - 1.0, 0.06), 30.0))])
    theta0 = np.concatenate([np.asarray(p, dtype=np.float64) for p in parts])
    res = minimize(_objective, theta0, args=(tm, spec), jac=True, method="L-BFGS-B", bounds=_bounds(spec),
                   options={"maxiter": iters, "maxcor": 30, "ftol": 1e-14, "gtol": 1e-6})
    a, tb, o, lam, eps, w = _unpack(res.x, spec)
    g = np.exp(a - logsumexp(a))
    fixed = [name for name, on in (("offsets", fix_offsets), ("common", common is not None)) if on]
    fit = SpeedFit(_kb_of(tb), g, o, lam, eps, w, -float(res.fun), top, middle, res.nit, fixed)
    if spec["fit_o"]:
        fit.o_err = offset_errors(tm, fit, off)
    return fit


def offset_errors(tm, fit, off):
    """Errors of the cable constants from the curvature of the likelihood in o alone (the speeds and the timing held
    at their fitted values)."""
    spec = {"fit_g": False, "fit_kb": False, "fit_o": True, "off": off, "a0": np.log(np.maximum(fit.g, 1e-300)),
            "tb0": _theta_of_kb(fit.kappa_bulk), "o0": None, "n_pad": len(fit.o)}
    theta = np.concatenate([off.free(fit.o), np.log(fit.lam), [_logit(fit.eps), math.log(max(fit.w - 1.0, 1e-3))]])
    no = off.P.shape[1]
    h = 1e-4
    hess = np.empty((no, no))
    for j in range(no):
        tp, tn = theta.copy(), theta.copy()
        tp[j] += h
        tn[j] -= h
        hess[:, j] = (_objective(tp, tm, spec)[1][:no] - _objective(tn, tm, spec)[1][:no]) / (2 * h)
    try:
        cov_free = np.linalg.inv(0.5 * (hess + hess.T))
        return np.sqrt(np.maximum(np.diag(off.P @ cov_free @ off.P.T), 0.0))
    except np.linalg.LinAlgError:
        return np.full(len(fit.o), np.nan)


def fit_speed_best(tm, n_pad, top, middle, bulks=(1.0, 1.1, 1.18), **kw):
    """The fit from several starting bulk speeds; the best one, with every start's result in .starts (the time zero
    and the bulk speed trade against each other, so a single start can end on a poorer optimum)."""
    fits = [fit_speed(tm, n_pad, top, middle, bulk=b, **kw) for b in bulks]
    best = max(fits, key=lambda f: f.loglik)
    best.starts = [{"bulk": b, "loglik": f.loglik, "common_ns": f.common, "kappa_bulk": f.kappa_bulk}
                   for b, f in zip(bulks, fits)]
    return best


def profile_time_zero(tm, n_pad, top, middle, steps_ps=(-50, -25, -12, 12, 25, 50)):
    """The free fit, then the profile of its log-likelihood over the common level of the cable constants (the time
    zero between the layers): each step refits everything else with the level fixed."""
    free = fit_speed_best(tm, n_pad, top, middle)
    pts = [(free.common, free.loglik, free.kappa_bulk)]
    for d in steps_ps:
        f = fit_speed(tm, n_pad, top, middle, start=free, common=free.common + d / 1000.0, iters=1500)
        pts.append((f.common, f.loglik, f.kappa_bulk))
        if f.loglik > free.loglik + 0.05:          # the free fit had not found the best level: restart there
            starts = free.starts
            free = fit_speed(tm, n_pad, top, middle, start=f)
            free.starts = starts
    pts.sort()
    xs, ys = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
    free.profile = {"level_ns": xs.tolist(), "loglik": ys.tolist(), "kappa_bulk": [p[2] for p in pts]}
    free.common_err = profile_interval(xs, ys, free.common, free.loglik)
    return free


def profile_interval(xs, ys, x0, y0):
    """(low, high) of the delta loglik = 0.5 interval around the best point (linear interpolation; None if the
    scan does not reach it on that side)."""
    out = []
    for side in (-1, 1):
        sel = (xs - x0) * side > 1e-9
        xx, yy = xs[sel], ys[sel]
        order = np.argsort(np.abs(xx - x0))
        xx, yy = xx[order], yy[order]
        prev_x, prev_y = x0, y0
        found = None
        for x, y in zip(xx, yy):
            if y0 - y >= 0.5:
                t = (y0 - 0.5 - prev_y) / (y - prev_y) if y != prev_y else 1.0
                found = prev_x + t * (x - prev_x)
                break
            prev_x, prev_y = x, y
        out.append(found)
    return tuple(out)


# =====================================================================
# the final pass: each track's joint posterior over its point nodes and kappa
# =====================================================================

def track_estimates(tm, fit, g=None, grid=None, chunk=250):
    """Posterior means and spreads of each track's points, path, zenith, kappa and beta, and the posterior weights
    of the point nodes and of the kappa grid (for the map). g and grid override the fit's speed distribution (the
    flat prior: flat_speed() on KAPPA_GRID); the fit's cable constants and timing are used either way."""
    grid = fit.grid if grid is None else grid
    g = fit.g if g is None else g
    logg = np.log(np.maximum(g, 1e-300))
    n = len(tm.tof)
    out = {k: np.empty(n) for k in ("u_top", "u_top_sd", "u_middle", "u_middle_sd", "s", "s_sd", "theta",
                                    "theta_sd", "kappa", "kappa_sd", "beta", "beta_sd", "p_slow", "p_up")}
    w_top = np.empty((n, NODES))
    w_mid = np.empty((n, NODES))
    w_kap = np.empty((n, len(grid)))
    off = tm.pair_offset(fit.o)
    slow, up = grid > KAPPA_SLOW, grid < 0
    lce, lte = math.log(max(1 - fit.eps, 1e-300)), math.log(max(fit.eps, 1e-300))
    for lo in range(0, n, chunk):
        sl = slice(lo, min(n, lo + chunk))
        m, b, s, theta = tm.node_values(sl)
        vco = tm.hit_var(fit.lam)[sl][:, None, None, None]
        vtl = fit.w ** 2 * vco
        res = (tm.tof[sl] - off[sl])[:, None, None, None] - grid[None, None, None, :] * m[..., None] - b[..., None]
        r2 = res * res
        lc = lce - 0.5 * (np.log(vco) + r2 / vco)
        lt = lte - 0.5 * (np.log(vtl) + r2 / vtl)
        lw = np.logaddexp(lc, lt) + logg[None, None, None, :]
        lw -= lw.reshape(lw.shape[0], -1).max(axis=1)[:, None, None, None]
        w = np.exp(lw)
        w /= w.reshape(w.shape[0], -1).sum(axis=1)[:, None, None, None]
        wn = w.sum(axis=3)                                     # (c, i, j): the point nodes
        wk = w.sum(axis=(1, 2))                                # (c, k): kappa
        wt, wm = wn.sum(axis=2), wn.sum(axis=1)
        w_top[sl], w_mid[sl], w_kap[sl] = wt, wm, wk
        for name, vals, wts in (("u_top", tm.nodes_t[sl], wt), ("u_middle", tm.nodes_m[sl], wm)):
            mean = np.sum(wts * vals, axis=1)
            out[name][sl] = mean
            out[name + "_sd"][sl] = np.sqrt(np.maximum(np.sum(wts * vals * vals, axis=1) - mean * mean, 0.0))
        for name, vals in (("s", s), ("theta", theta)):
            mean = np.sum(wn * vals, axis=(1, 2))
            out[name][sl] = mean
            out[name + "_sd"][sl] = np.sqrt(np.maximum(np.sum(wn * vals * vals, axis=(1, 2)) - mean * mean, 0.0))
        # direction first (the likelier one), then the speed's mean and spread within it: a posterior shared between
        # "up at c" and "down at c" has its plain mean near 0, which no particle can have
        pu = wk[:, up].sum(axis=1)
        side = np.where((pu > 0.5)[:, None], up[None, :], ~up[None, :])
        wd = np.where(side, wk, 0.0)
        wd /= np.maximum(wd.sum(axis=1, keepdims=True), 1e-300)
        for name, vals in (("kappa", grid), ("beta", 1.0 / grid)):
            mean = wd @ vals
            out[name][sl] = mean
            out[name + "_sd"][sl] = np.sqrt(np.maximum(wd @ (vals * vals) - mean * mean, 0.0))
        out["p_slow"][sl] = wk[:, slow].sum(axis=1)
        out["p_up"][sl] = pu
    return out, w_top, w_mid, w_kap


def triple_goal(estimate, values, weights, groups, gap=None):
    """Map estimate (the ordering) onto the posterior-expected distribution of each group: values/weights are each
    track's posterior points and their weights (n, k); returns one value per track. gap = (lo, hi): an interval
    the distribution has no weight in (|1/beta| < 1): there the quantile jumps across instead of interpolating."""
    out = np.full(len(estimate), np.nan)
    values = np.broadcast_to(values, weights.shape)
    for gid in np.unique(groups):
        idx = np.where(groups == gid)[0]
        v = values[idx].ravel()
        w = weights[idx].ravel() / len(idx)
        order = np.argsort(v, kind="stable")
        v, w = v[order], w[order]
        cdf = np.cumsum(w)
        cdf_mid = cdf - 0.5 * w
        ranks = np.argsort(np.argsort(estimate[idx], kind="stable"), kind="stable")
        q = (ranks + 0.5) / len(idx)
        x = np.interp(q, cdf_mid, v)
        if gap is not None:
            inside = (x > gap[0]) & (x < gap[1])
            step = v[np.minimum(np.searchsorted(cdf, q[inside]), len(v) - 1)]
            x[inside] = step
        out[idx] = x
    return out
