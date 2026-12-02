#!/usr/bin/env python3
"""fast_cls: fast, robust asymptotic CLs upper limits on a pyhf (HistFactory JSON) workspace.

    from fast_cls import upper_limit
    obs, exp, calc = upper_limit(spec)   # spec: workspace dict, signal already inserted
    # obs = observed mu_up, exp = expected mu_up at [-2,-1,0,+1,+2] sigma, calc.stats = fit diagnostics

    python3 fast_cls.py workspace.json[.gz]            # print the limits
    python3 fast_cls.py workspace.json[.gz] --check    # check the sparse model == pyhf on this workspace

Two parts, both stock pyhf 0.7.6 underneath (pyhf itself is not modified):

1. SparseHistFactory: the workspace's likelihood re-implemented in sparse jax, equal to pyhf 0.7.6's
   Model.logpdf to ~1e-13 and ~20-100x cheaper per evaluation on wide workspaces of single-bin
   channels. Only single-bin channels and the modifiers normsys / staterror / lumi / normfactor are
   supported; anything else raises (use backend="pyhf": pyhf's own model, same fitter, slower).

2. AsymptoticCLs: q~_mu asymptotic CLs (Cowan, Cranmer, Gross, Vitells 2011; the formulas of
   pyhf.infer.calculators.AsymptoticCalculator) with its own fitter, because pyhf's fits stall on a
   181-parameter workspace (ATLAS monojet) while reporting success. Every fit is checked by its
   Newton decrement and retried (L-BFGS-B, then damped Newton) if it stalled.
   This silent stall is probably at least part of why plain pyhf fails on the monojet workspace:
   a "successful" fit that stopped far from the minimum gives wrong test statistics, and so wrong
   limits, with no error or warning.

Needs: pip install "pyhf[jax]==0.7.6" "numpy<2.3" scipy
"""
import argparse, gzip, json, math, sys, time
import numpy as np
import pyhf


# =============================================================================================
# 1. Sparse HistFactory model
# =============================================================================================
# A sparse jax evaluation of a HistFactory JSON likelihood, numerically identical to pyhf 0.7.6's
# Model.logpdf but ~100-1000x cheaper on wide workspaces of single-bin channels.
#
# pyhf's jax backend pads every modifier into dense [modifier, sample, alpha, bin] tensors. On the
# monojet workspace (78 single-bin channels, 578 samples, 21301 normsys, 181 parameters) that makes one
# NLL+gradient cost ~78 ms, a limit ~25 min, and jax.hessian of it ~8 GB. Here
# each sample is one row: its nominal times a product of gathered factors.
#
# Semantics copied from pyhf 0.7.6 (checked against its source, and numerically by check_against_pyhf() below):
#   - normsys: interpcode code4 (pyhf's default), alpha0 = 1. hi/lo are the factors themselves:
#     alpha >= 1 -> hi^alpha, alpha <= -1 -> lo^-alpha, else 1 + sum_{i=1..6} a_i alpha^i, with a_i
#     from pyhf's A_inverse (code4.py). Constraint Normal(aux 0 | alpha, 1). Default init 0, bounds +-5.
#   - staterror: one gamma per (modifier name, bin), multiplying every sample that carries it.
#     Constraint Normal(aux 1 | gamma, sigma), sigma = sqrt(sum uncrt^2) / sum nominal over the
#     samples carrying it (0 if that sum is 0); sigma == 0 -> fixed, sigma set to 1. Init 1, bounds
#     (1e-10, 10).
#   - lumi: multiplies the sample; Normal(aux | lumi, sigma) with auxdata/sigmas from the measurement.
#   - normfactor: multiplies the sample; unconstrained; init 1, bounds (0, 10).
#   - Main term: sum over bins of xlogy(n, lam) - lam - gammaln(n + 1).
#   - The measurement config overrides inits/bounds/fixed/auxdata/sigmas per parameter.
# Only these four modifier types and single-bin channels are supported (anything else raises).
#
# Data layout: [main counts in spec channel order] + [auxdata of the constrained parameters, in this
# model's parameter order]. This is NOT pyhf's layout (pyhf sorts channels and orders aux by its own
# auxdata_order); check_against_pyhf() maps between the two by name.
# 

def _code4_coefficients(hi, lo):
    """pyhf code4 polynomial coefficients a_1..a_6 for alpha0 = 1, one row per (hi, lo)."""
    A_inv = np.array([
        [15 / 16, -15 / 16, -7 / 16, -7 / 16, 1 / 16, -1 / 16],
        [3 / 2, 3 / 2, -9 / 16, 9 / 16, 1 / 16, 1 / 16],
        [-5 / 8, 5 / 8, 5 / 8, 5 / 8, -1 / 8, 1 / 8],
        [-3 / 2, -3 / 2, 7 / 8, -7 / 8, -1 / 8, -1 / 8],
        [3 / 16, -3 / 16, -3 / 16, -3 / 16, 1 / 16, -1 / 16],
        [1 / 2, 1 / 2, -5 / 16, 5 / 16, 1 / 16, 1 / 16],
    ])
    lh, ll = np.log(hi), np.log(lo)
    b = np.stack([hi - 1, lo - 1, lh * hi, -ll * lo, lh ** 2 * hi, ll ** 2 * lo])
    return (A_inv @ b).T


class SparseHistFactory:
    def __init__(self, spec, measurement=0):
        import jax.numpy as jnp
        meas = spec["measurements"][measurement]["config"]
        names, kind = [], {}

        def par(name, k):
            if name not in kind:
                kind[name] = k
                names.append(name)
            elif kind[name] != k:
                raise ValueError(f"parameter {name} used as both {kind[name]} and {k}")
            return names.index(name)

        chans = spec["channels"]
        obs = {o["name"]: o["data"] for o in spec["observations"]}
        samp_chan, samp_nom, samp_mult, samp_ns = [], [], [], []
        st_num, st_den = {}, {}   # staterror name -> sum uncrt^2, sum nominal
        for ic, ch in enumerate(chans):
            for s in ch["samples"]:
                if len(s["data"]) != 1:
                    raise ValueError("only single-bin channels are supported")
                nom = float(s["data"][0])
                mult, ns = [], []
                for m in s["modifiers"]:
                    t = m["type"]
                    if t == "normsys":
                        ns.append((par(m["name"], t), float(m["data"]["hi"]), float(m["data"]["lo"])))
                    elif t in ("normfactor", "lumi"):
                        mult.append(par(m["name"], t))
                    elif t == "staterror":
                        mult.append(par(m["name"], t))
                        st_num[m["name"]] = st_num.get(m["name"], 0.0) + float(m["data"][0]) ** 2
                        st_den[m["name"]] = st_den.get(m["name"], 0.0) + nom
                    else:
                        raise ValueError(f"modifier type {t} not supported")
                samp_chan.append(ic); samp_nom.append(nom); samp_mult.append(mult); samp_ns.append(ns)

        n = len(names)
        init = np.zeros(n); bounds = [None] * n; fixed = [False] * n
        aux = [None] * n; sigma = [None] * n   # aux is None -> unconstrained
        for i, nm in enumerate(names):
            k = kind[nm]
            if k == "normsys":
                init[i], bounds[i], aux[i], sigma[i] = 0.0, (-5.0, 5.0), 0.0, 1.0
            elif k == "normfactor":
                init[i], bounds[i] = 1.0, (0.0, 10.0)
            elif k == "staterror":
                sg = math.sqrt(st_num[nm]) / st_den[nm] if st_den[nm] > 0 else 0.0
                init[i], bounds[i], aux[i], sigma[i] = 1.0, (1e-10, 10.0), 1.0, sg
                if sg == 0.0:
                    fixed[i], sigma[i] = True, 1.0
            elif k == "lumi":
                init[i], bounds[i] = 1.0, None   # must come from the measurement config
        for p in meas.get("parameters", []):
            if p["name"] not in kind:
                continue
            i = names.index(p["name"])
            if "inits" in p: init[i] = p["inits"][0]
            if "bounds" in p: bounds[i] = tuple(p["bounds"][0])
            if "fixed" in p: fixed[i] = bool(p["fixed"])
            if "auxdata" in p: aux[i] = float(p["auxdata"][0])
            if "sigmas" in p: sigma[i] = float(p["sigmas"][0])
        for i, nm in enumerate(names):
            if bounds[i] is None or (kind[nm] == "lumi" and (aux[i] is None or sigma[i] is None)):
                raise ValueError(f"{nm}: lumi needs bounds/auxdata/sigmas in the measurement config")

        self.par_names, self.kind = names, kind
        self.npars = n
        self.poi_index = names.index(meas["poi"])
        self.init, self.bounds, self.fixed = init, bounds, fixed
        self.channels = [c["name"] for c in chans]
        self.n_main = len(chans)
        con = [i for i in range(n) if aux[i] is not None]
        self.con_idx = np.array(con, dtype=int)
        self.aux_default = np.array([aux[i] for i in con])
        self.data_obs = np.concatenate([[obs[c][0] for c in self.channels], self.aux_default])

        ONE = n   # index of a constant 1.0 appended to the parameter vector
        km = max(len(x) for x in samp_mult)
        kn = max(len(x) for x in samp_ns)
        mult_idx = np.full((len(samp_nom), km), ONE, dtype=int)
        ns_idx = np.full((len(samp_nom), kn), ONE, dtype=int)
        ns_hi = np.ones((len(samp_nom), kn)); ns_lo = np.ones((len(samp_nom), kn))
        for r, (mu, ns) in enumerate(zip(samp_mult, samp_ns)):
            mult_idx[r, :len(mu)] = mu
            for c, (i, h, l) in enumerate(ns):
                ns_idx[r, c], ns_hi[r, c], ns_lo[r, c] = i, h, l
        coef = _code4_coefficients(ns_hi.ravel(), ns_lo.ravel()).reshape(ns_hi.shape + (6,))
        # padding: hi = lo = 1 -> coefficients 0, hi^a = 1: a factor of exactly 1
        self._j = dict(
            nom=jnp.asarray(samp_nom), chan=jnp.asarray(samp_chan), mult_idx=jnp.asarray(mult_idx),
            ns_idx=jnp.asarray(ns_idx), ln_hi=jnp.asarray(np.log(ns_hi)), ln_lo=jnp.asarray(np.log(ns_lo)),
            coef=jnp.asarray(coef), con_idx=jnp.asarray(self.con_idx),
            con_sigma=jnp.asarray([sigma[i] for i in con]))

    def expected_actualdata(self, pars):
        import jax
        import jax.numpy as jnp
        j = self._j
        p = jnp.concatenate([pars, jnp.ones(1, dtype=pars.dtype)])
        a = p[j["ns_idx"]]
        # pyhf's code4 masks: alpha >= 1 -> up branch; alpha <= -1 -> down branch; else polynomial
        poly = 1.0 + jnp.einsum("skr,rsk->sk", j["coef"], jnp.stack([a ** k for k in range(1, 7)]))
        f = jnp.where(a >= 1.0, jnp.exp(a * j["ln_hi"]), jnp.where(a > -1.0, poly, jnp.exp(-a * j["ln_lo"])))
        rate = j["nom"] * jnp.prod(f, axis=1) * jnp.prod(p[j["mult_idx"]], axis=1)
        return jax.ops.segment_sum(rate, j["chan"], num_segments=self.n_main)

    def expected_data(self, pars):
        import jax.numpy as jnp
        return jnp.concatenate([self.expected_actualdata(pars), pars[self._j["con_idx"]]])

    def logpdf(self, pars, data):
        """Scalar log-likelihood (pyhf's Model.logpdf(...)[0]); jax-traceable in pars and data."""
        import jax.numpy as jnp
        from jax.scipy.special import gammaln, xlogy
        j = self._j
        lam = self.expected_actualdata(pars)
        n, x = data[:self.n_main], data[self.n_main:]
        main = jnp.sum(xlogy(n, lam) - lam - gammaln(n + 1.0))
        mu, sg = pars[j["con_idx"]], j["con_sigma"]
        cons = jnp.sum(-jnp.log(sg * jnp.sqrt(2 * jnp.pi)) - jnp.square((x - mu) / (jnp.sqrt(2.0) * sg)))
        return main + cons


class PyhfModel:
    """pyhf's own model behind the same interface (backend="pyhf")."""

    def __init__(self, spec):
        import pyhf
        ws = pyhf.Workspace(spec)
        m = ws.model()
        self.m = m
        self.npars = m.config.npars
        self.poi_index = m.config.poi_index
        self.init = np.asarray(m.config.suggested_init(), dtype=float)
        self.bounds = [tuple(b) for b in m.config.suggested_bounds()]
        self.fixed = list(m.config.suggested_fixed())
        self.data_obs = np.asarray(ws.data(m), dtype=float)

    def expected_data(self, pars):
        return self.m.expected_data(pars)

    def logpdf(self, pars, data):
        return self.m.logpdf(pars, data)[0]


# =============================================================================================
# 2. Asymptotic CLs with a checked fitter
# =============================================================================================
class AsymptoticCLs:
    """Asymptotic CLs with the q~_mu test statistic (Cowan, Cranmer, Gross, Vitells 2011; the
    formulas of pyhf.infer.calculators.AsymptoticCalculator), with its own fitter, because pyhf's
    fits fail on this 181-parameter workspace. SLSQP started far from the minimum (2NLL 81164 at
    init vs 406, gradient norm ~1.8e6) can stop after one step and still report success. pyhf's
    default holds fixed parameters (lumi) with an SLSQP equality constraint, which makes that happen
    on every fit; with do_stitch=True most fits work but some fixed-mu fits still stall
    . Here the NLL is jitted once, with mu and the dataset as traced arguments;
    fixed parameters are removed from the vector; every fit is warm-started from the closest previous
    solution; and every result is checked by its Newton decrement (see _decrement), since a stall reports
    success. The background-only Asimov dataset is built, as in pyhf, from the conditional mu=0 fit
    to the observed data. Expected limits use the Asimov sigma, mu_up(n) =
    sigma * (n + Phi^-1(1 - alpha Phi(n))), which is the pyhf expected-CLs formula solved for mu."""

    def __init__(self, spec, backend="sparse"):
        import jax, jax.numpy as jnp
        from scipy.optimize import minimize
        jax.config.update("jax_enable_x64", True)
        pyhf.set_backend("jax")
        self.minimize = minimize
        # sparse: same likelihood as pyhf to ~1e-13 (check_against_pyhf), ~20x faster per evaluation
        m = SparseHistFactory(spec) if backend == "sparse" else PyhfModel(spec)
        self.model = m
        self.data_obs = jnp.asarray(m.data_obs)
        poi = m.poi_index
        fixed = list(m.fixed)
        fixed[poi] = True
        self.free = [i for i, f in enumerate(fixed) if not f]
        init = np.asarray(m.init, dtype=float)
        bnds = m.bounds
        self.bounds = [tuple(bnds[i]) for i in self.free]
        self.mu_bounds = tuple(bnds[poi])
        free_idx = jnp.asarray(self.free)
        base = jnp.asarray(init)

        def nll(x, mu, data):
            return -m.logpdf(base.at[free_idx].set(x).at[poi].set(mu), data)
        nll_free = lambda xm, data: nll(xm[:-1], xm[-1], data)
        self._f = jax.jit(jax.value_and_grad(nll))
        self._f_free = jax.jit(jax.value_and_grad(nll_free))
        # Hessian as lax.map over Hessian-vector products: one column at a time. jax.hessian
        # (jacfwd over jacrev) vmaps all ~181 tangents at once, and XLA constant-folds the model
        # tensors 181-wide: 8 GB RSS per process, OOM with a few in parallel .
        def hess_seq(f):
            def h(x, *args):
                grad = jax.grad(lambda y: f(y, *args))
                return jax.lax.map(lambda v: jax.jvp(grad, (x,), (v,))[1], jnp.eye(x.shape[0], dtype=x.dtype))
            return jax.jit(h)
        self._h = hess_seq(nll)
        self._h_free = hess_seq(nll_free)
        self._pars = jax.jit(lambda x, mu: base.at[free_idx].set(x).at[poi].set(mu))
        self.x_init = init[self.free]
        self.sols = {}   # dataset name -> {mu: (x, nll)}
        self.stats = dict(fits=0, retries=0, unconverged=0, max_decrement=0.0)
        self.datasets = {"obs": self.data_obs}
        x_b, _ = self.fit(0.0, "obs")
        self.datasets["asimov"] = jnp.asarray(m.expected_data(self._pars(x_b, 0.0)))
        self.fit(0.0, "asimov")
        self.muhat, self.nllhat = self.free_fit("obs")
        self.sigma = None

    DEC_TOL = 1e-3   # Newton decrement (NLL still to gain) above which a fit counts as stalled

    @staticmethod
    def _decrement(x, g, h, bounds):
        """1/2 g^T H^-1 g over the coordinates not held at an active bound: the NLL a Newton step
        would still gain. Parameter curvatures span ~1 (constrained NPs) to ~1e6 (normalisations on
        1e6-event bins), so a gradient norm says nothing; this does. ~0 at a true minimum."""
        lo = np.array([b[0] for b in bounds]); hi = np.array([b[1] for b in bounds])
        act = ((x <= lo + 1e-9) & (g > 0)) | ((x >= hi - 1e-9) & (g < 0))
        fr = ~act
        try:
            step = np.linalg.solve(h[np.ix_(fr, fr)], g[fr])
        except np.linalg.LinAlgError:
            return float("inf")
        return float(0.5 * g[fr] @ step)

    def _min(self, f, hess, x0, bounds):
        g = lambda x: tuple(np.asarray(v, dtype=float) for v in f(x))
        dec = lambda x: self._decrement(x, g(x)[1], np.asarray(hess(x), dtype=float), bounds)
        r = self.minimize(g, x0, jac=True, method="SLSQP", bounds=bounds, options=dict(maxiter=100000))
        d = dec(r.x)
        self.stats["fits"] += 1
        if not d <= self.DEC_TOL:
            # SLSQP stalled (it still says success): L-BFGS-B always moves downhill, then polish
            self.stats["retries"] += 1
            r = self.minimize(g, r.x, jac=True, method="L-BFGS-B", bounds=bounds, options=dict(maxiter=5000))
            r = self.minimize(g, r.x, jac=True, method="SLSQP", bounds=bounds, options=dict(maxiter=100000))
            d = dec(r.x)
            if not d <= self.DEC_TOL:
                # still stalled (seen in practice: a decrement ~6e4 left in one Asimov fit made the whole expected band
                # ~2.5x too strong):
                # damped Newton steps with the exact Hessian, the same one the decrement uses
                r.x, r.fun, d = self._newton(g, hess, r.x, float(r.fun), bounds)
                self.stats["newton"] = self.stats.get("newton", 0) + 1
            if not d <= self.DEC_TOL:
                self.stats["unconverged"] += 1
                print("warning: fit not converged after retry, Newton decrement %.3g" % d, file=sys.stderr)
        self.stats["max_decrement"] = max(self.stats["max_decrement"], d)
        self._last_dec = d
        return r.x, float(r.fun)

    def _newton(self, g, hess, x, fx, bounds, iters=50):
        """damped Newton on the coordinates not held at an active bound, clipped to the bounds, with a
        backtracking line search; stops at the decrement tolerance. Returns (x, f, decrement)."""
        lo = np.array([b[0] for b in bounds]); hi = np.array([b[1] for b in bounds])
        for _ in range(iters):
            f0, gr = g(x)
            h = np.asarray(hess(x), dtype=float)
            act = ((x <= lo + 1e-9) & (gr > 0)) | ((x >= hi - 1e-9) & (gr < 0))
            fr = ~act
            try:
                step = np.linalg.solve(h[np.ix_(fr, fr)], gr[fr])
            except np.linalg.LinAlgError:
                break
            d = float(0.5 * gr[fr] @ step)
            if d <= self.DEC_TOL:
                return x, float(f0), d
            t = 1.0
            while t > 1e-6:
                xn = x.copy(); xn[fr] = np.clip(x[fr] - t * step, lo[fr], hi[fr])
                fn = float(g(xn)[0])
                if fn < f0:
                    x, fx = xn, fn
                    break
                t *= 0.5
            else:
                break
        gr = g(x)[1]
        return x, float(g(x)[0]), self._decrement(x, gr, np.asarray(hess(x), dtype=float), bounds)

    def fit(self, mu, dname):
        sols = self.sols.setdefault(dname, {})
        if mu in sols:
            return sols[mu]
        x0 = sols[min(sols, key=lambda k: abs(k - mu))][0] if sols else self.x_init
        data = self.datasets[dname]
        sols[mu] = self._min(lambda x: self._f(x, mu, data), lambda x: self._h(x, mu, data), x0, self.bounds)
        return sols[mu]

    def free_fit(self, dname):
        x0 = np.append(self.fit(0.0, dname)[0], 0.1)
        data = self.datasets[dname]
        xm, v = self._min(lambda xm: self._f_free(xm, data), lambda xm: self._h_free(xm, data), x0,
                          self.bounds + [self.mu_bounds])
        if not self._last_dec <= self.DEC_TOL:
            # the joint fit can stall at its start value (seen in practice), while
            # fixed-mu fits converge: profile mu in 1D over fixed-mu fits instead. Only on failure,
            # so every run whose joint fit passed is unchanged.
            from scipy.optimize import minimize_scalar
            n_unc = self.stats["unconverged"]
            r = minimize_scalar(lambda mu: self.fit(float(mu), dname)[1], bounds=self.mu_bounds,
                                method="bounded", options=dict(xatol=1e-5))
            self.stats["unconverged"] = n_unc - 1 if n_unc > 0 else 0   # the stalled joint fit is replaced
            self.stats["profile_fallback"] = self.stats.get("profile_fallback", 0) + 1
            xm, v = np.append(self.fit(float(r.x), dname)[0], r.x), self.fit(float(r.x), dname)[1]
            print("free fit stalled: profiled mu instead, muhat %.5g" % r.x, file=sys.stderr)
        nll0 = self.fit(0.0, dname)[1]
        return (0.0, nll0) if nll0 <= v else (float(xm[-1]), v)

    def q_obs(self, mu):
        if self.muhat > mu:
            return 0.0
        return max(0.0, 2.0 * (self.fit(mu, "obs")[1] - self.nllhat))

    def q_asimov(self, mu):
        return max(1e-12, 2.0 * (self.fit(mu, "asimov")[1] - self.fit(0.0, "asimov")[1]))

    def cls_obs(self, mu):
        from scipy.stats import norm
        q, qa = self.q_obs(mu), self.q_asimov(mu)
        sq, sqa = np.sqrt(q), np.sqrt(qa)
        if sq <= sqa:
            psb, pb = norm.sf(sq), norm.cdf(sqa - sq)
        else:
            psb, pb = norm.sf((q + qa) / (2 * sqa)), norm.cdf((qa - q) / (2 * sqa))
        return psb / pb if pb > 0 else 0.0

    def expected(self, level=0.05, mu_guess=1.0):
        """[-2,-1,0,+1,+2 sigma] expected limits on mu, sigma iterated to the median limit."""
        from scipy.stats import norm
        mu = mu_guess
        for _ in range(3):
            self.sigma = mu / np.sqrt(self.q_asimov(mu))
            mu = self.sigma * norm.isf(level / 2)
        return [self.sigma * (n + norm.isf(level * norm.cdf(n))) for n in (-2, -1, 0, 1, 2)]

    def upper_limit(self, level=0.05):
        from scipy.optimize import brentq
        exp = self.expected(level)
        lo, hi = 0.5 * exp[0], 2.0 * exp[4]
        while self.cls_obs(lo) < level and lo > 1e-6:
            lo /= 4
        while self.cls_obs(hi) > level:
            hi *= 2
        obs = brentq(lambda mu: self.cls_obs(mu) - level, lo, hi, rtol=1e-3)
        return obs, exp


def rescale_sample(spec, sample, target=1000.0):
    """Copy of spec with `sample` (yields and staterror uncertainties) scaled so its total yield is
    `target`. Returns (new_spec, factor). A limit on mu for the new spec times `factor` is the limit
    for the original: fit tolerances and mu bounds behave best when mu_up is O(1)."""
    import copy
    spec = copy.deepcopy(spec)
    tot = sum(sum(s["data"]) for ch in spec["channels"] for s in ch["samples"] if s["name"] == sample)
    if tot <= 0:
        raise ValueError(f"sample {sample} has no positive yield")
    k = target / tot
    for ch in spec["channels"]:
        for s in ch["samples"]:
            if s["name"] != sample:
                continue
            s["data"] = [v * k for v in s["data"]]
            for m in s["modifiers"]:
                if m["type"] == "staterror":
                    m["data"] = [v * k for v in m["data"]]
    return spec, k


def upper_limit(spec, backend="sparse", signal_sample=None, target=1000.0, level=0.05):
    """CLs upper limits on the POI: (obs, [exp -2s, -1s, median, +1s, +2s], calculator).
    With signal_sample, that sample is first scaled to `target` events and the limits scaled back.
    ``level`` is alpha (= 1 - CL)."""
    k = 1.0
    if signal_sample:
        spec, k = rescale_sample(spec, signal_sample, target)
    c = AsymptoticCLs(spec, backend)
    obs, exp = c.upper_limit(level=level)
    return obs * k, [x * k for x in exp], c

# =============================================================================================
# Cross-check of the sparse model against pyhf on a given workspace
# =============================================================================================
def check_against_pyhf(spec, npoints=30, seed=7):
    """Compare SparseHistFactory with pyhf 0.7.6 on this workspace: init/bounds/fixed per parameter,
    and logpdf, its gradient and expected_data at random points (normsys alphas spanning all three
    code4 branches, incl. exactly +-1) on two datasets. Returns True if they agree."""
    import jax, jax.numpy as jnp
    jax.config.update("jax_enable_x64", True)
    pyhf.set_backend("jax")
    sp = SparseHistFactory(spec)
    ws = pyhf.Workspace(spec); m = ws.model(); cfg = m.config
    assert sorted(cfg.par_order) == sorted(sp.par_names) and cfg.npars == sp.npars
    P = np.empty(cfg.npars, dtype=int)   # P[i_pyhf] = index in sparse
    for nm in cfg.par_order:
        sl = cfg.par_slice(nm); assert sl.stop - sl.start == 1
        P[sl.start] = sp.par_names.index(nm)
    bad = [nm for nm in cfg.par_order for i in [cfg.par_slice(nm).start]
           if not (np.isclose(cfg.suggested_init()[i], sp.init[P[i]])
                   and np.allclose(cfg.suggested_bounds()[i], sp.bounds[P[i]])
                   and cfg.suggested_fixed()[i] == sp.fixed[P[i]])]
    print("init/bounds/fixed mismatches:", bad or "none")
    # data layouts differ: pyhf sorts channels and orders aux by auxdata_order
    D = [sp.channels.index(ch) for ch in cfg.channels]
    D += [sp.n_main + list(sp.con_idx).index(sp.par_names.index(nm)) for nm in cfg.auxdata_order]
    D = np.array(D)
    assert len(D) == len(sp.data_obs) and np.allclose(np.asarray(ws.data(m)), sp.data_obs[D]), "observed data differ"

    def to_sp_pars(pp): x = np.empty_like(pp); x[P] = pp; return x
    def to_sp_data(dp): x = np.empty_like(dp); x[D] = dp; return x
    f_py = jax.jit(jax.value_and_grad(lambda p, d: m.logpdf(p, d)[0]))
    f_sp = jax.jit(jax.value_and_grad(sp.logpdf))
    e_py = jax.jit(m.expected_data); e_sp = jax.jit(sp.expected_data)

    rng = np.random.default_rng(seed)
    init = np.asarray(cfg.suggested_init(), dtype=float)
    lo = np.array([b[0] for b in cfg.suggested_bounds()]); hi = np.array([b[1] for b in cfg.suggested_bounds()])
    kinds = [sp.kind[nm] for nm in cfg.par_order]
    points = [init]
    for _ in range(npoints):
        p = init.copy()
        for i, kd in enumerate(kinds):
            if cfg.suggested_fixed()[i]:
                continue
            if kd == "normsys":
                p[i] = rng.choice([rng.uniform(-3, 3), 1.0, -1.0, rng.uniform(-1, 1)])
            elif kd == "staterror":
                p[i] = np.clip(rng.normal(1, 0.05), lo[i], hi[i])
            elif kd == "normfactor":
                p[i] = rng.uniform(0.3, 3)
        points.append(p)
    worst = dict(val=0.0, grad=0.0, exp=0.0)
    for k, p in enumerate(points):
        for d in (np.asarray(ws.data(m), dtype=float), np.asarray(e_py(jnp.asarray(points[(k + 1) % len(points)])))):
            v1, g1 = f_py(jnp.asarray(p), jnp.asarray(d))
            v2, g2 = f_sp(jnp.asarray(to_sp_pars(p)), jnp.asarray(to_sp_data(d)))
            g1 = np.asarray(g1); g2 = np.asarray(g2)[P]
            worst["val"] = max(worst["val"], abs(float(v1) - float(v2)) / max(1.0, abs(float(v1))))
            worst["grad"] = max(worst["grad"], np.max(np.abs(g1 - g2) / np.maximum(1.0, np.abs(g1))))
        x1 = np.asarray(e_py(jnp.asarray(p))); x2 = np.asarray(e_sp(jnp.asarray(to_sp_pars(p))))[D]
        worst["exp"] = max(worst["exp"], np.max(np.abs(x1 - x2) / np.maximum(1.0, np.abs(x1))))
    print("%d points x 2 datasets; worst relative diffs: logpdf %.2e, gradient %.2e, expected_data %.2e"
          % (len(points), worst["val"], worst["grad"], worst["exp"]))
    ok = worst["val"] < 1e-10 and worst["grad"] < 1e-8 and worst["exp"] < 1e-10 and not bad
    print("PASS" if ok else "FAIL")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("workspace", help="pyhf workspace JSON (.json or .json.gz), signal already in it")
    ap.add_argument("--backend", choices=["sparse", "pyhf"], default="sparse")
    ap.add_argument("--signal-sample", help="scale this sample to --target events before fitting (limits scaled back)")
    ap.add_argument("--target", type=float, default=1000.0)
    ap.add_argument("--check", action="store_true", help="only compare the sparse model with pyhf")
    a = ap.parse_args()
    op = gzip.open if a.workspace.endswith(".gz") else open
    with op(a.workspace, "rt") as f:
        spec = json.load(f)
    if a.check:
        sys.exit(0 if check_against_pyhf(spec) else 1)
    t = time.time()
    obs, exp, c = upper_limit(spec, a.backend, a.signal_sample, a.target)
    print(json.dumps(dict(mu_up_obs=obs, mu_up_exp=exp, seconds=round(time.time() - t, 1), fit_stats=c.stats)))
    if c.stats["unconverged"]:
        print("WARNING: %d fit(s) did not converge" % c.stats["unconverged"], file=sys.stderr)


if __name__ == "__main__":
    main()
