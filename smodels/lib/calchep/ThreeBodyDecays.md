# 1→3 decays in calchep2slha and comparison with MadGraph

This note records why `calchep2slha` has a `--3body` option, the fix that `installer.py`
applies to CalcHEP 3.9.2 for it, and a comparison of `calchep2slha` with MadGraph5_aMC@NLO.
The comparison covers cross sections and decay widths for one point of the MCHM5
composite-Higgs model (top and bottom partners).

## 1. Setup

| | MadGraph | CalcHEP / calchep2slha |
|---|---|---|
| model | `MCHM5_UFO` | `unittests/testFiles/MCHM5-CH` (same Lagrangian) |
| version | MG5_aMC 3.8.1 | CalcHEP 3.9.2 |
| parameters | `param_card.dat` | same card, read through the `-f` option (`unittests/testFiles/slha/mchm5.slha` has identical values) |
| widths | `Auto` in the param_card (MadWidth, default options) | `pWidth` (2-body), plus `pWidthPref(name,1)` with `--3body` |

Spectrum (GeV): $m_{t_2}=1085.2$, $m_{t_3}=1482.4$, $m_{t_4}=4605.2$, $m_{b_2}=1414.2$,
$m_{X_{5/3}}=1000$. The composite Yukawa is large ($y_{PC}=2$), so 1→3 decays with
Higgs, $Z$ or $W$ radiation are not negligible.

## 2. Cross section $\sigma(pp\to t_3\bar t_3)$, 13 TeV

| run | PDF | scale | diagrams | $\sigma$ [$10^{-3}$ pb] |
|---|---|---|---|---|
| MG, user run | NNPDF2.3 LO (`nn23lo1`) | dynamical (`dynamical_scale_choice = -1`) | QCD only (default `WEIGHTED<=2`) | $1.7119\pm0.0027$ |
| MG | cteq6l1 | fixed $\mu_R=\mu_F=m_{t_3}$ | QCD only | $1.643\pm0.005$ |
| MG | cteq6l1 | fixed $\mu_R=\mu_F=m_{t_3}$ | QCD + EW (`QED<=2`) | $1.674\pm0.005$ |
| calchep2slha, `nf=5` | cteq6l1 | $(m_1+m_2)/2=m_{t_3}$ | all tree-level | $1.6687$ |
| calchep2slha, `nf=4` | cteq6l1 | $m_{t_3}$ | all tree-level | $1.6683$ |

The 2.6% difference between the user run and calchep2slha comes from different settings,
not from a bug:

1. **PDF and scale (−4.0% on MG).** This is a choice of setup. At LO the scale
   uncertainty alone is $\mathcal O(30\%)$.
2. **Electroweak diagrams (+1.9%).** By default MG keeps only the lowest QED order. CalcHEP
   includes all tree-level diagrams, in particular $q\bar q\to\gamma^*/Z^*\to t_3\bar t_3$.
   These do not interfere with $q\bar q\to g^*\to t_3\bar t_3$, because the colour
   structures differ (singlet vs octet), so they only add to $\sigma$.
3. **What remains:** with matched settings, the two codes differ by 0.3% (≈1.2σ of the MG
   statistical error). The following effects are negligible:
   * $b\bar b$ initial states: 0.02% (`nf=5` vs `nf=4`).
   * $\alpha_s$: CalcHEP reads $\alpha_s(\mu)$ from the PDF table,
     $\alpha_s(m_{t_3})=0.09004$. 1-loop running from $\alpha_s(M_Z)=0.130$ gives 0.09013.
     The difference is 0.1%, i.e. 0.2% in $\sigma\propto\alpha_s^2$.

To compare the two codes directly, run MG with `generate p p > t3 t3~ QED<=2`, `pdlabel =
cteq6l1` and `fixed_ren_scale = fixed_fac_scale = True` at $\mu=(m_1+m_2)/2$.

## 3. Decays without `--3body` (2-body only)

The 2-body partial widths of the two codes agree to about $10^{-4}$ for all five states. For
example, $\Gamma(t_2)=29.658$ GeV in both, and $\Gamma(X_{5/3}\to tW^+)=21.928$ GeV in both.
The total widths differ only because of the channels each code adds beyond 2-body:

| state | $\Gamma$ MG | $\Gamma$ CalcHEP 2-body | MG − CalcHEP | source |
|---|---|---|---|---|
| $t_2$ | 29.658 | 29.658 | 0 | — |
| $t_4$ | 1191.693 | 1191.693 | 0 | — |
| $t_3$ | 57.220 | 56.555 | +0.664 | MG 1→3 (0.671) minus CalcHEP's $b_2f\bar f'$ (0.007) |
| $X_{5/3}$ | 22.502 | 21.928 | +0.574 | MG 1→3 |
| $b_2$ | 22.769 | 20.661 | +2.108 | MG 1→3 (1.464) + 1→4 (0.655) − CalcHEP's $Zb$, $bh$ (0.010) |

Widths are in GeV. For $b_2$: the MG 2-body sum is $15.930+4.720=20.650$; adding the MG
multi-body channels, $1.026+0.438+0.329+0.325=2.119$, gives the MG total of $22.769$.

### How MadWidth handles this

* The MG widths came from `Auto` widths, i.e. MadWidth with the default
  `--body_decay=4.0025`. It adds the next multiplicity (up to 4-body) as long as its
  estimated error is above 0.25%.
* Channels with estimated $\mathrm{BR}<\texttt{min\_br}=0.0025/5=5\times10^{-4}$ are not
  computed. This removes, for example, $b_2\to Zb$ and $b_2\to bh$
  ($\mathrm{BR}\approx2.5\times10^{-4}$). calchep2slha writes channels down to `minBr = 1e-6`.
* N-body channels are built only from off-shell sub-channels (`mg5decay/decay_objects.py`),
  and **diagrams** with a propagator that can go on-shell are removed (arXiv:1402.1178).
  The 3-body channels therefore do not double count the 2-body ones.
* **Suspected double counting in the MG 4-body channels.**
  $\Gamma(b_2\to\bar c s\,th)/\Gamma(b_2\to W^-th)=0.329/1.026=0.32$ and
  $\Gamma(b_2\to\bar u d\,th)/\Gamma(b_2\to W^-th)=0.32$. Both are close to
  $\mathrm{BR}(W\to q\bar q')\approx1/3$. A genuinely off-shell $W^*$ would be suppressed by
  about $\Gamma_W/M_W\sim3\%$. If this is double counting, MG's $\Gamma_{b_2}$ is about
  0.65 GeV (3%) too large. This has not been traced through the MadWidth code.

## 4. 1→3 decays in CalcHEP

### What CalcHEP provides

* `pWidth(name)` with the default preference uses `pWidthSTD`. It goes to 3-body (and
  then 4-body) decays **only if no 2-body decay is open**.
* `pWidthPref(name, 1)` selects `pWidthPlus`. It computes the 2-body decays, then adds all
  processes of the next multiplicity, integrated numerically (`width13` for 1→3). Before
  integrating a process, it skips it if:
  1. any propagator can be on-shell, i.e. $m_0>\mu+m_{\rm rest}$ and $\mu>m_{\rm decay\
     products}$. These contributions are already in the 2-body decays, in the narrow-width
     approximation;
  2. for 1→3 with `VWdecay`/`VZdecay` on: any propagator is a $W$ or $Z$.
* `pWidthPref` is in `lib/dynamic_me.a` but not declared in the CalcHEP headers.

### Bug in CalcHEP 3.9.2 (`c_source/dynamicME/kin4.c`, `pWidthPlus`)

The masses `REAL pmass[6]` used by the on-shell filter (1) are never set. The only call
that would fill them is commented out together with a debug printout:

```c
//           for(int i=0;i<nout+1;i++) printf("%s ",  cc->interface->pinf(1,i+1,pmass+i,pdg+i)); printf("\n");
```

The filter therefore compares uninitialised values, and resonant 1→3 processes are
integrated. On the MCHM5 point this gives:

| state | 2-body | `pref=1`, `VWdecay=1` | `pref=1`, `VWdecay=0` |
|---|---|---|---|
| $t_2$ | 29.658 | 29.934 | 80.626 (e.g. $t_2\to bZW^+$ = 19.69, i.e. $t_2\to tZ$ with $t\to bW$) |
| $t_3$ | 56.555 | $1.1\times10^{17}$ | $6.6\times10^{20}$ |
| $t_4$ | 1191.69 | $2.0\times10^{18}$ | $6.5\times10^{20}$ |
| $b_2$ | 20.661 | $7.6\times10^{13}$ | $7.9\times10^{16}$ |
| $X_{5/3}$ | 21.928 | 44.160 ($X_{5/3}\to bW^+W^+$ = 22.23, i.e. $X_{5/3}\to tW^+$ with $t\to bW^+$) | 66.734 |

Widths are in GeV. The resonant channels either double count the 2-body decays (finite but
wrong widths) or nearly diverge through narrow on-shell BSM propagators (the $10^{13}$–
$10^{20}$ GeV widths).

**Fix:** set the masses before the filter:

```c
           for(int i=0;i<nout+1;i++) cc->interface->pinf(1,i+1,pmass+i,pdg+i);  /* SModelS fix: set the masses used by the on-shell filter */
```

`smodels/lib/calchep/installer.py` applies this to the sources before compiling CalcHEP.
An existing build is patched and recompiled by the next `make`; CalcHEP's archive rules
then rebuild only `kin4.o` in `dynamic_me.a`. If the buggy line is not found, as in a fixed
release, the file is left alone. `./installer.py -c` reports `kin4.c: patched`,
`unpatched` or `unknown`. An external CalcHEP (`make CALCHEP=...` or `$CALCHEP`) is not
patched. For such an installation, `CalcHEPWrapper.run(..., decays3body=True)` raises an
error if it still has the bug (`CalcHEPWrapper.kin4Status()`).

This bug is to be reported to the CalcHEP authors.

### The $W/Z$ filter

With `VWdecay`/`VZdecay` on, which calchep2slha uses for its 2-body decays, filter (2)
drops every 1→3 process with any $W$ or $Z$ propagator. That removes genuine
non-resonant channels such as $b_2\to t\bar t b$ and $X_{5/3}\to tt\bar b$ (via
$W^*\to t\bar b$), $X_{5/3}\to tZW^+$ and $X_{5/3}\to tW^+h$. With the patch,
`VWdecay=1` gives $\Gamma_{X_{5/3}}=21.928$ GeV (no 1→3 channel at all) and
$\Gamma_{b_2}=20.661$ GeV. `--3body` therefore switches `VWdecay`/`VZdecay` off while the
decays are computed. A below-threshold $X\to YV^*$ (here $t_3\to b_2W^{-*}$) then comes out
directly as explicit $X\to Yf\bar f'$ channels. The values are identical to those obtained
with `VWdecay=1` (e.g. $t_3\to b_2u\bar d$ = 0.0021 GeV in both).

## 5. Implementation in calchep2slha

| where | what |
|---|---|
| `calchep2slha.c` | `--3body` / `decays3body = on`: `VWdecay = VZdecay = 0`, `cleanDecayTable()`, then `pWidthPref(name, 1)` for every BSM state before the DECAY blocks are written |
| `installer.py` | `kin4Status()`, `patchCalcHEP()`: patch before the first compilation, or patch and re-run `make` for an existing build |
| `calchepWrapper.py` | `decays3body` option, `--3body` flag in `smodelsTools.py calchep2slha`, `kin4Status()` check before running |
| `smodels/etc/calchep2slha.cfg` | `decays3body = off` |
| `unittests/testCalchep2Slha.py` | `testDecays3Body`: total widths, unchanged 2-body partial widths, $b_2\to t\bar tb$ and $X_{5/3}\to tt\bar b$, absence of resonant channels; skipped for an unpatched CalcHEP |

Without `--3body` the output is unchanged: it is identical to the earlier 2-body
results (`test.slha`).

**Cost:** CalcHEP generates and compiles a matrix element for every 1→3 channel, including
those then rejected by the filter. The first `--3body` run for MCHM5 took about 290 s
(5 BSM states). The libraries are cached in the work directory, so a later run took
about 2 s. In a scan, the cost is paid once per model.

**Caveat:** for a state with no open 2-body decay, `pWidthPlus` adds the next multiplicity
after the lowest open one, so it computes 1→3 and 1→4 decays, which can be slow.

## 6. Results with `--3body` (patched CalcHEP) vs MadGraph

### Total widths (GeV)

| state | MG (MadWidth) | CalcHEP 2-body | CalcHEP 2+3-body | 1→3 fraction (CalcHEP) |
|---|---|---|---|---|
| $t_2$ | 29.658 | 29.658 | 30.340 | 2.2% |
| $t_3$ | 57.220 | 56.555 | 57.068 | 0.9% |
| $t_4$ | 1191.693 | 1191.693 | 1326.344 | 10.2% |
| $b_2$ | 22.769 | 20.661 | 21.128 | 2.2% |
| $X_{5/3}$ | 22.502 | 21.928 | 22.542 | 2.7% |

### Multi-body partial widths (GeV)

| decay | MG | CalcHEP |
|---|---|---|
| $t_2\to t\bar t t$ | – | 0.2409 |
| $t_2\to tZZ$ | – | 0.2270 |
| $t_2\to tZh$ | – | 0.1291 |
| $t_2\to thh$ | – | 0.0853 |
| $t_3\to W^-tW^+$ | 0.5491 | – (process dropped, see below) |
| $t_3\to W^-W^+t_2$ | 0.1218 | 0.1224 |
| $t_3\to t\bar t t$ | – | 0.1620 |
| $t_3\to \bar t b X_{5/3}$ | – | 0.0938 |
| $t_3\to ZZt_2,\ Zht_2,\ hht_2$ | – | 0.0545, 0.0538, 0.0180 |
| $t_3\to t\bar t t_2$ | – | 0.0080 |
| $t_3\to b_2 f\bar f'$ (5 channels) | – | 0.0021 ($u\bar d$), 0.0021 ($c\bar s$), 3 × 0.0007 ($\ell\nu$) |
| $b_2\to t\bar t b$ | 0.4383 | 0.4367 |
| $b_2\to W^-th$ | 1.0256 | – (process dropped, see below) |
| $b_2\to \bar c s\,th$, $\bar u d\,th$ (1→4) | 0.3294, 0.3253 | – (not computed) |
| $b_2\to \bar t b t_2$ | – | 0.0145 |
| $b_2\to W^-ht_2,\ W^-Zt_2$ | – | 0.0113, 0.0046 |
| $X_{5/3}\to tt\bar b$ | 0.1876 | 0.3403 |
| $X_{5/3}\to tZW^+$ | 0.1252 | 0.1914 |
| $X_{5/3}\to tW^+h$ | 0.2611 | 0.0822 |
| $t_4$, all 1→3 (40 channels) | – | 134.65 (largest: $\bar t bX_{5/3}$ 20.55, $\bar b tb_2$ 17.64, $\bar t tt_2$ 13.84, $W^-W^+t_3$ 13.49, $ZW^+b_2$ 11.95, $W^+hb_2$ 10.11) |

### Interpretation

* **Agreement** where both codes compute the same set of diagrams: $b_2\to t\bar tb$
  (0.4%), $t_3\to W^-W^+t_2$ (0.5%), and the $X_{5/3}$ total width (0.2%).
* **Resonance removal per process (CalcHEP) vs per diagram (MadWidth).** CalcHEP drops a
  whole process if any of its diagrams has a possibly on-shell propagator. MadWidth drops
  only those diagrams and keeps the non-resonant ones. So MG has $t_3\to W^-tW^+$
  (which can also proceed via an on-shell $X_{5/3}$) and $b_2\to W^-th$ (via an on-shell
  $t_2$), while CalcHEP has neither. Neither prescription is gauge invariant. In the
  narrow-width approximation, this part of the 1→3 width is ambiguous at the level of
  these differences.
* **Truncation.** MadWidth computed no 1→3 decays for $t_2$ and $t_4$: its error estimate
  stayed below 0.25%. CalcHEP finds +2.2% and +10.2% for them. For $t_4$ at 4.6 TeV with
  large composite couplings, MadWidth's estimate looks too optimistic.
* **Open issue.** The individual $X_{5/3}$ 1→3 channels differ by factors up to 3
  ($tW^+h$: 0.08 vs 0.26 GeV; $tt\bar b$: 0.34 vs 0.19 GeV), although their sums agree
  (0.614 vs 0.574 GeV). None of these final states has an on-shell intermediate state, so
  both codes should keep all diagrams. The cause has not been identified; it needs a
  diagram-by-diagram comparison.
* **1→4.** calchep2slha stops at 1→3 when a 2-body decay is open. The MG 1→4 channels of
  $b_2$ are the suspected double counting of section 3.

## 7. Reproducing

```bash
# calchep2slha (from smodels/, CalcHEP built and patched by 'make' in smodels/lib/calchep)
./smodelsTools.py calchep2slha -m unittests/testFiles/MCHM5-CH -f param_card.dat \
    -o test3body.slha -s 13 --3body

# MadGraph, cross section with CalcHEP-like settings
import model MCHM5_UFO
define p = g u c d s u~ c~ d~ s~
generate p p > t3 t3~ QED<=2
output pp2t3t3_ew
# run_card: pdlabel = cteq6l1, fixed_ren_scale = fixed_fac_scale = True,
#           scale = dsqrt_q2fact1 = dsqrt_q2fact2 = 1482.414

# MadGraph, widths: DECAY ... Auto in the param_card (default --body_decay=4.0025), or
#   compute_widths t2 t3 t4 b2 x53 --body_decay=2   (2-body only, to compare with calchep2slha
#                                                    without --3body)
```
