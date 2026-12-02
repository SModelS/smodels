# calchep2slha: CalcHEP interface of SModelS

Standalone generator of SModelS-ready SLHA files from a CalcHEP model.
For a given model and parameter point it

1. computes total widths and branching ratios of all BSM states (`DECAY` blocks);
2. computes LO cross sections $pp\to X$ and $pp\to XY$ for all BSM states $X,Y$
   (`XSECTION` blocks);
3. writes the BSM particle content (`QNUMBERS` and `MASS` blocks), so the same file
   works as the SModelS input and as the SModelS model file.

It relies only on the CalcHEP libraries.

## Layout and installation

This folder is organised as:

| file | role |
|---|---|
| `calchepversion` | CalcHEP version to install |
| `installer.py` | fetches `calchep_<version>.tgz` (uses a local copy if present, otherwise downloads it from theory.sinp.msu.ru), extracts it and compiles CalcHEP |
| `calchep2slha.c`, `hadronXsec.c/.h` | the interface, compiled into the `calchep2slha` executable |
| `Makefile` | runs the installer, then builds `calchep2slha` |
| `calchep_<version>/` | the CalcHEP installation (created by the installert) |
| `examples/` | example parameter file |

The wrapper is `smodels/tools/calchepWrapper.py`, and the default configuration is
`smodels/etc/calchep2slha.cfg`.

From the SModelS top directory:

```bash
make smodels_externaltools    # all external tools, including calchep2slha
make calchep2slha             # only the CalcHEP interface
```

Other ways to build it:

```bash
smodelsTools.py toolbox -m                         # builds calchep2slha if it is missing
cd smodels/lib/calchep; make                       # directly in this folder
cd smodels/lib/calchep; make CALCHEP=/path/to/calchep   # use an existing, compiled CalcHEP
```

In `make smodels_externaltools` (and `make externaltools`), a failed CalcHEP build only
prints a warning, and the other tools are still installed. `make calchep2slha` stops with
an error instead.

CalcHEP needs a C compiler, `make` and the X11 development libraries (e.g. `libx11-dev`).
A CalcHEP build cannot be moved, because its absolute path is compiled into it. If the
folder is moved, `installer.py` detects this and rebuilds CalcHEP from the tarball.

`installer.py` also patches `c_source/dynamicME/kin4.c` of CalcHEP 3.9.2 before compiling
it (an existing build is patched and recompiled by the next `make`). In 3.9.2, the masses
used to exclude 1->3 decays with a propagator that can go on-shell are never set (the call
that sets them is commented out together with a debug printout). Resonant processes are
then integrated, which double counts the 2-body decays or diverges. This only matters for
`--3body`. `./installer.py -c` reports whether the fix is applied. An external CalcHEP
(`make CALCHEP=...`) is not patched, and `--3body` is refused by the Python wrapper if it
has the bug.
CalcHEP is optional, so it is **not** part of `make -C smodels/lib`, which is the default
target that `setup.py` runs during `pip install`.

## Usage

```bash
./calchep2slha -m MODEL_DIR [-n N] [-p params.dat] [-s NAME=VALUE ...] [-o out.slha] [options]
```

* `-m` points to the directory that holds `vars<N>.mdl`, `prtcls<N>.mdl`, etc. A
  CalcHEP/micrOMEGAs project directory that contains `work/models` also works.
* The parameter file has one `name value` pair per line, and `#` starts a comment.
  `-s NAME=VALUE` overrides a value. Only independent parameters (`vars*.mdl`) can be set.
  Dependent parameters are recomputed by CalcHEP.
* Generated matrix-element libraries are cached in the work directory (`-w`, default
  `./calchep2slha_work`). Reuse it in parameter scans: only the first point pays for code
  generation. If the model files change, the cache is invalidated automatically.

Example (inert doublet model built into CalcHEP as model 4):

```bash
cd smodels/lib/calchep
./calchep2slha -m calchep_3.9.2/models -n 4 -p examples/IDM_params.dat -o IDM.slha
runSModelS.py -f IDM.slha -p parameters.ini   # with [particles] model = IDM.slha
```

Main options (see `--help` for the full list):

| option | default | meaning |
|---|---|---|
| `--sqrts 8,13` | `8,13` | c.m. energies in TeV |
| `--pdf NAME` | `cteq6l1` | proton PDF from `calchep/pdTables` (`--list-pdf`) |
| `--nf N` | 5 | quark flavours in the proton |
| `--kappa K` | 1 | $\mu_R=\mu_F=K\,(m_X+m_Y)/2$ ($K\,m_X$ for $pp\to X$) |
| `--min-xsec X` | `1e-6` | cross sections below X pb are not written |
| `--bsm LIST` | auto | BSM states. By default, every particle with $\lvert\mathrm{PDG}\rvert\notin\{1\text{–}6,11\text{–}16,21\text{–}25\}$ |
| `--exclude LIST` | – | do not produce these states (their decays are still written) |
| `--all-pairs` | off | turn off the dark-sector filter |
| `--keep-offshell-v` | off | print $X\to Y V^{(*)}$ below threshold as a 2-body decay instead of expanding it |
| `--3body` | off | also compute non-resonant 1->3 decays of the BSM states (see below) |
| `--no-single/--no-pair/--no-xsec/--no-decays` | | skip parts of the calculation |
| `--process A,B` | | print $\sigma(pp\to AB)$ only (for checks) |

### Configuration file

All options can also be given in a configuration file, `calchep2slha -c run.cfg`. The
template, with every key and its default, is
[`smodels/etc/calchep2slha.cfg`](../../etc/calchep2slha.cfg). Each line holds one
`key = value`, and `#` or `!` start a comment. A key that appears more than once keeps its
last value. Model parameters are given as `param:NAME = VALUE`. Command-line options placed
after `-c` override the file.

### Python wrapper

[`smodels/tools/calchepWrapper.py`](../../tools/calchepWrapper.py) is modelled on
the Pythia wrapper used by `xsecComputer.py`. For each run it

1. copies the template config to a temporary directory and appends the requested options
   and parameters,
2. runs `calchep2slha -c <config>` (and compiles it with `make` first if needed),
3. returns the cross sections as an SModelS `XSectionList` and removes the temporary
   directory. A failed run keeps its directory, which holds the config and the log.

```python
from smodels.tools.calchepWrapper import CalcHEPWrapper
tool = CalcHEPWrapper()
xsecs = tool.run("smodels/lib/calchep/calchep_3.9.2/models", {"MHX": 80, "MH3": 150, "MHC": 200},
                 outputFile="IDM.slha", modelNumber=4, sqrts=[8, 13])
```

Keyword options have the same names as the config keys (`modelNumber`, `sqrts`, `pdf`,
`nf`, `kappa`, `minXsec`, `bsm`, `exclude`, `singleProduction`, `pairProduction`,
`darkSectorFilter`, `computeDecays`, `expandOffshellV`, `decays3body`, `workDir`, `verbose`). Lists and
booleans are converted automatically, and an unknown key raises an error. If no `workDir`
is given, each model gets its own cache directory under `~/.cache/smodels/calchep2slha/`,
so repeated runs in a scan reuse the generated matrix elements.

Command line, either through `smodelsTools.py` or by running the module directly:

```bash
smodelsTools.py calchep2slha -m smodels/lib/calchep/calchep_3.9.2/models -n 4 \
        -P smodels/lib/calchep/examples/IDM_params.dat -p MHC=250 -s 8 13 -o IDM.slha
python3 -m smodels.tools.calchepWrapper ...   # same arguments
```

### Model parameters from an SLHA file

The wrapper can read the model parameters from an SLHA file, such as a MadGraph
`param_card` or an earlier `calchep2slha` output. The output then contains the whole
input file together with the computed blocks:

```python
xsecs = tool.run("smodels/lib/calchep/calchep_3.9.2/models", modelNumber=4, slhaFile="param_card.dat",
                 outputFile="point.slha",
                 slhaMap={"MH0": "MHX", "MA0": "MH3", "MHch": "MHC", "lamL": "laL"})
```
```bash
smodelsTools.py calchep2slha -m smodels/lib/calchep/calchep_3.9.2/models -n 4 -f param_card.dat -o point.slha \
        --slhamap MH0=MHX --slhamap MA0=MH3 --slhamap MHch=MHC --slhamap lamL=laL
```

**Reading parameters.** The wrapper looks at every `BLOCK` entry and every `DECAY` width.
For each one it picks the CalcHEP independent parameter (from `vars<N>.mdl`) using the
first rule that applies:

1. an explicit map by position, `slhaMap["MASS:35"] = "MHX"` (or `("MASS", 35)`, `"DECAY:23"`);
2. an explicit map by the comment name, `slhaMap["MH0"] = "MHX"`;
3. the comment name of the entry, e.g. `35 9.28e+01 # MHX`, when it is a model parameter;
4. the same, ignoring case, when only one model parameter matches.

Entries that match no parameter are ignored, and the parameters found are logged. Values
given with `parameters=`/`-p` override the file. A model generated from the same FeynRules
source as the param card usually needs no map. Note that the map only renames: you must
check that the two models use the same convention for each parameter.

**Building the output.** All input blocks are kept, with these exceptions:

* the `MASS` block is updated entry by entry for the BSM states;
* the `QNUMBERS` and `DECAY` blocks of the BSM states are replaced;
* at the computed energies, every `XSECTION` whose final state has only BSM states is
  removed. These blocks are either recomputed or, if they fell below `minXsec`, would
  otherwise be stale;
* comments directly before a replaced block are removed with it.

SM blocks are kept unchanged, for example SM `DECAY`s and SM-input blocks. Cross sections
at other energies are kept too, with a warning. The output may be the input file itself,
which is then updated in place. Running it again on its own output reads the parameters
back from `CALCHEPPAR` and leaves the file unchanged.

The wrapper is registered in the SModelS toolbox as `calchep2slha`, so
`smodelsTools.py toolbox` reports its status, and `smodelsTools.py toolbox -m` builds it
when it is missing: like pythia8, it fetches and builds CalcHEP in this folder. If
`$CALCHEP` is set, that installation is used instead. CalcHEP is an optional dependency. If
the build fails, the toolbox lists `calchep2slha` as not installed and logs an error, but it
does not stop.
Listing the toolbox never triggers a build. A run builds the executable automatically
unless `--noautocompile` is given.

### Which processes are computed

The tool starts from all BSM states and their antiparticles, and considers every
unordered pair $(X,Y)$ and every single $X$. A candidate is skipped when:

* **(exact)** its electric charge and SU(3) triality do not match any $q q$, $q\bar q$,
  $\bar q\bar q$, $gq$, $g\bar q$ or $gg$ initial state;
* **(dark-sector filter, model convention)** in CalcHEP/micrOMEGAs, names that start with
  `~` (`~~`) mark states odd under a $Z_2$ ($Z_2'$). $pp\to XY$ is computed only when $X$ and
  $Y$ are in the same sector, and $pp\to X$ only when $X$ is even. If the model's `~`
  labels do not reflect an exact symmetry, use `--all-pairs`;
* $m_X+m_Y\ge\sqrt s$.

A process that passes these filters but has no Feynman diagrams is recorded in the
cache (`*.nodiag`) and is not regenerated on later runs.

## Physics content and approximations

* **Cross sections are LO.** The formula is
  $\sigma=\sum_{a\le b}\int d\tau\,\mathcal L_{ab}(\tau,\mu_F)\,\hat\sigma_{ab}(\tau s,\mu_R)$,
  with $\mathcal L_{ab}=(2-\delta_{ab})\int_\tau^1\frac{dx}{x}f_a(x)f_b(\tau/x)$ and
  $\hat\sigma=\frac{p_{out}}{32\pi\,p_{in}\hat s}\int d\cos\theta\,\overline{|\mathcal M|^2}$
  from the CalcHEP matrix element. $\alpha_s(\mu_R)$ is taken from the PDF table.
  No K-factors are applied. The result is written with `qcd_order = 0`, so SModelS labels it LO.
  For coloured states, NLO/NLL corrections are typically factors of 1.3–2. Apply them
  separately if needed.
* **$pp\to X$ uses the narrow-width approximation:**
  $\sigma=\mathcal L_{ab}(M^2/s)\,\pi\overline{|\mathcal M|^2}/(2p_{in}Ms)$.
* **Widths/BRs** come from CalcHEP `pWidth`. It computes tree-level 2-body decays. When no
  2-body channel is open, it computes 3-body (and then 4-body) decays. Decays to
  $W^{(*)}/Z^{(*)}$ include the off-shell region. By default, a below-threshold
  $X\to YV^*$ is written as $X\to Yf\bar f'$ with $V$ branching ratios. Loop-induced
  decays are only present if the model contains the effective vertices.
* **1->3 decays (`--3body`, `decays3body = on`).** CalcHEP's `pWidthPref(name, 1)` is used
  for the BSM states: the 2-body decays plus all 1->3 processes in which no propagator
  can be on-shell (those are already included in the 2-body decays, in the narrow-width
  approximation). The exclusion is per process, not per diagram: a final state that can
  also be reached through an on-shell intermediate state is dropped completely. MadWidth
  instead drops only the resonant diagrams, so the two codes can differ for such final
  states. During this step `VWdecay`/`VZdecay` are switched off, since with them CalcHEP
  skips every 1->3 process with a $W$ or $Z$ propagator (e.g. $X\to tW^{+*}(\to t\bar b)$).
  A below-threshold $X\to YV^*$ then comes out directly as $X\to Yf\bar f'$. If no 2-body
  decay is open, the next multiplicity (4-body) is added instead. All 1->3 matrix elements
  are generated and compiled on the first run, which can take several minutes per model.
* Only the particle's `DECAY` block is written. SModelS assumes CP-conjugate decays for
  the antiparticle.
* **Scale** is fixed per process (`scale_scheme = 0`, "average mass"). The XSECTION
  entries record $\kappa_F=\kappa_R=K$ and the LHAPDF id of the PDF set.
* **Not done:** micrOMEGAs remaps a non-25 SM-like Higgs to PDG 25 in its interface.
  This tool does not. Choose `--bsm` accordingly in such models.

## Validation

Checks at 13 TeV with cteq6l1 and $\mu=$ the natural mass scale:

| process | calchep2slha | check |
|---|---|---|
| $pp\to ZZ$ | 10.10 pb | LO literature ≈ 10 pb (tests the identical-particle factor) |
| $pp\to W^+W^-$ | 69.3 pb | LO ≈ 70 pb |
| $pp\to t\bar t$ | 513 pb | LO ≈ 500–520 pb |
| $pp\to Z$ ($2\to1$) | 46.89 nb | 46.88 nb from $\Gamma(Z\to q\bar q)$ and the same luminosities (independent code path), agreement per subprocess < 0.5% |
| LHM $pp\to T_-\bar T_-$, $m=1$ TeV | 29.5 fb | LO vector-like-quark pair ≈ 25–30 fb |

The generated IDM file was run through `runSModelS.py` (v3.2.1). It is used as both
the input and the model file, and is mapped onto the TChiWW results.

## Models with external libraries

When the model loads, CalcHEP compiles the model's `extlib<N>.mdl` libraries and links
them into `VandP.so`. Some micrOMEGAs models use functions that exist only in micrOMEGAs
(for example spectrum calculators). Those models only work if those libraries are
available. Models generated by FeynRules/LanHEP with plain CalcHEP functions work directly.
