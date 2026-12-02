#!/usr/bin/env python3

"""
.. module:: calchepWrapper
   :synopsis: Wrapper for calchep2slha, a CalcHEP-based generator of SLHA files
              (BSM decays and LO pp -> X, pp -> X Y cross sections) for SModelS.

.. moduleauthor:: Andre Lessa <lessa.a.p@gmail.com>

Usage example::

    from smodels.tools.calchepWrapper import CalcHEPWrapper
    tool = CalcHEPWrapper()
    xsecs = tool.run(model="smodels/lib/calchep/calchep_3.9.2/models", modelNumber=4,
                     parameters={"MHX": 80., "MH3": 150., "MHC": 200.},
                     outputFile="IDM.slha", sqrts=[8, 13])

All options are passed to the executable through a configuration file, built
from the template smodels/etc/calchep2slha.cfg plus the options given to run().
"""

import os
import sys
import difflib
import shutil
import hashlib
import subprocess
from typing import Optional, Union

from smodels.tools.wrapperBase import WrapperBase
from smodels.base.smodelsLogging import logger, setLogLevel
from smodels.base.crossSection import XSectionList, getXsecFromSLHAFile
from smodels.base.physicsUnits import TeV, pb
from smodels.decomposition.exceptions import SModelSDecompositionError as SModelSError


class CalcHEPWrapper(WrapperBase):
    """
    An instance of this class represents the installation of calchep2slha.
    """

    def __init__(self,
                 configFile: str = "<install>/smodels/etc/calchep2slha.cfg",
                 executablePath: str = "<install>/smodels/lib/calchep/calchep2slha",
                 srcPath: str = "<install>/smodels/lib/calchep/",
                 cacheDir: str = "~/.cache/smodels/calchep2slha",
                 calchepPath: Optional[str] = None):
        """
        :param configFile: template configuration file (default options)
        :param executablePath: location of the calchep2slha executable
        :param srcPath: location of the calchep2slha sources (where 'make' is run)
        :param cacheDir: base directory for the CalcHEP work directories, where the
                         generated matrix elements are cached between runs
                         (one sub-directory per model)
        :param calchepPath: CalcHEP installation used to build calchep2slha.
                            Default: $CALCHEP if set, else the copy fetched and built
                            by smodels/lib/calchep/installer.py in
                            smodels/lib/calchep/calchep_<calchepversion>
        """
        WrapperBase.__init__(self)
        self.name = "calchep2slha"
        self.compiler = "C"
        self.executablePath = self.absPath(executablePath)
        self.executable = None
        self.srcPath = self.absPath(srcPath)
        self.cfgfile = self.absPath(configFile)
        if not os.path.isfile(self.cfgfile):
            raise IOError(f"configuration file {self.cfgfile} does not exist")
        self.cacheDir = os.path.abspath(os.path.expanduser(cacheDir))
        self.tempdir = None
        self.keepTempDir = False
        self.allowedKeys = self._readKeys(self.cfgfile)
        self.localCalcHEP = os.path.join(self.srcPath, f"calchep_{self.getCalcHEPVersion()}")
        if calchepPath is None:
            calchepPath = os.environ.get("CALCHEP", self.localCalcHEP)
        self.calchepPath = self.absPath(calchepPath)

    def getCalcHEPVersion(self) -> str:
        """ the CalcHEP version installed by default, stored in file 'calchepversion' """
        versionfile = os.path.join(self.srcPath, "calchepversion")
        if not os.path.exists(versionfile):
            return "unknown"
        with open(versionfile) as f:
            return f.read().strip()

    def __str__(self) -> str:
        ret = f"tool: {self.name}\n"
        ret += f"executable: {self.executablePath}\n"
        ret += f"CalcHEP: {self.calchepPath}\n"
        ret += f"config template: {self.cfgfile}\n"
        ret += f"cache dir: {self.cacheDir}\n"
        return ret

    def checkInstallation(self, compile: bool = False) -> bool:
        """
        Check if the calchep2slha executable exists and runs.

        :param compile: if True, try to compile it when it is missing. The default is
                        False, so that listing the toolbox never triggers a build
                        (calchep2slha needs a compiled CalcHEP, which is optional).
        :returns: True if the installation is ok
        """
        if not os.path.exists(self.executablePath) and compile:
            self.compile()
        if not os.path.exists(self.executablePath):
            return False
        if not os.access(self.executablePath, os.X_OK):
            self.chmod()
        try:
            proc = subprocess.run([self.executablePath, "--help"], stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, universal_newlines=True, timeout=30)
        except (OSError, subprocess.SubprocessError) as e:
            logger.error(f"cannot run {self.executablePath}: {e}")
            return False
        return proc.returncode == 0

    def compile(self) -> bool:
        """
        Compile calchep2slha with 'make' in smodels/lib/calchep. For the default
        CalcHEP location this fetches and builds CalcHEP first (installer.py), as is
        done for pythia8. Does not exit on failure (CalcHEP is an optional dependency).

        :returns: True if the compilation succeeded
        """
        if not self.maycompile:
            logger.error(f"Asking to compile, but auto-compilation turned off for {self.name}")
            return False
        if not os.path.isfile(os.path.join(self.srcPath, "Makefile")):
            logger.error(f"calchep2slha sources not found in {self.srcPath}")
            return False
        external = os.path.realpath(self.calchepPath) != os.path.realpath(self.localCalcHEP)
        if external:
            needed = ["FlagsForSh", "lib/dynamic_me.a", "lib/num_c.a"]
            missing = [f for f in needed if not os.path.exists(os.path.join(self.calchepPath, f))]
            if missing:
                logger.error(f"No compiled CalcHEP found in {self.calchepPath} (missing "
                             f"{', '.join(missing)}). Compile it, or unset $CALCHEP to let "
                             f"SModelS fetch and build its own copy.")
                return False
            logger.info(f"Compiling {self.name} against CalcHEP in {self.calchepPath}")
        else:
            logger.info(f"Compiling {self.name}; fetching and building CalcHEP "
                        f"{self.getCalcHEPVersion()} if needed. This may take a few minutes.")
        proc = subprocess.run(["make", "-C", self.srcPath, f"CALCHEP={self.calchepPath}"],
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True)
        logger.debug(proc.stdout)
        if proc.returncode != 0 or not os.path.exists(self.executablePath):
            logger.error(f"Compilation of {self.name} failed:\n{proc.stdout[-2000:]}")
            return False
        logger.info(f"Compilation of {self.name} succeeded!")
        return True

    def kin4Status(self) -> str:
        """ status of the CalcHEP fix needed for 1->3 decays (see installer.py):
        'patched', 'unpatched' or 'unknown' (sources not found or other version) """
        fname = os.path.join(self.calchepPath, "c_source", "dynamicME", "kin4.c")
        if not os.path.isfile(fname):
            return "unknown"
        with open(fname) as f:
            txt = f.read()
        if "SModelS fix: set the masses used by the on-shell filter" in txt:
            return "patched"
        if '//           for(int i=0;i<nout+1;i++) printf("%s ",  cc->interface->pinf(' in txt:
            return "unpatched"
        return "unknown"

    @staticmethod
    def _readKeys(cfgfile: str) -> set:
        """ get the option names defined in the template configuration file """
        keys = set()
        with open(cfgfile) as f:
            for line in f:
                line = line.split("#")[0].split("!")[0]
                if "=" in line:
                    key = line.split("=")[0].strip()
                    if key and not key.startswith("param:"):
                        keys.add(key)
        return keys

    @staticmethod
    def _formatValue(value) -> str:
        """ convert a python value to its configuration-file representation """
        if value is None:
            return ""
        if isinstance(value, bool):
            return "on" if value else "off"
        if isinstance(value, (list, tuple, set)):
            return ",".join(CalcHEPWrapper._formatValue(v) for v in value)
        if hasattr(value, "asNumber"):  # unum, e.g. 13*TeV
            return repr(float(value.asNumber(TeV)))
        if isinstance(value, float):
            return repr(value)
        return str(value)

    @staticmethod
    def modelDirectory(model: str) -> str:
        """ absolute directory of the model files (project/work/models if it exists),
        resolved in the same way as by the executable """
        model = os.path.abspath(os.path.expanduser(model))
        if os.path.isdir(os.path.join(model, "work", "models")):
            model = os.path.join(model, "work", "models")
        return model

    def defaultWorkDir(self, model: str, modelNumber: int) -> str:
        """ a work directory per (model, model number), inside the cache directory """
        model = self.modelDirectory(model)
        tag = hashlib.md5(f"{model}:{modelNumber}".encode()).hexdigest()[:8]
        model = model.rstrip("/")
        name = os.path.basename(model)
        if name == "models":  # e.g. .../IDM/work/models -> IDM, calchep/models -> calchep
            parent = os.path.dirname(model)
            if os.path.basename(parent) == "work":
                parent = os.path.dirname(parent)
            name = os.path.basename(parent) or name
        return os.path.join(self.cacheDir, f"{name}_{modelNumber}_{tag}")

    def unlink(self, unlinkdir: bool = True) -> None:
        """ remove the temporary directory (configuration, log, temporary output) """
        if self.tempdir in [None, ""]:
            return
        if self.keepTempDir:
            logger.warning("Keeping everything in " + self.tempdir)
            return
        logger.debug("Unlinking " + self.tempdir)
        if unlinkdir:
            shutil.rmtree(self.tempdir, ignore_errors=True)
            self.tempdir = None

    def writeConfig(self, model: str, parameters: Optional[dict] = None,
                    **options) -> str:
        """
        Write the configuration file for one run in the temporary directory.

        :param model: directory with the CalcHEP model files
        :param parameters: dictionary {name: value} of independent model parameters
        :param options: other configuration options (keys of calchep2slha.cfg),
                        e.g. modelNumber=4, sqrts=[8,13], pdf="cteq6l1", bsm=["~H+","~X"]
        :returns: path to the configuration file
        """
        unknown = set(options) - self.allowedKeys
        if unknown:
            raise SModelSError(f"unknown calchep2slha option(s): {', '.join(sorted(unknown))}. "
                               f"Allowed: {', '.join(sorted(self.allowedKeys))}")
        if not os.path.exists(model):
            raise SModelSError(f"model directory {model} not found")

        options = dict(options)
        options["model"] = self.modelDirectory(model)
        options.setdefault("modelNumber", 1)
        if options.get("workDir") is None:
            options["workDir"] = self.defaultWorkDir(model, options["modelNumber"])
        for key in ["output", "workDir", "paramFile"]:
            if options.get(key):
                options[key] = os.path.abspath(os.path.expanduser(options[key]))

        cfg = os.path.join(self.tempDirectory(), "temp.cfg")  # copy of the template
        with open(cfg, "a") as f:
            f.write("\n# ---- options set by calchepWrapper.py (override the defaults above)\n")
            for key, value in options.items():
                f.write(f"{key} = {self._formatValue(value)}\n")
            for name, value in (parameters or {}).items():
                f.write(f"param:{name} = {self._formatValue(value)}\n")
        logger.debug(f"calchep2slha configuration written to {cfg}")
        return cfg

    def run(self, model: str, parameters: Optional[dict] = None,
            outputFile: Optional[str] = None, unlink: bool = True,
            slhaFile: Optional[str] = None, slhaMap: Optional[dict] = None,
            **options) -> XSectionList:
        """
        Run calchep2slha: compute decays and LO cross sections and write the SLHA file.

        :param model: directory with the CalcHEP model files (or a CalcHEP/micrOMEGAs
                      project directory containing work/models)
        :param parameters: dictionary {name: value} of independent model parameters
                           (takes precedence over values read from slhaFile)
        :param outputFile: SLHA file to be written. If None, the file is written to the
                           temporary directory and removed if unlink is True
                           (only the cross sections are returned). It may be equal
                           to slhaFile (the input file is then updated in place).
        :param unlink: clean up the temporary directory after running
        :param slhaFile: optional input SLHA file with the model parameters (e.g. a
                         MadGraph param_card). Parameters are identified as described
                         in readSLHAParameters. The output then contains all input
                         blocks plus the computed ones (see mergeSLHA).
        :param slhaMap: optional mapping from SLHA entries to CalcHEP parameter names,
                        e.g. {"MH0": "MHX", "MASS:36": "MH3", "DECAY:23": "wZ"}
        :param options: further options, named as in smodels/etc/calchep2slha.cfg, e.g.
                        modelNumber, sqrts, pdf, nf, kappa, minXsec, minBr, bsm, exclude,
                        singleProduction, pairProduction, darkSectorFilter,
                        computeDecays, expandOffshellV, decays3body, workDir, verbose
        :returns: XSectionList with the cross sections computed in this run
        """
        if not self.checkInstallation(compile=self.maycompile):
            msg = f"{self.executablePath} is not available"
            if not self.maycompile:
                msg += " and automatic compilation is turned off"
            logger.error(msg)
            raise SModelSError(msg)

        if options.get("decays3body") and self.kin4Status() == "unpatched":
            msg = (f"decays3body requires the fix of c_source/dynamicME/kin4.c (CalcHEP 3.9.2 bug "
                   f"in the on-shell filter of 1->3 decays), not applied in {self.calchepPath}. "
                   f"Use the CalcHEP built by smodels/lib/calchep/installer.py, which applies it.")
            logger.error(msg)
            raise SModelSError(msg)
        self.tempdir = None  # new temporary directory for every run
        if outputFile is None:
            outputFile = os.path.join(self.tempDirectory(), "calchep2slha.slha")
        outputFile = self.absOutput(outputFile)
        # the executable writes to the temporary directory; the output file is
        # then written by mergeSLHA (block ordering, input blocks if slhaFile)
        generated = os.path.join(self.tempDirectory(), "generated.slha")
        if slhaFile is not None:
            slhaFile = self.absOutput(slhaFile)
            varNames = readModelVariables(self.modelDirectory(model),
                                          options.get("modelNumber", 1))
            allParams = readSLHAParameters(slhaFile, varNames, slhaMap)
            allParams.update(parameters or {})
            parameters = allParams
        elif slhaMap:
            logger.warning("slhaMap given without slhaFile: ignored")
        options["output"] = generated
        cfg = self.writeConfig(model, parameters, **options)

        cmd = [self.executablePath, "-c", cfg]
        logger.debug(f"Now running ''{' '.join(cmd)}''")
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True)
        logfile = os.path.join(self.tempDirectory(), "log")
        with open(logfile, "w") as f:
            f.write(" ".join(cmd) + "\n\n" + proc.stdout)
        logger.debug(proc.stdout)
        if proc.returncode != 0 or not os.path.isfile(generated):
            # keep the temporary directory of this run for inspection
            tail = "\n".join(proc.stdout.strip().splitlines()[-15:])
            msg = (f"calchep2slha failed (exit code {proc.returncode}). "
                   f"Configuration and log kept in {self.tempdir}.\n{tail}")
            logger.error(msg)
            self.tempdir = None
            raise SModelSError(msg)

        xsecs = getXsecFromSLHAFile(generated)
        sqrts = options.get("sqrts", [8, 13])
        if not isinstance(sqrts, (list, tuple, set)):
            sqrts = [sqrts]
        sqrts = [float(x.asNumber(TeV)) if hasattr(x, "asNumber") else float(x) for x in sqrts]
        if not (options.get("singleProduction", True) or options.get("pairProduction", True)):
            sqrts = []
        mergeSLHA(slhaFile, generated, outputFile, sqrts)
        self.slhaFile = outputFile
        logger.info(f"calchep2slha: {len(xsecs)} cross sections written to {self.slhaFile}")
        if unlink:
            self.unlink()
        return xsecs

    @staticmethod
    def absOutput(outputFile: str) -> str:
        return os.path.abspath(os.path.expanduser(outputFile))

    def tempDirectory(self) -> str:
        """ temporary directory holding the configuration file and the log """
        import tempfile
        if self.tempdir in [None, ""]:
            os.makedirs(self.defaulttempdir, exist_ok=True)
            self.tempdir = tempfile.mkdtemp(prefix="calchep2slha_", dir=self.defaulttempdir)
            shutil.copy(self.cfgfile, os.path.join(self.tempdir, "temp.cfg"))
        return self.tempdir


# --------------------------------------------------------------------------
#  SLHA input: reading model parameters and merging with the generated file
# --------------------------------------------------------------------------

def readModelVariables(modelDir: str, modelNumber: int = 1) -> list:
    """
    Names of the independent parameters of a CalcHEP model (vars<N>.mdl).

    :param modelDir: directory with the model files
    :param modelNumber: model number N
    :returns: list of parameter names, in the order of the file
    """
    fname = os.path.join(modelDir, f"vars{modelNumber}.mdl")
    if not os.path.isfile(fname):
        raise SModelSError(f"model file {fname} not found")
    names = []
    with open(fname) as f:
        lines = f.readlines()
    for line in lines[3:]:  # title, 'Variables', column header
        if line.startswith("="):
            break
        if line.startswith("%"):  # commented-out line in CalcHEP model files
            continue
        if "|" in line:
            name = line.split("|")[0].strip()
            # GG is reserved: CalcHEP sets it from the running alpha_s
            if name and name != "GG":
                names.append(name)
    return names


def _isNumber(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def _normalizeMap(slhaMap: Optional[dict]) -> dict:
    """ keys: 'NAME' (comment name), 'BLOCK:i[:j]' or ('BLOCK', i, ...), 'DECAY:pdg' """
    out = {}
    for key, value in (slhaMap or {}).items():
        if isinstance(key, (tuple, list)):
            key = ":".join(str(k) for k in key)
        key = str(key).strip()
        if ":" in key:
            block, rest = key.split(":", 1)
            key = block.strip().upper() + ":" + ":".join(k.strip() for k in rest.split(":"))
        out[key] = value
    return out


def _sectionHeader(line: str):
    """ returns (kind, key) if the line starts an SLHA section, else None """
    tokens = line.split("#")[0].split()
    if not tokens:
        return None
    first = tokens[0].upper()
    try:
        if first == "BLOCK" and len(tokens) > 1:
            name = tokens[1].upper()
            if name == "QNUMBERS" and len(tokens) > 2:
                return ("BLOCK", ("QNUMBERS", int(tokens[2])))
            return ("BLOCK", (name,))
        if first == "DECAY" and len(tokens) > 1:
            return ("DECAY", int(tokens[1]))
        if first == "XSECTION" and len(tokens) > 4:
            sqrts = round(float(tokens[1]), 3)
            nfin = int(tokens[4])
            fin = tuple(sorted(int(t) for t in tokens[5:5 + nfin]))
            ini = tuple(sorted(int(t) for t in tokens[2:4]))
            return ("XSECTION", (sqrts, ini, fin))
    except ValueError:
        pass
    return None


def _splitSLHA(text: str):
    """
    Split an SLHA file into a preamble (comment lines before the first section) and
    sections. Each section is a dict with 'kind', 'key', 'lead' (comment/blank lines
    just before its header) and 'lines' (header and body).
    """
    preamble, sections, current = [], [], None
    for line in text.splitlines(keepends=True):
        if not line.endswith("\n"):
            line += "\n"
        hdr = _sectionHeader(line)
        if hdr:
            lead = []
            if current is None:
                # trailing comments of the preamble belong to the first section
                while preamble and preamble[-1].lstrip().startswith("#"):
                    lead.insert(0, preamble.pop())
            else:
                while current["lines"] and (not current["lines"][-1].strip() or
                                            current["lines"][-1].lstrip().startswith("#")):
                    lead.insert(0, current["lines"].pop())
            current = {"kind": hdr[0], "key": hdr[1], "lead": lead, "lines": [line]}
            sections.append(current)
        elif current is None:
            preamble.append(line)
        else:
            current["lines"].append(line)
    return preamble, sections


# minimum difflib similarity ratio for matching an SLHA comment name to a model
# parameter up to case and small differences (e.g. 'ult11' -> 'ULt1x1': 0.91)
FUZZY_CUTOFF = 0.85


def readSLHAParameters(slhaFile: str, varNames: list,
                       slhaMap: Optional[dict] = None) -> dict:
    """
    Read model parameters from an SLHA file (e.g. a MadGraph param_card or a
    calchep2slha output file).

    Every BLOCK entry and DECAY width is matched to a CalcHEP parameter name:
      1. explicit map by position:      slhaMap["MASS:35"] = "MHX"
      2. explicit map by comment name:  slhaMap["MH0"] = "MHX"
      3. the comment name ('35 80. # MHX') equal to a model parameter
      4. the comment name equal to a model parameter up to case, if unique
      5. the comment name close to a single model parameter, ignoring case
         (difflib ratio >= FUZZY_CUTOFF, e.g. 'ult11' -> 'ULt1x1')
    Entries that match no independent parameter are ignored.

    :param slhaFile: SLHA file
    :param varNames: independent parameters of the model (see readModelVariables)
    :param slhaMap: optional explicit mapping, see above
    :returns: dictionary {CalcHEP parameter name: value}
    """

    if not os.path.isfile(slhaFile):
        raise SModelSError(f"SLHA file {slhaFile} not found")
    smap = _normalizeMap(slhaMap)
    varSet = set(varNames)
    lower = {} # Store all variables which have the same lower case representation
    for v in varNames:
        lower.setdefault(v.lower(), [])
        lower[v.lower()].append(v)

    for target in smap.values():
        if target not in varSet:
            raise SModelSError(f"slhaMap: '{target}' is not an independent parameter of the model")

    def guess_calchep_variable(var_name,fuzzy=False):
        """
        Try to guess the CalcHEP variable name from the SLHA variable name.
        """

        if var_name in varSet:
            return var_name
        elif var_name in smap:
            return smap[var_name]
        elif var_name.lower() in lower:
            new_var = lower[var_name.lower()]
            if len(new_var) == 1:
                return new_var[0]
        
        # If no exact match was found and fuzzy=True, accept a close match
        # (case-insensitive, e.g. 'ult11' -> 'ULt1x1'), but only if it is
        # unambiguous and similar enough. Otherwise the entry is ignored.
        if fuzzy:
            best_match = None
            matches = difflib.get_close_matches(var_name.lower(), lower.keys(),
                                                n=2, cutoff=FUZZY_CUTOFF)
            if not matches:
                return None
            elif len(matches) == 1:
                best_match = matches[0]
            elif len(matches) > 1:
                matches_scores = [difflib.SequenceMatcher(None, var_name.lower(), m).ratio() for m in matches]
                if max(matches_scores)/min(matches_scores) < 1.01:  # close enough to be ambiguous
                    logger.warning(f"SLHA entry '{var_name}' matches several model "
                                   f"parameters ({', '.join(matches)}): ignored. "
                                   f"Use slhaMap to set it explicitly.")
                    return None
                best_match = matches[matches_scores.index(max(matches_scores))]


            
            if best_match is None:
                return None
            
            if len(lower[best_match]) == 1:
                best = lower[best_match][0]
                logger.info(f"SLHA entry '{var_name}' matched to model parameter '{best}'")
                return best
            else:
                logger.warning(f"SLHA entry '{var_name}' matches several model "
                                f"parameters ({', '.join(lower[best_match])}): ignored. "
                                f"Use slhaMap to set it explicitly.")
                return None

        return None

        
    with open(slhaFile) as f:
        _, sections = _splitSLHA(f.read())

    params = {}

    for sec in sections:
        header = sec["lines"][0]
        if sec["kind"] == "DECAY":
            if '#' in header:
                tokens,comment = header.split("#",1)
                tokens = tokens.split()
            else:
                tokens = header.split()
                comment = ""
            
            if len(tokens) > 2 and _isNumber(tokens[2]):
                var_name = f"DECAY:{sec['key']}"
                ch_name = guess_calchep_variable(var_name,fuzzy=False)
                value = float(tokens[2])
                if ch_name is not None:
                    params[ch_name] = value
            continue

        if sec["kind"] != "BLOCK" or sec["key"][0] == "QNUMBERS":
            continue
        
        block = sec["key"][0]
        for line in sec["lines"][1:]:
            data, _, comment = line.partition("#")
            tokens = data.split()
            if len(tokens) < 2 or not all(_isNumber(t) for t in tokens):
                continue
            indices = [str(int(float(t))) for t in tokens[:-1]]
            var_name = f"{block}:{':'.join(indices)}"
            var_name_fallback = comment.split()[0].rstrip(":,") if comment.split() else ""
            value = float(tokens[-1])
            ch_name = guess_calchep_variable(var_name)
            if ch_name is None and var_name_fallback:
                ch_name = guess_calchep_variable(var_name_fallback,fuzzy=True)
            logger.debug(f"{var_name} ({var_name_fallback}) -> {ch_name} = {value}")
            if ch_name is not None:
                params[ch_name] = value
   
    if params:
        logger.info(f"read {len(params)} parameters from {slhaFile}")
    else:
        logger.warning(f"no model parameters identified in {slhaFile}")
    return params


INPUT_COMMENT = "# Input SLHA file: "

# sections written in a fixed order: CALCHEPPAR, MASS, (other input blocks),
# QNUMBERS, DECAY, XSECTION
_ORDERED = {("BLOCK", "CALCHEPPAR"), ("BLOCK", "MASS"), ("BLOCK", "QNUMBERS"),
            ("DECAY", None), ("XSECTION", None)}


def _orderKey(sec: dict):
    """ (kind, block name) of a section, as used in _ORDERED """
    return (sec["kind"], sec["key"][0] if sec["kind"] == "BLOCK" else None)


def _entryKey(tokens: list) -> tuple:
    """ the indices of a BLOCK entry: its leading integer tokens, without the
    value (e.g. '6000006 1085.2' -> (6000006,), '1 2 -0.73' -> (1, 2)) """
    if all(_isNumber(t) for t in tokens):
        tokens = tokens[:-1]
    key = []
    for t in tokens:
        try:
            key.append(int(t))
        except ValueError:
            break
    return tuple(key)


def _sortBlockEntries(lines: list) -> list:
    """
    Sort the entries of a BLOCK (header line first) by their indices. Comment and
    blank lines stay attached to the entry that follows them; entries without
    indices keep their relative order (the sort is stable).
    """
    entries, pending = [], []
    for line in lines[1:]:
        tokens = line.split("#")[0].split()
        if not tokens:
            pending.append(line)
            continue
        entries.append((_entryKey(tokens), pending + [line]))
        pending = []
    entries.sort(key=lambda e: e[0])
    return [lines[0]] + [l for _, ls in entries for l in ls] + pending


def mergeSLHA(inputFile: Optional[str], generatedFile: str, outputFile: str,
              sqrtsComputed: Optional[list] = None) -> None:
    """
    Combine the input SLHA file with the one generated by calchep2slha.

    All input sections are kept, except those recomputed by calchep2slha:
    QNUMBERS and DECAY blocks of the BSM states are replaced; the MASS block is
    updated entry by entry (input masses of other particles are kept); CALCHEPPAR
    is replaced. Input XSECTION blocks are removed when, at a computed sqrt(s)
    (sqrtsComputed, in TeV), all final-state particles are BSM states handled by
    calchep2slha: they are either recomputed or were found below minXsec, and
    would otherwise be stale. XSECTION blocks at other energies are kept (with a
    warning). The output file may be the input file itself.

    The output starts with a single comment line naming the input file (basename),
    followed by the blocks in this order: CALCHEPPAR, MASS, the other input blocks
    (in their original order), QNUMBERS, DECAY and XSECTION. Comments at the top
    of the input and generated files are not copied. The entries of each BLOCK
    are sorted by their indices (e.g. MASS by PDG code).

    :param inputFile: input SLHA file. If None, the generated file is only
                      reformatted (blocks reordered, initial comments removed).
    """
    inSecs = []
    if inputFile is not None:
        with open(inputFile) as f:
            _, inSecs = _splitSLHA(f.read())
        if inSecs:  # initial comments of the input (incl. those of a previous run)
            inSecs[0]["lead"] = []
    with open(generatedFile) as f:
        _, genSecs = _splitSLHA(f.read())
    if genSecs:  # header written by the executable
        genSecs[0]["lead"] = []

    genKeys = {(s["kind"], s["key"]) for s in genSecs}
    bsmPDGs = {abs(s["key"][1]) for s in genSecs
               if s["kind"] == "BLOCK" and s["key"][0] == "QNUMBERS"}
    computedRS = {round(1000. * float(x), 3) for x in (sqrtsComputed or [])}
    computedRS |= {s["key"][0] for s in genSecs if s["kind"] == "XSECTION"}

    def staleXsec(key):
        sqrts, _, final = key
        return bool(final) and all(abs(p) in bsmPDGs for p in final) and sqrts in computedRS

    nOther = 0
    genMass = next((s for s in genSecs if s["kind"] == "BLOCK" and s["key"] == ("MASS",)), None)
    massLines = {}
    if genMass:
        for line in genMass["lines"][1:]:
            tokens = line.split("#")[0].split()
            if len(tokens) >= 2:
                massLines[int(tokens[0])] = line

    # sections of the output, by kind: input sections first, then generated ones
    groups = {k: [] for k in _ORDERED}
    others = []  # input blocks not computed by calchep2slha, in input order
    mass = None
    nReplaced = 0
    for sec in inSecs:
        key = (sec["kind"], sec["key"])
        okey = _orderKey(sec)
        if sec["kind"] == "BLOCK" and sec["key"] == ("MASS",) and genMass:
            lines, seen = [sec["lines"][0]], set()
            for line in sec["lines"][1:]:
                tokens = line.split("#")[0].split()
                pdg = int(tokens[0]) if tokens and _isNumber(tokens[0]) else None
                if pdg in massLines:
                    lines.append(massLines[pdg])
                    seen.add(pdg)
                else:
                    lines.append(line)
            while len(lines) > 1 and not lines[-1].strip():
                lines.pop()
            lines += [massLines[p] for p in massLines if p not in seen]
            mass = {"kind": "BLOCK", "lead": [], "lines": lines}
        elif key in genKeys or (sec["kind"] == "XSECTION" and staleXsec(sec["key"])):
            nReplaced += 1  # drop the superseded block and the comments leading to it
        elif okey in _ORDERED:
            # moved to its group: comments leading to it would be misplaced
            if sec["kind"] == "XSECTION" and all(abs(p) in bsmPDGs for p in sec["key"][2]):
                nOther += 1
            groups[okey].append({"kind": sec["kind"], "lead": [], "lines": sec["lines"]})
        else:
            others.append(sec)

    if nOther:
        logger.warning(f"{nOther} input XSECTION blocks for BSM states at energies that were "
                       f"not computed are kept unchanged")
    for sec in genSecs:
        if sec is genMass and mass is not None:
            continue
        okey = _orderKey(sec)
        if okey in _ORDERED:
            groups[okey].append(sec)
        else:
            others.append(sec)
    if mass is not None:
        groups[("BLOCK", "MASS")].insert(0, mass)

    out = []
    if inputFile is not None:
        out += [f"{INPUT_COMMENT}{os.path.basename(inputFile)}\n", "\n"]
    order = [groups[("BLOCK", "CALCHEPPAR")], groups[("BLOCK", "MASS")], others,
             groups[("BLOCK", "QNUMBERS")], groups[("DECAY", None)],
             groups[("XSECTION", None)]]
    for group in order:
        for sec in group:
            lines = list(sec["lines"])
            if sec["kind"] == "BLOCK":
                lines = _sortBlockEntries(lines)
            while lines and not lines[-1].strip():
                lines.pop()
            out += sec["lead"] + lines + ["\n"]

    # collapse repeated blank lines
    clean = []
    for line in out:
        if not line.strip() and (not clean or not clean[-1].strip()):
            continue
        clean.append(line)
    with open(outputFile, "w") as f:
        f.writelines(clean)
    logger.debug(f"merged {inputFile} and {generatedFile} into {outputFile} "
                 f"({nReplaced} input sections replaced)")


def _parseParameters(items: list) -> dict:
    """ parse ['NAME=VALUE', ...] into a dictionary """
    params = {}
    for item in items or []:
        if "=" not in item:
            raise SModelSError(f"parameter must be given as NAME=VALUE, got '{item}'")
        name, value = item.split("=", 1)
        params[name.strip()] = float(value)
    return params


def _readParamFile(fname: str) -> dict:
    """ read 'name value' (or name=value) lines from a parameter file """
    params = {}
    with open(fname) as f:
        for line in f:
            line = line.split("#")[0].replace("=", " ").split()
            if len(line) >= 2:
                params[line[0]] = float(line[1])
    return params


def main(args) -> None:
    """ command-line entry point (see the argparse definition below) """
    setLogLevel(args.verbosity)
    tool = CalcHEPWrapper()
    tool.maycompile = not args.noautocompile
    tool.keepTempDir = args.keep

    parameters = {}
    if args.paramfile:
        parameters.update(_readParamFile(args.paramfile))
    parameters.update(_parseParameters(args.parameter))

    options = dict(modelNumber=args.modelnumber, sqrts=args.sqrts, pdf=args.pdf,
                   nf=args.nf, kappa=args.kappa, minXsec=args.minxsec,
                   minBr=args.minbr,
                   singleProduction=not args.nosingle, pairProduction=not args.nopair,
                   darkSectorFilter=not args.allpairs, computeDecays=not args.nodecays,
                   expandOffshellV=not args.keepoffshellv, decays3body=args.threebody)
    if args.bsm:
        options["bsm"] = args.bsm
    if args.exclude:
        options["exclude"] = args.exclude
    if args.workdir:
        options["workDir"] = args.workdir

    slhaMap = {}
    for item in args.slhamap or []:
        if "=" not in item:
            raise SModelSError(f"--slhamap expects KEY=NAME, got '{item}'")
        key, name = item.rsplit("=", 1)
        slhaMap[key.strip()] = name.strip()

    xsecs = tool.run(args.model, parameters, outputFile=args.output,
                     unlink=not args.keep, slhaFile=args.slhafile,
                     slhaMap=slhaMap or None, **options)
    print(f"\n{len(xsecs)} cross sections written to {tool.slhaFile}")
    for xsec in xsecs:
        print("%s %20s:  %.3e pb" % (xsec.info.label, xsec.pid, xsec.value / pb))


DESCRIPTION = "Compute decays and LO cross sections for a CalcHEP model."


def addArguments(ap) -> None:
    """ define the command-line arguments (shared by smodelsTools.py and __main__) """
    ap.add_argument("-m", "--model", required=True,
                    help="directory with the CalcHEP model files")
    ap.add_argument("-n", "--modelnumber", type=int, default=1, help="model number (default: 1)")
    ap.add_argument("-p", "--parameter", action="append",
                    help="model parameter NAME=VALUE (repeatable; overrides -P and -f)")
    ap.add_argument("-P", "--paramfile", help="file with 'name value' lines")
    ap.add_argument("-f", "--slhafile",
                    help="input SLHA file with the model parameters (e.g. a param_card); "
                         "its blocks are kept in the output")
    ap.add_argument("--slhamap", action="append",
                    help="map an SLHA entry to a CalcHEP parameter: NAME=CALCHEPNAME "
                         "(comment name) or BLOCK:INDEX=CALCHEPNAME (repeatable)")
    ap.add_argument("-o", "--output", default="calchep2slha.slha",
                    help="output SLHA file [calchep2slha.slha]; may be the same as the "
                         "-f file, which is then updated in place")
    ap.add_argument("-s", "--sqrts", nargs="+", type=float, default=[8, 13],
                    help="sqrt(s) in TeV (default: 8 13)")
    ap.add_argument("--pdf", default="cteq6l1", help="PDF set from calchep/pdTables (default: cteq6l1)")
    ap.add_argument("--nf", type=int, default=5, help="quark flavours in the proton (default: 5)")
    ap.add_argument("--kappa", type=float, default=1.0, help="scale factor, muR = muF = kappa*(m1+m2)/2 (default: 1)")
    ap.add_argument("--minxsec", type=float, default=1e-6, help="minimum cross section in pb (default: 1e-6)")
    ap.add_argument("--minbr", type=float, default=1e-6, help="decay channels with BR below this value are not written (default: 1e-6)")
    ap.add_argument("--bsm", nargs="+", help="CalcHEP names of the BSM states (default: all non-SM)")
    ap.add_argument("--exclude", nargs="+", help="BSM states not to be produced")
    ap.add_argument("--nosingle", action="store_true", help="skip p p -> X")
    ap.add_argument("--nopair", action="store_true", help="skip p p -> X Y")
    ap.add_argument("--allpairs", action="store_true", help="disable the dark-sector filter")
    ap.add_argument("--nodecays", action="store_true", help="skip DECAY blocks")
    ap.add_argument("--3body", dest="threebody", action="store_true",
                    help="also compute non-resonant 1->3 decays (slow on the first run)")
    ap.add_argument("--keepoffshellv", action="store_true",
                    help="do not expand X -> Y V* into 3-body decays")
    ap.add_argument("-w", "--workdir", help="CalcHEP work directory (default: per-model cache)")
    ap.add_argument("-k", "--keep", action="store_true", help="keep the temporary directory")
    ap.add_argument("--noautocompile", action="store_true",
                    help="do not compile calchep2slha automatically")
    ap.add_argument("-v", "--verbosity", default="info",
                    help="verbosity (debug, info, warning, error) (default: info)")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=DESCRIPTION)
    addArguments(ap)
    main(ap.parse_args())
