#!/usr/bin/env python3

"""
.. module:: testCalchep2Slha
   :synopsis: Tests the calchep2slha interface (smodels/tools/calchepWrapper.py)
              using the MCHM5 composite-Higgs model (top/bottom partners).

.. moduleauthor:: Andre Lessa <lessa.a.p@gmail.com>

"""

import sys,os
sys.path.insert(0,"../")
from smodels.tools import calchepWrapper
from smodels.tools.calchepWrapper import CalcHEPWrapper, readModelVariables, \
                                         readSLHAParameters
from smodels.base.physicsUnits import fb
from smodels.base.smodelsLogging import logger
from smodels.decomposition.exceptions import SModelSDecompositionError as SModelSError
import pyslha
import re
import shutil
import tempfile
import unittest


modelDir = "./testFiles/MCHM5-CH"
slhafile = "./testFiles/slha/mchm5.slha"


def getTool():
    """ the calchep2slha wrapper, compiled if needed. Returns None if
    calchep2slha is not available (CalcHEP is an optional dependency) """
    tool = CalcHEPWrapper()
    if not tool.checkInstallation(compile=True):
        return None
    return tool


class Calchep2SlhaTest(unittest.TestCase):
    # use different logging config for the unit tests.
    # logging.config.fileConfig( "./logging.conf" )
    from smodels.base.smodelsLogging import setLogLevel

    setLogLevel ( "warn" )

    def testReadModelVariables(self):
        """ test reading the independent parameters of the CalcHEP model """

        varNames = readModelVariables(modelDir)
        self.assertEqual(len(varNames), 61)
        self.assertEqual(varNames[:3], ['vev', 'xi', 'M0'])
        for v in ['MT2', 'MT3', 'MT4', 'MB2', 'ULt1x1', 'URb2x2', 'aS']:
            self.assertTrue(v in varNames)
        # widths (%WT2,...) and GG are not independent parameters
        for v in ['%WT2', 'WT2', 'GG', 'MX53']:
            self.assertFalse(v in varNames)

    def testReadSLHAParameters(self):
        """ test the matching of the SLHA (param_card) entries
            to the CalcHEP model parameters """

        varNames = readModelVariables(modelDir)
        params = readSLHAParameters(slhafile, varNames)
        # only independent parameters may be returned
        # (the executable refuses anything else)
        self.assertTrue(set(params).issubset(set(varNames)),
                        msg=f"not independent: {set(params)-set(varNames)}")
        expected = {'xi': 0.1, 'M0': 1000., 'yPC': 2., 'DelL': 1000.,
                    'DelR': 3883.3387, 'lamB': 0.038211593,
                    'ULt1x1': -0.73422387, 'ULt4x4': -0.99619020,
                    'URt1x4': -0.84004618, 'ULb1x2': 0.70711459,
                    'URb2x2': 0.99999448,
                    'MB': 4.7, 'MT': 173., 'MT2': 1085.2172, 'MT3': 1482.4139,
                    'MT4': 4605.1563, 'MB2': 1414.2214}
        for name, value in expected.items():
            self.assertTrue(name in params)
            self.assertAlmostEqual(params[name]/value, 1., 5, msg=name)
        # SM parameters must not be overwritten by unrelated entries
        # (e.g. '# SM vev' -> MZ, '# vt' -> MT, '# me' -> E)
        smValues = {'vev': 246., 'MZ': 91.1876, 'MT': 173.,
                    'aEWM1': 127.9, 'E': 2.718281828, 'Pi': 3.141592654}
        for name, value in smValues.items():
            if name in params:
                self.assertAlmostEqual(params[name]/value, 1., 3, msg=name)

    def testSLHAMap(self):
        """ test the explicit mapping of SLHA entries to model parameters """

        varNames = readModelVariables(modelDir, 1)
        slhaMap = {'MCHM:0': 'vev', 'MASS:6000006': 'MT2', 'xi': 'xi'}
        params = readSLHAParameters(slhafile, varNames, slhaMap)
        self.assertAlmostEqual(params['vev'], 246., 5)
        self.assertAlmostEqual(params['MT2']/1085.2172, 1., 5)
        self.assertAlmostEqual(params['xi'], 0.1, 5)
        # mapping to a parameter which does not exist must fail
        with self.assertRaises(SModelSError):
            readSLHAParameters(slhafile, varNames, {'MCHM:0': 'notAParameter'})

    def testWriteConfig(self):
        """ test the configuration file written for the executable """

        tool = CalcHEPWrapper()
        with self.assertRaises(SModelSError):
            tool.writeConfig("./testFiles/notAModel")
        tool.tempdir = None
        cfg = tool.writeConfig(modelDir, {'MT2': 1200., 'xi': 0.2},
                               sqrts=[8, 13], computeDecays=False,
                               bsm=['t2', 'X53'])
        with open(cfg) as f:
            lines = f.read().split("options set by calchepWrapper.py")[1]
        tool.unlink()
        self.assertIn("sqrts = 8,13\n", lines)
        self.assertIn("computeDecays = off\n", lines)
        self.assertIn("bsm = t2,X53\n", lines)
        self.assertIn("param:MT2 = 1200.0\n", lines)
        self.assertIn("param:xi = 0.2\n", lines)
        self.assertIn(f"model = {os.path.abspath(modelDir)}\n", lines)

    def testXsecAndDecays(self):
        """ test the computation of LO cross sections and decays at 13 TeV,
            starting from the MCHM5 param_card """

        tool = getTool()
        if tool is None:
            self.skipTest("calchep2slha is not available")

        fnew = tempfile.mkstemp(suffix=".slha")
        os.close(fnew[0])
        tmpfile = fnew[1]
        xsecs = tool.run(modelDir, slhaFile=slhafile, outputFile=tmpfile,
                         sqrts=[13])
        try:
            # Check cross sections returned by run
            # (reference: CalcHEP 3.9.2, cteq6l1, mu = (m1+m2)/2)
            refXsecs = {(-6000006, 6000006): 17.57079,
                        (-7000005, 7000005): 30.96456,
                        (-6000005, 6000005): 2.446083,
                        (-6000016, 6000016): 1.668684,
                        (-6000006, 7000005): 0.9958466}
            for pids, ref in refXsecs.items():
                xsec = [x for x in xsecs if x.pid == pids]
                self.assertEqual(len(xsec), 1, msg=str(pids))
                self.assertEqual(xsec[0].info.label, '13 TeV (LO)')
                self.assertAlmostEqual(xsec[0].value.asNumber(fb)/ref, 1., 2,
                                       msg=str(pids))
            # T4 (4.6 TeV) is too heavy to give T4 T4~ above minXsec
            self.assertFalse([x for x in xsecs if x.pid == (-6000026, 6000026)])

            # Check the output file
            with open(tmpfile) as f:
                self.checkLayout(f.read(), os.path.basename(slhafile))
            data = pyslha.readSLHAFile(tmpfile)
            # input blocks are kept
            for block in ['MCHM', 'ULTMIX', 'URTMIX', 'ULBMIX', 'URBMIX',
                          'MASS', 'CALCHEPPAR']:
                self.assertIn(block, data.blocks)
            self.assertAlmostEqual(data.blocks['MCHM'][2], 1000., 5)
            # parameters used by CalcHEP
            par = data.blocks['CALCHEPPAR']
            self.assertAlmostEqual(par[1], 246., 3)  # vev
            self.assertAlmostEqual(par[51], 91.1876, 3)  # MZ
            self.assertAlmostEqual(par[53], 173., 3)  # MT
            # masses
            self.assertAlmostEqual(data.blocks['MASS'][6000006]/1085.2172, 1., 5)
            self.assertAlmostEqual(data.blocks['MASS'][7000005], 1000., 3)
            # decays
            refWidths = {6000006: 29.65807, 6000016: 56.55524,
                         6000005: 20.66074, 7000005: 21.92767,
                         6000026: 1191.694}
            for pid, width in refWidths.items():
                self.assertAlmostEqual(data.decays[pid].totalwidth/width, 1., 3,
                                       msg=str(pid))
            brs = {tuple(sorted(d.ids)): d.br for d in data.decays[6000006].decays}
            self.assertAlmostEqual(brs[(6, 23)], 0.64778, 3)
            self.assertAlmostEqual(brs[(6, 25)], 0.27414, 3)
            self.assertAlmostEqual(brs[(5, 24)], 0.07419, 3)
            self.assertAlmostEqual(brs[(-24, 7000005)], 0.00389, 3)
            brs = {tuple(sorted(d.ids)): d.br for d in data.decays[7000005].decays}
            self.assertAlmostEqual(brs[(6, 24)], 1., 3)
            self.assertAlmostEqual(sum(d.br for d in data.decays[6000016].decays), 1., 3)
        except Exception as e:
            logger.error ( f"check {tmpfile}" )
            raise e
        os.remove(tmpfile)

    def checkLayout(self, text, inputName=None):
        """ check the layout of an SLHA file written by the wrapper: a single
            comment line with the input file (basename), then CALCHEPPAR, MASS,
            other blocks, QNUMBERS, DECAY and XSECTION blocks """

        lines = text.splitlines()
        sections = [l.split()[0].upper() + ("" if not l.upper().startswith("BLOCK")
                                            else " " + l.split()[1].upper())
                    for l in lines if re.match(r"(BLOCK|DECAY|XSECTION)\s", l, re.I)]
        if inputName is not None:
            self.assertEqual(lines[0], f"{calchepWrapper.INPUT_COMMENT}{inputName}")
            first = 1
        else:
            first = 0
        # no other comment before the first block
        firstBlock = next(i for i, l in enumerate(lines) if l.strip() and
                          not l.startswith("#"))
        self.assertFalse([l for l in lines[first:firstBlock] if l.strip()])
        self.assertEqual(sum(l.startswith(calchepWrapper.INPUT_COMMENT) for l in lines),
                         first)
        self.assertEqual(sections[0], "BLOCK CALCHEPPAR")
        self.assertEqual(sections[1], "BLOCK MASS")
        rank = {"BLOCK QNUMBERS": 1, "DECAY": 2, "XSECTION": 3}
        ranks = [rank.get(s, 0) for s in sections[2:]]
        self.assertEqual(ranks, sorted(ranks), msg=str(sections))
        self.assertIn(3, ranks)
        self.assertIn(2, ranks)
        self.assertIn(1, ranks)
        # entries of each BLOCK sorted by their indices
        block, keys = None, []
        for l in lines + ["BLOCK END"]:
            tokens = l.split("#")[0].split()
            if not tokens:
                continue
            if re.match(r"(BLOCK|DECAY|XSECTION)$", tokens[0], re.I):
                self.assertEqual(keys, sorted(keys), msg=f"block {block}")
                block = " ".join(tokens[:2]) if tokens[0].upper() == "BLOCK" else None
                keys = []
            elif block is not None:
                keys.append(tuple(int(t) for t in tokens[:-1]))

    def testStandalone(self):
        """ test the output layout without an input SLHA file """

        tool = getTool()
        if tool is None:
            self.skipTest("calchep2slha is not available")

        fnew = tempfile.mkstemp(suffix=".slha")
        os.close(fnew[0])
        tmpfile = fnew[1]
        try:
            xsecs = tool.run(modelDir, parameters={'vev': 246., 'xi': 0.1},
                             outputFile=tmpfile, sqrts=[13], bsm=['t2', 'X53'])
            with open(tmpfile) as f:
                out = f.read()
            self.checkLayout(out)
            data = pyslha.readSLHAFile(tmpfile)
            self.assertEqual(set(data.decays), {6000006, 7000005})
            self.assertEqual(len(re.findall(r"^XSECTION\s", out, re.M)), len(xsecs))
        except Exception as e:
            logger.error ( f"check {tmpfile}" )
            raise e
        os.remove(tmpfile)

    def testDecays3Body(self):
        """ test the non-resonant 1->3 decays (decays3body). Needs the fix of
            CalcHEP's kin4.c applied by installer.py. The first run compiles all
            1->3 matrix elements of the model (several minutes) """

        tool = getTool()
        if tool is None:
            self.skipTest("calchep2slha is not available")
        if tool.kin4Status() == "unpatched":
            self.skipTest("CalcHEP without the kin4.c fix")

        fnew = tempfile.mkstemp(suffix=".slha")
        os.close(fnew[0])
        tmpfile = fnew[1]
        try:
            tool.run(modelDir, slhaFile=slhafile, outputFile=tmpfile,
                     singleProduction=False, pairProduction=False,
                     decays3body=True)
            data = pyslha.readSLHAFile(tmpfile)
            # total widths: 2-body + non-resonant 1->3
            refWidths = {6000006: 30.3403, 6000016: 57.0678, 6000005: 21.1280,
                         7000005: 22.5416, 6000026: 1326.344}
            for pid, width in refWidths.items():
                self.assertAlmostEqual(data.decays[pid].totalwidth/width, 1., 3,
                                       msg=str(pid))
                self.assertAlmostEqual(sum(d.br for d in data.decays[pid].decays), 1., 3)
            partial = lambda pid, ids: sum(d.br for d in data.decays[pid].decays
                                           if sorted(d.ids) == sorted(ids)) \
                                       * data.decays[pid].totalwidth
            # 2-body partial widths are unchanged
            self.assertAlmostEqual(partial(6000006, [6, 23])/19.2119, 1., 3)
            self.assertAlmostEqual(partial(7000005, [6, 24])/21.9277, 1., 3)
            # 1->3 through an off-shell W (skipped by CalcHEP with VWdecay on)
            # (MadWidth: 0.4383 GeV)
            self.assertAlmostEqual(partial(6000005, [-6, 5, 6])/0.4367, 1., 2)
            self.assertAlmostEqual(partial(7000005, [-5, 6, 6])/0.3403, 1., 2)
            # resonant 1->3 processes must be excluded (kin4.c fix):
            # X53 -> t W+ with t -> b W+, t2 -> t Z with t -> b W+
            self.assertEqual(partial(7000005, [5, 24, 24]), 0.)
            self.assertEqual(partial(6000006, [5, 23, 24]), 0.)
        except Exception as e:
            logger.error ( f"check {tmpfile}" )
            raise e
        os.remove(tmpfile)

    def testUpdateInPlace(self):
        """ test updating an SLHA file in place, twice: the recomputed blocks
            must replace the old ones (no duplicates) """

        tool = getTool()
        if tool is None:
            self.skipTest("calchep2slha is not available")

        fnew = tempfile.mkstemp(suffix=".slha")
        os.close(fnew[0])
        tmpfile = fnew[1]
        shutil.copy(slhafile, tmpfile)
        try:
            xsecs1 = tool.run(modelDir, slhaFile=tmpfile, outputFile=tmpfile,
                              sqrts=[13])
            with open(tmpfile) as f:
                out1 = f.read()
            xsecs2 = tool.run(modelDir, slhaFile=tmpfile, outputFile=tmpfile,
                              sqrts=[13])
            with open(tmpfile) as f:
                out2 = f.read()
            def nLines(pattern, text):
                return len(re.findall(pattern, text, re.MULTILINE | re.IGNORECASE))
            self.assertEqual(len(xsecs1), len(xsecs2))
            self.assertEqual(nLines(r"^XSECTION\s", out1), len(xsecs1))
            self.assertEqual(nLines(r"^XSECTION\s", out2), len(xsecs2))
            self.checkLayout(out2, os.path.basename(tmpfile))
            for pid in [6000006, 6000016, 6000026, 6000005, 7000005]:
                self.assertEqual(nLines(rf"^DECAY\s+{pid}\s", out2), 1, msg=str(pid))
                self.assertEqual(nLines(rf"^BLOCK\s+QNUMBERS\s+{pid}\s", out2), 1,
                                 msg=str(pid))
            self.assertEqual(nLines(r"^BLOCK\s+MCHM\s", out2), 1)
            self.assertEqual(nLines(r"^BLOCK\s+MASS\s", out2), 1)
        except Exception as e:
            logger.error ( f"check {tmpfile}" )
            raise e
        os.remove(tmpfile)


if __name__ == "__main__":
    unittest.main()
