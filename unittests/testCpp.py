#!/usr/bin/env python3

"""
.. module:: testCpp
   :synopsis: Tests the C++ interface

.. moduleauthor:: Wolfgang Waltenberger <wolfgang.waltenberger@gmail.com>

"""

import sys
sys.path.insert(0,"../")
from smodels.base.smodelsLogging import setLogLevel
setLogLevel ( "error" )

import unittest
if sys.version[0]=="2":
    import commands as CMD
else:
    import subprocess as CMD

class CppTest(unittest.TestCase):
    def compile(self):
        """ compile the C++ interface """
        cmd = "cd ../cpp; make"
        a = CMD.getoutput ( cmd ).split("\n" )
        ## now check if "done" appears in the last line
        if "done" not in a[-1] and "done" not in a[-2]:
            print ( f"[testCpp] keyword 'done' missing in output:\n{a}" )
        self.assertTrue ( "done" in a[-1] or "done" in a[-2] )

    def writeOutput(self ):
        """ write the default output. will *define* the unit test. """
        f=open("default_cpp.txt","w" )
        cmd = "cd ../cpp; ./run"
        a = CMD.getoutput(cmd)
        f.write ( a )
        f.close()

    def writeIni(self, dbpath ):
        """ write the ini file """
        templf = open ( "../cpp/template.ini", "rt" )
        templines = templf.readlines()
        templf.close()
        if "database" in dbpath and "https" not in dbpath:
                dbpath = f"../unittests/{dbpath}"
        parmf = open ( "../cpp/parameters.ini", "wt" )
        for line in templines:
            parmf.write ( line.replace ( "@@DBPATH@@", dbpath ) )
        parmf.close()

    def writeDebug ( self, txt ):
        """ write debugging file """
        print ( "test failed. writing output to testCpp.dbg" )
        f=open("testCpp.dbg","w")
        for i in txt:
            f.write ( f"{i}\n" )
        f.close()

    def normalizeUnits(self, line : str) -> str:
        """ convert every "<number> [<unit>]" in line to a canonical unit
        (fb for cross sections, GeV for energies), so that lines
        differing only by the choice of units compare as equal """
        import re
        from smodels.base import physicsUnits

        def convert(match):
            value, unitName = match.group(1), match.group(2)
            unit = getattr(physicsUnits, unitName, None)
            if unit is None:
                return match.group(0)
            quantity = float(value) * unit
            for canonical, name in [(physicsUnits.fb, "fb"),
                                    (physicsUnits.GeV, "GeV")]:
                try:
                    return f"{quantity.asNumber(canonical):.6E} [{name}]"
                except Exception:
                    continue
            return match.group(0)

        number = r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)"
        return re.sub(number + r"\s*\[\s*([A-Za-z]+)\s*\]", convert, line)

    def runExample(self):
        """ now run the example """
        from databaseLoader import dbpath
        self.writeIni ( dbpath )
        cmd = "cd ../cpp; ./run"
        l = CMD.getoutput(cmd)
        verbose = False
        if verbose:
            print ( l )
        l = l[l.find('Input status'):]
        la = l.split("\n")
        a = [ x.strip() for x in la  if x.strip() and x.strip()[0] != '#'
             and 'WARNING' not in x and 'INFO' not in x]
        with open("default_cpp.txt","r" ) as f:
            l = f.read()
            l = l[l.find('Input status'):]
            lb = l.split("\n")
            b = [ x.strip() for x in lb  if x.strip() and x.strip()[0] != '#'
                 and 'WARNING' not in x and 'INFO' not in x]
        ## convert all "value [unit]" pairs to common units, so that
        ## e.g. "1.72E+00 [fb]" and "1.72E-03 [pb]" compare as equal
        a = [ self.normalizeUnits(x) for x in a ]
        b = [ self.normalizeUnits(y) for y in b ]
        if len(a) != len(b):
            print ( "Files have different lengths" )
            self.writeDebug( a )
        self.assertEqual(len(a), len(b))
        for linenr,(x,y) in enumerate(zip(a,b)):
            if x == y:
                continue
            xvals = [v.strip() for v in x.split()]
            yvals = [v.strip() for v in y.split()]
            if len(xvals) != len(yvals):
                self.writeDebug( a )
            self.assertEqual(len(xvals), len(yvals), f"Lines:\n {x} and \n {y} \n differ")
            for i,xv in enumerate(xvals):
                yv = yvals[i]
                if "=======" in xv and "=======" in yv:
                    continue
                try:
                    yv = eval(yv)
                    xv = eval(xv)
                except:
                    pass
                if isinstance(yv,float) and isinstance(xv,float):
                    if abs(xv)<1e-10 and abs(yv)<1e-10: ## tiny llhds are ok
                        yv=xv
                    dlt = abs ( ( xv - yv ) / (xv + yv) )
                    if abs(dlt)>.1:
                        self.writeDebug( a )
                    self.assertAlmostEqual( dlt, 0., 1 )
                else:
                    if xv != yv:
                        print ( f"Error in line #{int(linenr + 1)}:\n{x} (your version) vs\n{y} (official version)" )
                        self.writeDebug( a )
                    self.assertEqual(xv, yv)
        ## reset parameter.ini file
        self.writeIni ( "unittest" )

    def testRun(self):
        self.compile()
        #self.writeOutput()
        self.runExample()

if __name__ == "__main__":
    unittest.main()
