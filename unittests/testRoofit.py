#!/usr/bin/env python3

"""
.. module:: testRoofit
   :synopsis: Test the ROOT/spey-roofit statistical model plumbing.
"""

import os
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, "../")

from smodels.base.physicsUnits import fb
from smodels.experiment.databaseObj import Database
from smodels.experiment.infoObj import Info
from smodels.statistics.basicStats import observed
from smodels.statistics.speyTools import SpeyRetriever
from smodels.statistics.statsTools import CompRetriever


class _GlobalInfo:
    id = "test-roofit"
    lumi = 1. / fb
    regionMappings = {
        "SR1": {"smodels": "SR1", "roofit": "channelA[0]"},
        "SR2": {"smodels": "SR2", "roofit": "channelA[1]"},
        "CR1": {"smodels": None, "roofit": "channelCR"},
    }
    regionSets = {"all": ["SR1", "SR2", "CR1"]}
    statModels = {"all": [("roofit", "model.root")]}
    cachedModels = {"model.root": b"ROOTFILE"}


class _DataSet:
    globalInfo = _GlobalInfo


class RoofitTest(unittest.TestCase):

    def testRegionMappingDefaults(self):
        info = Info()
        regions = info.canonizeRegions({
            "SR1": {"smodels": "SR1", "pyhf": "pyhfChannel"},
            "SR2": {"smodels": "SR2"},
        })
        self.assertEqual(regions["SR1"]["roofit"], "pyhfChannel")
        self.assertEqual(regions["SR2"]["roofit"], "SR2")

    def testCacheRootModelAsBytes(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            with open(os.path.join(tmpdir, "model.root"), "wb") as f:
                f.write(b"ROOTFILE")
            info = Info()
            info.path = os.path.join(tmpdir, "globalInfo.txt")
            info.regionSets = {"all": ["SR1"]}
            info.statModels = {"all": [("full_roofit", "model.root")]}
            info.cacheStatsModels()
            self.assertEqual(info.cachedModels["model.root"], b"ROOTFILE")

    def testForRoofitPassesRootFileToSpey(self):
        kwargs = {}

        def fakeBackend(**kw):
            kwargs.update(kw)
            return "model"

        with patch("smodels.statistics.speyTools.get_backend",
                   return_value=fakeBackend) as getBackend:
            facade = SpeyRetriever.forRoofit("all", _DataSet(),
                                             {"SR1": 2., "SR2": 3.})
        getBackend.assert_called_once_with("root.roofit")
        self.assertEqual(kwargs["analysis"], "test-roofit")
        self.assertEqual(kwargs["signal_yields"], {"channelA": [2., 3.]})
        self.assertTrue(os.path.isfile(kwargs["workspace"]))
        with open(kwargs["workspace"], "rb") as f:
            self.assertEqual(f.read(), b"ROOTFILE")
        self.assertEqual(facade.dataType, "roofit")
        facade.roofitData.cleanup()

    def testRoofitFromUnitTestDatabase(self):
        from smodels.base.model import Model
        from smodels.base.particle import Particle
        from smodels.decomposition import decomposer
        from smodels.matching.theoryPrediction import theoryPredictionsFor
        from smodels.share.models.SMparticles import SMList

        slhaFile = os.path.expanduser(
            "./testFiles/slha/TRA1_2000_500_500.slha")
        db = Database("./dbEXOT201806/", force_load="txt",
                      subpickle=False)
        self.assertEqual(len(db.expResultList), 1)
        expResult = db.expResultList[0]
        self.assertEqual(expResult.globalInfo.id, "ATLAS-EXOT-2018-06")

        zprime = Particle(isSM=False, label="Zprime", pdg=55,
                          eCharge=0, colordim=1, spin=1)
        zprime._isInvisible = False
        xd = Particle(isSM=False, label="MET", pdg=52,
                      eCharge=0, colordim=1, spin=1. / 2.)
        model = Model([zprime, xd, xd.chargeConjugate("MET~")], SMList)
        model.updateParticles(slhaFile)

        topDict = decomposer.decompose(model, sigmacut=0. * fb)
        predictions = theoryPredictionsFor(db, topDict, combinedResults=True)
        self.assertEqual(len(predictions), 1)
        prediction = predictions[0]

        nll = prediction.nll(mu=1.0)
        self.assertAlmostEqual(nll, 19.247954093466973, places=5)

    def testNativeRetrieverDelegates(self):
        sentinel = object()
        with patch.object(SpeyRetriever, "forRoofit",
                          return_value=sentinel) as forRoofit:
            ret = CompRetriever.forRoofit("all", _DataSet(), {"SR1": 1.})
        self.assertIs(ret, sentinel)
        forRoofit.assert_called_once()


if __name__ == "__main__":
    unittest.main()
