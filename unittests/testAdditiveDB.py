#!/usr/bin/env python3

"""
.. module:: testAdditiveDB
   :synopsis: performs tests with adding databases

.. moduleauthor:: Wolfgang Waltenberger <wolfgang.waltenberger@gmail.com>

"""

import sys
sys.path.insert(0,"../")
from smodels.experiment.databaseObj import Database
import unittest

class AdditiveDBTest(unittest.TestCase):
    # use different logging config for the unit tests.
    import logging.config
    logging.config.fileConfig( "./logging.conf" )
    from smodels.base.smodelsLogging import logger

    def testAddingSubset(self):
        """ tests adding same dataset """
        from databaseLoader import dbpath, database, dbpathtiny
        # db1 = Database ( "./database/" )
        db1 = database
        ## tinydb has an overlap with database
        db2 = Database ( f"{dbpathtiny}+{dbpath}" )
        self.assertTrue ( len(db2.expResultList)-1 == len(db1.expResultList) )
        tx1, tx2 = [], []
        for er1, er2 in zip ( db1.expResultList, db2.expResultList ):
            tx1.append ( er1.getTxNames() )
            tx2.append ( er2.getTxNames() )
        self.assertTrue ( len(tx1) == len(tx2) )

    def testEmptyResult(self):
        """ checks if empty result stays in """
        from databaseLoader import dbpathtiny
        db = Database ( dbpathtiny )
        ers_tot = db.expResultList
        ers = db.getExpResults()
        nres = len(ers)
        if nres != 2:
            print ( f"[testAdditiveDB] number of results in tinydb is {nres}: {[ x.globalInfo.id for x in ers ]}" )
        self.assertTrue ( nres==2 )

    def testKeepEmptyDatasetsFlag(self):
        """ tests keepEmptyDatasets flag in getExpResults """
        from databaseLoader import database
        # Filter to a txname that does not exist: datasets become empty after filtering.
        res_keep = database.getExpResults(analysisIDs='CMS-PAS-SUS-15-002',
                                          txnames='TDoesNotExist',
                                          keepEmptyDatasets=True)
        self.assertEqual(len(res_keep), 1)
        self.assertEqual(res_keep[0].getTxNames(), [])
        # Default behavior should be the same as keepEmptyDatasets=True
        res_default = database.getExpResults(analysisIDs='CMS-PAS-SUS-15-002',
                                             txnames='TDoesNotExist')
        self.assertEqual(len(res_default), 1)
        self.assertEqual(res_default[0].getTxNames(), [])

        # When dropping empty datasets/analyses, the filtered-out result should disappear.
        res_drop = database.getExpResults(analysisIDs='CMS-PAS-SUS-15-002',
                                          txnames='TDoesNotExist',
                                          keepEmptyDatasets=False)
        self.assertEqual(res_drop, [])

    def testAddingTxname(self):
        """ tests adding same dataset """
        sel = "CMS-PAS-SUS-15-002"
        tx1, tx2 = [], []
        from databaseLoader import dbpath, database
        db1 = database
        # db1 = Database ( "./database/" )
        for er1 in db1.expResultList: 
            if er1.globalInfo.id == sel:
                tx1.append ( er1.getTxNames() )
        tx1 = tx1[0]
        db2 = Database ( f"{dbpath}+./dbadd1/" ) ## adds a t1 txname
        self.assertTrue ( len(db2.expResultList) == len(db1.expResultList) )
        for er2 in db2.expResultList:
            if er2.globalInfo.id == sel:
                tx2.append ( er2.getTxNames() )
        tx2 = tx2[0]
        self.assertTrue ( len(tx2) == len(tx1)+1 )

    def testAddingDataset(self):
        """ tests adding a dataset """
        sel = "CMS-SUS-13-012"
        tx1, tx2 = [], []
        db1 = Database ( "./database/" )
        for er1 in db1.expResultList: 
            if er1.globalInfo.id == sel:
                tx1.append ( er1.getTxNames() )
        tx1 = tx1[0]
        db2 = Database ( "./database/+./dbadd1/" ) ## adds a t1 txname
        self.assertTrue ( len(db2.expResultList) == len(db1.expResultList) )
        db2.selectExpResults( analysisIDs = sel )
        for er2 in db2.expResultList:
            tx2.append ( er2.getTxNames() )
        tx2 = tx2[0]
        db2 = Database ( "./database/+./dbadd1/" ) ## adds a t1 txname
        self.assertTrue ( len(tx2) == len(tx1)+5 )

if __name__ == "__main__":
    unittest.main()
