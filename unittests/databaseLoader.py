#!/usr/bin/env python3

"""
.. module:: databaseLoader
   :synopsis: When running the complete test suite, we need to
              load the database only once

.. moduleauthor:: Wolfgang Waltenberger <wolfgang.waltenberger@gmail.com>

"""

import sys
sys.path.insert(0,"../")
from smodels.experiment.databaseObj import Database

# dbpath = "./database"
# dbpath = "../../smodels-database"
dbpath = "unittest"

dbpathextra = "unittestextra"
# dbpathextra = "./database_extra"
dbpathtiny = "unittesttiny"
# dbpathtiny = "./tinydb/"

database = Database( dbpath)

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--database", default=dbpath)
    database = Database ( parser.parse_args().database )
    print ( database )
