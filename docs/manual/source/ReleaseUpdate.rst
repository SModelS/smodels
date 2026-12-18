.. index:: What's New

.. |decomposition| replace:: :doc:`decomposition <Decomposition>`
.. |constraint| replace:: :ref:`constraint <ULconstraint>`
.. |constraints| replace:: :ref:`constraints <ULconstraint>`
.. |runSModelS| replace:: :ref:`runSModelS.py <runSModelS>`
.. |database| replace:: :ref:`database<databaseDefs>`
.. |Database| replace:: :ref:`Database<databaseDefs>`
.. |Fastlim| replace:: :ref:`Fastlim <addingFastlim>`
.. |output| replace:: :ref:`output <smodelsOutput>`
.. |results| replace:: :ref:`experimental results <ExpResult>`
.. |txnames| replace:: :ref:`txnames <TxName>`
.. |EM| replace:: :ref:`EM-type <EMtype>`
.. |UL| replace:: :ref:`UL-type <ULtype>`
.. |EMr| replace:: :ref:`EM-type result <EMtype>`
.. |ULr| replace:: :ref:`UL-type result <ULtype>`
.. |EMrs| replace:: :ref:`EM-type results <EMtype>`
.. |ULrs| replace:: :ref:`UL-type results <ULtype>`
.. |ExpRes| replace:: :ref:`Experimental Result<ExpResult>`
.. |ExpRess| replace:: :ref:`Experimental Results<ExpResult>`
.. |expres| replace:: :ref:`experimental result<ExpResult>`
.. |express| replace:: :ref:`experimental results<ExpResult>`
.. |Dataset| replace:: :ref:`DataSet<DataSet>`
.. |Datasets| replace:: :ref:`DataSets<DataSet>`
.. |dataset| replace:: :ref:`data set<DataSet>`
.. |datasets| replace:: :ref:`data sets<DataSet>`
.. |parameters| replace:: :ref:`parameters file <parameterFile>`
.. |ssigBRe| replace:: :math:`\sum \sigma \times BR \times \epsilon`
.. |Cpp| replace:: :ref:`C++ Interface<Cpp>`



What's New
==========
The major novelties of all releases since v1.0 are as follows:

New in Version 3.3.0:
^^^^^^^^^^^^^^^^^^^^^

**Changes in the code:**

  * Fixed a bug with prefit CLs and upper limit values for `NNs <statistics.html#module-statistics.nnInterface>`_
  * Fixed the Asimov data treatment for `simplified likelihoods <statistics.html#module-statistics.simplifiedLikelihoods>`_ and :ref:`analyses combinations <analysesCombination>`, aligning their CLs and upper limits with the NN treatment. Asimov computers are now cached per evaluation type, ``nll_minA`` is the Asimov nll at mu=0, and the a posteriori convention uses ``mu_hat=0`` and ``nll=nllA``. Results for simplified-likelihood and analysis-combination CLs and upper limits may change slightly
  * Fixed `database.getExpResults <experiment.html#experiment.databaseObj.Database.getExpResults>`_ ( ``txnames = [ ... ]`` ) filter, it got ignored in recent SModelS versions
  * Renamed the pmSigma argument to nnSigma in the `statistical interfaces <statistics.html#module-statistics>`_. nnSigma explicitly denotes the uncertainty from the NN model only, not any other statistical or systematic uncertainty
  * Small build fix for :ref:`resummino <xsecResummino>` adapter if gsl is in non-standard path
  * mu=1e9 added to list of values tried out when bracketing upper limits
  * Phasing out `getLlhds <statistics.html#statistics.analysesCombinations.AnaCombLikelihoodComputer.getLlhds>`_ in favor of `getNLLs <statistics.html#statistics.analysesCombinations.AnaCombLikelihoodComputer.getNLLs>`_
  * A "~" in :ref:`database paths <parameterFilePath>` now expands to $HOME
  * NNAdapter now imported from `hep_olll <https://pypi.org/project/hep-olll/>`_ (pypi)
  * Theory predictions for combined SRs now list only the txnames, topologies and signal cross-section
    entering the combination. This can lead to small changes in the output, but it does not impact
    the r-value

**Changes/additions to the database:**

  * Introduced model type ``full_pyhf`` in `statModels <DatabaseStructure.html#experimental-result-folder>`_
  * NN models in existing analyses:

     * Updated NN models for ATLAS-SUSY-2019-09, ATLAS-SUSY-2019-08, ATLAS-SUSY-2018-04, ATLAS-SUSY-2018-32
     * Changed to NN model with signal uncertainties for ATLAS-SUSY-2018-16
  * |Database| update: new |ULrs| and |EMrs| for vector-like quark (VLQ) topologies (new |txnames| TBB*, TTT*, TXX*, TYY*) from recast in `arXiv:2609.00127 <https://arxiv.org/abs/2609.00127>`_ for ATLAS-SUSY-2016-07, ATLAS-SUSY-2016-14, ATLAS-SUSY-2018-09, ATLAS-SUSY-2018-10, ATLAS-SUSY-2018-22, ATLAS-SUSY-2018-31, CMS-SUS-16-033, CMS-SUS-19-006, CMS-EXO-19-002 and CMS-TOP-18-003 (CMS-EXO-19-002 and CMS-TOP-18-003 are new analyses in v3.3.0)
    -  **NOTE:** for scenarios with VLQs, it is recommended to
    use the "nonaggregated" database add-on addition to "official"

**Changes that do not affect the end user:**

  * First experimental support for roofit via `spey <https://spey.readthedocs.io>`_
  * Updated unit-test reference outputs for the revised Asimov treatment
  * Introduced convenience `theoryprediction.experimentalId <matching.html#matching.theoryPrediction.TheoryPrediction.experimentalId>`_ method
  * In case a text |database| is given, and we have an unpickling error, try repickling (only affecting running in parallel on clusters with text |database|)
  * Started modelMeta to document provenance of stats models
  * Increased verbosity in `determineBrentBracket <statistics.html#statistics.basicStats.determineBrentBracket>`_
  * Small fix in `pyhfInterface.totalYieldsFromSignals <statistics.html#statistics.pyhfInterface.PyhfUpperLimitComputer.totalYieldsFromSignals>`_ debugging method
  * Renamed the pmSigma argument to nnSigma in the `statistical interfaces <statistics.html#module-statistics>`_. nnSigma explicitly denotes the uncertainty from the NN model only, not any other statistical or systematic uncertainty
  * Small build fix for :ref:`resummino <xsecResummino>` adapter if gsl is in non-standard path
  * mu=1e9 added to list of values tried out when bracketing UL
  * Phasing out `getLlhds <statistics.html#statistics.analysesCombinations.AnaCombLikelihoodComputer.getLlhds>`_ in favor of `getNLLs <statistics.html#statistics.analysesCombinations.AnaCombLikelihoodComputer.getNLLs>`_
  * Fixed potential double counting of topologies for overlapping txnames in EM results


New in Version 3.2.1:
^^^^^^^^^^^^^^^^^^^^^

  * Fix in official database pickle causing crashes
  * Renamed 'out-of-repo printer' to `custom printer <OutputDescription.html#custom-printers>`_
  * Custom printers can now also be used with |runSModelS|
  * Recipe for `custom printer <customPrinter.html>`_ added, custom printers also mentioned in OutputDescription
  * Added mechanism to check that printers do not overwrite each other
  * Fix for `printerRegistry <tools.printers.html#module-tools.printers.printerRegistry>`_ in combination with ncpus > 1 multiprocessing and custom printers
  * Renamed types to smodels_types in `base <base.html#module-base>`_ to avoid name clashes
  * Silenced an "unknown solver option 'disp'" warning in scipy
  * Onnx_session_options defined in `runtime <base.html#module-base.base.runtime>`_
  * Disabled telemetry for onnxruntime as it causes problems on some mac os systems
  * Loosened a consistency check on ML models
  * Improved github's live shells for mac OS
  * Bumped up pythia8 from 8317 to 8318
  * Updated authorlist in BANNER

New in Version 3.2.0:
^^^^^^^^^^^^^^^^^^^^^

  * First support for NN surrogate statistical models (ONNX format)
  * Modified the syntax for describing statistical models in the database: in the globalInfo.txt files, the fields datasetOrder, covariance, jsonFiles and jsonFiles_FullLikelihood have been replaced by regionMappings, regionSets and statModels, see `DatabaseStructure <DatabaseStructure.html#experimental-result-folder>`_. Note that this BREAKS BACKWARDS COMPATIBILITY
  * Small fixes in likelihood calculations and `pyhf interface <statistics.html#module-statistics.pyhfInterface>`_
  * Moved all interfaces from .likelihoods to .nlls
  * Changed the |decomposition| algorithm to a lightweight DFS method for improved performance in models with large number of topologies
  * Updated `lheReader <base.html#module-base.lheReader>`_ to properly deal with MG5 LHE files (fixes github issue `#53 <https://github.com/SModelS/smodels/issues/53>`_, see also discussion `#54 <https://github.com/SModelS/smodels/issues/54>`_)
  * Fixed pythia8 paths in automatic downloader
  * Introduced a printer registry for out-of-repo printers
  * |Database| extension (stat models): added ONNX models to ATLAS-SUSY-2018-04, ATLAS-SUSY-2018-16, ATLAS-SUSY-2018-32, ATLAS-SUSY-2019-08, ATLAS-SUSY-2019-09 -- thanks to Humberto Reyes-Gonzalez, Joaquin Iturriza Ramirez and Rafal Maselek for their help
  * |Database| extension (new results): added ATLAS-SUSY-2018-09 (EM), ATLAS-SUSY-2019-02 (TSlepSlep, UL) ATLAS-SUSY-2019-04 (EM), ATLAS-SUSY-2020-27 (UL+EM), CMS-SUS-18-004 (EM), CMS-EXO-19-019 (UL), CMS-SUS-21-008 (UL), CMS-SUS-23-003 (UL) -- thanks to Lucas Heck and Axel Schwingrouber-Mazet for valuable contributions
  * Database now pickles with protocol 5 instead of protocol 4

New in Version 3.1.1:
^^^^^^^^^^^^^^^^^^^^^

  * Added :ref:`final states <finalStates>` information to output
  * Introduced evaluationType to make the statistical calculations more explicit
  * Bumped up pythia8 from 8315 to 8317 (fixes "force" bug)
  * Fixed issues with fortran compilation of nllfast on lxplus (thanks Jonas Wuerzinger for reporting this)
  * Added filter for slogdet warnings (relevant on MacOS)
  * Minor fixes in `slha printer <tools.printers.html#module-tools.printers.slhaPrinter>`_
  * Fixed bug preventing the extended output to be printed
  * Fix for pyslha 3.3.1
  * Small fixes in `slha printer <tools.printers.html#module-tools.printers.slhaPrinter>`_, `pyhf interface <statistics.html#module-statistics.pyhfInterface>`_
  * |Database| extension: ATLAS-SUSY-2019-04 (UL), ATLAS-SUSY-2018-19 (EM), TRV1nunu added to CMS-EXO-20-004, ATLAS-SUSY-2018-22-multibin, ATLAS-SUSY-2018-22, ATLAS-EXOT-2018-06

New in Version 3.1.0:
^^^^^^^^^^^^^^^^^^^^^

  * Introduced :ref:`minmassgapISR <parameterFileMinmassgapISR>` parameter for controlling the mass compression for ISR topologies. WARNING: with the default setting, behavior for ISR topologies differs from previous versions!
  * Improved the syntax of pyhf fields in globalInfo.txt:jsonFiles
  * Small fixes in analyses combinations, better handling exceptions in likelihood computations (we thank Leo Constantin for help with a bug fix concerning failed likelihood computations)
  * Fixed an inconsistency with the upper limits from analysis combinations. analysis-combined ULs may be different by up to ~ 10%
  * Improved way of finding upper limits, UL computations may vary slightly numerically
  * renamed 'expected' flag to an 'evaluationType' enum throughout the code
  * Bumped up pythia8 from 8308 to 8315
  * Bumped up lhapdf used in resummino from 6.5.4 to 6.5.5
  * |Database| extension: ATLAS-EXOT-2018-06 (EM), additional topologies for CMS-EXO-20-004 (EM).
  * Small fixes in |database|: ATLAS-SUSY-2018-14 (UL), ATLAS-SUSY-2018-31 (EM), CMS-SUS-20-004 (UL)
    -- results for these analyses may vary with respect to the previous version!
  * Fixed bug preventing the extended output to be printed
  * Added final states information to output

New in Version 3.0.3.post1:
^^^^^^^^^^^^^^^^^^^^^^^^^^^

  * Tiny fix to setup.py to make smodels/lib/check_fortran_compiler.sh to be packaged

New in Version 3.0.3:
^^^^^^^^^^^^^^^^^^^^^

  * Fixes in build info to prepare for conda-forge
  * Fixed wrong imports, overlooked in refactoring from v2 -> v3
  * Fixed pythia8 autocompile

New in Version 3.0.2:
^^^^^^^^^^^^^^^^^^^^^

  * Small fix in pyhf caching code (results should not change)
  * Fixes with parallelisation of :ref:`resummino cross section <xsecResummino>` computer
  * Tiny fix to allow '#' without subsequent whitespace as comment in text database

New in Version 3.0.1:
^^^^^^^^^^^^^^^^^^^^^

  * Bug fix for printing signal region combination results
  * Replaced algorithm for :ref:`clustering SMS <cluster>` for UL results by a modified minimum spanning tree algorithm
  * Made the :ref:`pyhf backend <parameterFilePyhfbackend>` configurable, see also `pyhfInterface.setBackend <statistics.html#statistics.pyhfInterface.setBackend>`_. WARNING: if backend specified is not found, we now fall back to numpy!

New in Version 3.0.0:
^^^^^^^^^^^^^^^^^^^^^

  * **Extension to general SMS topologies** (no longer restricted to Z\ :sub:`2` symmetric topologies)
  * Large code refactoring
  * Added option for selecting which quantum numbers to be ignored in prompt results (see  the :ref:`ignorePromptQNumbers<erasePrompt>` option in parameters.ini)
  * Added :ref:`outputFormat <parameterFileOutputFormat>` option to parameters.ini to allow for writing the output using the old format (old bracket notation instead of new string representation of SMS)
  * Output for |EMrs| now reports negative log likelihoods, instead of likelihoods
  * Changes in missing topologies (coverage): the grouping of topologies is now done only by final states and ignores the topology structure (see :ref:`missing topologies <finalStateSMS>`)
  * `model.updateParticles <base.html#base.model.Model.updateParticles>`_ and `crossSection.getXsecFromSLHAFile <base.html#base.crossSection.getXsecFromSLHAFile>`_ can now also supply SLHA strings instead of SLHA filenames as argument
  * Z2parity attribute of particles is no longer needed (in :ref:`QNUMBERS blocks <qnumberSLHA>`)
  * `jsonFiles <DatabaseStructure.html#experimental-result-folder>`_ entries in database now allow to specify also pyhf region names and region types (signal or control region)
  * Enabled EMs for control regions to emulate signal leakage to control regions (see :ref:`pyhf Approach <pyhfllhd>`)
  * Introduced signalUncertainty field in the globalInfo.txt files to quantify signal uncertainties for pyhf statistical models (see :ref:`pyhf Approach <pyhfllhd>`)
  * Introduced centralized database dictionary to decrease redundancies in SMS matching (see :ref:`SMS Dictionary <smsDictionary>`)
  * Clustering of SMS for UL results replaced by a (simple) K-means clustering algorithm (see :ref:`Clustering <cluster>`)
  * Changed the lock file mechanism for downloading the database to work with all file systems, fixes `#37 <https://github.com/SModelS/smodels/issues/37>`_
  * Added CITATION.cff file, closes `#38 <https://github.com/SModelS/smodels/issues/38>`_
  * Added smodels-analyses.json in database

  * |Database| extension: added results from 11 ATLAS and 6 CMS analyses (hfm=HistFactory model, cov=covariance matrix for SR combination):

     * results from ATLAS: ATLAS-SUSY-2018-33 (EM), ATLAS-SUSY-2018-16 (EM+hfm), ATLAS-SUSY-2018-13 (EM), ATLAS-SUSY-2018-09 (UL), ATLAS-EXOT-2019-03 (UL), ATLAS-EXOT-2018-48 (UL), ATLAS-EXOT-2018-06 (UL), ATLAS-EXOT-2013-11 (UL)
     * results from CMS: CMS-SUS-21-007 (UL), CMS-EXO-20-008 (UL), CMS-EXO-19-012 (UL), CMS-EXO-16-057 (UL), CMS-EXO-12-059 (UL)
     * EM results from recasts: ATLAS-SUSY-2019-08 (MA5), ATLAS-SUSY-2018-42 (`LLP repo <https://github.com/llprecasting/recastingCodes/tree/main/HSCPs/ATLAS-SUSY-2018-42>`_), ATLAS-SUSY-2018-22 (CM2), CMS-EXO-20-004 (`MonoXSMS <https://doi.org/10.5281/zenodo.13324003>`_)


    Note that the 4 ATLAS-EXOT and 5 CMS-EXO analyses above are resonance searches, while ATLAS-SUSY-2018-13 is an RPV SUSY search. These 10 analyses can only be treated with the new graph-based topology description of SModelS v3.


New in Version 2.3.3:
^^^^^^^^^^^^^^^^^^^^^

  * added :ref:`resummino cross section <xsecResummino>` computer
  * fixed bug in computation of error on muhat, for `pyhf likelihoods <tools.html#tools.pyhfInterface.PyhfUpperLimitComputer.lmax>`_
    (affects mostly the numpy backend)
  * small change in initialisation of gradient descent method for computation of
    `combined mu_hat <tools.html#tools.analysesCombinations.AnaCombLikelihoodComputer.lmax>`_, to increate robustness of method

New in Version 2.3.2:
^^^^^^^^^^^^^^^^^^^^^

  * fixed bug in initialisation of :ref:`analyses combination <analysesCombination>`
  * added smodels version to output of "txt" printer

New in Version 2.3.1:
^^^^^^^^^^^^^^^^^^^^^

  * fixed bug for reading :ref:`QNUMBERS blocks <qnumberSLHA>` from SLHA files
  * small fixes in how pythia6 and pythia8 are built
  * small fix in truncated Gaussian llhd experimental feature
  * small fix in computation of combined upper limits
  * combinationmatrices are now forced to be symmetric
  * added isCombinableWith method also for CombinedDataSets
  * added a recipe for how to use a `combinations matrix <combinationsmatrix.html>`_
  * `runtime.nCPUs() <tools.html#tools.runtime.nCPUs>`_ now returns number of available CPUs, not all CPUs
  * :ref:`xsecComputer <xsecCalc>` now has --tempdir option
  * StatsComputer now has `CLs <tools.html#tools.statsTools.StatsComputer.CLs>`_ method
  * changed default prompt width from 1e-8 to 1e-11 GeV in code

New in Version 2.3.0:
^^^^^^^^^^^^^^^^^^^^^

  * fixed bug for an LHE input only with anti-particles
  * fixed error that truncated signal yields when computing expected upper limits
  * added minMass parameter for setting a minimum mass threshold for BSM masses
  * fixed C++ interface to work with python 3.11
  * bumped up pythia8 from 8.307 to 8.308
  * SModelS can now track inter-analyses combinability at the level of whole `analyses <experiment.html#experiment.expResultObj.ExpResult.isCombinableWith>`_ as well as individual `signal regions <experiment.html#experiment.datasetObj.DataSet.isCombinableWith>`_
  * added support for :ref:`SLv2 <SLV2>` (Gaussian with a skew), arXiv:1809.05548
  * refactored the statistics modules
  * introduced "full_llhds" database add-on (see :ref:`parameter.ini file <parameterFileDatabase>`)
  * |database| extension, added new results from 6 ATLAS and 4 CMS analyses (hfm=HistFactory model, cov=covariance matrix for SR combination):

     * results from ATLAS: ATLAS-SUSY-2018-05 (UL,EM+hfm), ATLAS-SUSY-2018-32 (EM+hfm), ATLAS-SUSY-2018-41 (EM+cov, updated), ATLAS-SUSY-2018-42 (UL,EM), ATLAS-SUSY-2019-02 (UL,EM+cov), ATLAS-SUSY-2013-12 (8TeV, EM)
     * results from CMS: CMS-SUS-19-010 (UL), CMS-SUS-20-004 (UL,EM), CMS-SUS-21-002 (UL,EM+cov)
     * added expected ULs to CMS-SUS-19-009

New in Version 2.2.1:
^^^^^^^^^^^^^^^^^^^^^

  * fixes in :ref:`analyses combinations <analysesCombination>`, simplified and pyhf :ref:`likelihoods <likelihoodCalc>`
  * small fixes for python 3.10
  * bumped up pythia8 from 8.306 to 8.307
  * included :ref:`example on how to plot likelihoods from analysis combination  <Examples>`
  * small bug fix for particle addition

New in Version 2.2.0.post1:
^^^^^^^^^^^^^^^^^^^^^^^^^^^

  * removed dependency on importlib.metadata to make it work with python <= 3.7

New in Version 2.2.0:
^^^^^^^^^^^^^^^^^^^^^

  * Introduced (user-defined) :ref:`combinations of analyses <analysesCombination>`
  * Changed expected limits computed with pyhf from post-fit to pre-fit
  * A few smaller changes around expected likelihoods and limits
  * Changed default value of :ref:`promptWidth parameter <parameterFileModel>` from 1e-8 to 1e-11 GeV
  * Allow :ref:`ncpus <parameterFileNcpus>` to take on zero and negative values in
    ini file [meaning use all but this (absolute) number of CPU cores]
  * Notion of "nonaggregated" databases introduced
  * Small fixes in the :ref:`Howto's <Examples>`
  * Updates in references.bib, installation notes
  * More small fixes in unit tests
  * |Database| extension, added new results from 4 ATLAS and 11 CMS analyses:

     * results from ATLAS: ATLAS-SUSY-2018-08 (UL+EM), ATLAS-SUSY-2018-40 (UL+EM), ATLAS-SUSY-2018-41 (UL+EM), ATLAS-SUSY-2019-09 (UL+EM, full likelihood)
     * results from CMS: CMS-SUS-16-050 (EM), CMS-SUS-18-004 (UL), CMS-SUS-18-007 (UL), CMS-SUS-19-008 (UL), CMS-SUS-19-011 (UL), CMS-SUS-19-013 (UL), CMS-SUS-20-001 (UL), CMS-SUS-20-002 (UL)
     * recast with MadAnalysis5: CMS-SUS-16-039 (EM), CMS-SUS-16-048 (EM), CMS-SUS-19-006 (EM); all incl. covariance matrices

New in Version 2.1.1:
^^^^^^^^^^^^^^^^^^^^^

  * Caching weight matrix in simplified :ref:`likelihoods <likelihoodCalc>`
  * Notion of "debug" databases introduced
  * Introduced :ref:`reportAllSRs <parameterFileReportAllSRs>` option
  * Tiny fix in mybinder link (see https://pypi.org/project/smodels/)
  * Small fixes in unit tests
  * Improved truncated Gaussians in likelihoodsFromLimits (but kept as experimental feature)
  * Experimental features can now be turned on via ini file

New in Version 2.1.0:
^^^^^^^^^^^^^^^^^^^^^

  * Ability to merge :ref:`Databases <parameterFileDatabase>` using '+' as a delimiter: "latest_fastlim" and "official_fastlim" are now written as "latest+fastlim", and "official+fastlim".
  * useSuperseded flag in `getExpResults  <experiment.html#experiment.databaseObj.Database.getExpResults>`_ is marked as deprecated, as we now just put superseded results in separate database
  * |Datasets| now have an `.isCombinableWith <experiment.html#experiment.datasetObj.DataSet.isCombinableWith>`_ function
  * Slightly extended output of :ref:`summary printer <parameterFileSummaryprinter>`
  * Added scan summary (:ref:`summary.txt <scanSummary>`) when running over multiple files
  * Added :ref:`expandedOutput <parameterFileSLHAprinter>` option to slha-printer
  * :ref:`Output <outputDescription>` for efficiency-map results now reports :ref:`L, L_max and L_SM <likelihoodCalc>`
  * The :ref:`likelihood <likelihoodCalc>` is now maximized only for positive values of the signal strength
    in the computation of L_max
  * Pythia8 version in :ref:`xsecComputer <xsecCalc>` updated from 8226 to 8306
  * Improved :ref:`interactive plots <interactivePlots>`
  * |Database| updated with results from 5 new ATLAS and 1 new CMS analyses: CMS-EXO-19-010 (disappearing tracks) UL,  ATLAS-SUSY-2016-08 (displaced leptons) EM,      ATLAS-SUSY-2018-10 (1l+jets) UL+EM, ATLAS-SUSY-2018-12 (0l+jets) UL+EM, ATLAS-SUSY-2018-22 (0l+jets) UL+EM, ATLAS-SUSY-2018-23 (EWino, WH) UL
  * added EM results for  ATLAS-SUSY-2017-03 (EWino, WZ), ATLAS-SUSY-2018-06 (EWino, WZ),  ATLAS-SUSY-2018-14 (sleptons),  CMS-SUSY-14-021 (stops)
  * created and added THSCPM10 and THSCPM11 EMs for ATLAS-SUSY-2016-32;
  * replaced some 8 TeV ATLAS conf notes with the published results:   (ATLAS-CONF-2013-007 -> ATLAS-SUSY-2013-09, ATLAS-CONF-2013-061 -> ATLAS-SUSY-2013-18, ATLAS-CONF-2013-089  -> ATLAS-SUSY-2013-20)
  * corrected off-shell regions of some existing |EMrs| (in three 13 TeV and eigth 8 TeV analyses).


New in Version 2.0.0:
^^^^^^^^^^^^^^^^^^^^^

  * Introduction of :ref:`particle class <particleClass>`
  * Introduction of model class (see :ref:`Basic Input <basicInput>`)
  * Input model can now be defined by an SLHA file with :ref:`QNUMBERS blocks <qnumberSLHA>`
  * Unified treatment of SLHA and LHE input files (see :ref:`decomposer <decomp>` and :ref:`LHE-reader <lhereader>`)
  * :ref:`Decomposition <decomposition>`  and |ExpRess| can now handle lifetime dependent results
  * Added :ref:`field "type" <txnameFile>` to the experimental results in the database
  * Added (optional) :ref:`field "intermediateState" <txnameFile>` to the experimental results in the database
  * Inclusive branches can now describe inclusive vertices
  * Added possibility for analysis specific detector size
  * New :ref:`missing topologies <topCoverage>` algorithm and output
  * Added "latest" and "latest_fastlim" :ref:`Database <parameterFileDatabase>` abbreviations
  * Added support for central database server
  * Small bug fix in :ref:`likelihood computation <likelihoodCalc>`
  * Small fix due to an API change in pyhf 0.6
  * Changes in output: :ref:`width values added <pyOut>`, :ref:`coverage groups <coverageGroups>` and others (see :ref:`output description <outputDescription>` for details)
  * Added option for signal strength multipliers in :ref:`cross section calculator <xsecCalc>`
  * Small bug fixes in :ref:`models <basicInput>`



New in Version 1.2.4:
^^^^^^^^^^^^^^^^^^^^^
  * Added pyhf support
  * Pickle path bug fix
  * Bug fix for parallel xseccomputers
  * Introduced the SMODELS_CACHEDIR environment variable to allow for a different
    location of the cached database file
  * Fixed dataId bug in datasets

New in Version 1.2.3:
^^^^^^^^^^^^^^^^^^^^^
  * |Database| updated with results from more than 20 new analyses
  * Server for databases is now smodels.github.io, not smodels.hephy.at
  * Small bug fix for displaced topologies
  * Small fix in slha printer, r_expected was r_observed
  * :ref:`Downloaded database files <parameterFilePath>` now stored in $HOME/.cache/smodels

New in Version 1.2.2:
^^^^^^^^^^^^^^^^^^^^^

  * Updated official |database|, added T3GQ eff maps and a few ATLAS 13 TeV results, see `github database release page <https://github.com/SModelS/smodels-database-release/releases>`_
  * Database "official" now refers to a database without fastlim results, "official_fastlim", to the official database *with* fastlim
  * List displaced signatures in :ref:`missing topologies <topCoverage>`
  * Improved description about lifetime reweighting in doc
  * Fix in cluster for asymmetric masses
  * Small improvements in the :ref:`interactive plots tool <interactivePlots>`

New in Version 1.2.1:
^^^^^^^^^^^^^^^^^^^^^

  * Fix in particleNames.py for non-MSSM models
  * Fixed the `marginalize <marginalize.html>`_ recipe
  * Fixed the T2bbWWoff 44 signal regions plots in `ConfrontPredictions <ConfrontPredictions.html>`_  in manual

New in Version 1.2.0:
^^^^^^^^^^^^^^^^^^^^^

  * Decomposition and experimental results can include
    non-MET BSM final states (e.g. heavy stable charged particles)
  * Added lifetime reweighting at |decomposition| for meta-stable particles
  * Added finalState property for Elements
  * Introduction of :ref:`inclusive simplified models <inclusiveSMS>`
  * Inclusion of HSCP and R-hadron results in the database

New in Version 1.1.3:
^^^^^^^^^^^^^^^^^^^^^

  * Support for :ref:`covariance matrices <combineSRs>` and combination of signal regions (see :ref:`combineSR <parameterFileCombineSRs>` in |parameters|)
  * New plotting tool added to smodelsTools (see :ref:`Interactive Plots Maker <interactivePlots>`)
  * Path to particles.py can now be specified in parameters.ini file (see :ref:`model <parameterFileModel>` in |parameters|)
  * Wildcards allowed when selecting analyses, datasets, txnames (see :ref:`analyses <parameterFileAnalyses>`, :ref:`txnames <parameterFileTxnames>` and :ref:`dataselector <parameterFileDataselector>`  in |parameters|)
  * Option to show individual contribution from topologies to total theory prediction (see :ref:`addTxWeights <parameterFileAddTxWeights>` in |parameters|)
  * URLs are allowed as database paths (see :ref:`path <parameterFilePath>` in |parameters|)
  * Python default changed from python2 to python3
  * Fixed lastUpdate bug, now giving correct date
  * Changes in pickling (e.g. subpickling, removing redundant zeroes)
  * Added fixpermissions to smodelsTools.py, for system-wide installs (see :ref:`Files Permissions Fixer <permissionsFixer>`)
  * Fixed small issue with pair production of even particles
  * Moved the :ref:`code documentation <CodeDocs>` to the manual
  * Added :ref:`option for installing <phenoInstallation>` within the source folder


New in Version 1.1.2:
^^^^^^^^^^^^^^^^^^^^^

  * Database update only, the code is the same as v1.1.1

New in Version 1.1.1:
^^^^^^^^^^^^^^^^^^^^^

  * |Cpp|
  * Support for pythia8 (see :ref:`Cross Section Calculator <xsecCalc>`)
  * Improved binary database
  * Automated SLHA and LHE file detection
  * Fix and improvements for missing topologies
  * Added SLHA-type output
  * Small improvements in interpolation and clustering


New in Version 1.1.0:
^^^^^^^^^^^^^^^^^^^^^

  * The inclusion of efficiency maps (see |EMrs|)
  * A new and more flexible database format (see :ref:`Database structure <databaseStruct>`)
  * Inclusion of likelihood and :math:`\chi^2` calculation for |EMrs|
    (see :ref:`likelihood calculation <likelihoodCalc>`)
  * Extended information on the :ref:`topology coverage <topCoverage>`
  * Inclusion of a database broswer tool for easy access to the information
    stored in the database (see :ref:`database browser <databaseBrowser>`)
  * The database now supports also a more efficient :ref:`binary format <databasePickle>`
  * Performance improvement for the |decomposition| of the input model
  * Inclusion of new simplified results to the |database| (including a few 13 TeV results)
  * |Fastlim| efficiency maps can now also be used in SModelS
