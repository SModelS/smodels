#!/usr/bin/env python3

"""
.. module:: statsTools
   :synopsis: a module that contains the class responsible for
              all statistical computations. Designed to
              eventually become simply a frontend for spey

.. moduleauthor:: Wolfgang Waltenberger <wolfgang.waltenberger@gmail.com>

"""

__all__ = [ "StatsComputer", "getCompRetrieverModule" ]

from typing import List, Union, Dict, Optional
from smodels.statistics.exceptions import SModelSStatisticsError as SModelSError
from smodels.base.smodelsLogging import logger
from smodels.base.physicsUnits import fb, UnitLumi, UnitXSec
from smodels.statistics.simplifiedLikelihoods import SLUpperLimitComputer, SLData
from smodels.statistics.pyhfInterface import PyhfData, PyhfUpperLimitComputer
from smodels.statistics.nnInterface import NNData, NNUpperLimitComputer
from smodels.statistics.basicStats import observed, apriori, NllEvalType, exponentiateNLL
from smodels.statistics.truncatedGaussians import TruncatedGaussians
from smodels.statistics.analysesCombinations import AnaCombLikelihoodComputer
from smodels.base.physicsUnits import UnitXSec
from smodels.tools.caching import lru_cache,roundCache,mu_digits
from smodels.experiment.datasetObj import DataSet, CombinedDataSet
from smodels.base.runtime import _deltas_rel_default
import numpy as np



def getCompRetrieverModule() -> type:
    """ very single convenience function to centralize
    switching between our stats code and spey. """
    from smodels.base import runtime
    if runtime._experimental["spey"]:
        from smodels.statistics.speyTools import SpeyRetriever as CompRetriever
        return CompRetriever
    else:
        from smodels.statistics.statsTools import CompRetriever
        return CompRetriever

class CompRetriever:
    """ simple class that retrieves and constructs the sub computers required by StatsComputer """


    @classmethod
    def forUpperLimit( cls, datasetPrediction) -> 'SimpleUpperLimitComputer':
        """ get a sub computer for an upper limit result.

        :param dataset: DataSet object

        :returns: a sub computer
        """

        computer = SimpleUpperLimitComputer(datasetPrediction)
        return computer

    @classmethod
    def forSingleBin( cls, regionSet : str, dataset : DataSet, nsigDict : dict,
                      deltas_rel : Union[None,float] = None,
                      lumi : Optional[UnitLumi]=None ) ->  SLUpperLimitComputer:
        """ get a sub computer for an efficiency map (single bin).

        :param dataset: DataSet object
        :param regionSet: the regionSet defining the SRs for which to construct the computer
        :param nsigDict: Dictionary of signal events for each SR
        :param deltas_rel: Relative uncertainty for the signal

        :returns: a sub computer
        """

        if deltas_rel is None:
            deltas_rel = _deltas_rel_default

        if regionSet != dataset.getID():
            logger.error ( f"regionSet {regionSet} does not match dataset id {dataset.getID()}" )
            raise SModelSError ( f"regionSet {regionSet} does not match dataset id {dataset.getID()}" )
        modelname = f"{dataset.globalInfo.id}:{regionSet}"
        data = SLData( dataset.dataInfo.observedN, dataset.dataInfo.expectedBG,
                     dataset.dataInfo.bgError**2, deltas_rel = deltas_rel,
                     nsignal = list(nsigDict.values()), lumi = lumi,
                     name = modelname, regionSet = regionSet )
        # Set limits from dataInfo to be used as default (if nSigma = 0)
        data.expectedUpperLimit = getattr(dataset.dataInfo, "expectedUpperLimit", None)
        data.upperLimit = getattr(dataset.dataInfo, "upperLimit", None)
        computer = SLUpperLimitComputer ( data )
        computer.allowNegativeSignals = False
        return computer

    @classmethod
    def forTruncatedGaussian(cls, datasetPrediction: object, corr : float =0.6, 
                             regionSet : Union[None,str] = None ) -> Union[None,TruncatedGaussians]:
        """ get a sub computer for truncated gaussians
        :param datasetPrediction: DataSetPrediction object (for an upper limit result)
        :param corr: correction factor: \
                ULexp_mod = ULexp / (1. - corr*((ULobs-ULexp)/(ULobs+ULexp))) \
                a factor of corr = 0.6 is proposed.
        :returns: a TruncatedGaussians sub computer, or None if it cannot be built
        """


        # marked as experimental feature
        dataset = datasetPrediction.dataset
        avgSMS = datasetPrediction.averageSMS
        xsec = datasetPrediction.xsection
        if avgSMS is None:
            logger.error( f"dataset prediction for {dataset.globalInfo.id} has no average SMS! why??" )
            return None
        if xsec is None or xsec.asNumber(fb) <= 0.:
            return None

        eul = dataset.getUpperLimitFor(sms=avgSMS,
                    txnames=datasetPrediction.txnames, evaluationType=apriori )
        ul = dataset.getUpperLimitFor(sms=avgSMS,
                    txnames=datasetPrediction.txnames, evaluationType=observed )
        if eul is None or ul is None:
            return None
        kwargs = { "upperLimitOnMu": float((ul/xsec).asNumber()),
                    "expectedUpperLimitOnMu": float((eul/xsec).asNumber()),
                    "corr": corr }
        computer = TruncatedGaussians ( **kwargs )
        computer.regionSet = regionSet
        return computer

    @classmethod
    def forMultiBinSL(cls,regionSet : str, dataset: CombinedDataSet, nsigDict: dict,
                      deltas_rel : Union[None,float] = None  ) -> SLUpperLimitComputer:
        """ get a subcomputer for simplified likelihood sr-combination.

        :param dataset: CombinedDataSet object
        :param regionSet: the regionSet defining the SRs for which to construct the computer
        :param nsigDict: Dictionary of signal events for each SR
        :param deltas_rel: Relative uncertainty for the signal

        :returns: a subcomputer
        """

        if deltas_rel is None:
            deltas_rel = _deltas_rel_default

        if regionSet not in dataset.globalInfo.statModels:
            raise SModelSError( f"{regionSet} not in statModels in {dataset.globalInfo.id}" )
        covs = dataset.globalInfo.cachedModels
        type_n_models = dataset.globalInfo.statModels[regionSet]
        mtype,covname = type_n_models[0] # get first statistical model
        if mtype != "sl":
            raise SModelSError(f"expected sl but got {mtype} for type of stats model in {dataset.globalInfo.id}")

        srList = dataset.globalInfo.regionSets[regionSet]
        cov = covs[covname]
        if not isinstance(cov, list):
            logger.error(f"covariance field has wrong type: {type(cov)} in {dataset.globalInfo.id}")
            raise SModelSError(f"covariance field has wrong type: {type(cov)} in {dataset.globalInfo.id}")
        if len(cov) == 0:
            logger.error(f"covariance matrix has length {len(cov)} but regionSet {regionSet} has {len(srList)} signal regions in {dataset.globalInfo.id}")
            raise SModelSError(f"covariance matrix has length {len(cov)} but regionSet {regionSet} has {len(srList)} signal regions in {dataset.globalInfo.id}")

        # Collect relevant data:
        nobs = []
        bg = []
        nsig = []
        third_momenta = []
        for sr in srList:
            ds = dataset.getDataSet(sr)
            if ds is None:
                raise SModelSError(f"SR {sr} defined in regionSet {regionSet} not found in dataset {dataset.globalInfo.id}")
            nobs.append(ds.dataInfo.observedN)
            bg.append(ds.dataInfo.expectedBG)
            nsig.append(nsigDict.get(sr, 0.0))
            third_momenta.append(getattr(ds.dataInfo, "thirdMoment", None ))

        c = third_momenta.count ( None )
        if c > 0:
            if c < len(third_momenta):
                logger.warning ( f"third momenta given for some but not all signal regions in {dataset.globalInfo.id}" )
            third_momenta = None

        objName = f"{ds.globalInfo.id}:{covname}"
        data = SLData( nobs, bg, cov, third_moment=third_momenta,
                     nsignal = nsig,
                     deltas_rel = deltas_rel, lumi=dataset.getLumi(),
                     name = objName, regionSet = regionSet )
        computer = SLUpperLimitComputer ( data )
        computer.allowNegativeSignals = False
        return computer

    @classmethod
    def forNNs(cls, regionSet : str, dataset: CombinedDataSet, nsigDict: dict ) -> NNUpperLimitComputer:
        """ get a sub computer for an NN combination.

        :param regionSet: the regionSet defining the SRs for which to construct the computer
        :param dataset: CombinedDataSet object
        :param nsigDict: Dictionary of signal events for each SR

        :returns: a sub computer
        """
        globalInfo = dataset.globalInfo
        labelToONNX = {}
        regionMappings = globalInfo.regionMappings

        for sr in globalInfo.regionSets[regionSet]:
            if sr not in regionMappings:
                logger.error ( f"SR {sr} defined in regionSet {regionSet} not found in regionMappings for dataset {dataset.globalInfo.id}" )
                raise SModelSError ( f"SR {sr} defined in regionSet {regionSet} not found in regionMappings for dataset {dataset.globalInfo.id}" )
            labelToONNX[sr] = regionMappings[sr]["onnx"]

        if regionSet not in globalInfo.statModels:
            logger.error ( f"regionSet {regionSet} not found in statModels for dataset {dataset.globalInfo.id}" )
            raise SModelSError ( f"regionSet {regionSet} not found in statModels for dataset {dataset.globalInfo.id}" )

        modelList = globalInfo.statModels[regionSet]
        if len(modelList) == 0:
            logger.error ( f"no model defined for regionSet {regionSet} in dataset {dataset.globalInfo.id}" )
            raise SModelSError ( f"no model defined for regionSet {regionSet} in dataset {dataset.globalInfo.id}" )

        model_type, model_filename = modelList[0] # Always use first model
        if model_type != "onnx":
            logger.error ( f"model type {model_type} for regionSet {regionSet} in dataset {dataset.globalInfo.id} is not 'onnx'" )
            raise SModelSError ( f"model type {model_type} for regionSet {regionSet} in dataset {dataset.globalInfo.id} is not 'onnx'" )

        # Get dictionary for signal yields using the ONNX labels
        f_signals = {onnx_sr : nsigDict.get(label,0.0) for label,onnx_sr in labelToONNX.items()}

        data = NNData( f_signals, dataset, regionSet )
        upperLimitComputer = NNUpperLimitComputer(data, lumi=dataset.getLumi(),
                                                  onnxfilename = model_filename)

        return upperLimitComputer

    @classmethod
    def forRoofit( cls, regionSet : str, dataset : CombinedDataSet,
                   nsigDict : dict ):
        """ get a sub computer for a ROOT/roofit statistical model.

        ROOT models are only supported through the spey-roofit backend,
        so this factory simply delegates to :class:`SpeyRetriever`.

        :param regionSet: name of signal region set
        :param dataset: CombinedDataSet object
        :param nsigDict: Dictionary with signal yields for each SR

        :returns: a sub computer
        """
        from smodels.statistics.speyTools import SpeyRetriever
        return SpeyRetriever.forRoofit(regionSet=regionSet, dataset=dataset,
                                       nsigDict=nsigDict)

    @classmethod
    def forPyhf( cls, regionSet : str, dataset : CombinedDataSet,
                 nsigDict : dict ) -> PyhfUpperLimitComputer:
        """ get a sub computer for pyhf combination.

        :param regionSet: name of signal region set
        :param dataset: CombinedDataSet object
        :param nsigDict: Dictionary with signal yields for each SR

        :returns: a sub computer
        """

        globalInfo = dataset.globalInfo
        regionMappings = globalInfo.regionMappings
        labelToPyhf = {}
        for sr_label in globalInfo.regionSets[regionSet]:
            if sr_label not in regionMappings:
                logger.error ( f"SR {sr_label} defined in regionSet {regionSet} not found in regionMappings for dataset {dataset.globalInfo.id}" )
                raise SModelSError ( f"SR {sr_label} defined in regionSet {regionSet} not found in regionMappings for dataset {dataset.globalInfo.id}" )
            if regionMappings[sr_label]["smodels"] is not None:
                labelToPyhf[sr_label] = regionMappings[sr_label]["pyhf"]

        if regionSet not in globalInfo.statModels:
            logger.error ( f"regionSet {regionSet} not found in statModels for dataset {dataset.globalInfo.id}" )
            raise SModelSError ( f"regionSet {regionSet} not found in statModels for dataset {dataset.globalInfo.id}" )

        modelList = globalInfo.statModels[regionSet]
        if len(modelList) == 0:
            logger.error ( f"no model defined for regionSet {regionSet} in dataset {dataset.globalInfo.id}" )
            raise SModelSError ( f"no model defined for regionSet {regionSet} in dataset {dataset.globalInfo.id}" )

        model_type, model_filename = modelList[0] # Always use first model
        if model_type != "pyhf" and model_type != "full_pyhf":
            logger.error ( f"model type {model_type} for regionSet {regionSet} in dataset {dataset.globalInfo.id} is not 'pyhf/full_pyhf'" )
            raise SModelSError ( f"model type {model_type} for regionSet {regionSet} in dataset {dataset.globalInfo.id} is not 'pyhf/full_pyhf'" )

        # Get dictionary for signal yields using the pyhf labels
        nsignals = {label : nsigDict.get(label,0.0) for label in labelToPyhf.keys()}
        json = globalInfo.cachedModels[model_filename]
        regions = [regionMappings[label] for label in globalInfo.regionSets[regionSet]]
        logger.debug(f"list of datasets: {list(labelToPyhf.keys())}")


        includeCRs = False
        if hasattr(globalInfo,'includeCRs'):
            includeCRs = globalInfo.includeCRs
        signalUncertainty = None
        if hasattr(globalInfo,"signalUncertainty"):
            signalUncertainty = globalInfo.signalUncertainty

        # Loading the jsonFiles, unless we already have them (because we pickled)
        data = PyhfData(nsignals, json, regions,
                        includeCRs, signalUncertainty, globalInfo,
                        jsonFileName = model_filename, regionSet = regionSet)
        upperLimitComputer = PyhfUpperLimitComputer( data,
                                                    lumi=dataset.getLumi() )
        return upperLimitComputer

    @classmethod
    def forAnalysesComb(cls,theoryPredictions: list, deltas_rel : Optional[float]) \
            -> AnaCombLikelihoodComputer:
        """ get a sub computer for combination of analyses
        :param theoryPredictions: list of TheoryPrediction objects
        :param deltas_rel: relative error for the signal
        :returns: a sub computer
        """
        # Only allow negative signal if all theory predictions allow for it
        allowNegativeSignals = all([tp.statsComputer.allowNegativeSignals
                                    for tp in theoryPredictions])

        computer = AnaCombLikelihoodComputer( theoryPredictions=theoryPredictions,
                                              deltas_rel=deltas_rel )
        computer.allowNegativeSignals = allowNegativeSignals
        return computer


class SimpleUpperLimitComputer:
    """
    A simple wrapper to return statistical information for upper limit results.
    Note that only a limited set of methods are implemented, since they are not defined for upper limit results.
    """

    # No likelihood is available for upper limit results
    hasLikelihood = False

    def __init__ ( self, datasetPrediction : list, regionSet : str):
        """
        Initialise the DataSetPredictions with all relevant information
        """

        self.statsModelName = None # For upper limit results, we do not have a name for the statistical model
        self.datasetPrediction = datasetPrediction
        self.regionSet = regionSet # For upper limits this is just the dataset ID

        if self.datasetPrediction.dataset.getType() != 'upperLimit':
            raise ValueError(f"SimpleUpperLimitComputer can only be used for upper limit results, but got {self.datasetPrediction.dataset.getType()}")

    def getUpperLimit( self, evaluationType : NllEvalType = observed,
                       nSigma : int = 0, **kwargs ) -> UnitXSec:
        """
        Get the upper limit on sigma, using the UL map.
        :param evaluationType: one of: observed, apriori, aposteriori
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc.
        For error bands.
        :return: upper limit (Unum object)
        """

        dataset = self.datasetPrediction.dataset
        avgSMS = self.datasetPrediction.averageSMS
        txnames = self.datasetPrediction.txnames
        ul = dataset.getUpperLimitFor(
                        sms=avgSMS, txnames=txnames,
                        evaluationType=evaluationType,
                        nSigma = nSigma
                    )
        return ul

    def getUpperLimitOnMu(self, evaluationType  : NllEvalType = observed, 
                          nSigma : int  =0, **kwargs) -> Union[None,float]:
        """
        Get the upper limit on mu, using the UL map.
        The upper limit is simply 1/r-value.

        :param evaluationType: one of: observed, apriori, aposteriori
        :param nSigma: the upper limit for central value (0), + 1 sigma, - 1 sigma, etc. For error bands.
        :return: upper limit on mu (float)
        """

        r = self.getRValue(evaluationType=evaluationType, 
                           nSigma=nSigma, **kwargs)

        if r is None or r == 0.0:
            return None
        else:
            return 1/r
        
    def getRValue(self, evaluationType : NllEvalType = observed,
                  nSigma : int = 0, **kwargs ) -> Union[float,None]:
        """
        Get the r value = theory prediction / experimental upper limit

        :param evaluationType: one of: observed, apriori, aposteriori
        :param nnSigma: optional uncertainty of the NN model prediction.
                        This is exclusively the NN model error, not any
                        other statistical or systematic error.
        """
        if "expected" in kwargs:
            import warnings
            warnings.warn ( "flag 'expected' in theoryPrediction.getRValue() renamed to evaluationType, please adapt!", DeprecationWarning, stacklevel=2 )
            evaluationType = kwargs["expected"]
            kwargs.pop ( "expected" )
        for k,v in kwargs.items():
            if k not in [ "nnSigma" ]:
                logger.error ( f"unknown argument {k} in theoryPrediction.getRValue()" )
        upperLimit = self.getUpperLimit(evaluationType, nSigma = nSigma, **kwargs )
        if upperLimit is None or upperLimit.asNumber(fb) == 0.0:
            r = None
            return r
        else:
            r = (self.getXSec()/upperLimit).asNumber()
            return r

    def getXSec(self) -> UnitXSec:
        """
        Get the cross-section for this dataset.
        :return: cross-section (Unum object)
        """
        return self.datasetPrediction.xsection

    def getMostSensitiveModel(self) -> None:
        """ There are no statistical models for upper limit results """
        return None

    def getTxnames(self) -> list:
        """ Return the list of txnames for this dataset prediction """
        return self.datasetPrediction.txnames

    def getSMS(self) -> list:
        """ Return the list of SMS for this dataset prediction """
        return self.datasetPrediction.smsList

class StatsComputer:
    """ this is the stats computer, it takes the subcomputers
    upon construction, and handles all the delegations to them,
    getting the most sensitive model, etc
    """

    # Likelihood-based methods (nll, CLs, ...) are available
    hasLikelihood = True

    def __init__ ( self, subComputers : list, allowNegativeSignals : bool = False,
                   datasetPredictions : list = [], 
                   dataset : Union[CombinedDataSet,DataSet] = None ):
        """
         Initialise. allowNegativeSignals is true if its true for all
         subcomputers.

        :param datasetPredictions: a list of DataSetPrediction objects
        :param xsection: total signal cross-section to be used when it cannot
                         be obtained from the most sensitive model (e.g. if the
                         upper limit computation failed or the sub computer
                         does not provide it).
        """
        self.subComputers = subComputers
        self.allowNegativeSignals = allowNegativeSignals
        self.datasetPredictions = datasetPredictions
        self.xsection = 0.0*fb
        self._statsModelName = None
        self.dataset = dataset # Stores the dataset or combined dataset used by the computeer refers to
        for computer in self.subComputers:
            computer.allowNegativeSignals = self.allowNegativeSignals
        # Store the total cross-section for convenience
        for dp in datasetPredictions:
            self.xsection += dp.xsection
        

    @staticmethod
    def _combinedSRs(globalInfo, statsModels : dict) -> set:
        """
        Returns the set of (SModelS) dataset IDs which appear in
        at least one of the region sets with a statistical model.
        """
        regionMappings = getattr(globalInfo, "regionMappings", None)
        srIDs = set()
        for regionSet in statsModels:
            for region in globalInfo.regionSets.get(regionSet, []):
                if regionMappings is not None:
                    region = regionMappings[region]['smodels']
                srIDs.add(region)
        return srIDs

    @classmethod
    def forDataSetPredictions(cls, datasetPredictions: list,
                              dataset : Union[CombinedDataSet,DataSet],
                              statsModels : Union[dict,None],
                              deltas_rel: Optional[float] = None) -> Union[None,'StatsComputer',
                                                                           'SimpleUpperLimitComputer']:

        """Construct a StatsComputer from a list of DataSetPrediction objects.

        Inspects the data type and statistical model of the dataset
        predictions and delegates to the appropriate sub-computer factory
        (SL, pyhf, NN or truncated Gaussian).

        :param datasetPredictions: a list of DataSetPrediction objects
        :param statsModels: a dictionary of statistical models
        :param deltas_rel: the relative delta for the statistical analysis
        :param dataset: the CombinedDataSet holding *all* the datasets
                        (including the ones without signal) of the
                        experimental result. Required when combining
                        multiple datasets.
        :returns: a StatsComputer instance, or None if no suitable computer can be built
        """

        if deltas_rel is None:
            deltas_rel = _deltas_rel_default

        CompRetriever = getCompRetrieverModule()
        # If there is only a single dataset, we have a trivial computer
        computerList = []
        if len(datasetPredictions) == 0:
            return None

        dataType = dataset.getType()
        if dataType not in ['upperLimit', 'efficiencyMap', 'combined']:
            raise SModelSError(f"Unknown data type {dataType} for dataset predictions")
        
        # Fetch a (trivial) statsComputer for upper limit results
        if dataType == 'upperLimit':
            if len(datasetPredictions) != 1:
                raise SModelSError(f"StatsComputers can only handle a single upper limit result, not {len(datasetPredictions)}!.")
            from smodels.base.runtime import experimentalFeature
            dsPred = datasetPredictions[0]
            if experimentalFeature( "truncatedgaussians" ):
                computer = CompRetriever.forTruncatedGaussian(dsPred,
                                                              regionSet=dsPred.dataset.getID())
                if computer is not None:
                    return cls(subComputers=[computer],
                               allowNegativeSignals=computer.allowNegativeSignals,
                               datasetPredictions=datasetPredictions)
            return SimpleUpperLimitComputer(datasetPrediction=dsPred,
                                            regionSet=dsPred.dataset.getID())


        # Fetch a (trivial) statsComputer for a single efficiency map result
        elif dataType == 'efficiencyMap':
            if  len(datasetPredictions) != 1:
                raise SModelSError(f"StatsComputers for efficiency maps should correspond to a single dataset, not {len(datasetPredictions)} datasets!.")
            dsPred = datasetPredictions[0]
            ds = dsPred.dataset
            nsigDict = {ds.getID(): dsPred.computeNsig()}
            computer = CompRetriever.forSingleBin(regionSet=ds.getID(),dataset=ds,
                                                nsigDict=nsigDict, deltas_rel=deltas_rel,
                                                lumi=ds.getLumi())

            return  cls(subComputers=[computer], allowNegativeSignals=computer.allowNegativeSignals,
                        datasetPredictions=datasetPredictions, dataset = dataset)

        # Fetch a statsComputer for a combination of efficiency map results with statistical models
        elif dataType == 'combined':
            if not statsModels:
                raise SModelSError("A non-empty statsModels dictionary is required to combine multiple datasets")
            # Build a dictionary with the predictions for each signal region
            srNsigDictAll = { dp.dataset.getID(): dp.computeNsig() for dp in datasetPredictions }
            for regionSet,modelList in statsModels.items():
                if regionSet not in dataset.globalInfo.regionSets:
                    logger.error(f"A statistical model has been defined for {regionSet}, but it has not been found in regionSets")
                    raise ValueError(f"A statistical model has been defined for {regionSet}, but it has not been found in regionSets")

                if not modelList or len(modelList) == 0:
                    continue

                # Get the dict of signal yields for the given set of SRs:
                # (if the SR does not appear in theory predictions, set its signal yield to 0)
                srNsigDict = {sr: srNsigDictAll.get(sr, 0.0)
                            for sr in dataset.globalInfo.regionSets[regionSet]}

                # Always use the first model:
                model_type,_ = modelList[0]
                if model_type == "sl":
                    computerList.append(CompRetriever.forMultiBinSL(regionSet=regionSet,dataset=dataset,
                                                            nsigDict=srNsigDict,
                                                            deltas_rel = deltas_rel ))
                elif model_type == "onnx":
                    computerList.append(CompRetriever.forNNs(regionSet=regionSet,dataset=dataset,
                                                    nsigDict=srNsigDict))
                elif model_type in [ "pyhf", "full_pyhf" ]:
                    computerList.append(CompRetriever.forPyhf(regionSet=regionSet,dataset=dataset,
                                                    nsigDict=srNsigDict))
                elif model_type in [ "roofit", "full_roofit" ]:
                    computerList.append(CompRetriever.forRoofit(regionSet=regionSet,dataset=dataset,
                                                    nsigDict=srNsigDict))
                else:
                    logger.error(f"Unknown statistical model type {model_type} for regionSet {regionSet} in dataset {dataset}")
                    raise SModelSError(f"Unknown statistical model type {model_type} for regionSet {regionSet} in dataset {dataset}")
        else:
            raise SModelSError(f"Unknown data type {dataType} for dataset predictions")


        if len(computerList) == 0:
            return None
        
        allowNegativeSignals = all([comp.allowNegativeSignals for comp in computerList])
        return cls(subComputers=computerList, allowNegativeSignals=allowNegativeSignals,
                   datasetPredictions=datasetPredictions, dataset=dataset)

    @classmethod
    def forAnalysisCombination(cls, theoryPredictions: list, deltas_rel: Optional[float] = None) -> Union[None,'StatsComputer']:
        """Construct a StatsComputer for a combination of analyses.

        :param theoryPredictions: a list of TheoryPrediction objects
        :param deltas_rel: relative uncertainty in signal (float)
        :returns: a StatsComputer instance, or None if no suitable computer can be built
        """
        if deltas_rel is None:
            deltas_rel = _deltas_rel_default

        CompRetriever = getCompRetrieverModule()

        computerList = []
        # Only combine if all theory predictions have a likelihood
        if all(getattr(tp.statsComputer, "hasLikelihood", False) for tp in theoryPredictions):
                computer = CompRetriever.forAnalysesComb(theoryPredictions,
                                                         deltas_rel)
                computerList.append(computer)

        if not isinstance(computerList,list) or len(computerList) == 0:
            return None
        else:
            allowNegativeSignals = all([comp.allowNegativeSignals for comp in computerList])
            return cls(subComputers=computerList, allowNegativeSignals=allowNegativeSignals)

    @lru_cache
    def computeStatistics ( self, evaluationType : NllEvalType = observed,
                      return_nll : bool = True,
                      check_for_maxima : bool = False )-> Dict:
        """
        Return the Five Values: l(bsm), l(sm), muhat, l(muhat), sigma(mu_hat)

        :param check_for_maxima: if true, then check lmax against l(sm) and l(bsm)
                                 correct, if necessary
        """
        assert return_nll == True, f"Asking to compute compute statistics with return_nll = {return_nll}"
        ret = self.nll_min ( evaluationType = evaluationType, return_dict = True )
        if ret is None:
            return {}
        nll_min = ret[ "nll_min" ]

        nllbsm = self.nll ( mu = 1., evaluationType=evaluationType )
        nllsm = self.nll ( mu = 0., evaluationType=evaluationType )
        ret["nllbsm"] = nllbsm
        ret["nllsm"] = nllsm
        if check_for_maxima:
            if nllsm < nll_min: ## if return_nll is off, its the other way
                muhat = ret["muhat"]
                logger.debug(f"nllsm={nllsm:.2g} < nll_min({muhat:.2g})={nll_min:.2g}: will correct")
                ret[ "nll_min" ] = nllsm
                ret["muhat"] = 0.0
            if nllbsm < nll_min:
                muhat = ret["muhat"]
                logger.debug(f"nllbsm={nllbsm:.2g} < nll_min({muhat:.2g})={nll_min:.2g}: will correct")
                ret[ "nll_min" ] = nllbsm
                ret["muhat"] = 1.0
        return ret

    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def nll ( self, mu : float = 1.0, evaluationType : NllEvalType = observed,
              asimov : Union[None,float] = None, **kwargs  ) -> Union[None,float]:
        """ simple frontend to individual computers """
        msm = self.getMostSensitiveModel()
        kwargs.update ( { "evaluationType": evaluationType, "asimov": asimov } )
        # kwargs = { "evaluationType": evaluationType, "asimov": asimov }
        if msm is None:
            return None
        self.transform ( evaluationType )
        try:
            ret = msm.nll ( mu, **kwargs)
        finally:
            ## never leave the (SL) sub computers with transformed data
            if evaluationType != observed:
                self.transform ( observed )
        return ret

    def nllsm( self, evaluationType : NllEvalType = observed,
                 return_nll : bool = True ) -> float:
        """likelihood at SM point, same as .def likelihood( ( mu = 0. )"""
        nllDict = self.computeStatistics(evaluationType, 
                                       return_nll = return_nll )
        return nllDict["nllsm"]

    def sigma_mu(self, evaluationType : NllEvalType = observed ) -> float:
        """sigma_mu of mu_hat"""
        llhDict = self.computeStatistics(evaluationType)
        return llhDict["sigma_mu"]

    def muhat(self, evaluationType : NllEvalType = observed ) -> float:
        """position of maximum likelihood"""
        llhDict = self.computeStatistics(evaluationType)
        return llhDict["muhat"]


    def likelihood ( self, mu : float = 1.0, evaluationType : NllEvalType = observed,
                  return_nll : bool = True, asimov : Union[None,float] = None,
                  **kwargs ) -> Union[None,float]:
        """ convenience function, should become obsolete longterm """
        nll = self.nll ( mu, evaluationType, asimov, **kwargs )
        return exponentiateNLL ( nll, doIt = not return_nll )

    def nllToLikelihood ( self, nll : Union[None,float], return_nll : bool ) -> Union[None, float]:
        """ if not return_nll, then compute likelihood from nll """
        if return_nll:
            return nll
        return np.exp ( - nll ) if nll is not None else None

    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def CLs ( self, mu : float = 1.,
              evaluationType : NllEvalType=observed,
              **kwargs ) -> Union[float,None]:
        """ compute CLs value for a given value of the poi """
        msm = self.getMostSensitiveModel()
        # print ( f"@@ST0 getMostSensitiveModel eType {evaluationType} ret {ret}" )
        if msm is None:
            return None

        if hasattr ( msm , "CLs" ):
            return msm.CLs ( mu,
                    evaluationType = evaluationType, **kwargs )
        return None

    def transform ( self, evaluationType: NllEvalType ):
        """ SL only. transform the data to evaluationType or observed """
        for subComputer in self.subComputers:
            if subComputer is None:
                continue
            # (truncated gaussians do not define a dataType)
            if getattr(subComputer, "dataType", "truncGaussian") in [ "pyhf", "truncGaussian", "analysesComb", "nn" ]:
                continue
            subComputer.transform ( evaluationType )

    def getLlhds(self, **kwargs ) -> dict:
        """
        Facility to access the likelihoods for the individual analyses and
        the combined likelihood.
        Returns a dictionary with the analysis IDs as keys and the likelihood
        values as values.  Mostly used for plotting the likelihoods.

        :param muvals: List with values for the signal strenth for which
        the likelihoods must be evaluated.
        :param idx: index of subcomputer
        :param evaluationType: returns the observed/priori expected/posteriori expected likelihood values.
        :param normalize: If True normalizes the likelihoods such that they
        sum up to one over muvals.
        """
        idx = kwargs.pop("idx",0)
        if idx >= len(self.subComputers):
             logger.error(f"only {len(self.subComputers)} computers for prediction but index {idx} was requested")
             raise SModelSError(f"only {len(self.subComputers)} computers for prediction index {idx} was requested")

        return self.subComputers[idx].getLlhds( **kwargs )

    def nll_min ( self, evaluationType : NllEvalType = observed, return_dict : bool = False, ** kwargs ) -> Union[None,dict,float]:
        """
        :returns: dictionary with muhat, sigma_mu and nll_min as keys
        """
        msm = self.getMostSensitiveModel()
        if msm is None:
            if return_dict:
                return { "nll_min": float("nan" ), "muhat": float("nan"),
                     "sigma_mu": float("nan") }
            else:
                return float("nan")
        self.transform ( evaluationType )
        try:
            ret = msm.nll_min (
                evaluationType = evaluationType,
                allowNegativeSignals = msm.allowNegativeSignals, **kwargs )
        finally:
            ## never leave the (SL) sub computers with transformed data,
            ## e.g. the observed CLs root function and the asimov
            ## computers are built from the current model
            if evaluationType != observed:
                self.transform ( observed )
        if not return_dict and ret is not None:
            return ret["nll_min"]
        else:
            return ret

    @lru_cache
    def getMostSensitiveModel ( self ) -> Union[PyhfUpperLimitComputer,NNUpperLimitComputer,\
                                                SLUpperLimitComputer,AnaCombLikelihoodComputer,\
                                                TruncatedGaussians,None]:
        """ convenience function to get the most significant model

        :returns: dictionary with idx of the computer, ul_min,
        limit_on_xsecs
        and the name of the most sensitive model
        """
        ul_min = float("inf")
        most_sensitive_computer = None
        for computer in self.subComputers:
            ul = computer.getUpperLimitOnMu ( evaluationType=apriori )
            if ul is not None and ul < ul_min:
                ul_min = ul
                most_sensitive_computer = computer
        return most_sensitive_computer

    @lru_cache
    def getXSec ( self ) -> UnitXSec:
        """ get the total signal cross-section for the most sensitive model """
        if len(self.subComputers) == 1:
            # no need to compute upper limits to select the model
            msm = self.subComputers[0]
        else:
            msm = self.getMostSensitiveModel()
        if msm is None or not hasattr(msm, "getTotalXSec"):
            # Use the default cross-section, if defined
            return self.xsection
        return msm.getTotalXSec()

    @lru_cache
    def getUpperLimit ( self, evaluationType : NllEvalType = observed,
           limit_on_xsec : bool = True,
           nSigma : int = 0, **kwargs ) -> Union[float,UnitXSec,None]:
        """
        Simple frontend to the upperlimit computers, later to spey.poi_upper_limit

        :param limit_on_xsec: if True, then return the limit on the
        cross section
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc. For error bands.
        :param kwargs: may contain nnSigma, the uncertainty of the NN model
                       prediction. This is exclusively the NN model error,
                       not any other statistical or systematic error.
        """
        
        ulmu = self.getUpperLimitOnMu(
                   evaluationType = evaluationType, nSigma = nSigma, **kwargs )
        if ulmu is None or not limit_on_xsec:
            return ulmu
        xsec = self.getXSec()
        if xsec is None:
            return None
        ret = ulmu*xsec
        return ret

    def getUpperLimitOnMu ( self, evaluationType : NllEvalType = observed,
               nSigma : int = 0, **kwargs ) -> Union[float,UnitXSec,None]:
        """
        Simple frontend to the upperlimit computers, later to spey.poi_upper_limit

        :param limit_on_xsec: if True, then return the limit on the
        cross section
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc. For error bands.
        :param kwargs: may contain nnSigma, the uncertainty of the NN model
                       prediction. This is exclusively the NN model error,
                       not any other statistical or systematic error.
        """
        msm = self.getMostSensitiveModel()
        if msm is None:
            return None
        ulmu = msm.getUpperLimitOnMu(
                    evaluationType = evaluationType, nSigma = nSigma, **kwargs )
        
        return ulmu

    @lru_cache
    def getRValue( self, evaluationType : NllEvalType = observed,
                   nSigma : int = 0, **kwargs ) -> Union[float,None]:
        """
        Get the r value = theory prediction / experimental upper limit

        :param evaluationType: one of: observed, apriori, aposteriori
        :param nnSigma: optional uncertainty of the NN model prediction.
                        This is exclusively the NN model error, not any
                        other statistical or systematic error.
        """
        if "expected" in kwargs:
            import warnings
            warnings.warn ( "flag 'expected' in theoryPrediction.getRValue() renamed to evaluationType, please adapt!", DeprecationWarning, stacklevel=2 )
            evaluationType = kwargs["expected"]
            kwargs.pop ( "expected" )
        for k,v in kwargs.items():
            if k not in [ "nnSigma" ]:
                logger.error ( f"unknown argument {k} in theoryPrediction.getRValue()" )
        upperLimit = self.getUpperLimit(evaluationType, nSigma = nSigma,
                                        limit_on_xsec = True, **kwargs )
        xsec = self.getXSec()
        if xsec is None or upperLimit is None or upperLimit.asNumber(fb) == 0.0:
            r = None
            return r
        else:
            r = (xsec/upperLimit).asNumber()
            return r

    def getMostSensitivePredictions(self) -> list:
        """
        Returns the list of DataSetPrediction objects contributing to the most sensitive model.
        If regionSets is not defined, return all predictions.
        """

        # For a single prediction, it is the most sensitive one by default
        if len(self.datasetPredictions) <= 1:
            return self.datasetPredictions
        
        msm = self.getMostSensitiveModel()
        if msm is None:
            return self.datasetPredictions
        regionSet = msm.regionSet
        allowedSets = getattr(self.dataset.globalInfo, "regionSets", None)
        if allowedSets is None:
            return self.datasetPredictions
        elif regionSet not in allowedSets:
            logger.error(f"regionSet {regionSet} not found in regionSets: {allowedSets} for dataset {self.dataset}")
            raise SModelSError(f"regionSet {regionSet} not found in regionSets: {allowedSets} for dataset {self.dataset}")

        srList = self.dataset.globalInfo.regionSets[regionSet]
        mostSensitivePredictions = [dp for dp in self.datasetPredictions if dp.dataset.getID() in srList]

        return mostSensitivePredictions
    
    def getTxnames(self) -> list:
        """
        Returns the list of txnames for contributing to the most sensitive model.
        """

        mostSensitivePredictions = self.getMostSensitivePredictions()
        txnameList = set([])
        for dp in mostSensitivePredictions:
            txnameList.update(dp.txnames)

        return list(txnameList)

    def getSMS(self) -> list:
        """
        Returns the list of SMS contributing to the most sensitive model.
        """
        mostSensitivePredictions = self.getMostSensitivePredictions()
        smsList = []
        for dp in mostSensitivePredictions:
            smsList += dp.smsList

        return smsList

    @property
    def statsModelName(self) -> Union[str,None]:
        """ name of the most sensitive model """

        if self._statsModelName is None:
            msm = self.getMostSensitiveModel()
            if msm is not None:
                self._statsModelName = getattr(msm, "statsModelName", None)
        
        return self._statsModelName
