"""
.. module:: theoryPrediction
   :synopsis: Provides a class to encapsulate the results of the computation of
              reference cross sections and related functions.

.. moduleauthor:: Andre Lessa <lessa.a.p@gmail.com>
"""

from smodels.base.physicsUnits import TeV, fb, UnitXSec
from smodels.experiment.datasetObj import CombinedDataSet,DataSet
from smodels.experiment.databaseObj import Database
from smodels.decomposition.theorySMS import TheorySMS
from smodels.matching.exceptions import SModelSMatcherError as SModelSError
from smodels.statistics.basicStats import observed, apriori, NllEvalType
from smodels.matching import clusterTools
from smodels.base.smodelsLogging import logger
from smodels.tools.caching import roundCache,lru_cache
from typing import Union, Dict, Callable, Optional, List, Any
import numpy as np

# number of digits for rounding the mu argument when computing likelihoods
mu_digits = 8

__all__ = [ "TheoryPrediction", "theoryPredictionsFor",
            "TheoryPredictionsCombiner" ]

class DataSetPrediction(object):
    """
    An instance of this class represents the theory prediction
    for a single dataset.
    """

    def __init__(self, dataset : DataSet, smsList : List[TheorySMS], 
                 averageSMS : Optional[TheorySMS] = None):
        """
        Initialize the DataSetPrediction object.

        :param dataset: an instance of DataSet
        :param smsList: a list of TheorySMS instances
        :param averageSMS: an instance of TheorySMS representing the average SMS for the dataset
        """
        self.dataset = dataset
        self.txnames = []
        self.averageSMS = averageSMS
        self.smsList = smsList[:]        
        for sms in self.smsList:
            if sms.txname not in dataset.txnameList:
                raise SModelSError(f"Txname {sms.txname} is not present in the dataset.")
            if sms.txname not in self.txnames:
                self.txnames.append(sms.txname)
        self.xsection = self.computeXSection()

    def computeXSection(self) -> UnitXSec:
        """
        Compute the total cross-section for the dataset prediction,
        which corresponds to the sum of the contributions of the SMS in self.smsList.
        """
    
        xsection = 0*fb
        # Adds the contributions of all txnames
        # (for an UL result there will be a single txname)
        for tx in self.txnames:
            # Filter the SMS
            smsList = [sms for sms in self.smsList
                        if sms.txname is tx]
            # Build dictionary needed for evaluation:
            xsection += tx.evalConstraintFor(smsList)

        return xsection

    def computeNsig(self) -> float:
        """
        Compute the total number of signal events for the dataset prediction,
        which corresponds to the sum of the contributions of the SMS in self.smsList
        times the integrated luminosity of the dataset.
        """

        nsig = self.xsection*self.dataset.getLumi()

        return float(nsig.asNumber())


class TheoryPrediction(object):
    """
    An instance of this class represents the results of the theory prediction
    for an analysis.
    """

    def __init__(self, datasetPredictions : List[DataSetPrediction],
                 dataset : Optional[CombinedDataSet] = None):
        """
        Initialize the theory prediction object.

        :param datasetPredictions: list of dataset predictions (List[DataSetPrediction]).
        :param dataset: the CombinedDataSet for the experimental result.
                        Required if more than one dataset prediction is given.
        """

        self.datasetPredictions = datasetPredictions[:]
        self.statsComputer = None
        self._xsection = None
        self._conditions = None

        if self.datasetPredictions:
            if dataset is not None:
                self.dataset = dataset
            elif len(self.datasetPredictions) == 1:
                self.dataset = self.datasetPredictions[0].dataset
            else:
                raise SModelSError("A CombinedDataSet must be given for theory predictions with multiple datasets")

            self.txnames = set([])
            self.smsList = []
            avgSMSlist = []
            for dp in self.datasetPredictions:
                self.txnames.update(dp.txnames)
                self.smsList += dp.smsList
                avgSMSlist.append(dp.averageSMS)
            uniqueSMS = all(avgSMSlist[0] == avgSMS for avgSMS in avgSMSlist[1:])
            # If so, keep it in the theoryPrediction, otherwise set to None
            if uniqueSMS:
                avgSMS = avgSMSlist[0]
            else:
                avgSMS = None
            self.avgSMS = avgSMS

    def experimentalId( self ) -> str:
        """
        Return Id of tpred's expresult
            - anaId:upperLimit      if dataType = upperLimit
            - anaId:dataId          if dataType = efficiencyMap
            - anaId:matrixname      if dataType = combined,SLv1,v2
            - anaId:jsonFileName    if dataType = combined,pyhf
            - anaId:onnxFileName    if dataType = combined,nn
        """
        anaId = self.analysisId()
        dtype = self.dataType()

        if dtype == "upperLimit":
            return f"{anaId}:{dtype}"

        elif dtype == "combined":
            if self.statsComputer is None:
                sc0 = None
            else:
                sc0 = self.statsComputer.getMostSensitiveModel()
            if sc0 is None:
                dsId = self.dataId()
                logger.debug( f"sc0=None in {anaId} dsId: {dsId}" )
                return f"{anaId}:{dsId}"

            # sc0_type = sc0.dataType
            return f"{anaId}:{sc0.name}"
        dsId = self.dataId() # for em-type results
        return f"{anaId}:{dsId}"

    def __str__(self) -> str:
        ret = f"{self.analysisId()}:{self.xsection}"
        return ret

    def dataId(self) -> Union[None,str]:
        """
        Return ID of dataset
        """
        if self.dataset is None:
            return None

        return self.dataset.getID()

    def analysisId(self) -> Union[None,str]:
        """
        Return experimental analysis ID
        """

        if self.dataset is None:
            return None

        return self.dataset.globalInfo.id

    def dataType(self, short : bool = False ) -> Union[None,str]:
        """
        Return the type of dataset
        :param: short, if True, return abbreviation (ul,em,comb)

        :returns: data type, as a string, e.g. "efficiencyMap"
        """
        if self.dataset is None:
            return None

        if short:
            t = self.dataset.getType()
            D = {"upperLimit": "ul", "efficiencyMap": "em",
                 "combined": "comb"}
            if t in D.keys():
                return D[t]
            return "??"

        return self.dataset.getType()

    def type(self) -> str:
        """
        Return the type of theory prediction (single result)
        """

        return str(type(self).__name__)


    @property
    def xsection(self) -> Union[None,UnitXSec]:
        """
        The (fiducial) signal cross-section of the theory prediction.
        For upper limit results it is computed directly from the SMS.
        For efficiency map (single or combined signal regions) results
        it is computed by the statsComputer.
        """
        if getattr(self, "_xsection", None) is None:
            self._xsection = self.computeXSection()
        return self._xsection

    @xsection.setter
    def xsection(self, value : Union[None,UnitXSec]):
        self._xsection = value

    @property
    def conditions(self) -> Union[None,List[float]]:
        """
        The conditions for the theory prediction.
        For upper limit results it is computed directly from the SMS.
        For efficiency map (single or combined signal regions) results
        it is computed by the statsComputer.
        """
        if getattr(self, "_conditions", None) is None:
            self.computeConditions()
        return self._conditions

    def computeXSection(self) -> UnitXSec:
        """
        Compute the total cross-section for the theory prediction.
        If a statsComputer is available (i.e. for EM results), 
        it is used to compute the cross-section.
        For UL results, where not statsComputer is available, 
        the cross-section is computed by summing the contributions
        of the SMS in self.SMSlist.
        """

        # If already computed, do nothing
        if getattr(self, "_xsection", None) is not None:
            return self._xsection

        xsection = None
        statsComputer = self.statsComputer
        if statsComputer is not None:
            xsection = statsComputer.getXSec()
        # If a statsComputer has not been defined (or could not
        # compute it), sum over all dataset cross-sections
        if xsection is None:
            xsection = 0.*fb
            for dsPred in self.datasetPredictions:
                xsection += dsPred.xsection

        return xsection

    def totalXsection(self) -> UnitXSec:
        """
        Return the total cross-section for this theory prediction
        (kept for backwards compatibility, same as self.xsection).
        """
        return self.xsection

    def computeConditions(self):
        """
        Compute the conditions for the theory prediction by
        evaluating the conditions for all txnames.
        """

        # Adds the contributions of all txnames
        # (for an UL result there will be a single txname
        # and for EM results there should be no conditions)
        allConditions = []
        for tx in self.txnames:
            # Filter the SMS
            smsList = [sms for sms in self.smsList
                        if sms.txname is tx]
            cond = tx.evalConditionsFor(smsList)
            if cond is None:
                continue
            allConditions += cond

        if not allConditions:
            conditions = None
        else:
            conditions = allConditions[:]

        self._conditions = conditions


    def getmaxCondition(self) -> float:
        """
        Returns the maximum xsection from the list conditions

        :returns: maximum condition xsection (float)
        """

        if not self.conditions:
            return 0.0

        values = [0.0]
        for value in self.conditions:
            if value == "N/A" or value is None:
                continue
            values.append(float(value))
        return max(values)

    def getTxNamesWeights(self,sort : bool = True) -> dict:
        """
        Returns a dictionary with the txname objects as keys
        and their total weights as values.
        :param sort: If True, the dictionary is sorted according
        to the largest weights.
        """

        txnamesWeightsDict = {}
        for sms in self.smsList:
            if sms.txname not in txnamesWeightsDict:
                txnamesWeightsDict[sms.txname] = sms.weight.asNumber(fb)
            else:
                txnamesWeightsDict[sms.txname] += sms.weight.asNumber(fb)

        if sort:
            txnamesWeightsDict = dict(sorted(txnamesWeightsDict.items(),
                                        key=lambda x: (x[1],str(x[0])), reverse=True))

        return txnamesWeightsDict

    def whenDefined(function : Callable ) -> Callable:
        """
        Returns the function whenever the likelihood-based statistical
        calculation is possible (i.e. when self.statsComputer is defined
        and provides a likelihood, which is not the case for upper limit
        results)
        """

        def wrapper(self, *args, **kwargs):
            if not getattr(self.statsComputer, "hasLikelihood", False):
                return None
            return function(self, *args, **kwargs)

        return wrapper

    def getUpperLimit( self, evaluationType : NllEvalType = observed,
                       nSigma : int = 0, **kwargs ) -> Union[None,UnitXSec]:
        """
        Get the upper limit on sigma*eff.
        For UL-type results, use the UL map. For EM-Type returns
        the corresponding dataset (signal region) upper limit.
        For combined results, returns the upper limit on the
        total sigma*eff (for all signal regions/datasets).

        :param evaluationType: one of: observed, apriori, aposteriori
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc. For error bands.
        :return: upper limit (Unum object)
        """
        if self.statsComputer is None:
            return None
        return self.statsComputer.getUpperLimit( evaluationType = evaluationType,
                    nSigma = nSigma, limit_on_xsec = True, **kwargs )

    def getUpperLimitOnMu(self, evaluationType : NllEvalType = observed,
            nSigma : int = 0, **kwargs ) -> Union[None,float]:
        """
        Get upper limit on signal strength multiplier, using the
        theory prediction value and the corresponding upper limit
        (i.e. mu_UL = upper limit/theory xsec)

        :param evaluationType: one of: observed, apriori, aposteriori
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc. For error bands.
        :returns: upper limit on signal strength multiplier mu
        """
        if "expected" in kwargs:
            import warnings
            warnings.warn ( "flag 'expected' in theoryPrediction.getUpperLimitOnMu() renamed to evaluationType, please adapt!", DeprecationWarning, stacklevel=2 )
            evaluationType = kwargs.pop ( "expected" )
        upperLimit = self.getUpperLimit( evaluationType=evaluationType,
                                         nSigma=nSigma, **kwargs )
        xsec = self.xsection
        if xsec is None or upperLimit is None or xsec.asNumber(fb) == 0.:
            return None

        return (upperLimit/xsec).asNumber()

    def getRValue(self, evaluationType : NllEvalType = observed,
                  nSigma : int = 0, **kwargs ) -> Union[float,None]:
        """
        Get the r value = theory prediction / experimental upper limit

        :param evaluationType: one of: observed, apriori, aposteriori
        """
        if self.statsComputer is None:
            return None
        return self.statsComputer.getRValue( evaluationType = evaluationType,
                                             nSigma = nSigma, **kwargs )

    @whenDefined
    def nllsm( self, evaluationType : NllEvalType = observed,
             return_nll : bool = False ) -> float:
        """likelihood at SM point, same as .def likelihood( ( mu = 0. )"""
        nllDict = self.computeStatistics(evaluationType)
        return nllDict["nllsm"]

    @whenDefined
    def nll_min( self, evaluationType : NllEvalType = observed,
                 return_dict : bool = False,
                 **kwargs ) -> Union[float,dict]:
        """ nll at mu_hat
        :param return_dict: if true, return also mu_hat and sigma_mu
        """
        nllDict = self.computeStatistics(evaluationType)
        if len(kwargs)>0:
            nllDict = self.statsComputer.nll_min (
                    evaluationType = evaluationType, **kwargs )
        if return_dict:
            return nllDict
        return nllDict["nll_min"]

    @whenDefined
    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def CLs( self, mu : float = 1., evaluationType : NllEvalType = observed,
             **kwargs ) -> Union[float,None]:
        """ obtain the CLs value of the combination for a given poi value "mu" """
        cls = self.statsComputer.CLs ( poi_test = mu,
                evaluationType = evaluationType, **kwargs )
        return cls

    @whenDefined
    def sigma_mu(self, evaluationType : NllEvalType = observed ) -> float:
        """sigma_mu of mu_hat"""
        llhDict = self.computeStatistics(evaluationType)
        return llhDict["sigma_mu"]

    @whenDefined
    def muhat(self, evaluationType : NllEvalType = observed ) -> float:
        """position of maximum likelihood"""
        llhDict = self.computeStatistics(evaluationType)
        return llhDict["muhat"]

    @whenDefined
    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def nll(self, mu: float = 1.0, evaluationType : NllEvalType = observed,
            asimov : Optional[int] = None, **kwargs ) -> float:
        """
        get the nll for a signal strength modifier mu
        :param evaluationType: one of: observed, apriori, aposteriori
        :asimov: get for asimov data with this mu, or None
        """
        if asimov != None and abs(asimov)>1e-8 and abs(asimov-1)>1e-8:
            raise SModelSError (
               "currently we only handle asimov data for 0. or 1." )
        if "expected" in kwargs:
            import warnings
            warnings.warn ( "flag 'expected' in theoryPrediction.getRValue() renamed to evaluationType, please adapt!", DeprecationWarning, stacklevel=2 )
            evaluationType = kwargs["expected"]
        for k,v in kwargs.items():
            if k not in [ "pmSigma" ]:
                logger.error ( f"unknown argument {k} in theoryPrediction.likelihood()" )

        # for truncated gaussians the fits only work with negative signals!
        nll = self.statsComputer.nll(poi_test = mu,
                evaluationType = evaluationType, asimov = asimov, **kwargs )
        return nll

    @whenDefined
    def likelihood(self, mu : float = 1.0, evaluationType : NllEvalType = observed,
            return_nll : bool =False, asimov : Optional[int] = None,
            **kwargs ) -> float:
        """
        get the likelihood for a signal strength modifier mu.
        this is a method to prepare for a transition to dealing with nlls only

        :param evaluationType: one of: observed, apriori, aposteriori
        """
        mnll = self.nll ( mu=mu, evaluationType=evaluationType,
                         asimov=asimov, **kwargs )
        return self.nllToLikelihood ( mnll, return_nll )

    def nllToLikelihood ( self, nll : Union[None,float], return_nll : bool ) -> Union[None, float]:
        """ if not return_nll, then compute likelihood from nll """
        if return_nll:
            return nll
        return np.exp ( - nll ) if nll is not None else None

    @whenDefined
    @lru_cache
    def computeStatistics(self, evaluationType : NllEvalType = observed ) -> Dict[str, Any]:
        """
        Compute the likelihoods, and upper limit for this theory prediction.
        The resulting values are stored as the likelihood, lmax, and lsm
        attributes.
        :param evaluationType: one of: observed, apriori, aposteriori
        """
        # Compute likelihoods and related parameters:
        llhdDict = self.statsComputer.get_five_values(
                evaluationType = evaluationType, return_nll = True )
        return llhdDict


class TheoryPredictionList(object):
    """
    An instance of this class represents a collection of theory prediction
    objects.
    """

    def __init__(self, theoryPredictions: Union[None, list[TheoryPrediction], 'TheoryPredictionList'] = None, maxCond: Optional[float] = None):
        """
        Initializes the list.

        :parameter theoryPredictions: list of TheoryPrediction objects
        :parameter maxCond: maximum relative violation of conditions for valid
        results. If defined, it will keep only the theory predictions with
        condition violation < maxCond.
        """
        self._theoryPredictions = []
        if theoryPredictions and isinstance(theoryPredictions,
                                            (TheoryPredictionList,list)):

            if not maxCond:
                self._theoryPredictions = theoryPredictions
            else:
                newPredictions = []
                for theoPred in theoryPredictions:
                    mCond = theoPred.getmaxCondition()
                    if mCond != "N/A" and round(mCond/maxCond, 2) > 1.0:
                        continue
                    else:
                        newPredictions.append(theoPred)
                self._theoryPredictions = newPredictions

    def append(self, theoryPred: TheoryPrediction):
        self._theoryPredictions.append(theoryPred)

    def __str__(self) -> str:
        if len(self._theoryPredictions) == 0:
            return "no predictions."
        ret = f"{len(self._theoryPredictions)} predictions: "
        ret += ", ".join([str(s) for s in self._theoryPredictions])
        return ret

    def __iter__(self):
        for theoryPrediction in self._theoryPredictions:
            yield theoryPrediction

    def __getitem__(self, index: int) -> TheoryPrediction:
        return self._theoryPredictions[index]

    def __len__(self) -> int:
        return len(self._theoryPredictions)

    def __add__(self, theoPredList: 'TheoryPredictionList') -> Optional['TheoryPredictionList']:
        if isinstance(theoPredList, TheoryPredictionList):
            res = TheoryPredictionList()
            res._theoryPredictions = self._theoryPredictions + theoPredList._theoryPredictions
            return res
        else:
            return None

    def __radd__(self, theoPredList: 'TheoryPredictionList') -> 'TheoryPredictionList':
        if theoPredList == 0:
            return self
        else:
            return self.__add__(theoPredList)

    def removeRNone(self):
        """
        Remove predictions for which r-value = None
        (such as when the UL computer fails due to convergence issues).
        """

        tpList = [tp for tp in self._theoryPredictions
                  if tp.getRValue() is not None]
        self._theoryPredictions = tpList[:]

    def sortTheoryPredictions(self):
        """
        Reverse sort theoryPredictions by R value.
        Used for printer.
        """
        self._theoryPredictions = sorted(
            self._theoryPredictions,
            key=lambda theoPred: (theoPred.getRValue() is not None, theoPred.getRValue()),
            reverse=True,
        )


class TheoryPredictionsCombiner(TheoryPrediction):
    """
    Facility used to combine theory predictions from different analyses.
    If a list with a single TheoryPrediction is given, return the TheoryPrediction
    object.
    """

    def __new__(cls,theoryPredictions: list,
                slhafile : Union[None,str] = None,
                deltas_rel : Union[float,None] = None ):
        """
        If called with a list containing a single TheoryPrediction, return the TheoryPrediction object.
        Otherwise, create a TheoryPredictionsCombiner object.
        """

        if len(theoryPredictions) == 1:
            return theoryPredictions[0]
        else:
            tpCombiner = super(TheoryPredictionsCombiner, cls).__new__(cls)
            return tpCombiner

    def __init__( self, theoryPredictions: list,
                  slhafile : Union[None,str]=None,
                  deltas_rel : Union[float,None]=None ):
        """
        Constructor.

        :param theoryPredictions: the List of theory predictions
        :param slhafile: optionally, the slhafile can be given, for debugging
        :param deltas_rel: relative uncertainty in signal (float).
                           Default value is 20%.
        """

        if len(theoryPredictions) == 0:
            raise SModelSError("asking to combine zero theory predictions")

        self.theoryPredictions = theoryPredictions
        self.slhafile = slhafile
        if deltas_rel is None:
            from smodels.base.runtime import _deltas_rel_default

            deltas_rel = _deltas_rel_default
        self.deltas_rel = deltas_rel
        from smodels.statistics.statsTools import StatsComputer
        self.statsComputer = StatsComputer.forAnalysisCombination(theoryPredictions, deltas_rel=deltas_rel)

    @classmethod
    def selectResultsFrom(cls, theoryPredictions : Union[List[TheoryPrediction],TheoryPredictionList],
                          anaIDs : List[str] ) -> Optional['TheoryPredictionsCombiner']:
        """
        Select the results from theoryPrediction list which match one
        of the IDs in anaIDs. If there are multiple predictions for the
        same ID for which a likelihood is available, it gives priority
        to the ones with largest evaluationType r-values.

        :param theoryPredictions: list of TheoryPrediction objects
        :param anaIDs: list with the analyses IDs (in string format) to be combined
        :return: a TheoryPredictionsCombiner object for the selected predictions.
                 If no theory prediction was selected, return None.
        """

        # First select the theory predictions which correspond to the analyses to be combined
        filteredTPs = [tp for tp in theoryPredictions if tp.analysisId() in anaIDs]
        filteredIDs = set([tp.analysisId() for tp in filteredTPs])
        # Now remove results with no likelihood available
        selectedTPs = [tp for tp in filteredTPs if tp.likelihood() is not None]
        selectedIDs = set([tp.analysisId() for tp in selectedTPs])
        # Warn the user concerning results with no likelihoods:
        for anaID in filteredIDs.difference(selectedIDs):
            logger.info(
                f"No likelihood available for {anaID}. This analysis will not be used in analysis combination." )
        # If no results are available, return None
        if len(selectedTPs) == 0:
            return None

        # Define a hierarchy for the results:
        priority = {"combined": 2, "efficiencyMap": 1, "upperLimit": 0}
        # Now sort by highest priority and then by highest evaluationType r-value:
        selectedTPs = sorted(
            selectedTPs, key=lambda tp: (priority[tp.dataType()],
                                 tp.getRValue(evaluationType=apriori) is not None,
                                 tp.getRValue(evaluationType=apriori))
        )
        # Now get a single TP for each result
        # (the highest ranking analyses with r != None come last
        # and are kept in the dict)
        uniqueTPs = {tp.analysisId(): tp for tp in selectedTPs}
        uniqueTPs = list(uniqueTPs.values())

        combiner = cls(uniqueTPs)
        return combiner

    def dataId(self) -> str:
        """
        Return a string with the IDs of all the datasets used in the combination.
        """
        ids = [str(tp.dataset.getID()) for tp in self.theoryPredictions]
        ret = ",".join(ids)

        return ret

    def analysisId(self) -> str:
        """
        Return a string with the IDs of all the experimental results
        used in the combination.
        """

        ret = ",".join(sorted([tp.analysisId() for tp in self.theoryPredictions]))

        return ret

    def dataType(self, short: bool = False) -> str:
        """
        Return its type (combined)
        :param: short, if True, return abbreviation (anacomb)
        """
        if short:
            return "comb"
        else:
            return "combined"

    @property
    def xsection(self) -> UnitXSec:
        """
        Return the total cross-section summed over all combined theory predictions.
        """

        if getattr(self, "_xsection", None) is None:
            ret = 0.0 * fb
            if self.theoryPredictions is not None:
                for tp in self.theoryPredictions:
                    ret += tp.xsection
            self._xsection = ret
        return self._xsection

    def getmaxCondition(self) -> float:
        """
        Returns the maximum xsection from the list conditions

        :returns: maximum condition xsection (float)
        """
        conditions = [tp.getmaxCondition() for tp in self.theoryPredictions]
        return max(conditions)

    def getTxNamesWeights(self, sort : bool = True ) -> dict:
        """
        Returns a dictionary with the txname objects as keys
        and their total weights as values.
        :param sort: If True, the dictionary is sorted according to
        the largest weights.
        """

        txnamesWeightsDict = {}
        for theoPred in self.theoryPredictions:
            txW = theoPred.getTxNamesWeights(sort=False)
            for tx,w in txW.items():
                if tx not in txnamesWeightsDict:
                    txnamesWeightsDict[tx] = 0.0
                txnamesWeightsDict[tx] += w

        if sort:
            txnamesWeightsDict = dict(sorted(txnamesWeightsDict.items(),
                                      key=lambda x: (x[1],x[0]), reverse=True))

        return txnamesWeightsDict

    def getLlhds(self, **kwargs ) -> dict:
        """
        Facility to access the likelihoods for the individual analyses and
        the combined likelihood.
        Returns a dictionary with the analysis IDs as keys and the likelihood
        values as values.  Mostly used for plotting the likelihoods.

        :param muvals: List with values for the signal strenth for which
        the likelihoods must be evaluated.
        :param evaluationType: returns the observed/priori expected/posteriori expected likelihood values.
        :param normalize: If True normalizes the likelihoods such that they
        sum up to one over muvals.
        """
        return self.statsComputer.getLlhds( **kwargs )

    def describe(self) -> str:
        """returns a string containing a list of all analysisId and dataIds"""
        ids = []
        for tp in self.theoryPredictions:
            ids.append(f"{tp.analysisId()}:{tp.dataId()}")
        return f"SRs: {', '.join(ids)}"


def theoryPredictionsFor(database : Database, smsTopDict : Dict,
        maxMassDist : float = 0.2, useBestDataset : bool = True,
        combinedResults : bool = True,
        deltas_rel : Union[None,float] = None) -> list:
    """
    Compute theory predictions for the given experimental result, using the list of
    SMS in smsTopDict.
    For each Txname appearing in expResult, it collects the SMS and
    efficiencies, combine the SMS and compute the conditions  (if exist).

    :parameter database: the database with the selected experimental results
    :parameter smsTopDict: dictionary of SMS, where the canonical names are keys and the TheorySMS objects are values.
                           (TopologyDict object)
    :parameter maxMassDist: maximum mass distance for clustering SMS (float)
    :parameter useBestDataset: If True, uses only the best dataset (signal region).
               If False, returns predictions for all datasets (if combinedResults is False),
               or only the combinedResults (if combinedResults is True).
    :parameter combinedResults: add theory predictions that result from
               combining datasets.
    :parameter deltas_rel: relative uncertainty in signal (float). Default value is 20%.

    :returns:  a TheoryPredictionList object containing a list of TheoryPrediction
               objects
    """
    if deltas_rel is None:
        from smodels.base.runtime import _deltas_rel_default
        deltas_rel = _deltas_rel_default

    if not isinstance(database,Database):
        errorMsg = "The argument for theoryPredictionsFor should be a"
        errorMsg += f" database with the selected experimental results and not {type(database)}"
        logger.error(errorMsg)
        raise SModelSError(errorMsg)

    # Compute matches between TheorySMS from decomposition and the
    # (unique) ExpSMS in the database
    expSMSDict = database.expSMSDict
    # Compute dictionary with matches:
    smsMatch = expSMSDict.getMatchesFrom(smsTopDict)

    ret = []
    for expResult in database.expResultList:
        dataSetResults = []
        #  Compute predictions for each data set (for UL analyses there is one single set)
        for dataset in expResult.datasets:
            predList = _getDataSetPredictions(dataset, smsMatch, expSMSDict,
                                              maxMassDist, deltas_rel)
            if predList:
                dataSetResults.append(predList)
        if not dataSetResults:  # no results at all?
            continue

        #  For results with more than one dataset keep all dataset predictions
        if len(dataSetResults) == 1:  # only a single dataset? Easy case.
            expResults = dataSetResults[0]
        else:
            if combinedResults: # Include combination
                combinedRes = _getCombinedResultFor(dataSetResults, expResult,
                                                    deltas_rel)
                if combinedRes is not None:
                    dataSetResults.append(combinedRes) # Add the combined result to the list of results
            if not useBestDataset: #  Report all datasets
                expResults = sum(dataSetResults)
            else:
                expResults = TheoryPredictionList()
                bestRes = _getBestResult(dataSetResults)
                if bestRes is not None:
                    expResults.append(bestRes) # Best result = combination if available

        # A SR not entering any combination can be the most sensitive result
        if len(expResults) == 1 and isinstance(expResults[0].dataset, CombinedDataSet): # We only have 1 result, and it is a combined result
            bestPred = expResults[0]
            bestExpectedR = bestPred.getRValue(evaluationType=apriori)
            bestXsec = bestPred.xsection
            if bestExpectedR is None:
                bestExpectedR = 0.0
                bestXsec = 0.0*fb

            for predList in dataSetResults:
                for tpred in predList:
                    dataset = tpred.dataset
                    if isinstance(dataset, CombinedDataSet): continue # It is the combined dataset, don't compare it to itself
                    regionType = regionTypeOf(dataset)
                    if regionType == 'SR': # Only a SR can be the best SR
                        # We are interested in SR that are not combined -> Check if it is the case
                        isCombinedWith = []
                        assert hasattr ( dataset, "dataInfo" ), "why does the dataset here not have a dataInfo?"
                        dataId = dataset.getID()
                        if hasattr ( expResult.globalInfo, "regionMappings" ) and not hasattr ( expResult.globalInfo, "regionSets" ):
                            raise SModelSError ( f"{expResult.globalInfo.id} has regionMappings but no regionSets" )
                        for regionSetName in expResult.globalInfo.statModels.keys():
                            regionList = expResult.globalInfo.regionSets[regionSetName] # List of labels for the signal regions
                            for region in regionList:
                                if hasattr ( expResult.globalInfo, "regionMappings" ):
                                    regionDict = expResult.globalInfo.regionMappings[region] # dictionary mapping the label to the smodels, pyhf,... names
                                    if dataId == regionDict['smodels']:
                                        for reg in regionList:
                                            regDict = expResult.globalInfo.regionMappings[reg ]
                                            isCombinedWith.append(regDict['smodels'])
                                elif dataId == region:
                                    isCombinedWith += regionList

                        if isCombinedWith: # The region belongs to a combination set? Yes: check if it is really combined; No: all good, can be a bestSR candidate
                            isCombinedWith = set(isCombinedWith)
                            isCombinedWith.remove(dataId)

                            # Do not consider the region only if it exists a combined result with it, i.e. if other regions among its combination set have a result
                            datasetResultsId = [tp.dataset.getID() for tpList in dataSetResults for tp in tpList]
                            if any([True if region in datasetResultsId else False for region in isCombinedWith]):
                                continue

                        xsec = tpred.xsection
                        expectedR = (xsec/dataset.getSRUpperLimit(evaluationType=apriori)).asNumber()
                        if expectedR > bestExpectedR or (expectedR == bestExpectedR and xsec > bestXsec):
                            bestExpectedR = expectedR
                            bestXsec = xsec
                            bestPred = tpred

            expResults = TheoryPredictionList([bestPred])

        for theoPred in expResults:
            theoPred.expResult = expResult
            theoPred.deltas_rel = deltas_rel
            # Check if region corresponds to a CR or VR, in which case we do not report the upper limit
            regionType = regionTypeOf(theoPred.dataset)
            if regionType not in [ "CR", "VR" ]:
                theoPred.upperLimit = theoPred.getUpperLimit()
            else:
                theoPred.upperLimit = None

        expResults.sortTheoryPredictions()

        for theoPred in expResults:
            ret.append(theoPred)

    tpList = TheoryPredictionList(ret)
    # tpList.removeRNone() # Remove results with r = None
    tpList.sortTheoryPredictions()

    return tpList

def regionTypeOf ( region : Any ) -> Union[None,str]:
    """
    A quality of life function to know the type of a dataset (SR, CR or VR).
    :region: an efficiency-map-type dataset.
    :returns: the corresponding value given to regionMappings,
              'SR' if there is no regionMappings, or if it is a combined dataset,
              'CR' if the region is tagged as such in its corresponding regionMappings,
              and None if the region is not an EM-type dataset or if the globalInfo as a regionMappings but it does not include the region.
    """
    if isinstance(region,CombinedDataSet):
        return 'SR' # Combined dataset is considered as 'SR'
    if region.dataInfo.dataType != 'efficiencyMap':
        return None # Dataset is not efficiency-map-type
    regionType = 'SR' # By default we assume it is a SR
    globalInfo = region.globalInfo

    if hasattr(globalInfo,"regionMappings"):
        assert type ( globalInfo.regionMappings) == dict, \
            f"{expResult.globalInfo.id} regionMappings are not a dict"
        regionDict = globalInfo.regionMappings.get(region.dataInfo.dataId, None)
        anaId = globalInfo.id
        if regionDict is None:
            logger.warning ( f"Cannot evaluate the type of {region} from {anaId}, it is not listed in the regionMappings dict!" )
            return None
        regionType = regionDict.get("type", None)
        if regionType is None:
            logger.warning ( f"No type found in the regionMappings dict of {anaId} for {region}" )

    return regionType

def _getCombinedResultFor(dataSetResults: List[TheoryPredictionList], expResult: Any,
        deltas_rel: Optional[float] = None) -> Union[None,TheoryPredictionList]:
    """
    Compute the combined result for all datasets, if a statistical model is
    available. Return a TheoryPrediction object
    with the signal cross-section summed over all the signal regions
    and the respective upper limit.

    :param datasetPredictions: List of TheoryPrediction objects
    for each signal region
    :param expResult: ExpResult object corresponding to the experimental result
    :param deltas_rel: relative uncertainty in signal (float)

    :return: TheoryPrediction object
    """

    if len(dataSetResults) == 1:
        tpList = dataSetResults[0]
        return tpList
    elif not expResult.hasStatsModel():
        return None

    statsModels = expResult.globalInfo.statModels

    # Don't give combined result if all regions are CRs
    regionTypeDict = {}
    for predList in dataSetResults:
        for tpred in predList:
            regionTypeDict[tpred.dataId()] = regionTypeOf(tpred.dataset)

    if all(regionType != 'SR' for regionType in regionTypeDict.values()):
        return None

    datasetPredictions = []
    for predList in dataSetResults:
        if len(predList) != 1:
            raise SModelSError("Results with multiple datasets should have a single theory prediction (EM-type)!")
        pred = predList[0]
        if len(pred.datasetPredictions) != 1:
            raise SModelSError("A theory prediction should contain a single dataset!")
        dsPred = pred.datasetPredictions[0]
        datasetPredictions.append(dsPred)


    # The combined dataset holds all datasets of the experimental result
    # (including the ones without a signal prediction), which are
    # required for building the statistical model
    combinedDataset = CombinedDataSet(expResult)
    theoryPrediction = TheoryPrediction(datasetPredictions, dataset=combinedDataset)
    theoryPrediction.statsComputer = getStatsComputerFor(datasetPredictions,
                                                         statsModels=statsModels,
                                                         deltas_rel=deltas_rel,
                                                         dataset=combinedDataset)

    tpList = TheoryPredictionList([theoryPrediction])
    return tpList

def getStatsComputerFor(datasetPredictions: List[DataSetPrediction],
                         statsModels: Optional[Dict] = None,
                         deltas_rel: Optional[float] = None,
                         dataset: Optional[CombinedDataSet] = None) -> Any:
    """
    Returns a StatsComputer object for the given list of DataSetPrediction objects.
    If no statistical model is available, returns the statsComputer for a single bin or upper limit result (depending on the type of the dataset).

    :param dataset: CombinedDataSet with all the datasets of the experimental
                    result (required when combining multiple datasets)
    """
    from smodels.statistics.statsTools import StatsComputer

    statsComputer = StatsComputer.forDataSetPredictions(datasetPredictions,
                                                         statsModels, deltas_rel,
                                                         dataset=dataset)

    return statsComputer



def _getBestResult(dataSetResults: list) -> Optional[TheoryPrediction]:
    """
    Returns the best result according to the evaluationType upper limit.
    If a combined result is included in the list, always return it.

    :param datasetPredictions: list of TheoryPredictionList objects
    :return: best result (TheoryPrediction object)
    """

    # In the case of UL analyses or efficiency-maps with a single signal region
    # return the single result:
    if len(dataSetResults) == 1:
        return dataSetResults[0]

    # If combination is included, always return it
    for predList in dataSetResults:
        for tp in predList:
            if isinstance(tp.dataset,CombinedDataSet):
                return tp


    # For efficiency-map analyses with multipler signal regions,
    # select the best one according to the evaluationType upper limit:
    bestExpectedR = 0.0
    bestXsec = 0.0*fb
    bestPred = None
    for predList in dataSetResults:
        if len(predList) != 1:
            logger.error("Multiple clusters should only exist for upper limit results!")
            raise SModelSError()

        dataset = predList[0].dataset
        if dataset.getType() != "efficiencyMap":
            txt = (
                "Multiple data sets should only exist for efficiency map results, but we have them for %s?"
                % (predList[0].analysisId())
            )
            logger.error(txt)
            raise SModelSError(txt)

        regionType = regionTypeOf(dataset)
        if regionType != "SR":
            continue

        pred = predList[0]
        xsec = pred.xsection
        expectedR = (xsec/dataset.getSRUpperLimit(evaluationType=apriori)).asNumber()
        if expectedR > bestExpectedR or (expectedR == bestExpectedR and xsec > bestXsec):
            bestExpectedR = expectedR
            bestPred = pred
            bestXsec = xsec

    return bestPred

def _getDataSetPredictions(dataset: Any, smsMatch: dict,
        smsDict: Any, maxMassDist: float, deltas_rel: Optional[float] = None) \
        -> Optional[TheoryPredictionList]:
    """
    Compute theory predictions for a given data set.
    For upper-limit results returns the list of theory predictions for the
    experimental result.  For efficiency-map results returns the list of theory
    predictions for the signal region.  Uses the list of SMS in
    smsTopDict.
    For each Txname appearing in dataset, it collects the SMS and efficiencies,
    combine the masses (if needed) and compute the conditions (if existing).

    :parameter dataset: Data Set to be considered (DataSet object)
    :parameter smsTopDict: dictionary of SMS, where the canonical names
    are keys and the TheorySMS objects are values.  (TopologyDict object)
    :parameter maxMassDist: maximum mass distance for clustering SMS (float)
    :returns:  a TheoryPredictionList object containing a list of
    TheoryPrediction objects
    """
    if deltas_rel is None:
        from smodels.base.runtime import _deltas_rel_default
        deltas_rel = _deltas_rel_default

    predictionList = TheoryPredictionList()
    #  Select SMS belonging to expResult and apply efficiencies
    smsList = _getSMSFor(dataset,smsMatch,smsDict)

    if len(smsList) == 0:
        return None

    #  Check dataset sqrts format:
    if (dataset.globalInfo.sqrts/TeV).normalize()._unit:
        ID = dataset.globalInfo.id
        logger.error(f"Sqrt(s) defined with wrong units for {ID}")
        return False

    # Compute relevant SMS weights
    newList = []
    for sms in smsList:
        # Get cross-sections for correct CM energy:
        sms.weight = sms.weightList.getXsecsFor(dataset.globalInfo.sqrts)
        if not sms.weight:
            continue
        # Get largest weight (in case there are LO, NLO,... values)
        sms.weight = sms.weight.getMaxXsec()
        # Multiply weight by SMSs efficiency:
        sms.weight = sms.weight*sms.eff
        newList.append(sms)
    smsList = newList[:]


    #  Combine SMS according to their respective constraints and masses
    #  (For efficiencyMap analysis group all SMS)
    clusters = _combineSMS(smsList, dataset, maxDist=maxMassDist)

    #  Collect results and evaluate conditions
    for cluster in clusters:
        datasetPredictions = [DataSetPrediction(dataset,cluster.smsList,
                                                cluster.averageSMS)]
        theoryPrediction = TheoryPrediction(datasetPredictions)
        theoryPrediction.statsComputer = getStatsComputerFor(datasetPredictions,
                                                             statsModels=None,
                                                             deltas_rel=deltas_rel)
        # Skip results with too small (invisible) cross-sections
        if theoryPrediction.xsection < 1e-6*fb:
            continue

        predictionList._theoryPredictions.append(theoryPrediction)

    if len(predictionList) == 0:
        return None
    else:
        return predictionList


def _getSMSFor(dataset: Any, smsMatch: dict, smsDict: Any) -> list:
    """
    Get SMS that belong to any of the TxNames in dataset
    (appear in any of constraints in the result).

    :parameter dataset:  Data Set to be considered (DataSet object)
    :parameter smsMatch: dictionary with unique ExpSMS as keys and
    the corresponding list of (matched TheorySMS, orignal TheorySMS) as values
    :returns: list of SMS (TheorySMS objects)
    """

    smsList = []
    for txname in dataset.txnameList:
        # Loop over unique SMS for the given txname:
        for smsLabel,txsms in smsDict[txname].items():
            for sms,sms_orig in smsMatch[txsms]:
                # Tag the original SMS as covered:
                sms_orig.setCoveredBy(dataset.globalInfo.type)
                newSMS = sms.copy()
                newSMS = smsDict.setTxNodeOrdering(newSMS,txname,smsLabel)
                # Compute efficiency
                eff = txname.getEfficiencyFor(newSMS)
                if eff is None or abs(eff) < 1e-14:
                    continue
                # Tag the original SMS as tested:
                sms_orig.setTestedBy(dataset.globalInfo.type)
                newSMS.eff = eff
                newSMS.txname = txname
                newSMS.txlabel = smsLabel
                smsList.append(newSMS)

    return smsList


def _combineSMS(smsList: list, dataset: Any, maxDist: float) -> \
        list[clusterTools.SMSCluster]:
    """
    Combine SMS according to the data set type.
    If expResult == upper limit type, first group SMS with different TxNames
    and then into mass clusters.
    If expResult == efficiency map type, group all SMS into a single cluster.

    :parameter smsList: list of SMS (TheorySMS objects)
    :parameter expResult: Data Set to be considered (DataSet object)
    :returns: list of SMS clusters (SMSCluster objects)
    """

    clusters = []
    tpe = dataset.getType()

    if tpe == "efficiencyMap":  # cluster all SMS
        clusters += clusterTools.clusterSMS(smsList, maxDist, dataset)
    elif tpe == "upperLimit":  # Cluster each txname individually
        txnames = list(set([sms.txname for sms in smsList]))
        for txname in txnames:
            txnameSMS = [sms for sms in smsList if sms.txname is txname]
            clusters += clusterTools.clusterSMS(txnameSMS, maxDist, dataset)
    else:
        logger.warning(f"Unkown data type: {tpe}. Data will be ignored.")

    return clusters
