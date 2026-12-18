#!/usr/bin/env python3

"""
.. module:: nnInterface
   :synopsis: Code that delegates the computation of limits and
   likelihoods to machine learned models

.. moduleauthor:: Wolfgang Waltenberger <wolfgang.waltenberger@gmail.com>

"""

from typing import Union, Text, Tuple, Callable, Optional
import copy
import numpy as np
import sys
import onnxruntime
from smodels.base.smodelsLogging import logger
from smodels.base.physicsUnits import UnitLumi, UnitXSec
from smodels.statistics.basicStats import determineBrentBracket, CLsfromNLL, \
         observed, apriori, aposteriori, NllEvalType, \
         CLsWithErrorsfromNLL
from smodels.statistics.exceptions import SModelSStatisticsError as SModelSError
from scipy import optimize, differentiate
from smodels.tools.caching import roundCache, lru_cache
from smodels.tools.caching import mu_digits

nninfo = {
    "hasgreeted": False,
    "repeat": 0
}

nnSettings = {
    "errs_on_min": True
}

def clsRootFunc( mu : float, return_type: Text, obj : Callable,
        evaluationType : NllEvalType, nll_min : float, nll_minA : float,
        mu_hat : float, nSigma : int, nnSigma : int,
        s_nll_min : Optional[float], s_nll_minA : Optional[float] ) \
        -> Union[float,Tuple]:
    """ the cls root function for the ml models.

    :param nnSigma: 0 for the central value, or +1/-1 to shift the
                    likelihood by the uncertainty of the NN model.
                    This is exclusively the error returned by the NN
                    model, not any other statistical or systematic error.
    """
    # at - infinity this should be .95,
    # at + infinity it should -.05
    # Make sure to always compute the correct llhd value (from
    # theoryPrediction)
    # and not used the cached value (which is constant for mu~=1 an mu~=0)
    nllA = obj.nll(mu, asimov = 0, nnSigma = 0, evaluationType = evaluationType )
    s_nllA, s_nll = None, None
    if nnSigma != 0:
        # s_nllA = 0. # abs ( obj.nll( mu, asimov = 0,
        #       nnSigma = 1 ) - nllA )
        s_nllA = abs ( obj.nll( mu, asimov = 0, nnSigma = 1,
                       evaluationType = evaluationType ) - nllA )
    if evaluationType == aposteriori:
        nll = nllA
        if nnSigma != 0:
            s_nll = s_nllA
    else:
        nll = obj.nll ( mu, evaluationType=evaluationType,
                        asimov = None, nnSigma = 0 )
        if nnSigma != 0:
            s_nll = abs ( obj.nll ( mu, evaluationType=evaluationType,
                                    asimov = None, nnSigma = 1 ) - nll )
    if nnSigma == 0:
        ret = None
        if nll is not None and nllA is not None:
            ret = CLsfromNLL( nllA, nll_minA, nll, nll_min, (mu_hat > mu), \
                              return_type=return_type, nSigma = nSigma )
        return ret
    if nll is None or nllA is None:
        ret = None, None
    else:
        ret = CLsWithErrorsfromNLL(nllA, nll_minA, nll, nll_min, \
                   s_nllA, s_nll_minA, s_nll, s_nll_min, (mu_hat > mu), \
                   return_type=return_type, nSigma = nSigma )
    return ret[0]+nnSigma*ret[1]

class NNData:
    """
    Holds data for use in the machine learned models
    :ivar nsignals: signal predictions list divided into sublists,
    one for each json file
    :ivar regionSet: the label for the set of signal regions used by the onnx model.
    """

    def __init__(self, nsignals: dict, dataObject: object, regionSet : str = ""):
        self.nsignals = nsignals  # fb
        self.dataObject = dataObject
        self.globalInfo = dataObject.globalInfo
        datasets = [ds.getID() for ds in self.dataObject.origdatasets]
        self.origDataSetOrder = datasets
        self.regionSet = regionSet
        self.getTotalYield()

    def getTotalYield ( self ) -> float:
        """ the total yield in all signal regions """
        S = 0
        for signal in self.nsignals.values():
            if isinstance(signal, list):
                for sig in signal:
                    S += sig
            else:
                S += signal
        self.totalYield = S

    def getTotalXSec ( self ) -> UnitXSec:
        return self.totalYield / self.globalInfo.lumi

class NNUpperLimitComputer:
    """
    Class that computes the upper limit using the jsons files and signal
    informations in the 'data' instance of 'NNData'
    """

    def __init__( self, data : NNData, cl : float = 0.95,
            lumi : Optional[UnitLumi] = None, onnxfilename : str = "?" ):
        """

        :param data: instance of 'NNData' holding the signals information
        :param cl: confdence level at which the upper limit is desired
        to be computed
        :param lumi: optional luminosity
        :ivar data: created from data
        :ivar nsignals: signal predictions list divided into sublists,
        one for each json file
        :ivar zeroSignalsFlag: list boolean flags in case all signals are zero
        for a specific json
        :ivar cl: created from cl
        :ivar alreadyBeenThere: boolean flag that identifies when nsignals
        accidentally passes twice at two identical values
        """
        self.data = data
        self.name = f"{data.globalInfo.id}:{onnxfilename}"
        self.allowNegativeSignals = False
        self.dataType = "nn"
        self.regionSet = getattr(data,"regionSet","")

        regionSet = getattr(data,"regionSet", "")
        self.statsModelName = f"{regionSet} (onnx)"

        from smodels.base.runtime import onnx_session_options as session_options
        """
        session_options = copy.deepcopy ( onnx_session_options )
        import onnxruntime
        version = onnxruntime.__version__.split(".")
        if int(version[0])<=1 and int(version[1])<=20:
            session_options={ "inter_op_num_threads": 1,
                              "intra_op_num_threads": 1 }
        """
        if onnxfilename not in self.data.globalInfo.cachedModels:
            logger.error ( f"could not find {onnxfilename} among cached models")
            sys.exit(-1)
        onnxb = data.globalInfo.cachedModels[onnxfilename]
        ## disable telemetry
        import os, sys
        # it seems via setting an environment variable is the safer bet
        os.environ["ORT_DISABLE_TELEMETRY"] = "1"
        import onnxruntime as ort
        # but lets keep also the 'cleaner' version in
        ort.disable_telemetry_events()
        oll_dir = f"{os.path.dirname(__file__)}/"
        sys.path.insert ( 0, oll_dir )
        from hep_olll.nnAdapter import NNAdapter
        self.adaptor = NNAdapter ( onnxb, onnxfilename,
             session_options = session_options,
             validate_metadata = False )

        # del self.data.globalInfo.onnxes # we wont need that, thank you
        self.lumi = lumi
        self.nsignals = copy.deepcopy ( self.data.nsignals )
        logger.debug( f"Signals : {self.nsignals}" )
        # self.zeroSignalsFlag = self.data.zeroSignalsFlag
        self.cl = cl

        self.alreadyBeenThere = (
            # boolean to detect whether self.signals
            # has returned to an older value
            False
        )
        self.welcome()
        self.checkConsistencyMu0()

    def myNLL ( self, x : list ) -> np.array:
        if type(x) in [ list, np.array, np.ndarray ]:
            ret = []
            for xi in x:
                ret.append ( self.myNLL ( xi ) )
            return np.array ( ret )
        d = self._actual_nll ( x )
        ret = d[ self.str_nll ]
        return ret

    def getSigmaMu ( self, mu : float, str_nll : str ) -> float:
        """ get sigma at mu
        :param str_nll: what nll to ask, e.g. nll_obs_1

        :returns: sigma
        """
        self.str_nll = str_nll
        o = differentiate.hessian ( self.myNLL, np.array ( [ mu ]  ) )
        hessian = o.ddf[0][0][0]
        sigma_mu = 0.
        if hessian > 0.:
            sigma_mu = np.sqrt ( 1. / hessian )
        return sigma_mu

    def getTotalXSec ( self ) -> UnitXSec:
        return self.data.getTotalXSec()

    def isControlRegion ( self, srname : str ) -> bool:
        """ check if srname is control region
        :returns: true if srname is control region
        """
        srname0 = srname
        if srname.endswith ( "-0" ):
            srname0 = srname[:-2]
        for region in self.data.globalInfo.regionMappings.values():
            if srname == region["onnx"]:
                ret = region["type"]=="CR"
                return ret
            if srname0 == region["onnx"]:
                ret = region["type"]=="CR"
                return ret
        return False

    def checkConsistencyMu0 ( self ):
        """ when getting predictions for bkg_yields (SRs) and obs_yields (CRs),
        nll_*_mu0 == nll_*_mu1. check for this.
        """
        tolerance = 3e-2 # FIXME eventually we need to lower this number
        nlls = self._actual_nll ( mu = 0. )
        errors = {}
        for label in [ "nll_exp", "nll_obs", "nllA_exp", "nllA_obs" ]:
            nll0, nll1 = nlls[f"{label}_0"], nlls[f"{label}_1"]
            err = 2. * abs ( nll1-nll0 ) / ( nll1+nll0 )
            errors[label]=err
            if err > tolerance:
                raise SModelSError ( f"error for {self.name} {label} for mu=0 is too large: {err:.2g}>{tolerance:.1g}" )

    def totalYieldsFromSignals ( self, mu : float ) -> dict :
        """ given the signal yields self.nsignals, return the total
        yields, signal + background

        :param mu: signal strength multiplier to test
        :returns: list of total yields
        """

        yields = [] # obsolete
        yields = {}
        for srname,smyield in self.adaptor.onnxMeta["bkg_yields"].items():
            p1 = srname.rfind("-")
            realname = srname[:p1]
            if realname not in self.nsignals:
                realname = f"{realname}[{srname[p1+1:]}]"
                if realname not in self.nsignals:
                    continue
                assert realname in self.nsignals, \
                  f"nnInterface: cannot find sr name {realname} in '{' '.join(self.nsignals.keys())}'"
            # smodelsname = self.data.globalInfo
            signal = float ( self.nsignals[realname]*mu )
            if self.isControlRegion ( srname ):
                if hasattr ( self.data.globalInfo, "includeCRs" ) and self.data.globalInfo.includeCRs == False:
                    continue
                obsyield = self.adaptor.onnxMeta["obs_yields"][srname]
                ## seems like a CR! replaced bkgexpected with observed (postfit)
                smyield = obsyield
            tot = smyield + signal
            yields[srname ] = tot
        return yields

    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def _actual_nll(self, mu : float,
        outputType : Optional[str] = None ) -> Optional[Union[dict, float]]:
        """ the method that really wraps around the llhd computation.
        :param outputType: if None return dictionary with all
        values, else supply string, e.g. nll_obs_1, for observed at mu=1.

        :returns: dictionary with nlls, obs and exp, mu=0 and 1
        """
        try:
            mu = mu[0]
        except (TypeError,IndexError):
            pass

        # from signal yields compute total yields
        yields = self.totalYieldsFromSignals( mu )
        ret = self.adaptor.predict(yields, yields_are_signal_yields = False )

        if outputType == None:
            return ret
        # we return what has been asked
        if outputType in ret:
            return ret[ outputType ]
        logger.error ( f"outputType {outputType} unknown. should be one of: None, nll_obs_1, etc" )
        sys.exit(-1)

    def welcome(self):
        """
        greet the world
        """

        if nninfo["hasgreeted"]:
            return
        ver = onnxruntime.__version__
        logger.info( f"NN interface, we are using onnxruntime v{ver}" )
        nninfo["hasgreeted"] = True

    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def CLs( self, mu : float = 1.0, evaluationType : NllEvalType = observed,
             allowNegativeSignals : bool = False,
             nSigma : int = 0, nnSigma : int = 0 ) -> float:
        """Compute CLs for a given signal strength mu.

        :param mu: signal strength multiplier
        :param evaluationType: one of: observed, apriori, aposteriori
        :param allowNegativeSignals: if True, allow negative signal strengths
        :param nSigma: sigma band for error bands (0 for central value)
        :param nnSigma: 0 for the central value, or +1/-1 to shift by the
                        uncertainty of the NN model. This is exclusively
                        the error returned by the NN model, not any other
                        statistical or systematic error.
        :returns: CLs value
        """
        mu_hat, sigma_mu, clsRoot, nll_min, nll_minA, \
            s_nll_min, s_nll_minA = self.getCLsRootFunc(
                evaluationType=evaluationType,
                allowNegativeSignals=allowNegativeSignals,
                nSigma = nSigma, nnSigma = nnSigma )
        # we set these errors to zero, they should be strongly correlated
        # with s_nll and s_nllA
        # s_nll_min, s_nll_minA = 0., 0. ## FIXME
        if mu_hat is None:
            return float("inf")
        clsRootArgs = { "mu": mu, "return_type": "CLs",
            "obj": self, "evaluationType" : evaluationType,
            "nll_min": nll_min, "nll_minA": nll_minA, "mu_hat": mu_hat,
            "nSigma": nSigma, "nnSigma": nnSigma,
            "s_nll_min": s_nll_min, "s_nll_minA": s_nll_minA }
        ret = float ( clsRoot ( **clsRootArgs ) )
        return ret

    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def nll( self, mu : float = 1.0, evaluationType : NllEvalType = observed,
             asimov : Optional[int] = None,
             nnSigma : int = 0 ) -> Optional[float]:
        """
        Returns the value of the likelihood. \
        Inspired by the 'pyhf.infer.mle' module but for non-log likelihood

        :param evaluationType: one of: observed, apriori, aposteriori
        :param asimov: if true, compute for asimov data
        :param nnSigma: usually 0, +1 or -1. Get the likelihood plus that
                        number of NN-model sigmas. This is exclusively the
                        error returned by the NN model, not any other
                        statistical or systematic error.
        If None compute for most sensitive analysis.
        """
        assert asimov in [ 0, None ], \
            f"asimov {asimov} not acccepted. should be one of: 0, None"
        ret = self._actual_nll(mu)
        if ret == None:
            return None
        muLabel = 1
        if abs(mu)<1e-6:
            muLabel = 0
        # evaluationType == observed and \
        if nnSigma != 0 and "sigma_obs" not in ret:
            ## probably we fell back to pyhf likelihoods,
            # so we return Nones
            return None
        # print ( f"@@0 getting nll asimov={asimov} mu={muLabel} etype={evaluationType}" )
        if evaluationType == observed:
            if asimov not in [ None ]:
                c_label = f'nllA_obs_{muLabel}'
                s_label = "sigma_obsA"
            else:
                c_label = f'nll_obs_{muLabel}'
                s_label = "sigma_obs"
        elif evaluationType == aposteriori:
            ## when asked for a posteriori, we return nllA_obs_1
            c_label = f'nllA_obs_{muLabel}'
            s_label = "sigma_obsA"
        else: # evaluationType = apriori
            if asimov not in [ None ]:
                c_label = f'nllA_exp_{muLabel}'
                s_label = "sigma_expA"
            else:
                c_label = f'nll_exp_{muLabel}'
                s_label = "sigma_exp"
        nll = ret[ c_label ]
        if nnSigma != 0:
            nll += nnSigma * ret[ s_label ]

        logger.debug( "Calling likelihood")
        return nll

    @lru_cache
    def nll_min( self, evaluationType : NllEvalType = observed,
              allowNegativeSignals : bool = True,
              asimov : Optional[int] = None ) -> dict:
        """
        Returns the (negative log) max likelihood

        :param evaluationType: one of: observed, apriori, aposteriori
        :param allowNegativeSignals: if False, then negative nsigs are
        replaced with 0.
        :param asimov: if true, compute for asimov data
        If None compute for most sensitive analysis.
        """
        obs_v_exp = "obs"
        if evaluationType == apriori:
        # if evaluationType != observed:
            obs_v_exp = "exp"
        A = ""
        if asimov not in [ None ] or evaluationType == aposteriori:
            ## a posteriori, nll() returns nllA_obs, so minimize that too
            A = "A"
        str_nll = f"nll{A}_{obs_v_exp}_1"
        self.str_nll = str_nll
        # print ( f"@@NNI nll_min for eType {evaluationType} asimov {asimov}: str_nll {str_nll}" )
        ## these values are global nll_min
        # str_nll = f"nLL{A}_{obs_v_exp}"
        # str_nll_min = f"{str_nll}_max"
        #muhat_g,nllmin_g = self.adaptor.onnxMeta[ str_nll_min ]
        #print ( f"@@  --- muhat_g {muhat_g} nllmin_g {nllmin_g}" )
        options = { "disp": False, "maxiter": 200 }

        ## FIXME compute sigma_mu, compute via nllA


        method = "Nelder-Mead"
        initx0s = [ 0., .1, -.1, .3, -.3, 1., -1., 3., -3., 10., -10., 100,-100 ]
        for x0 in initx0s:
            bounds=[(-100,100)] if allowNegativeSignals else [(0,100)]
            if bounds[0][0] > x0:
                bounds = [(x0,100)]
            if bounds[0][1] < x0:
                bounds = [(bounds[0][0],x0)]

            o = optimize.minimize ( self._actual_nll, x0=x0,
                    args=(str_nll,), tol=1e-8, options = options,
                    method = method, bounds=bounds )
            if o.success == True and o.fun>0:
                muhat, nllmin = o.x[0], o.fun
                sigma_mu = self.getSigmaMu ( muhat, str_nll )

                #nll0 = self.nll ( mu=0., evaluationType = evaluationType,
                #                  asimov = asimov )
                #if nll0 < nllmin: # if SM is lower, use it
                #    nllmin = nll0
                #    muhat = 0.
                ret = { "nll_min": float ( nllmin ), "muhat": float ( muhat ),
                        "sigma_mu": float ( sigma_mu ) }
                # print ( f"@@NNr nll_min ret {ret} allowNegativeSignals {allowNegativeSignals} evaluationType {evaluationType} asimov {asimov} name {self.name}" )
                return ret
            if x0 == initx0s:
                method = "L-BFGS-B"
        logger.warning ( "could not find nll_min!" )
        return None


    @lru_cache
    def getUpperLimitOnMu(self, evaluationType : NllEvalType = observed,
            allowNegativeSignals : bool = False,
            nSigma : int = 0, nnSigma : int = 0 ) -> float:
        """
        Compute the upper limit on the signal strength modifier with:
        - by default, the combination of the workspaces in self.workspaces

        :param evaluationType: one of: observed, apriori, aposteriori
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc.  For error bands.
        :param nnSigma: 0 for the central value, or +1/-1 to shift by the
                        uncertainty of the NN model. This is exclusively
                        the error returned by the NN model, not any other
                        statistical or systematic error.
        :return: the upper limit at 'self.cl' level (0.95 by default)
        """
        mu_hat, sigma_mu, clsRoot, nll_min, nll_minA, \
            s_nll_min, s_nll_minA = self.getCLsRootFunc(
                evaluationType=evaluationType,
                allowNegativeSignals=allowNegativeSignals,
                nSigma = nSigma, nnSigma = nnSigma )
        # we set these errors to zero, they should be strongly correlated
        # with s_nll and s_nllA
        # s_nll_min, s_nll_minA = 0., 0. ## FIXME
        if mu_hat is None:
            return float("inf")
        clsRootArgs = {"return_type": "CLs-alpha", "obj": self,
            "evaluationType" : evaluationType,
            "nll_min": nll_min, "nll_minA": nll_minA, "mu_hat": mu_hat,
            "nSigma": nSigma, "nnSigma": nnSigma,
            "s_nll_min": s_nll_min, "s_nll_minA": s_nll_minA }
        try:
            a, b = determineBrentBracket(mu_hat, sigma_mu, clsRoot,
                    allowNegative = allowNegativeSignals, args=clsRootArgs,
                        verbose = False, label=f"NN:{self.name}" )
        except Exception as e:
            logger.debug ( f"exception {e}" )
            return float("inf")
        mu_lim = optimize.brentq(clsRoot, a, b,
                args = tuple(clsRootArgs.values()), rtol=1e-03, xtol=1e-06 )
        # print ( f"@@NNI get UL {mu_lim} {self.name} allowN {allowNegativeSignals}" )
        return float ( mu_lim )

    def getCLsRootFunc(self, evaluationType: NllEvalType = observed,
            allowNegativeSignals : bool = False,
            nSigma : int = 0, nnSigma : int = 0 ) -> Tuple[float, float, Callable]:
        """
        Obtain the function "CLs-alpha[0.05]" whose root defines the upper limit,
        plus mu_hat and sigma_mu

        :param evaluationType: one of: observed, apriori, aposteriori
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc.  For error bands.
        :param nnSigma: 0 for the central value, or +1/-1 to shift by the
                        uncertainty of the NN model. This is exclusively
                        the error returned by the NN model, not any other
                        statistical or systematic error.
        If None compute for most sensitive analysis.
        """
        # a posteriori expected is needed here
        # mu_hat is mu_hat for signal_rel
        """
        fA = self.nll_min( evaluationType = observed,
            allowNegativeSignals=allowNegativeSignals, asimov = 0 )
        if fA == None:
            return None, None, None, None, None, None, None
        mu_hatA, sigma_muA, nll_minA = fA["muhat"], fA["sigma_mu"], fA["nll_min"]
        print ( f"@@02 mu_hatA {mu_hatA} nll_minA {nll_minA}" )
        """
        s_nll_minA, s_nll_min = 0., 0.
        mu_hatA = 0
        nll_minA = self.nll ( mu = 0, evaluationType = evaluationType, asimov = 0 )
        sigma_muA = 1
        #fmin = self.nll_min ( evaluationType=evaluationType,
        #                      allowNegativeSignals=allowNegativeSignals )
        #if fmin == None:
        #    return None, None, None, None, None, None, None
        mu_hat = 0. # fmin["muhat"]

        if evaluationType == aposteriori:
            # this is not true, right?
            nll_min = nll_minA
            #mu hat = 0.
            # mu_hat = fmin["muhat"]
            sigma_mu = sigma_muA
        else:
            fmin = self.nll_min ( evaluationType=evaluationType,
                                  allowNegativeSignals=allowNegativeSignals )

            #if fmin == None:
            #    return None, None, None, None, None, None, None

            mu_hat, sigma_mu, nll_min = \
                    ( fmin[x] for x in ["muhat", "sigma_mu", "nll_min"] )
            mu_hat = mu_hat if mu_hat is not None else 0.0
        if nnSettings["errs_on_min"] and nnSigma != 0:
            # actually we get better coverage if we dont do this!
            # if we want to compute ULs for nlls +- 1 sigma,
            # we compute the usual mu_hat, but add nnSigma times sigma
            # to nll_min(A)
            s_nll_minA = abs ( self.nll ( mu_hatA,
                    evaluationType = evaluationType,
                    nnSigma = 1, asimov = 0 ) - nll_minA )
            if evaluationType == aposteriori:
                s_nll_min = s_nll_minA
            else:
                s_nll_min = abs ( self.nll ( mu_hat,
                     evaluationType = evaluationType,
                     nnSigma = 1 ) - nll_min )

        #from smodels.base import runtime
        #useTevatron = runtime.experimentalFeature ( "tevatroncls" )
        #if useTevatron:
        #    return mu_hat, sigma_mu, clsRootTevatron
        return mu_hat, sigma_mu, clsRootFunc, nll_min, nll_minA,\
                s_nll_min, s_nll_minA
