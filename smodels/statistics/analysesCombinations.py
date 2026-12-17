#!/usr/bin/env python3

"""
.. module:: analysesCombinations
   :synopsis: a module with the methods required for computing the likelihood and
   upper limits for a combination of theory predictions (analyses combination).
   Mostly used by the TheoryPredictionsCombiner class.

.. moduleauthor:: Wolfgang Waltenberger <wolfgang.waltenberger@gmail.com>
.. moduleauthor:: Jamie Yellen <j.yellen.1@research.gla.ac.uk>
.. moduleauthor:: Andre Lessa <lessa.a.p@gmail.com>
"""

import numpy as np
from smodels.base.physicsUnits import fb, UnitXSec
from smodels.base.smodelsLogging import logger
from smodels.statistics.basicStats import CLsfromNLL, determineBrentBracket, \
     findRoot, exponentiateNLL
import scipy.optimize as optimize
from scipy.special import logsumexp
from smodels.statistics.exceptions import SModelSStatisticsError as SModelSError
from typing import Text, Tuple, Callable, Union, Dict, Optional
from smodels.tools.caching import roundCache, lru_cache
from smodels.statistics.basicStats import observed, aposteriori, NllEvalType
from smodels.tools.caching import mu_digits

class AnaCombLikelihoodComputer(object):
    """Computer that combines likelihoods from multiple theory predictions
    (analyses) to compute joint limits and test statistics."""

    def __init__(self, theoryPredictions: list, deltas_rel: Optional[float] = None):
        """constructor.

        :param theoryPredictions: the List of theory predictions
        :param deltas_rel: relative uncertainty in signal (float). \
                           Default value is 20%.
        """
        if len(theoryPredictions) == 0:
            raise SModelSError("asking to combine zero theory predictions")
        self.theoryPredictions = theoryPredictions
        if deltas_rel is None:
            from smodels.tools.runtime import _deltas_rel_default

            deltas_rel = _deltas_rel_default
        self.deltas_rel = deltas_rel
        self.name = "anaComb"
        self.dataType = "analysesComb"
        self.allowNegativeSignals = False
        self.statsModelName = None # we do not define a statistical model name for analysis combination

    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def nll(
        self,
        mu: float = 1.0,
        evaluationType : NllEvalType = observed,
        asimov: Union[None,float] = None,
    ) -> float:
        """
        Compute the negative log likelihood at a given mu. For now this is
        just a proxy method to ease transition of codes that depend on SModelS.

        :param mu: signal strength
        :param evaluationType: one of: observed, apriori, aposteriori
        :param asimov: if not None, compute llhd for asimov data with mu=asimov
        """
        try:
            mu = mu[0]  # some of these methods use arrays with a single element
        except:
            pass

        nll = 0.0
        changed = False
        for tp in self.theoryPredictions:
            tmp = tp.nll(mu, evaluationType=evaluationType, asimov=asimov )
            if tmp != None:
                nll = nll + tmp     #Add neg log llhds
                changed = True
            else:
                return None
        if changed == False:
            return None
        return nll

    @lru_cache
    def nll_min(
        self,
        allowNegativeSignals: bool = False,
        evaluationType : NllEvalType = observed,
        asimov: Union[None,float] = None,
    ) -> Union[Dict, None]:
        """find muhat and nll_min.

        :param allowNegativeSignals: if true, then also allow for negative values
        :param evaluationType: one of: observed, apriori, aposteriori
        :returns: mu_hat, i.e. the maximum likelihood estimate of mu, if extended
        output is requested, it returns a dictionary with mu_hat,
        sigma_mu -- the standard deviation around mu_hat, and nll_min,
        i.e. the likelihood at mu_hat
        """

        muhats, weighted = [], []
        totweight = 0.0
        for tp in self.theoryPredictions:
            muhat = asimov
            if asimov is None:
                muhat = tp.muhat(evaluationType=evaluationType)
            sigma_mu = tp.sigma_mu(evaluationType=evaluationType)
            if sigma_mu in [None, 0.0]:
                sigma_mu = 1.0  # unity weights if no weights
            if muhat is not None:
                muhats.append(muhat)
                w = 1.0 / sigma_mu**2
                weighted.append(w * muhat)
                totweight += w
        # for a single theory prediction, we return just that
        if len(muhats)==1:
            muhat = muhats[0]
            if muhat < 0. and not allowNegativeSignals:
                muhat = 0.
            retnllh = self.theoryPredictions[0].nll ( muhat, evaluationType = evaluationType, asimov=asimov )
            ret = {"muhat": float(muhat), "sigma_mu": float(sigma_mu), "nll_min": retnllh }
            return ret

        if len(muhats) == 0:
            logger.error("Asked to compute muhat for the combination, but could not find muhat for the individual analyses")
            ret = {"muhat": None, "sigma_mu": None, "nll_min": None }
            return ret


        toTry = [sum(weighted) / totweight]

        #Add additional initialization points near the first one to make sure that minima is not lost due to small differences in the initialization values
        fluc = max(1e-6, 1e-5*toTry[0])  #incase toTry[0] = 0.0, take 1e-06
        toTry += [toTry[0] - fluc, toTry[0] + fluc]

        def fun(mu: Union[float, np.ndarray]) -> Union[float, None]:
            # Make sure to always compute the correct llhd value (from theoryPrediction)
            # and not used the cached value (which is constant for mu~=1 an mu~=0)
            if isinstance(mu,np.ndarray):
                x = float(mu[0])
            else:
                x = float(mu)
            return self.nll(x, evaluationType=evaluationType, asimov=asimov)

        if allowNegativeSignals:
            toTry += [1.0, 0.0, 3.0, -1.0, 10.0, -3.0, 0.1, -0.1]
        else:
            toTry += [1.0, 0.0, 3.0, 10.0, 0.1]
        for mu0 in toTry:
            # Minimize with a delta_mu = 1e-3*mu0 when computing the first derivative
            # (if delta_mu is too small, the derivative might give zero and terminate the
            # minimization) o  = scipy.optimize.minimize(fun, mu0 ) ## the unbounded method
            mxm = float(max(muhats))
            upper = 3.0 * mxm
            if upper <= 1.5:  #
                upper = 1.5
            bounds = [0, upper]
            if allowNegativeSignals:
                m = float(min(muhats))
                if m < 0.0:
                    bounds[0] = 3.0 * m
            bounds = [
                tuple(bounds),
            ]
            # if bounds[1] < bounds[0]:
            #    logger.error ( f"bounds are reversed, this should not happen" )
            o = optimize.minimize(fun, mu0, bounds=bounds, tol=1e-9)
            if not o.success:
                logger.debug(
                    f"combiner.nll_min did not terminate successfully: {o.message} "
                    f"mu_hat={o.x} hess={o.hess_inv}"
                )
            # the inverted hessian is a good approximation for the variance at the
            # minimum
            invh = o.hess_inv
            try:
                invh = invh.todense()
            except AttributeError:
                pass
            hessian = invh[0][0]
            nll_ = o.fun
            #removed if condition: "and nll_ < 998.0", because sometimes nll_ > 998.0. Not necessarily a bad thing?
            #However lmax = np.exp(-nll_) for large nll -> 0
            if hessian > 0.0 and o.success:  # found a maximum. all good. #and nll_ < 998.0
                break
            # the hessian is negative meaning we found a maximum, not a minimum
            if hessian <= 0.0:
                logger.debug(
                    f"combiner.nll_min the hessian {hessian} is negative at mu_hat={o.x}. "+
                    "try again with different initialisation."
                )
        mu_hat = o.x[0]
        # lmax = np.exp(-o.fun)  # fun is *always* nll
        if hessian < 0.0:    #or nll_ > 998.0: again remove nll_ cut
            logger.error(
                "tried with several starting points to find maximum, always ended up in minimum. "
                "bailing out."
            )
            return None

        if not allowNegativeSignals and mu_hat < 0.0:
            mu_hat = 0.0  # fixme for this case we should reevaluate the hessian!
        sigma_mu = np.sqrt(hessian)
        ret = {"muhat": float(mu_hat), "sigma_mu": float(sigma_mu) }
        ret["nll_min"] = nll_
        return ret

    @lru_cache
    def getUpperLimitOnMu(self, evaluationType : NllEvalType=observed,
            allowNegativeSignals : bool = False, nSigma : int = 0 ) -> float:
        """get upper limit on signal strength multiplier, i.e. value for mu for \
           which CLs = 0.95

        :param evaluationType: one of: observed, apriori, aposteriori
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc.  For error bands.
        :returns: upper limit on signal strength multiplier mu
        """
        mu_hat, sigma_mu, clsRoot = self.getCLsRootFunc(
                evaluationType=evaluationType,
                allowNegativeSignals=allowNegativeSignals,
                nSigma = nSigma )

        a, b = determineBrentBracket(mu_hat, sigma_mu, clsRoot,
                allowNegative = allowNegativeSignals, label=f"AC:{self.name}" )
        mu_lim = findRoot(clsRoot, a, b, rtol=1e-03, xtol=1e-06 )
        return mu_lim

    def getTotalXSec ( self ) -> UnitXSec:
        xsec = 0.0*fb
        for tp in self.theoryPredictions:
            xsec += tp.xsection
        return xsec


    def getCLsRootFunc(self, evaluationType : NllEvalType=observed,
                          allowNegativeSignals : bool = False, nSigma : int = 0 ) \
            -> Tuple[float, float, Callable]:
        """
        Obtain the function "CLs-alpha[0.05]" whose root defines the upper limit,
        plus mu_hat and sigma_mu
        :param nSigma: the upper limit for central value (0),
        + 1 sigma, - 1 sigma, etc.  For error bands.
        :param evaluationType: one of: observed, apriori, aposteriori
        """
        fmh = self.nll_min( evaluationType=evaluationType,
                         allowNegativeSignals=allowNegativeSignals )
        mu_hat, sigma_mu = fmh["muhat"], fmh["sigma_mu"]
        ## as in the NN interface, the Asimov data are generated for mu=0,
        ## so nll_minA is simply the Asimov nll at mu=0
        nll0A = self.nll( mu=0., evaluationType=evaluationType, asimov=0. )

        if evaluationType == aposteriori:
            ## as in the NN interface, use the Asimov nll also for the data,
            ## i.e. qmu = qmuA (the median expected test statistic)
            mu_hat = 0.
            nll0 = nll0A
        else:
            mu_hat = mu_hat if mu_hat is not None else 0.0
            nll0 = self.nll(mu_hat, evaluationType=evaluationType,
                            asimov=None )

        # logger.error ( f"COMB nll0A {nll0A:.3f}" )
        # return 1.

        def clsRoot(mu: float, return_type: Text = "CLs-alpha") -> float:
            # at - infinity this should be .95,
            # at + infinity it should -.05
            # Make sure to always compute the correct llhd value (from theoryPrediction)
            # and not used the cached value (which is constant for mu~=1 an mu~=0)
            nllA = self.nll ( mu, evaluationType=evaluationType,
                              asimov = 0. )
            nll = nllA if evaluationType == aposteriori else \
                  self.nll (mu, evaluationType=evaluationType, asimov = None)

            if nll is None or nllA is None:
                return None
            ret = CLsfromNLL( nllA, nll0A, nll, nll0, (mu_hat>mu),
                              return_type=return_type, nSigma=nSigma )
            return ret

        return mu_hat, sigma_mu, clsRoot

    @roundCache(argname='mu',argpos=1,digits=mu_digits)
    def CLs( self, mu : float = 1., evaluationType : NllEvalType=observed,
             return_type: Text = "CLs", nSigma : int = 0,
             nnSigma : int = 0 ) -> float:
        """
        Compute the exclusion confidence level of the model

        :param mu: compute for the parameter of interest mu
        :param evaluationType: one of: observed, apriori, aposteriori
        :param return_type: (Text) can be "CLs-alpha", "1-CLs", "CLs" \
                        CLs-alpha: returns CLs - 0.05 \
                        alpha-CLs: returns 0.05 - CLs \
                        1-CLs: returns 1-CLs value \
                        CLs: returns CLs value
        :param nnSigma: uncertainty of the NN model prediction. This is
                        exclusively the NN model error, not any other
                        statistical or systematic error. The combiner does
                        not support it, so it must be zero.
        """
        assert nnSigma == 0, f"nnSigma {nnSigma} not supported by combiner"
        assert return_type in ["CLs-alpha", "alpha-CLs", "1-CLs", "CLs"], \
            f"Unknown return type: {return_type}."
        _, _, clsRoot = self.getCLsRootFunc(evaluationType=evaluationType,
                nSigma = nSigma )

        return float(clsRoot(mu, return_type=return_type))

    def getLlhds(self, muvals : list ,
            evaluationType : NllEvalType = observed,
            normalize : bool = True,
            return_nlls : bool = False ) -> tuple:
        """
        Compute the likelihoods for the individual analyses and the combined
        likelihood.
        Returns a dictionary with the analysis IDs as keys and the
        likelihood values as values.

        :param muvals: List with values for the signal strenth for which the
        likelihoods must be evaluated.
        :param evaluationType: one of: observed, apriori, aposteriori
        :param normalize: If True the likelihoods are normalized such that
        they sum up to one over muvals. The normalization is performed by
        getNLLs in log space; no further normalization is done here.
        :param return_nlls: If True, return the nlls alongside the likelihoods.

        :returns: dictionary of likelihoods, or tuple of dictionary of
        likelihoods and dictionary of nlls if return_nlls is True
        """
        nlls = self.getNLLs(muvals, evaluationType, normalize=normalize)
        llhds = {anaID: np.exp(-nll) for anaID, nll in nlls.items()}
        if return_nlls:
            return llhds, nlls
        return llhds

    def getNLLs(self, muvals : list ,
            evaluationType : NllEvalType = observed,
            normalize : bool = False ) -> dict:
        """
        Compute the nlls for the individual analyses and the combined
        nlls.
        Returns a dictionary with the analysis IDs as keys and the
        nll values as values.

        :param muvals: List with values for the signal strenth for which the
        likelihoods must be evaluated.
        :param evaluationType: one of: observed, apriori, aposteriori
        :param normalize: If True, shift the nlls by a constant such that the
        corresponding likelihoods, exp(-nll), sum up to one over muvals. The
        shift is computed in log space using the log-sum-exp trick, which
        keeps the calculation stable also for large nll values. NaN entries
        are ignored in the normalization and remain NaN.
        :returns: dictionary of nlls
        """
        nlls = {}
        nlls['combined'] = np.array([self.nll(mu, \
                evaluationType=evaluationType) for mu in muvals], dtype=float)

        for tp in self.theoryPredictions:
            tp.computeStatistics(evaluationType=evaluationType)
            nlls[tp.analysisId()] = np.array([tp.nll(mu, \
                evaluationType=evaluationType) for mu in muvals], dtype=float )

        if normalize:
            for anaID, nll in nlls.items():
                valid = np.isfinite(nll)
                if not np.any(valid):
                    continue
                # log(sum_i exp(-nll_i)). Adding this constant to every nll
                # makes sum_i exp(-nll_i) == 1. Using logsumexp avoids the
                # overflow/underflow of a plain log(sum(exp(...))).
                nlls[anaID] = nll + logsumexp(-nll[valid])
        return nlls
