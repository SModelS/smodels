#ifndef CALCHEP2SLHA_HADRON_XSEC_H
#define CALCHEP2SLHA_HADRON_XSEC_H

#include <stdio.h>

/*
 * Leading-order hadronic cross sections  p p -> X [Y]  computed with the
 * CalcHEP dynamic matrix-element library (process code generated on the fly)
 * and the PDF tables shipped with CalcHEP (calchep/pdTables/*.pdt).
 *
 * The algorithm follows micrOMEGAs' hCollider():
 *
 *   sigma = sum_{a<=b}  int dtau  L_ab(tau; muF) * sigmaHat_ab(tau*S; muR)
 *
 *   L_ab(tau) = (2 - delta_ab) int_tau^1 dx/x f_a(x) f_b(tau/x)
 *   sigmaHat  = p_out/(32 pi p_in shat) int dcos |M|^2           (2 -> 2)
 *   sigma     = L_ab(M^2/S) pi |M|^2 / (2 p_in M S)               (2 -> 1, narrow width)
 *
 * CalcHEP |M|^2 already includes initial-state spin/colour averaging and the
 * identical-particle symmetry factor of the final state.
 */

/* Load a proton PDF from CalcHEP's pdTables directory. Returns 0 on success.
   Must be called after setModel() (needs calchepDir).                       */
int         hxSetPDF(const char *name);
const char *hxPDFName(void);
int         hxPDFLhaId(void);         /* LHAPDF id of the set (0 if unknown) */
void        hxListPDF(FILE *f);
double      hxAlphaS(double Q);       /* alpha_s from the PDF table (fallback: SLHAplus alphaQCD) */

/* LO cross section in pb for p p -> name1 name2 (name2 == NULL for 2->1).
   sqrtS in GeV; Qren/Qfact > 0 are fixed scales in GeV.
   err (may be NULL): 0 ok, 1 process could not be generated (e.g. no diagrams),
   2 wrong particle name, 3 parameter error.                                  */
double hxPPxsec(double sqrtS, int nf, double Qren, double Qfact,
                const char *name1, const char *name2, int verbose, int *err);

#endif
