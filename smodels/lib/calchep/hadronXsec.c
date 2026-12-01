/*
 * LO hadronic cross sections p p -> X [Y] with CalcHEP.
 * See hadronXsec.h for the formulae. Kinematics and normalisation follow
 * micrOMEGAs (sources/cs22.c, sources/pdt2.c), re-implemented here so that
 * only the CalcHEP libraries are needed.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <dirent.h>
#include <sys/stat.h>

#include "dynamicME/include/dynamic_cs.h"
#include "dynamicME/include/vp.h"
#include "strfun/include/pdt.h"
#include "ntools/include/1d_integration.h"
#include "VandP.h"

#include "hadronXsec.h"

#define GEV2PB 3.8937966E8   /* (hbar c)^2 in GeV^2 pb */

extern double alphaQCD(double Q);   /* SLHAplus */

/* ------------------------------------------------------------------ PDFs */

/* slots: pdg -5..-1 -> 0..4, 1..5 -> 5..9, gluon -> 10 */
#define NSLOT 11
static pdtStr *pdf[NSLOT];
static char    pdfName[100] = "";
static int     pdfId = 0;

static int slot(int pdg)
{
  if (pdg == 21) return 10;
  if (pdg >= -5 && pdg <= -1) return pdg + 5;
  if (pdg >= 1 && pdg <= 5) return pdg + 4;
  return -1;
}

static const struct { const char *name; int id; } lhaIds[] = {
  {"cteq6l1", 10042}, {"cteq66", 10550}, {"CT10", 10800},
  {"NNPDF31_lo_as_0118", 315000}, {"NNPDF31_lo_as_0130", 315200},
  {"NNPDF23_lo_as_0130_qed", 247000}, {"PDF4LHC15_nlo_mc", 90900},
  {"MRST2004qed_proton", 20460}, {NULL, 0}
};

static pdtList *scanPdtDir(void)
{
  pdtList *all = NULL;
  char *dname = malloc(strlen(calchepDir) + 20);
  sprintf(dname, "%s/pdTables", calchepDir);
  DIR *d = opendir(dname);
  if (!d) { fprintf(stderr, "calchep2slha: cannot open %s\n", dname); free(dname); return NULL; }
  struct dirent *dp;
  while ((dp = readdir(d))) {
    size_t l = strlen(dp->d_name);
    if (dp->d_name[0] == '.' || l < 5 || strcmp(dp->d_name + l - 4, ".pdt")) continue;
    char *fn = malloc(strlen(dname) + l + 2);
    sprintf(fn, "%s/%s", dname, dp->d_name);
    makePdtList(fn, &all);
    free(fn);
  }
  closedir(d);
  free(dname);
  /* names look like "cteq6l1(proton)": keep the set name only */
  for (pdtList *c = all; c; c = c->next) { char *p = strchr(c->name, '('); if (p) *p = 0; }
  return all;
}

void hxListPDF(FILE *f)
{
  pdtList *all = scanPdtDir();
  fprintf(f, "Proton PDF sets available in %s/pdTables:\n", calchepDir);
  for (pdtList *c = all; c; c = c->next) if (c->beamP == 2212) fprintf(f, "  %s\n", c->name);
  delPdtList(all);
}

int hxSetPDF(const char *name)
{
  pdtList *all = scanPdtDir(), *c;
  for (c = all; c; c = c->next) if (c->beamP == 2212 && strcmp(c->name, name) == 0) break;
  if (!c) { fprintf(stderr, "calchep2slha: PDF set '%s' not found\n", name); delPdtList(all); return 1; }

  for (int i = 0; i < NSLOT; i++) if (pdf[i]) { freePdtData(pdf[i]); free(pdf[i]); pdf[i] = NULL; }

  static const int pdgs[NSLOT] = {-5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 21};
  for (int i = 0; i < NSLOT; i++)
    for (int j = 0; c->partons[j]; j++)
      if (c->partons[j] == pdgs[i]) {
        pdf[slot(pdgs[i])] = calloc(1, sizeof(pdtStr));
        if (getPdtData(c->file, c->items[j], pdf[slot(pdgs[i])])) {
          free(pdf[slot(pdgs[i])]); pdf[slot(pdgs[i])] = NULL;
        }
        break;
      }
  /* antiquark distribution not listed separately -> same as quark (sea) */
  for (int q = 1; q <= 5; q++)
    if (!pdf[slot(-q)] && pdf[slot(q)] && q > 2) {
      pdf[slot(-q)] = calloc(1, sizeof(pdtStr));
      int j; for (j = 0; c->partons[j] && c->partons[j] != q; j++);
      getPdtData(c->file, c->items[j], pdf[slot(-q)]);
    }
  if (!pdf[slot(21)] || !pdf[slot(1)] || !pdf[slot(2)]) {
    fprintf(stderr, "calchep2slha: PDF set '%s' is incomplete\n", name);
    delPdtList(all);
    return 2;
  }
  snprintf(pdfName, sizeof(pdfName), "%s", name);
  pdfId = 0;
  for (int i = 0; lhaIds[i].name; i++) if (strcmp(lhaIds[i].name, name) == 0) pdfId = lhaIds[i].id;
  delPdtList(all);
  return 0;
}

const char *hxPDFName(void) { return pdfName; }
int hxPDFLhaId(void) { return pdfId; }

static double partonPDF(int pdg, double x, double q)
{
  int n = slot(pdg);
  if (n < 0 || !pdf[n] || x >= 1) return 0;
  if (abs(pdg) == 4 && q < 1.4) return 0;
  if (abs(pdg) == 5 && q < 5) return 0;
  if (x < pdf[n]->x_min) x = pdf[n]->x_min;
  if (q < pdf[n]->q_min) q = pdf[n]->q_min;
  double r = interFunc(x, q, pdf[n]);
  return r > 0 ? r : 0;
}

double hxAlphaS(double Q)
{
  pdtStr *g = pdf[slot(21)];
  if (g && g->alpha) {
    double a = interAlpha(Q, g);
    if (a > 0) return a;
  }
  return alphaQCD(Q);
}

/* parton luminosity  L_ab(tau) = (2-delta_ab) int_0^{-ln tau} dy f_a(e^-y) f_b(tau e^y) */
typedef struct { int a, b; double tau, q; } lumCtx;

static double lumIntegrand(double y, void *p)
{
  lumCtx *c = p;
  double x = exp(-y);
  return partonPDF(c->a, x, c->q) * partonPDF(c->b, c->tau / x, c->q);
}

static double luminosity(int a, int b, double tau, double q)
{
  if (tau >= 1) return 0;
  lumCtx c = {a, b, tau, q};
  int err = 0;
  double r = simpson_arg(lumIntegrand, &c, 0., -log(tau), 1.E-3, &err);
  return a == b ? r : 2 * r;
}

/* ------------------------------------------------------- partonic 2 -> 2 */

typedef struct {
  numout *cc;
  int nsub;
  REAL m[4];
  int pc1, pc2;
  double S, sMin, Qren, Qfact, GG;
  double pin, pout;
  REAL pvect[16];
} xsCtx;

static double cosIntegrand(double cs, void *p)
{
  xsCtx *c = p;
  double sn = sqrt(fabs((1 - cs) * (1 + cs)));
  int err = 0;
  c->pvect[9]  = c->pout * sn;  c->pvect[11] = c->pout * cs;
  c->pvect[13] = -c->pvect[9];  c->pvect[15] = -c->pvect[11];
  return c->cc->interface->sqme(c->nsub, c->GG, c->pvect, NULL, &err);
}

/* partonic cross section in pb at sqrt(shat) */
static double sigmaHat(xsCtx *c, double shat)
{
  double rs = sqrt(shat);
  c->pin  = decayPcm(rs, c->m[0], c->m[1]);
  c->pout = decayPcm(rs, c->m[2], c->m[3]);
  if (c->pin <= 0 || c->pout <= 0) return 0;
  for (int i = 0; i < 16; i++) c->pvect[i] = 0;
  c->pvect[0]  = sqrt(c->m[0] * c->m[0] + c->pin * c->pin);   c->pvect[3] =  c->pin;
  c->pvect[4]  = sqrt(c->m[1] * c->m[1] + c->pin * c->pin);   c->pvect[7] = -c->pin;
  c->pvect[8]  = sqrt(c->m[2] * c->m[2] + c->pout * c->pout);
  c->pvect[12] = sqrt(c->m[3] * c->m[3] + c->pout * c->pout);
  int err = 0;
  double angInt = simpson_arg(cosIntegrand, c, -1., 1., 1.E-3, &err);
  return GEV2PB * c->pout / (32 * M_PI * c->pin * shat) * angInt;
}

/* integrand in x in [0,1]:  shat = sMin*(1 + x*((S/sMin)^(1-P)-1))^(1/(1-P)),
   dtau/dx = (shat/S)^P * (1-(sMin/S)^(1-P))/(1-P).  P=1.5 flattens the
   steeply falling luminosity (same choice as micrOMEGAs).                    */
#define PMAP 1.5
static double sIntegrand(double x, void *p)
{
  xsCtx *c = p;
  double A = pow(c->S / c->sMin, 1 - PMAP);
  double shat = c->sMin * pow(1 + x * (A - 1), 1 / (1 - PMAP));
  double tau = shat / c->S;
  double jac = pow(tau, PMAP) * (1 - pow(c->sMin / c->S, 1 - PMAP)) / (1 - PMAP);
  double sh = sigmaHat(c, shat);
  if (sh == 0) return 0;
  return jac * sh * luminosity(c->pc1, c->pc2, tau, c->Qfact);
}

/* ------------------------------------------------------- process set-up */

static int partonOK(int pdg, int nf)
{
  pdg = abs(pdg);
  if (pdg == 21) return 1;
  if (nf >= 2) return pdg >= 1 && pdg <= nf;
  return nf == 1 && pdg == 2;
}

/* Marker for processes without diagrams, so that the (slow) code generation
   is not re-attempted on every run. Invalidated when the model changes.    */
static char *noDiagFile(const char *lib)
{
  char *f = malloc(strlen(libDir) + strlen(lib) + 20);
  sprintf(f, "%s/%s.nodiag", libDir, lib);
  return f;
}

static numout *ppProcess(const char *n1, const char *n2, int nf, int *err)
{
  char l1[40] = "", l2[40] = "", lib[200], *proc;
  if (pname2lib((char *)n1, l1) || (n2 && pname2lib((char *)n2, l2))) { *err = 2; return NULL; }
  if (!n2)                    sprintf(lib, "PP_%s_nf%d", l1, nf);
  else if (strcmp(l1, l2) > 0) sprintf(lib, "PP_%s%s_nf%d", l1, l2, nf);
  else                         sprintf(lib, "PP_%s%s_nf%d", l2, l1, nf);

  char *marker = noDiagFile(lib);
  struct stat st;
  if (stat(marker, &st) == 0 && checkMtime(marker) == 0) { free(marker); *err = 1; return NULL; }

  proc = malloc(100 + 20 * (size_t)nModelParticles);
  if (n2) sprintf(proc, "proton,proton->%s,%s{", n1, n2);
  else    sprintf(proc, "proton,proton->%s{", n1);
  int first = 1;
  for (int i = 0; i < nModelParticles; i++)
    if (ModelPrtcls[i].NPDG && partonOK(ModelPrtcls[i].NPDG, nf)) {
      if (!first) strcat(proc, ",");
      first = 0;
      strcat(proc, ModelPrtcls[i].name);
      if (strcmp(ModelPrtcls[i].name, ModelPrtcls[i].aname)) { strcat(proc, ","); strcat(proc, ModelPrtcls[i].aname); }
    }

  numout *cc = getMEcode(0, ForceUG, proc, NULL, "", lib);
  free(proc);
  if (!cc || cc->interface->nprc == 0) {
    FILE *f = fopen(marker, "w");
    if (f) { fprintf(f, "no diagrams\n"); fclose(f); }
    free(marker);
    *err = 1;
    return NULL;
  }
  free(marker);
  return cc;
}

double hxPPxsec(double sqrtS, int nf, double Qren, double Qfact,
                const char *n1, const char *n2, int verbose, int *errp)
{
  int dummy;
  int *err = errp ? errp : &dummy;
  *err = 0;
  if (!pdfName[0] && hxSetPDF("cteq6l1")) { *err = 3; return 0; }
  if (nf > 5) nf = 5;
  if (!pTabPos(n1) || (n2 && !pTabPos(n2))) { *err = 2; return 0; }

  numout *cc = ppProcess(n1, n2, nf, err);
  if (!cc) return 0;
  if (passParameters(cc)) { *err = 3; return 0; }

  xsCtx c;
  memset(&c, 0, sizeof(c));
  c.cc = cc;
  c.S = sqrtS * sqrtS;
  c.Qren = Qren;
  c.Qfact = Qfact;
  c.GG = sqrt(4 * M_PI * hxAlphaS(Qren));

  int nout = cc->interface->nout;
  double total = 0;

  for (c.nsub = 1; c.nsub <= cc->interface->nprc; c.nsub++) {
    int pdg[5];
    char *nm[5];
    for (int i = 0; i < 2 + nout; i++) nm[i] = cc->interface->pinf(c.nsub, i + 1, c.m + i, pdg + i);
    /* (b,a) is accounted for by the factor 2 in the luminosity of (a,b) */
    if (pdg[0] > pdg[1]) continue;
    c.pc1 = pdg[0];
    c.pc2 = pdg[1];
    double sig = 0;

    if (nout == 1) {
      double M = c.m[2];
      double pin = decayPcm(M, c.m[0], c.m[1]);
      if (pin > 0 && M < sqrtS) {
        int e = 0;
        for (int i = 0; i < 16; i++) c.pvect[i] = 0;
        c.pvect[0] = sqrt(c.m[0] * c.m[0] + pin * pin);  c.pvect[3] =  pin;
        c.pvect[4] = sqrt(c.m[1] * c.m[1] + pin * pin);  c.pvect[7] = -pin;
        c.pvect[8] = M;
        double me2 = cc->interface->sqme(c.nsub, c.GG, c.pvect, NULL, &e);
        sig = luminosity(c.pc1, c.pc2, M * M / c.S, Qfact) * me2 * GEV2PB * M_PI / (2 * pin * M * c.S);
      }
    } else if (nout == 2) {
      double thr = fmax(c.m[0] + c.m[1], c.m[2] + c.m[3]);
      c.sMin = thr * thr * (1 + 1.E-10);
      if (c.sMin < c.S) {
        int e = 0;
        sig = simpson_arg(sIntegrand, &c, 0., 1., 1.E-3, &e);
        if (e && verbose) fprintf(stderr, "  integration warning (code %d) in %s %s -> %s %s\n", e, nm[0], nm[1], nm[2], nm[3]);
      }
    }
    if (verbose > 1) {
      printf("    %s %s ->", nm[0], nm[1]);
      for (int i = 2; i < 2 + nout; i++) printf(" %s", nm[i]);
      printf("  : %.4E pb\n", sig);
    }
    total += sig;
  }
  return total;
}
