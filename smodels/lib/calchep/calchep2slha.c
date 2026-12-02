/*
 * calchep2slha: generate an SModelS-ready SLHA file from a CalcHEP model.
 *
 *   1) decay widths and branching ratios of all BSM states   (DECAY blocks)
 *   2) LO cross sections  p p -> X  and  p p -> X Y  for BSM X, Y (XSECTION blocks)
 *   3) BSM particle content (QNUMBERS + MASS blocks), so that the output can
 *      also be used as the SModelS 'model' file.
 *
 * Only the CalcHEP libraries are used.
 * Run with --help for usage.
 */
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <math.h>
#include <getopt.h>
#include <unistd.h>
#include <limits.h>
#include <errno.h>
#include <time.h>
#include <sys/stat.h>

#include "dynamicME/include/dynamic_cs.h"
#include "dynamicME/include/vp.h"
#include "VandP.h"
#ifndef P_NAME_SIZE
#define P_NAME_SIZE 12  /* as in calchep include/VandP_size.h */
#endif
#include "version.h"

#include "hadronXsec.h"

/* ------------------------------------------------------------- options */

typedef struct {
  char *modelDir;
  int modelNum;
  char *paramFile;
  char **sets; int nSets;
  char *outFile;
  char *workDir;
  double sqrts[10]; int nSqrts;
  char *pdfName;
  int nf;
  double minXsec;          /* pb */
  double minBr;            /* BRs below this are not written */
  double kappa;            /* mu_R = mu_F = kappa * (m1+m2)/2 */
  char *bsmList;           /* explicit list of BSM particles */
  char *excludeList;       /* BSM particles to exclude from production */
  int doDecays, doSingle, doPair, darkFilter, expandOffshellV;
  int decays3body;          /* add non-resonant 1->3 decays (pWidthPref(name,1)) */
  int verbose;
  char *testProc;          /* compute one process and exit */
} Options;

static void usage(const char *prog)
{
  printf(
"Usage: %s -m MODEL_DIR [options]\n"
"       %s -c CONFIG_FILE [options]\n"
"\n"
"  -c, --config FILE      read options from a configuration file (see\n"
"                         smodels/etc/calchep2slha.cfg); options given after -c override it\n"
"\n"
"Model and parameters:\n"
"  -m, --model DIR        directory with the CalcHEP model files (vars<N>.mdl, ...).\n"
"                         A CalcHEP/micrOMEGAs project directory (with work/models) is also accepted.\n"
"  -n, --model-num N      model number N (default 1)\n"
"  -p, --params FILE      parameter file, lines 'name value' ('#' starts a comment)\n"
"  -s, --set NAME=VALUE   set a model parameter (repeatable, applied after --params)\n"
"\n"
"Output:\n"
"  -o, --output FILE      output SLHA file (default calchep2slha.slha)\n"
"  -w, --workdir DIR      CalcHEP work directory where generated matrix-element libraries\n"
"                         are cached between runs (default ./calchep2slha_work)\n"
"\n"
"Cross sections (LO, CalcHEP):\n"
"      --sqrts LIST       comma-separated c.m. energies in TeV (default 8,13)\n"
"      --pdf NAME         PDF set from calchep/pdTables (default cteq6l1); --list-pdf to list\n"
"      --nf N             number of quark flavours in the proton (default 5)\n"
"      --kappa K          scale factor: mu_R = mu_F = K*(m1+m2)/2 (default 1)\n"
"      --min-xsec X       do not write cross sections below X pb (default 1e-6)\n"
"      --no-single        skip p p -> X\n"
"      --no-pair          skip p p -> X Y\n"
"      --no-xsec          skip all cross sections\n"
"      --all-pairs        do not apply the dark-sector filter (see below)\n"
"\n"
"BSM states:\n"
"      --bsm LIST         comma-separated CalcHEP names of the BSM states (antiparticles added\n"
"                         automatically). Default: all particles with |PDG| not in the SM list\n"
"                         {1-6,11-16,21-25}.\n"
"      --exclude LIST     BSM states not to be produced (decays are still computed)\n"
"\n"
"Decays:\n"
"      --no-decays        skip the DECAY blocks\n"
"      --min-br B         do not write decay channels with BR < B (default 1e-6)\n"
"      --keep-offshell-v  print X -> Y W(*)/Z(*) below threshold as 2-body decays instead of\n"
"                         expanding them into 3-body X -> Y f f' using BR(W/Z -> f f')\n"
"      --3body            also compute 1->3 decays of the BSM states (processes with a\n"
"                         propagator that can be on-shell are excluded, as they are already\n"
"                         included in the 2-body channels). Needs CalcHEP with the kin4.c\n"
"                         fix applied by installer.py. Slow on the first run.\n"
"\n"
"Other:\n"
"      --process A[,B]    compute sigma(p p -> A [B]) only, print it and exit\n"
"      --list-pdf         list available PDF sets and exit\n"
"  -v, --verbose          more output (repeat for subprocess details)\n"
"  -h, --help             this help\n"
"\n"
"Dark-sector filter: particles whose CalcHEP name starts with '~' ('~~') are taken as odd under\n"
"a Z2 (Z2') symmetry, as in micrOMEGAs. p p -> X Y is only computed for X, Y in the same\n"
"sector and p p -> X only for even X. Final states whose electric charge or triality\n"
"cannot come from two partons are always skipped.\n", prog, prog);
}

static void addSet(Options *o, const char *s)
{
  o->sets = realloc(o->sets, (o->nSets + 1) * sizeof(char *));
  o->sets[o->nSets++] = strdup(s);
}

static int parseList(const char *s, double *v, int nmax);

static int cfgBool(const char *v, int *res)
{
  if (!strcasecmp(v, "on") || !strcasecmp(v, "true") || !strcasecmp(v, "yes") || !strcmp(v, "1")) { *res = 1; return 0; }
  if (!strcasecmp(v, "off") || !strcasecmp(v, "false") || !strcasecmp(v, "no") || !strcmp(v, "0")) { *res = 0; return 0; }
  return 1;
}

static char *trimStr(char *s)
{
  while (*s == ' ' || *s == '\t') s++;
  char *e = s + strlen(s);
  while (e > s && (e[-1] == ' ' || e[-1] == '\t' || e[-1] == '\n' || e[-1] == '\r')) *--e = 0;
  return s;
}

/* Same output as CalcHEP's slhaDecayPrint (dynamicME/kin4.c), but channels with
   BR < minBr are not written. The cut is applied to the BR as written, i.e. after
   expanding X -> Y V* into X -> Y f f' (dVirt). Omitted BRs are NOT renormalised:
   the width is the full width and the sum of omitted BRs is given as a comment.
   Channels are written in order of decreasing BR.
   The txtList returned by pWidth belongs to CalcHEP's decay table: not freed.  */
/* Decay channels of one particle, collected so they can be sorted by BR.     */
typedef struct { double br; char txt[256]; } DecayLine;
typedef struct { DecayLine *l; int n, nmax; } DecayList;

static void addDecay(DecayList *d, double br, const char *fmt, ...)
{
  if (d->n == d->nmax) {
    d->nmax = d->nmax ? 2 * d->nmax : 32;
    d->l = realloc(d->l, d->nmax * sizeof(DecayLine));
    if (!d->l) { fprintf(stderr, "out of memory\n"); exit(1); }
  }
  va_list ap;
  va_start(ap, fmt);
  vsnprintf(d->l[d->n].txt, sizeof d->l[d->n].txt, fmt, ap);
  va_end(ap);
  d->l[d->n++].br = br;
}

static int cmpDecay(const void *a, const void *b)   /* descending BR */
{
  double x = ((const DecayLine *)a)->br, y = ((const DecayLine *)b)->br;
  return (x < y) - (x > y);
}

/* in CalcHEP's dynamic_me.a (kin4.c), not declared in its headers */
extern int pWidthPref(const char *name, int pref);

static int printDecay(char *name, int dVirt, double minBr, FILE *f)
{
  txtList all;
  char N[5][P_NAME_SIZE], buf[200], ids[64];
  int id[5];
  double omitted = 0;
  DecayList d = {NULL, 0, 0};

  int PDG = pNum(name);
  if (!PDG) return 0;
  fprintf(f, "DECAY %d  %E  # %s\n", PDG, pWidth(name, &all), name);
  for (; all; all = all->next) {
    double br;
    int dim;
    char *chB, *chE;
    if (sscanf(all->txt, "%lf", &br) != 1) continue;
    chB = strstr(all->txt, "->");
    if (!chB) continue;
    chB += 2;
    for (dim = 0, chE = chB - 1; chE && dim < 5; dim++, chE = strchr(chE + 1, ',')) {
      buf[0] = 0;
      sscanf(chE + 1, "%199[^,]", buf);
      snprintf(N[dim], P_NAME_SIZE, "%s", trimStr(buf));
      id[dim] = pNum(N[dim]);
    }
    if (dVirt && dim == 2 && pMass(name) <= pMass(N[0]) + pMass(N[1])) {
      int v[2];
      for (int k = 0; k < 2; k++) v[k] = (id[k] == 23 || abs(id[k]) == 24);
      if (v[0] || v[1]) {
        if (id[0] != id[1]) br /= 2;
        for (int k = 0; k < 2; k++) if (v[k]) {
          txtList LV;
          pWidth(N[k], &LV);
          for (; LV; LV = LV->next) {
            double brV;
            char name1[64], name2[64];
            char *chD = strstr(LV->txt, "->");
            if (!chD || sscanf(LV->txt, "%lf", &brV) != 1) continue;
            chD += 2;
            if (sscanf(chD, "%63[^,],%63s", name1, name2) != 2) continue;
            snprintf(buf, sizeof buf, "%s", trimStr(name1));
            if (br * brV < minBr) { omitted += br * brV; continue; }
            addDecay(&d, br * brV, "   %E  3  %d  %d  %d  # %s,%s->%s\n", br * brV, id[1 - k],
                     pNum(buf), pNum(name2), N[1 - k], N[k], chD);
          }
          if (id[0] == id[1]) break;
        }
        continue;
      }
    }
    if (br < minBr) { omitted += br; continue; }
    ids[0] = 0;
    for (int i = 0; i < dim; i++)
      snprintf(ids + strlen(ids), sizeof ids - strlen(ids), " %d", id[i]);
    addDecay(&d, br, "   %E  %d  %s  # %s\n", br, dim, ids, trimStr(chB));
  }
  qsort(d.l, d.n, sizeof(DecayLine), cmpDecay);
  for (int i = 0; i < d.n; i++) fputs(d.l[i].txt, f);
  free(d.l);
  if (omitted > 0) fprintf(f, "#  %E  # sum of omitted BRs (BR < %G)\n", omitted, minBr);
  fprintf(f, "\n");
  return PDG;
}

/* Configuration file: one 'key = value' per line; '#' or '!' start a comment.
   Model parameters are given as 'param:NAME = VALUE'.
   See smodels/etc/calchep2slha.cfg for the list of keys.                    */
static int readConfig(const char *fname, Options *o)
{
  FILE *f = fopen(fname, "r");
  if (!f) { fprintf(stderr, "Cannot open configuration file %s\n", fname); return 1; }
  char line[4096];
  int ln = 0, nerr = 0;
  while (fgets(line, sizeof(line), f)) {
    ln++;
    char *h = strpbrk(line, "#!");
    if (h) *h = 0;
    char *eq = strchr(line, '=');
    char *key = trimStr(line);
    if (!*key) continue;
    if (!eq) { fprintf(stderr, "%s:%d: expected 'key = value'\n", fname, ln); nerr++; continue; }
    *eq = 0;
    key = trimStr(key);
    char *val = trimStr(eq + 1);
    char *sval = *val ? strdup(val) : NULL;
    int b, bad = 0;

    if (!strncmp(key, "param:", 6)) {
      char *pn = trimStr(key + 6);
      if (!*pn || !sval) bad = 1;
      else {
        char *s = malloc(strlen(pn) + strlen(val) + 2);
        sprintf(s, "%s=%s", pn, val);
        addSet(o, s);
        free(s);
      }
    }
    else if (!strcmp(key, "model"))            o->modelDir = sval;
    else if (!strcmp(key, "modelNumber"))      o->modelNum = atoi(val);
    else if (!strcmp(key, "paramFile"))        o->paramFile = sval;
    else if (!strcmp(key, "output"))           { if (sval) o->outFile = sval; else bad = 1; }
    else if (!strcmp(key, "workDir"))          { if (sval) o->workDir = sval; else bad = 1; }
    else if (!strcmp(key, "sqrts"))            o->nSqrts = parseList(val, o->sqrts, 10);
    else if (!strcmp(key, "pdf"))              { if (sval) o->pdfName = sval; else bad = 1; }
    else if (!strcmp(key, "nf"))               o->nf = atoi(val);
    else if (!strcmp(key, "kappa"))            o->kappa = atof(val);
    else if (!strcmp(key, "minXsec"))          o->minXsec = atof(val);
    else if (!strcmp(key, "minBr"))            o->minBr = atof(val);
    else if (!strcmp(key, "bsm"))              o->bsmList = sval;
    else if (!strcmp(key, "exclude"))          o->excludeList = sval;
    else if (!strcmp(key, "process"))          o->testProc = sval;
    else if (!strcmp(key, "verbose"))          o->verbose = atoi(val);
    else if (!strcmp(key, "computeDecays"))    { if (cfgBool(val, &b)) bad = 1; else o->doDecays = b; }
    else if (!strcmp(key, "singleProduction")) { if (cfgBool(val, &b)) bad = 1; else o->doSingle = b; }
    else if (!strcmp(key, "pairProduction"))   { if (cfgBool(val, &b)) bad = 1; else o->doPair = b; }
    else if (!strcmp(key, "darkSectorFilter")) { if (cfgBool(val, &b)) bad = 1; else o->darkFilter = b; }
    else if (!strcmp(key, "expandOffshellV"))  { if (cfgBool(val, &b)) bad = 1; else o->expandOffshellV = b; }
    else if (!strcmp(key, "decays3body"))      { if (cfgBool(val, &b)) bad = 1; else o->decays3body = b; }
    else { fprintf(stderr, "%s:%d: unknown key '%s'\n", fname, ln, key); nerr++; continue; }
    if (bad) { fprintf(stderr, "%s:%d: invalid value '%s' for '%s'\n", fname, ln, val, key); nerr++; }
  }
  fclose(f);
  return nerr;
}

static int parseList(const char *s, double *v, int nmax)
{
  int n = 0;
  char *c = strdup(s), *tok, *save = NULL;
  for (tok = strtok_r(c, ",", &save); tok && n < nmax; tok = strtok_r(NULL, ",", &save)) v[n++] = atof(tok);
  free(c);
  return n;
}

static int inNameList(const char *list, const char *name)
{
  if (!list) return 0;
  char *c = strdup(list), *tok, *save = NULL;
  int found = 0;
  for (tok = strtok_r(c, ", ", &save); tok; tok = strtok_r(NULL, ", ", &save))
    if (strcmp(tok, name) == 0) { found = 1; break; }
  free(c);
  return found;
}

static char *absPath(const char *p)
{
  if (!p) return NULL;
  if (p[0] == '/') return strdup(p);
  char cwd[PATH_MAX];
  if (!getcwd(cwd, sizeof(cwd))) return strdup(p);
  char *r = malloc(strlen(cwd) + strlen(p) + 2);
  sprintf(r, "%s/%s", cwd, p);
  return r;
}

static int mkdirP(const char *dir)
{
  char *tmp = strdup(dir);
  for (char *p = tmp + 1; *p; p++)
    if (*p == '/') { *p = 0; mkdir(tmp, 0755); *p = '/'; }
  int r = mkdir(tmp, 0755);
  free(tmp);
  return (r == 0 || errno == EEXIST) ? 0 : 1;
}

/* ------------------------------------------------------------- particles */

static const int smPDG[] = {1, 2, 3, 4, 5, 6, 11, 12, 13, 14, 15, 16, 21, 22, 23, 24, 25, 0};

static int isSMpdg(int pdg)
{
  for (int i = 0; smPDG[i]; i++) if (abs(pdg) == smPDG[i]) return 1;
  return 0;
}

static int darkSector(const char *name)
{
  if (name[0] != '~') return 0;
  return name[1] == '~' ? 2 : 1;
}

/* electric charge (x3) and colour representation of a particle name */
static void chargeColour(const char *name, int *q3, int *cdim)
{
  int n = pTabPos(name), sign = n > 0 ? 1 : -1;
  ModelPrtclsStr *p = ModelPrtcls + abs(n) - 1;
  *q3 = sign * p->q3;
  *cdim = p->cdim;
  if (sign < 0 && (abs(*cdim) == 3 || abs(*cdim) == 6)) *cdim = -*cdim;
}

static int triality(int cdim)
{
  switch (cdim) {
    case 3: case -6: return 1;
    case -3: case 6: return 2;
    default: return 0;
  }
}

/* (charge, triality) of all two-parton initial states */
static int nInit = 0, initQ3[200], initT[200];

static void buildInitialStates(int nf)
{
  char *pn[20];
  int np = 0;
  for (int i = 0; i < nModelParticles; i++) {
    int pdg = abs(ModelPrtcls[i].NPDG);
    if (pdg == 21 || (pdg >= 1 && pdg <= nf)) {
      pn[np++] = ModelPrtcls[i].name;
      if (strcmp(ModelPrtcls[i].name, ModelPrtcls[i].aname)) pn[np++] = ModelPrtcls[i].aname;
    }
  }
  nInit = 0;
  for (int a = 0; a < np; a++)
    for (int b = a; b < np; b++) {
      int qa, qb, ca, cb;
      chargeColour(pn[a], &qa, &ca);
      chargeColour(pn[b], &qb, &cb);
      int q = qa + qb, t = (triality(ca) + triality(cb)) % 3, k;
      for (k = 0; k < nInit; k++) if (initQ3[k] == q && initT[k] == t) break;
      if (k == nInit) { initQ3[nInit] = q; initT[nInit] = t; nInit++; }
    }
}

/* Necessary condition for p p -> a [b]: electric charge and triality must
   match some two-parton initial state (qq, q qbar, qbar qbar, gq, g qbar, gg).
   Note: no fermion-number condition can be imposed, since gq is fermionic
   (e.g. q g -> squark gluino).                                              */
static int productionAllowed(const char *a, const char *b)
{
  int qa, ca, qb = 0, cb = 1;
  chargeColour(a, &qa, &ca);
  if (b) chargeColour(b, &qb, &cb);
  int q = qa + qb, t = (triality(ca) + triality(cb)) % 3;
  for (int k = 0; k < nInit; k++) if (initQ3[k] == q && initT[k] == t) return 1;
  return 0;
}

static double massValue(int i)
{
  const char *m = ModelPrtcls[i].mass;
  if (strcmp(m, "0") == 0) return 0;
  double v = 0;
  if (findVal(m, &v)) return pMass(ModelPrtcls[i].name);
  return v;
}

/* ------------------------------------------------------------- params */

static int readParams(const char *fname)
{
  FILE *f = fopen(fname, "r");
  if (!f) { fprintf(stderr, "Cannot open parameter file %s\n", fname); return 1; }
  char line[1024];
  int ln = 0, nerr = 0;
  while (fgets(line, sizeof(line), f)) {
    ln++;
    char *h = strchr(line, '#');
    if (h) *h = 0;
    char name[256];
    double val;
    int k = sscanf(line, "%255s %lf", name, &val);
    if (k <= 0) continue;
    if (k == 1) {
      /* allow 'name=value' */
      char *eq = strchr(name, '=');
      if (eq && sscanf(eq + 1, "%lf", &val) == 1) { *eq = 0; k = 2; }
    }
    if (k != 2) { fprintf(stderr, "%s:%d: cannot parse line\n", fname, ln); nerr++; continue; }
    if (assignVal(name, val)) { fprintf(stderr, "%s:%d: '%s' is not an independent parameter of the model\n", fname, ln, name); nerr++; }
  }
  fclose(f);
  return nerr;
}

static int setParam(const char *s)
{
  char name[256];
  double val;
  const char *eq = strchr(s, '=');
  if (!eq || eq - s >= 255 || sscanf(eq + 1, "%lf", &val) != 1) { fprintf(stderr, "--set expects NAME=VALUE, got '%s'\n", s); return 1; }
  memcpy(name, s, eq - s);
  name[eq - s] = 0;
  if (assignVal(name, val)) { fprintf(stderr, "'%s' is not an independent parameter of the model\n", name); return 1; }
  return 0;
}

/* ------------------------------------------------------------- main */

int main(int argc, char **argv)
{
  Options o;
  memset(&o, 0, sizeof(o));
  o.modelNum = 1;
  o.outFile = "calchep2slha.slha";
  o.workDir = "calchep2slha_work";
  o.sqrts[0] = 8; o.sqrts[1] = 13; o.nSqrts = 2;
  o.pdfName = "cteq6l1";
  o.nf = 5;
  o.minXsec = 1.E-6;
  o.minBr = 1.E-6;
  o.kappa = 1;
  o.doDecays = o.doSingle = o.doPair = o.darkFilter = o.expandOffshellV = 1;
  o.sets = NULL;
  int listPDF = 0;

  enum { O_SQRTS = 1000, O_PDF, O_NF, O_KAPPA, O_MINX, O_MINBR, O_NOSINGLE, O_NOPAIR, O_NOXSEC, O_ALLPAIRS,
         O_BSM, O_EXCL, O_NODEC, O_KEEPV, O_3BODY, O_PROC, O_LISTPDF };
  static struct option lopts[] = {
    {"config", 1, 0, 'c'}, {"model", 1, 0, 'm'}, {"model-num", 1, 0, 'n'}, {"params", 1, 0, 'p'}, {"set", 1, 0, 's'},
    {"output", 1, 0, 'o'}, {"workdir", 1, 0, 'w'}, {"verbose", 0, 0, 'v'}, {"help", 0, 0, 'h'},
    {"sqrts", 1, 0, O_SQRTS}, {"pdf", 1, 0, O_PDF}, {"nf", 1, 0, O_NF}, {"kappa", 1, 0, O_KAPPA},
    {"min-xsec", 1, 0, O_MINX}, {"min-br", 1, 0, O_MINBR}, {"no-single", 0, 0, O_NOSINGLE}, {"no-pair", 0, 0, O_NOPAIR},
    {"no-xsec", 0, 0, O_NOXSEC}, {"all-pairs", 0, 0, O_ALLPAIRS}, {"bsm", 1, 0, O_BSM},
    {"exclude", 1, 0, O_EXCL}, {"no-decays", 0, 0, O_NODEC}, {"keep-offshell-v", 0, 0, O_KEEPV},
    {"3body", 0, 0, O_3BODY},
    {"process", 1, 0, O_PROC}, {"list-pdf", 0, 0, O_LISTPDF}, {0, 0, 0, 0}};
  int c;
  while ((c = getopt_long(argc, argv, "c:m:n:p:s:o:w:vh", lopts, NULL)) != -1) {
    switch (c) {
      case 'c': if (readConfig(optarg, &o)) return 1; break;
      case 'm': o.modelDir = optarg; break;
      case 'n': o.modelNum = atoi(optarg); break;
      case 'p': o.paramFile = optarg; break;
      case 's': addSet(&o, optarg); break;
      case 'o': o.outFile = optarg; break;
      case 'w': o.workDir = optarg; break;
      case 'v': o.verbose++; break;
      case 'h': usage(argv[0]); return 0;
      case O_SQRTS: o.nSqrts = parseList(optarg, o.sqrts, 10); break;
      case O_PDF: o.pdfName = optarg; break;
      case O_NF: o.nf = atoi(optarg); break;
      case O_KAPPA: o.kappa = atof(optarg); break;
      case O_MINX: o.minXsec = atof(optarg); break;
      case O_MINBR: o.minBr = atof(optarg); break;
      case O_NOSINGLE: o.doSingle = 0; break;
      case O_NOPAIR: o.doPair = 0; break;
      case O_NOXSEC: o.doSingle = o.doPair = 0; break;
      case O_ALLPAIRS: o.darkFilter = 0; break;
      case O_BSM: o.bsmList = optarg; break;
      case O_EXCL: o.excludeList = optarg; break;
      case O_NODEC: o.doDecays = 0; break;
      case O_KEEPV: o.expandOffshellV = 0; break;
      case O_3BODY: o.decays3body = 1; break;
      case O_PROC: o.testProc = optarg; break;
      case O_LISTPDF: listPDF = 1; break;
      default: usage(argv[0]); return 1;
    }
  }
  if (!o.modelDir) { fprintf(stderr, "No model directory given (-m or 'model' in the config file)\n\n"); usage(argv[0]); return 1; }
  if (o.nSqrts < 1 || o.kappa <= 0 || o.nf < 1) { fprintf(stderr, "Invalid --sqrts/--kappa/--nf\n"); return 1; }

  /* resolve paths before moving to the work directory */
  char *modelDir = absPath(o.modelDir);
  {
    char *alt = malloc(strlen(modelDir) + 20);
    sprintf(alt, "%s/work/models", modelDir);
    struct stat st;
    if (stat(alt, &st) == 0 && S_ISDIR(st.st_mode)) { free(modelDir); modelDir = alt; } else free(alt);
    char *vars = malloc(strlen(modelDir) + 30);
    sprintf(vars, "%s/vars%d.mdl", modelDir, o.modelNum);
    if (access(vars, R_OK)) { fprintf(stderr, "Model file %s not found\n", vars); return 1; }
    free(vars);
  }
  char *paramFile = absPath(o.paramFile);
  char *outFile = absPath(o.outFile);
  char *workDir = absPath(o.workDir);
  if (mkdirP(workDir) || chdir(workDir)) { fprintf(stderr, "Cannot use work directory %s\n", workDir); return 1; }

  /* ---- model */
  if (setModel(modelDir, o.modelNum)) { fprintf(stderr, "Cannot load model %d from %s\n", o.modelNum, modelDir); return 2; }
  if (listPDF) { hxListPDF(stdout); return 0; }
  int nerr = 0;
  if (paramFile) nerr += readParams(paramFile);
  for (int i = 0; i < o.nSets; i++) nerr += setParam(o.sets[i]);
  if (nerr) return 3;
  int err = calcMainFunc();
  if (err) { fprintf(stderr, "Error in the evaluation of the model constraints (code %d) for this parameter point\n", err); return 4; }

  if ((o.doSingle || o.doPair || o.testProc) && hxSetPDF(o.pdfName)) return 5;
  buildInitialStates(o.nf > 5 ? 5 : o.nf);

  /* ---- single process mode */
  if (o.testProc) {
    char *a = strdup(o.testProc), *b = strchr(a, ',');
    if (b) *b++ = 0;
    for (int k = 0; k < o.nSqrts; k++) {
      double m = pMass(a) + (b ? pMass(b) : pMass(a));
      double Q = o.kappa * m / 2;
      int e;
      double s = hxPPxsec(1000 * o.sqrts[k], o.nf, Q, Q, a, b, o.verbose + 1, &e);
      printf("sigma(p p -> %s%s%s) at sqrt(s) = %g TeV, Q = %g GeV, PDF %s: %.5E pb%s\n",
             a, b ? " " : "", b ? b : "", o.sqrts[k], Q, hxPDFName(), s, e ? "  (no process / error)" : "");
    }
    return 0;
  }

  /* ---- BSM list */
  int nBSM = 0, *bsm = malloc(nModelParticles * sizeof(int));
  for (int i = 0; i < nModelParticles; i++) {
    ModelPrtclsStr *p = ModelPrtcls + i;
    int sel = o.bsmList ? (inNameList(o.bsmList, p->name) || inNameList(o.bsmList, p->aname))
                        : !isSMpdg(p->NPDG);
    if (!sel) continue;
    if (p->NPDG == 0) { fprintf(stderr, "warning: %s has PDG code 0 and is ignored\n", p->name); continue; }
    bsm[nBSM++] = i;
  }
  if (o.bsmList) {
    char *cpy = strdup(o.bsmList), *tok, *save = NULL;
    for (tok = strtok_r(cpy, ", ", &save); tok; tok = strtok_r(NULL, ", ", &save))
      if (!pTabPos(tok)) { fprintf(stderr, "--bsm: unknown particle '%s'\n", tok); return 1; }
    free(cpy);
  }
  if (!nBSM) { fprintf(stderr, "No BSM particles selected\n"); return 1; }

  printf("calchep2slha: model '%s' (%d particles), %d BSM states\n", modelDir, nModelParticles, nBSM);

  FILE *f = fopen(outFile, "w");
  if (!f) { fprintf(stderr, "Cannot write %s\n", outFile); return 1; }
  time_t now = time(NULL);
  char ts[64];
  strftime(ts, sizeof(ts), "%Y-%m-%d %H:%M:%S", localtime(&now));
  fprintf(f, "######################################################################\n");
  fprintf(f, "# SLHA file for SModelS generated by calchep2slha with CalcHEP %s\n", VERSION);
  fprintf(f, "# %s\n", ts);
  fprintf(f, "# model: %s (model number %d)\n", modelDir, o.modelNum);
  if (paramFile) fprintf(f, "# parameter file: %s\n", paramFile);
  for (int i = 0; i < o.nSets; i++) fprintf(f, "# --set %s\n", o.sets[i]);
  fprintf(f, "######################################################################\n\n");

  /* independent model parameters, for bookkeeping */
  fprintf(f, "BLOCK CALCHEPPAR   # independent CalcHEP model parameters\n");
  for (int i = 0; i < nModelVars; i++) fprintf(f, " %4d  %16.8E  # %s\n", i + 1, (double)varValues[i], varNames[i]);
  fprintf(f, "\n");

  /* ---- QNUMBERS */
  for (int k = 0; k < nBSM; k++) {
    ModelPrtclsStr *p = ModelPrtcls + bsm[k];
    fprintf(f, "BLOCK QNUMBERS %d  # %s\n", p->NPDG, p->name);
    fprintf(f, "     1  %d  # 3 times electric charge\n", p->q3);
    fprintf(f, "     2  %d  # number of spin states (2S+1)\n", p->spin2 + 1);
    fprintf(f, "     3  %d  # colour rep (1: singlet, 3: triplet, 6: sextet, 8: octet)\n", p->cdim);
    fprintf(f, "     4  %d  # particle/antiparticle distinction (0 = own antiparticle)\n", strcmp(p->name, p->aname) ? 1 : 0);
    fprintf(f, "    11  %d  # Z2 parity from CalcHEP name (0: even, 1: odd)\n\n", darkSector(p->name) ? 1 : 0);
  }

  /* ---- MASS */
  fprintf(f, "BLOCK MASS\n");
  for (int k = 0; k < nBSM; k++)
    fprintf(f, "  %9d  %16.8E  # %s\n", ModelPrtcls[bsm[k]].NPDG, massValue(bsm[k]), ModelPrtcls[bsm[k]].name);
  fprintf(f, "\n");

  /* ---- DECAY */
  if (o.doDecays) {
    printf("computing decay widths and branching ratios ...\n");
    fflush(stdout);
    if (o.decays3body) {
      /* 2-body + non-resonant 1->3 channels (CalcHEP's pWidthPlus). With VWdecay/VZdecay on,
         CalcHEP skips every 1->3 process with a W/Z propagator (e.g. X -> t W*(-> t b~)), so they
         are switched off here; X -> Y V* below threshold then appears as explicit 1->3 decays. */
      VWdecay = VZdecay = 0;
      cleanDecayTable();
      for (int k = 0; k < nBSM; k++) pWidthPref(ModelPrtcls[bsm[k]].name, 1);
    } else if (!VWdecay || !VZdecay) { VWdecay = VZdecay = 1; cleanDecayTable(); }
    for (int k = 0; k < nBSM; k++) {
      ModelPrtclsStr *p = ModelPrtcls + bsm[k];
      printDecay(p->name, o.expandOffshellV, o.minBr, f);
      if (o.verbose) printf("  %-8s width = %.4E GeV\n", p->name, pWidth(p->name, NULL));
    }
  }

  /* ---- cross sections */
  if (o.doSingle || o.doPair) {
    /* list of production candidates: BSM particles and antiparticles */
    int nn = 0;
    char **names = malloc(2 * nBSM * sizeof(char *));
    for (int k = 0; k < nBSM; k++) {
      ModelPrtclsStr *p = ModelPrtcls + bsm[k];
      if (inNameList(o.excludeList, p->name) || inNameList(o.excludeList, p->aname)) continue;
      if (pMass(p->name) <= 0) { fprintf(stderr, "warning: %s is massless, not produced\n", p->name); continue; }
      names[nn++] = p->name;
      if (strcmp(p->name, p->aname)) names[nn++] = p->aname;
    }
    double rsMax = 0;
    for (int k = 0; k < o.nSqrts; k++) if (1000 * o.sqrts[k] > rsMax) rsMax = 1000 * o.sqrts[k];

    fprintf(f, "# LO cross sections from CalcHEP %s, PDF %s, mu_R = mu_F = %g*(m1+m2)/2\n"
               "# entries: scale_scheme qcd_order ew_order kappa_f kappa_r pdf_id sigma[pb] code version\n\n",
            VERSION, hxPDFName(), o.kappa);
    int nx = 0, ntried = 0;

    for (int pass = 1; pass <= 2; pass++) {
      if (pass == 1 && !o.doSingle) continue;
      if (pass == 2 && !o.doPair) continue;
      printf("computing p p -> %s cross sections ...\n", pass == 1 ? "X" : "X Y");
      fflush(stdout);
      for (int i = 0; i < nn; i++)
        for (int j = (pass == 1 ? -1 : i); j < (pass == 1 ? 0 : nn); j++) {
          const char *a = names[i], *b = j >= 0 ? names[j] : NULL;
          if (o.darkFilter) {
            if (!b && darkSector(a)) continue;
            if (b && darkSector(a) != darkSector(b)) continue;
          }
          if (!productionAllowed(a, b)) continue;
          double mtot = pMass(a) + (b ? pMass(b) : 0);
          if (mtot >= rsMax) continue;
          double Q = o.kappa * (b ? mtot / 2 : mtot);
          int pdgA = pNum(a), pdgB = b ? pNum(b) : 0;
          ntried++;
          int written = 0;
          for (int k = 0; k < o.nSqrts; k++) {
            double rs = 1000 * o.sqrts[k];
            if (mtot >= rs) continue;
            int e = 0;
            double s = hxPPxsec(rs, o.nf, Q, Q, a, b, o.verbose > 1 ? 2 : 0, &e);
            if (e == 1) break;    /* no diagrams: skip other energies */
            if (e) { fprintf(stderr, "warning: error %d for p p -> %s %s\n", e, a, b ? b : ""); break; }
            if (o.verbose) printf("  p p -> %-6s %-6s  sqrt(s)=%5g TeV : %.4E pb\n", a, b ? b : "", o.sqrts[k], s);
            if (!(s > o.minXsec)) continue;
            if (!written) fprintf(f, "# p p -> %s %s\n", a, b ? b : "");
            written = 1;
            if (b) fprintf(f, "XSECTION  %.6E  2212  2212  2  %d  %d\n", rs, pdgA, pdgB);
            else   fprintf(f, "XSECTION  %.6E  2212  2212  1  %d\n", rs, pdgA);
            fprintf(f, "   0  0  0  %.3f  %.3f  %d  %.6E  CalcHEP  %s\n", o.kappa, o.kappa, hxPDFLhaId(), s, VERSION);
            nx++;
          }
          if (written) fprintf(f, "\n");
        }
    }
    printf("%d processes considered, %d cross sections written\n", ntried, nx);
    free(names);
  }

  fclose(f);
  printf("SLHA file written to %s\n", outFile);
  return 0;
}
