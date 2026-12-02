   smodelsTools.py calchep2slha [-h] -m MODEL [-n MODELNUMBER]                                    [-p PARAMETER] [-P PARAMFILE]                                    [-f SLHAFILE] [--slhamap SLHAMAP]                                    [-o OUTPUT] [-s SQRTS [SQRTS ...]]                                    [--pdf PDF] [--nf NF] [--kappa KAPPA]                                    [--minxsec MINXSEC] [--minbr MINBR]                                    [--bsm BSM [BSM ...]]                                    [--exclude EXCLUDE [EXCLUDE ...]]                                    [--nosingle] [--nopair] [--allpairs]                                    [--nodecays] [--3body] [--keepoffshellv]                                    [-w WORKDIR] [-k] [--noautocompile]                                    [-v VERBOSITY]

options:
  -h, --help            show this help message and exit
  -m MODEL, --model MODEL
                        directory with the CalcHEP model files
  -n MODELNUMBER, --modelnumber MODELNUMBER
                        model number (default: 1)
  -p PARAMETER, --parameter PARAMETER
                        model parameter NAME=VALUE (repeatable; overrides -P                        and -f)
  -P PARAMFILE, --paramfile PARAMFILE
                        file with 'name value' lines
  -f SLHAFILE, --slhafile SLHAFILE
                        input SLHA file with the model parameters (e.g. a                        param_card); its blocks are kept in the output
  --slhamap SLHAMAP     map an SLHA entry to a CalcHEP parameter:
                        NAME=CALCHEPNAME (comment name) or                        BLOCK:INDEX=CALCHEPNAME (repeatable)
  -o OUTPUT, --output OUTPUT
                        output SLHA file [calchep2slha.slha]; may be the same                        as the -f file, which is then updated in place
  -s SQRTS, --sqrts SQRTS
                        sqrt(s) in TeV (default: 8 13)
  --pdf PDF             PDF set from calchep/pdTables (default: cteq6l1)
  --nf NF               quark flavours in the proton (default: 5)
  --kappa KAPPA         scale factor, muR = muF = kappa*(m1+m2)/2 (default: 1)
  --minxsec MINXSEC     minimum cross section in pb (default: 1e-6)
  --minbr MINBR         decay channels with BR below this value are not
                        written (default: 1e-6)
  --bsm BSM    CalcHEP names of the BSM states (default: all non-SM)
  --exclude EXCLUDE
                        BSM states not to be produced
  --nosingle            skip p p -> X
  --nopair              skip p p -> X Y
  --allpairs            disable the dark-sector filter
  --nodecays            skip DECAY blocks
  --3body               also compute non-resonant 1->3 decays (slow on the
                        first run)
  --keepoffshellv       do not expand X -> Y V* into 3-body decays
  -w WORKDIR, --workdir WORKDIR
                        CalcHEP work directory (default: per-model cache)
  -k, --keep            keep the temporary directory
  --noautocompile       do not compile calchep2slha automatically
  -v VERBOSITY, --verbosity VERBOSITY
                        verbosity (debug, info, warning, error) (default:                        info)