#!/usr/bin/env python3

""" the installer script, fetches CalcHEP, explodes the tarball, compiles.
Modelled on smodels/lib/pythia8/installer.py.

A CalcHEP build is not relocatable (its absolute path is compiled into
include/rootDir.h and into several scripts), so an existing build made in a
different directory is removed and rebuilt from the tarball. """

import os
import sys
import shutil

URLS = [ "https://theory.sinp.msu.ru/~pukhov/CALCHEP/",
         "https://smodels.github.io/downloads/tarballs/" ]

def getVersion():
    """ obtain the CalcHEP version we wish to use, stored in file 'calchepversion' """
    if not os.path.exists ( "calchepversion" ):
        print ( "[installer.py] error cannot determine calchepversion." )
        sys.exit(-1)
    with open("calchepversion","rt") as f:
        ver = f.read()
        ver = ver.strip()
        f.close()
    return ver

def calchepDir():
    return f"calchep_{getVersion()}"

def tarballName():
    return f"calchep_{getVersion()}.tgz"

def rmTarball():
    """ remove cruft tarballs """
    tarball = tarballName()
    if os.path.exists ( tarball ):
        os.unlink ( tarball )

def fetch():
    """ fetch tarball from the CalcHEP web page or smodels.github.io """
    tarball = tarballName()
    if os.path.exists ( tarball ):
        size = os.stat ( tarball ).st_size
        if size > 1000000:
            print ( f"[installer.py] tarball {tarball} exists. Won't fetch." )
            return tarball
        else:
            rmTarball()
    import requests
    for url in URLS:
        path = os.path.join ( url, tarball )
        print ( f"[installer.py] fetching {tarball} from {url}" )
        try:
            r = requests.get ( path, stream=True, verify=True, timeout=60 )
        except Exception as e:
            print ( f"[installer.py] could not fetch tarball: {e}" )
            continue
        if r.status_code != 200:
            print ( f"[installer.py] could not fetch tarball: {r.reason}." )
            continue
        with open ( tarball, "wb" ) as f:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk: f.write ( chunk )
            f.close()
        return tarball
    rmTarball()
    print ( f"[installer.py] could not fetch {tarball}. Place it manually in {os.getcwd()}." )
    sys.exit(-1)

def unzip():
    """ explode the tarball """
    Dir = calchepDir()
    if os.path.exists ( Dir ):
        if os.path.isdir ( Dir ):
            print ( f"[installer.py] {Dir} exists, skip explosion of tarball." )
            return
        else:
            os.unlink ( Dir )
    tarball = tarballName()
    import tarfile
    print ( f"[installer.py] extracting to {Dir}" )
    with tarfile.open( tarball, 'r:gz') as f:
        def is_within_directory(directory, target):
            abs_directory = os.path.abspath(directory)
            abs_target = os.path.abspath(target)
            prefix = os.path.commonprefix([abs_directory, abs_target])
            return prefix == abs_directory

        def safe_extract(tar, path="."):
            for member in tar.getmembers():
                member_path = os.path.join(path, member.name)
                if not is_within_directory(path, member_path):
                    raise Exception("Attempted Path Traversal in Tar File")
            if sys.version_info.major >= 3 and sys.version_info.minor >= 12:
                tar.extractall(path,filter="data")
            else:
                tar.extractall(path)

        safe_extract(f)
    if not os.path.isdir ( Dir ):
        print ( f"[installer.py] tarball did not contain {Dir}" )
        sys.exit(-1)

def builtFor():
    """ the directory the existing build was made for (None if not built) """
    rootDir = os.path.join ( calchepDir(), "include", "rootDir.h" )
    if not os.path.exists ( rootDir ):
        return None
    with open ( rootDir ) as f:
        txt = f.read()
    # #define rootDir "/path/to/calchep"
    if '"' not in txt:
        return None
    return txt.split('"')[1]

def checkCalcHEP():
    """ check if a compiled CalcHEP already exists, built for this location """
    Dir = calchepDir()
    for afile in [ "lib/dynamic_me.a", "lib/num_c.a", "lib/serv.a", "lib/sqme_aux.so",
                   "FlagsForSh", "FlagsForMake" ]:
        if not os.path.exists ( os.path.join ( Dir, afile ) ):
            return False
    where = builtFor()
    if where is None or os.path.realpath ( where ) != os.path.realpath ( Dir ):
        print ( f"[installer.py] {Dir} was built for {where}, needs to be rebuilt here." )
        return False
    return True

def rmCalcHEPFolder():
    """ remove the calchep_<ver> folder if exists """
    path = calchepDir()
    if not os.path.exists ( path ):
        return
    shutil.rmtree ( path )

def compileCalcHEP():
    """ compile CalcHEP """
    cmd = f"cd {calchepDir()}; make"
    print ( f"[installer.py] {cmd}" )
    # CalcHEP's getFlags writes a template '../FlagsForSh' next to its folder
    stray = "FlagsForSh"
    hadStray = os.path.exists ( stray )
    import subprocess
    ps = subprocess.Popen ( cmd, shell=True, stdout = subprocess.PIPE, \
                            stderr = subprocess.STDOUT )
    for c in iter(lambda: ps.stdout.read(1), b''):
        sys.stdout.buffer.write(c)
        sys.stdout.buffer.flush()
    ps.wait()
    if not hadStray and os.path.exists ( stray ):
        os.unlink ( stray )
    if not checkCalcHEP():
        print ( "[installer.py] compilation of CalcHEP failed. CalcHEP needs a C compiler, "
                "make and the X11 development libraries (e.g. libx11-dev)." )
        sys.exit(-1)

def installCalcHEP():
    """ fetch tarball, unzip it, compile CalcHEP """
    if checkCalcHEP():
        print ( "[installCalcHEP] found an install that looks ok, will use it" )
        rmTarball()
        return
    rmCalcHEPFolder() # incomplete or built elsewhere: start from scratch
    fetch()
    unzip()
    compileCalcHEP()
    rmTarball()

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="CalcHEP install script" )
    parser.add_argument( '-v', '--version', help='report calchepversion',
                         action='store_true')
    parser.add_argument( '-c', '--check', help='only check the installation',
                         action='store_true')
    args = parser.parse_args()
    os.chdir ( os.path.dirname ( os.path.abspath ( __file__ ) ) )
    if args.version:
        print ( getVersion() )
        sys.exit()
    if args.check:
        ok = checkCalcHEP()
        print ( f"{calchepDir()}: {'ok' if ok else 'not installed'}" )
        sys.exit ( 0 if ok else 1 )
    installCalcHEP()
