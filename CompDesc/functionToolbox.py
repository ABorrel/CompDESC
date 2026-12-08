"""
OPERA launcher kept for callers that still import it from this module.

CompDesc 2.0 dropped the rest of the old toolbox. ``runOPERAFromStruct`` is
the one entry django_dev still calls.
"""

from os import path, system

OPERA = "/home/alexb/opt/OPERA/application/run_OPERA.sh"
MATLAB = "/home/alexb/opt/MATLAB/MATLAB_Runtime/R2023b"


def runOPERAFromStruct(psmi, pfilout, popera="", pmatlab="", onlyPhysChem=0, update=0):
    """
    OPERA 2.9.6 predicts from a structure file. The previous -d/-fp/-cdk
    descriptor inputs fail in this release.
    """
    if popera == "":
        popera = OPERA
    if pmatlab == "":
        pmatlab = MATLAB

    if path.exists(pfilout) and update == 0:
        return pfilout

    endpoints = "-StrP -BCF -BP -logP -MP -VP -WS -AOH -BioDeg -RB -HL -KM -KOA -Koc -RT -logD -FuB -Clint -pKa"
    if onlyPhysChem != 1:
        endpoints += " -CERAPP -CoMPARA -CATMoS"
    cmd = "%s %s -s %s -o %s %s" % (popera, pmatlab, psmi, pfilout, endpoints)
    print(cmd)
    system(cmd)
    return pfilout
