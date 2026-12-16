"""
Small eqtools helper for the kEFIT project.

eqtools' CModEFITTree assumes non-ANALYSIS EFIT trees keep their results under
    \\<tree>::top.results.
but on C-Mod the EFITxx trees (e.g. EFIT21) keep them under
    \\<tree>::top.efit.results.        (e.g. \\EFIT21::TOP:EFIT.RESULTS.A_EQDSK:CPASMA)
so CModEFITTree(shot, tree='efit21') fails with TreeNNF. This subclass only
changes that root path; everything else is the standard eqtools behaviour.
Read-only: eqtools only reads from MDS+.
"""
import eqtools
from eqtools.EFIT import EFITTree


class CModEFITxxTree(eqtools.CModEFIT.CModEFITTree):
    def __init__(self, shot, tree='efit21', length_unit='m', gfile='g_eqdsk',
                 afile='a_eqdsk', tspline=False, monotonic=True):
        if tree.upper() == 'ANALYSIS':
            root = '\\analysis::top.efit.results.'
        else:
            root = '\\' + tree + '::top.efit.results.'
        # Skip CModEFITTree.__init__ (which hard-codes the wrong root) and call
        # the generic EFITTree constructor directly with the corrected root.
        EFITTree.__init__(self, shot, tree, root, length_unit=length_unit,
                          gfile=gfile, afile=afile, tspline=tspline,
                          monotonic=monotonic)
        self.getFluxVol()  # same as CModEFITTree
