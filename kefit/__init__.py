"""kEFIT: offline kinetic EFIT for C-Mod (see README_kEFIT.md)."""
import warnings

# eqtools warns on import that its optional tricubic-spline extension is missing; kEFIT does
# not use tricubic splines (tspline=False), so the message is only noise.
warnings.filterwarnings('ignore', message='trispline module could not be loaded')
