"""kEFIT: offline kinetic EFIT for C-Mod (see README.md)."""
import warnings

# eqtools warns on import that its optional tricubic-spline extension is missing; kEFIT does
# not use tricubic splines (tspline=False), so the message is only noise.
warnings.filterwarnings('ignore', message='trispline module could not be loaded')

# ECE radii that no channel covers give an all-NaN column in the sawtooth crash average; the
# result there is NaN, as intended.
warnings.filterwarnings('ignore', message='Mean of empty slice')
