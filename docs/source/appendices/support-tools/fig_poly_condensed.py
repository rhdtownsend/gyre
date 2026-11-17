#!/usr/bin/env python
#
# Centrally condensed composite polytrope plot

# Imports

import matplotlib.pyplot as plt
import matplotlib.ticker as tkr
import numpy as np

from pygyre import *
from colors import *

# Plot settings

plt.style.use('web.mplstyle')

# Read plot data

tab = read_model('poly.condensed.h5')

# Do the plot (skip the central point, which has x = 0)

x = tab['x'][1:]

fig, ax = plt.subplots()

ax.loglog(x, tab['theta'][1:], color=ORANGE, label=r'$\theta$')
ax.loglog(x, tab['rho/rho_0'][1:], color=SKY_BLUE, label=r'$\rho/\rho_{0}$')
ax.loglog(x, tab['P/P_0'][1:], color=BLUE_GREEN, label=r'$P/P_{0}$')
ax.loglog(x, tab['M_r/M'][1:], color=BLACK, label=r'$M_{r}/M$')

ax.set_xlim(1E-5, 1)
ax.set_ylim(1E-14, 3)

ax.set_xlabel(r'$z/z_{\rm s}$')

ax.legend()

# Write out the figure

fig.tight_layout()
fig.savefig('fig_poly_condensed.svg')
