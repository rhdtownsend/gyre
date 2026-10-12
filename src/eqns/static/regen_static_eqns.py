#!/usr/bin/env python3
# Program : regen_static_eqns.py
# Purpose : regenerate equations using sympy (static-tide)
#
# Copyright 2013-2026 Rich Townsend & The GYRE Team
#
# This file is part of GYRE. GYRE is free software: you can
# redistribute it and/or modify it under the terms of the GNU General
# Public License as published by the Free Software Foundation, version 3.
#
# GYRE is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
# or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
# License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

import sympy as sp
import sympy.printing.fortran as spf

from symbols import *

# Declare equation matrices

# Differential equation Jacobian matrix and inhomogeneous vector

A = sp.Matrix([
    [3 - U(x) - l_e, 1],
    [lamda - V_g*U(x) - As*U(x), -U(x) - l_e + 2]
])

# Inner boundary condition matrices and inhomogeneous vectors

IB_regular = sp.Matrix([
    [l_e, -1]
])

# Outer boundary condition matrices and inhomogeneous vectors

OB_vacuum = sp.Matrix([
    [l_e + 1 - U(x), 1]
])

# Match condition matrix and inhomogeneous vector

C = sp.Matrix([
    [1, 0],
    [-U(x), 1]
])

t = sp.zeros(2, 1)

# Routines to generate inhomogeneous terms from the corresponding
# matrices

def generate_r(A):

    r = sp.Matrix([
        0,
        (-V_g-As)*U(x)*z
    ])*z_scl

    r_dyn = sp.zeros(2, 1)

    return r, r_dyn

def generate_s_inner(B):

    s = sp.Matrix(-(B[:,0]*z + B[:,1]*dz)*z_scl)

    s_dyn = sp.zeros(1, 1)

    return s, s_dyn

def generate_s_outer(B):

    s = sp.Matrix(-(B[:,0]*z + B[:,1]*dz)*z_scl)

    s[0] = s[0] + (2*l_e+1)*z*z_scl # Add on inhomogeneous boundary term

    s_dyn = sp.zeros(1, 1)

    return s, s_dyn

def generate_t(C):

    # This likely needs to be fixed

    t = sp.zeros(2, 1)

    t_dyn = sp.zeros(2, 1)

    return t, t_dyn

# Main program

if __name__ == '__main__':

    # Define the variable transformation matrix

    T = sp.eye(2)

    # Regenerate equation include files

    with open(f'A.inc', 'w') as file:
        file.write(generate_A(A, generate_r, T)+'\n')

    with open(f'IB_regular.inc', 'w') as file:
        file.write(generate_IB(IB_regular, generate_s_inner, T)+'\n')

    with open(f'OB_vacuum.inc', 'w') as file:
        file.write(generate_OB(OB_vacuum, generate_s_outer, T)+'\n')

    with open(f'C.inc', 'w') as file:
        file.write(generate_C(C, generate_t, T)+'\n')
