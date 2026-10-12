#!/usr/bin/env python3
# Program : regen_ad_eqns.py
# Purpose : regenerate equations using sympy (adiabatic)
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

# Differential equation Jacobian matrix

A = sp.Matrix([
    [V_g - 1 - l_i,
     lamda/(c_1(x)*alpha_omg*omega_c**2) - V_g*alpha_gam,
     alpha_grv*lamda/(c_1(x)*alpha_omg*omega_c**2),
     0],
    [c_1(x)*alpha_omg*omega_c**2 - As_iso,
     As - U(x) + 3 - l_i,
     0,
     -alpha_grv],
    [0,
     0,
     3 - U(x) - l_i,
     1],
    [U(x)*As,
     U(x)*V_g,
     lamda,
     -U(x) - l_i + 2]
])

# Inner boundary condition matrices

IB_regular = sp.Matrix([
    [c_1(x)*alpha_omg*omega_c**2, -l_i, -alpha_grv*l_i, 0],
    [0, 0, l_i, -1]
])

IB_zero_r = sp.Matrix([
    [1, 0, 0, 0],
    [0, 0, 0, 1]
])

IB_zero_h = sp.Matrix([
    [0, 1, alpha_grv, 0],
    [0, 0, 0, 1]
])

# Outer boundary condition matrices

OB_vacuum = sp.Matrix([
    [1, -1, 0, 0],
    [alpha_gbc*U(x), 0, l_e + 1, 1]
])

OB_zero_r = sp.Matrix([
    [1, 0, 0, 0],
    [alpha_gbc*U(x), 0, l_e + 1, 1]
])

OB_zero_h = sp.Matrix([
    [0, 1, alpha_grv, 0],
    [alpha_gbc*U(x), 0, l_e + 1, 1]
])

OB_dziem = sp.Matrix([
    [1 + (lamda/(c_1(x)*alpha_omg*omega_c**2) - 4 - c_1(x)*alpha_omg*omega_c**2)/V,
     -1,
     alpha_grv*(lamda/(c_1(x)*alpha_omg*omega_c**2) - l_e - 1)/V,
     0],
    [alpha_gbc*U(x), 0, l_e + 1, 1]
])

OB_decomp = sp.Matrix([
    [-(chi-a_11), a_12, -alpha_grv*G_1, alpha_grv*G_2],
    [alpha_gbc*U(x), 0, l_e + 1, 1]
])

OB_jcd = sp.Matrix([
    [chi-b_11,
     -b_12,
     alpha_grv*((lamda/(c_1(x)*alpha_omg*omega_c**2) - l_e - 1)*b_12/(V_g + As)),
     0],
    [alpha_gbc*U(x), 0, l_e + 1, 1]
])

OB_gamma1 = sp.Matrix([
    [1, 0, 0, 0],
    [0, 1, 1, 0]
])

OB_gamma2 = sp.Matrix([
    [V_g+l_e, lamda/(c_1(x)*alpha_omg*omega_c**2), lamda/(c_1(x)*alpha_omg*omega_c**2), 0],
    [0, 0, l_e + 1, 1]
])

# Match condition matrix and inhomogeneous vector

C = sp.Matrix([
    [1, 0, 0, 0],
    [-U(x), U(x), 0, 0],
    [0, 0, 1, 0],
    [U(x), 0, 0, 1]
])

# Routines to generate inhomogeneous terms from the corresponding
# matrices

def generate_r(A):

    r = (A[:,2]*z + A[:,3]*dz)*z_scl
    r[2] = 0
    r[3] = 0

    r = r.subs(alpha_grv, 1)
    r_dyn = r*alpha_omg*omega_c**2
    r_bdf = sp.zeros(4, 1)

    return r, r_dyn, r_bdf

def generate_inner_s(B):

    s = -(B[:,2]*z + B[:,3]*dz)*z_scl

    s = s.subs(alpha_grv, 1)
    s_dyn = s*alpha_omg*omega_c**2
    s_bdf = sp.zeros(2, 1)

    return s, s_dyn, s_bdf

def generate_outer_s(B):

    s = -(B[:,2]*z + B[:,3]*dz)*z_scl

    s[1] = s[1] + (2*l_e+1)*z*z_scl # Add on inhomogeneous boundary term

    s = s.subs(alpha_grv, 1)
    s_dyn = s*alpha_omg*omega_c**2
    s_bdf = sp.Matrix([0, (2*l_e+1)*z*z_scl])

    return s, s_dyn, s_bdf

def generate_t(C):

    # This likely needs to be fixed

    t = sp.zeros(4, 1)
    t_dyn = t*alpha_omg*omega_c**2
    t_bdf = sp.zeros(4, 1)

    return t, t_dyn, t_bdf

# Main program

if __name__ == '__main__':

    # Define variable transformation matrices

    T_gyre = sp.eye(4)

    T_dziem = sp.Matrix([
        [1, 0, 0, 0],
        [0, 1, alpha_grv, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1]
    ])

    T_jcd = sp.Matrix([
        [1, 0, 0, 0],
        [0, lamda/(c_1(x)*alpha_omg*omega_c**2), alpha_grv*lamda/(c_1(x)*alpha_omg*omega_c**2), 0],
        [0, 0, -1, 0],
        [0, 0, U(x)-1, -1]
    ])

    T_rjcd = sp.Matrix([
        [1, 0, 0, 0],
        [0, 1/(c_1(x)*alpha_omg*omega_c**2), alpha_grv/(c_1(x)*alpha_omg*omega_c**2), 0],
        [0, 0, -1, 0],
        [0, 0, U(x)-1, -1]
    ])

    T_mix = sp.Matrix([
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, -1, 0],
        [0, 0, U(x)-1, -1]
    ])

    T_lagp = sp.Matrix([
        [1, 0, 0, 0],
        [-V_2(x), V_2(x), 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1]
    ])

    # Regenerate equation include files

    for vars, T in zip(('gyre', 'dziem', 'jcd', 'rjcd', 'mix', 'lagp'), (T_gyre, T_dziem, T_jcd, T_rjcd, T_mix, T_lagp)):

        with open(f'{vars}/A.inc', 'w') as file:
            file.write(generate_A(A, generate_r, T)+'\n')

        with open(f'{vars}/IB_regular.inc', 'w') as file:
            file.write(generate_IB(IB_regular, generate_inner_s, T)+'\n')

        with open(f'{vars}/IB_zero_r.inc', 'w') as file:
            file.write(generate_IB(IB_zero_r, generate_inner_s, T)+'\n')

        with open(f'{vars}/IB_zero_h.inc', 'w') as file:
            file.write(generate_IB(IB_zero_h, generate_inner_s, T)+'\n')

        with open(f'{vars}/OB_vacuum.inc', 'w') as file:
            file.write(generate_OB(OB_vacuum, generate_outer_s, T)+'\n')

        with open(f'{vars}/OB_zero_r.inc', 'w') as file:
            file.write(generate_OB(OB_zero_r, generate_outer_s, T)+'\n')

        with open(f'{vars}/OB_zero_h.inc', 'w') as file:
            file.write(generate_OB(OB_zero_h, generate_outer_s, T)+'\n')

        with open(f'{vars}/OB_dziem.inc', 'w') as file:
            file.write(generate_OB(OB_dziem, generate_outer_s, T)+'\n')

        with open(f'{vars}/OB_decomp.inc', 'w') as file:
            file.write(generate_OB(OB_decomp, generate_outer_s, T)+'\n')

        with open(f'{vars}/OB_jcd.inc', 'w') as file:
            file.write(generate_OB(OB_jcd, generate_outer_s, T)+'\n')

        with open(f'{vars}/OB_gamma1.inc', 'w') as file:
            file.write(generate_OB(OB_gamma1, generate_outer_s, T)+'\n')

        with open(f'{vars}/OB_gamma2.inc', 'w') as file:
            file.write(generate_OB(OB_gamma2, generate_outer_s, T)+'\n')

        with open(f'{vars}/C.inc', 'w') as file:
            file.write(generate_C(C, generate_t, T)+'\n')

        with open(f'{vars}/R.inc', 'w') as file:
            file.write(generate_R(T)+'\n')
