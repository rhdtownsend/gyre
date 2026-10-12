#!/usr/bin/env python3
# Program : regen_nad_eqns.py
# Purpose : regenerate equations using sympy (non-adiabatic)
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
     0,
     ups_T,
     0],
    [c_1(x)*alpha_omg*omega_c**2 - As_iso,
     As - U(x) + 3 - l_i,
     0,
     -alpha_grv,
     ups_T,
     0],
    [0,
     0,
     3 - U(x) - l_i,
     1,
     0,
     0],
    [U(x)*As,
     U(x)*V_g,
     lamda,
     -U(x) - l_i + 2,
     -U(x)*ups_T,
     0],
    [V*(nabla_ad*(U(x) - c_1(x)*alpha_omg*omega_c**2) - 4*(nabla_ad - nabla) + c_kap_ad*V*nabla + c_dif)/f_rht,
     V*(lamda/(c_1(x)*alpha_omg*omega_c**2)*(nabla_ad - nabla) - c_kap_ad*V*nabla - c_dif)/f_rht,
     alpha_grv*(V*lamda/(c_1(x)*alpha_omg*omega_c**2)*(nabla_ad - nabla))/f_rht,
     alpha_grv*(V*nabla_ad)/f_rht,
     V*nabla*(4*f_rht - c_kap_S)/f_rht - df_rht - (l_i - 2),
     -V*nabla/(c_rad*f_rht)],
    [alpha_hfl*lamda*(nabla_ad/nabla - 1)*c_rad - V*c_eps_ad - alpha_egv*c_egv*nabla_ad*V,
     V*c_eps_ad - lamda*c_rad*alpha_hfl*nabla_ad/nabla + lamda*f_conv/(c_1(x)*alpha_omg*omega_c**2) + alpha_egv*c_egv*nabla_ad*V,
     alpha_grv*lamda*f_conv/(c_1(x)*alpha_omg*omega_c**2),
     0,
     c_eps_S - alpha_hfl*lamda*c_rad/(nabla*V) + alpha_thm*i_omega_c*c_thk + alpha_egv*c_egv,
     -1 - l_i]
])

# Differential Jacobian matrix with turbulent drag term. This is
# formed from the non-adiabatic matrix with a turbulent correction to
# the radial momentum equation:
#
#  x dy/dx = A y + G y_trb - x d/dx(y_trb) + r_nad
#
# with
#
#  G = As + V_g - U + 1 - l
#
# and
#
#  y_trb = F_trb [x dy_1/dx + (l-1) y_1] e_2
#
# where e_2 is the basis vector associated with the radial momentum
# equation, and F_trb = i omega nu_trb / (g r).
#
# Introducing the intermediate matrix H so that y_trb = H y, we rewrite
# the differential equations as
#
#  x dz/dx = A_trb z + r
#
# where
#
#   z = y + y_trb
#   A_trb = (A_nad + G H) Q
#   Q = (I + H)^-1
#
# After z is found, y can be reconstructed as y = Q z

G = As + V_g - U(x) + 1 - l_i

H = F_trb * sp.Matrix([
    [0, 0, 0, 0, 0, 0],
    [A[0,0] + l_i - 1, A[0,1], A[0,2], A[0,3], A[0,4], A[0,5]],
    [0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0]
    ])

Q = sp.Inverse(sp.eye(6) + H)

A_trb = (A + G*H) @ Q

# Inner boundary condition matrices

IB_regular = sp.Matrix([
    [c_1(x)*alpha_omg*omega_c**2, -l_i, -alpha_grv*l_i, 0, 0, 0],
    [0, 0, l_i, -1, 0, 0],
    [0, 0, 0, 0, 1, 0]
])

IB_zero_r = sp.Matrix([
    [1, 0, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0],
    [0, 0, 0, 0, 1, 0]
])

IB_zero_h = sp.Matrix([
    [0, 1, alpha_grv, 0, 0, 0],
    [0, 0, 0, 1, 0, 0],
    [0, 0, 0, 0, 1, 0]
])

# Outer boundary condition matrices

OB_vacuum = sp.Matrix([
    [1, -1, 0, 0, 0, 0],
    [alpha_gbc*U(x), 0, l_e + 1, 1, 0, 0],
    [2 - 4*nabla_ad*V, 4*nabla_ad*V, 0, 0, 4*f_rht, -1]
])

OB_zero_r = sp.Matrix([
    [1, 0, 0, 0, 0, 0],
    [alpha_gbc*U(x), 0, l_e + 1, 1, 0, 0],
    [2 - 4*nabla_ad*V, 4*nabla_ad*V, 0, 0, 4*f_rht, -1]
])

OB_zero_h = sp.Matrix([
    [0, 1, alpha_grv, 0, 0, 0],
    [alpha_gbc*U(x), 0, l_e + 1, 1, 0, 0],
    [2 - 4*nabla_ad*V, 4*nabla_ad*V, 0, 0, 4*f_rht, -1]
])

OB_dziem = sp.Matrix([
    [1 + (lamda/(c_1(x)*alpha_omg*omega_c**2) - 4 - c_1(x)*alpha_omg*omega_c**2)/V,
     -1,
     alpha_grv*(lamda/(c_1(x)*alpha_omg*omega_c**2) - l_e - 1)/V,
     0,
     0,
     0],
    [alpha_gbc*U(x), 0, l_e + 1, 1, 0, 0],
    [2 - 4*nabla_ad*V, 4*nabla_ad*V, 0, 0, 4*f_rht, -1]
])

OB_decomp = sp.Matrix([
    [-(chi-a_11), a_12, -alpha_grv*G_1, alpha_grv*G_2, 0, 0],
    [alpha_gbc*U(x), 0, l_e + 1, 1, 0, 0],
    [2 - 4*nabla_ad*V, 4*nabla_ad*V, 0, 0, 4*f_rht, -1]
])

OB_jcd = sp.Matrix([
    [chi-b_11,
     -b_12,
     alpha_grv*((lamda/(c_1(x)*alpha_omg*omega_c**2) - l_e - 1)*b_12/(V_g + As)),
     0,
     0,
     0],
    [alpha_gbc*U(x), 0, l_e + 1, 1, 0, 0],
    [2 - 4*nabla_ad*V, 4*nabla_ad*V, 0, 0, 4*f_rht, -1]
])

# Match condition matrix and inhomogeneous vector

C = sp.Matrix([
    [1, 0, 0, 0, 0, 0],
    [-U(x), U(x), 0, 0, 0, 0],
    [0, 0, 1, 0, 0, 0],
    [U(x), 0, 0, 1, 0, 0],
    [-V*nabla_ad, V*nabla_ad, 0, 0, 1, 0],
    [0, 0, 0, 0, 0, 1]
])

# Routines to generate inhomogeneous terms from the corresponding
# matrices

def generate_r(A):

    # Psi = x**l * GM/R
    # z_3 = Psi/g*r * x**2-l
    #     = x**2/g*r * GM/R
    #     = c_1

    # dPsi/dx = l*x**l-1 * GM/R**2
    # z_4 = 1/g dPsi/dx x**2-l
    #     = 1/g l*x**l-1 x**2-l GM/R**2
    #     = x/g * GM/R
    #     = l*c_1/

    r = sp.Matrix((A[:,2]*z + A[:,3]*dz)*z_scl)
    #r = sp.Matrix((A[:,2]*c_1(x) + A[:,3]*l_i*c_1(x))*z_scl)

    # Add on gradient terms

#    r[2] = r[2] - x*c_1(x).diff(x)*z_scl
#    r[3] = r[3] - l_i*x*c_1(x).diff(x)*z_scl
    r[2] = 0
    r[3] = 0

    r = r.subs(alpha_grv, 1)
    r_dyn = r*alpha_omg*omega_c**2

    r = sp.simplify(r)

    return r, r_dyn

def generate_inner_s(B):

    s = sp.Matrix(-(B[:,2]*z + B[:,3]*dz)*z_scl)

    s = s.subs(alpha_grv, 1)
    s_dyn = s*alpha_omg*omega_c**2

    return s, s_dyn

def generate_outer_s(B):

    s = sp.Matrix(-(B[:,2]*z + B[:,3]*dz)*z_scl)

    s[1] = s[1] + (2*l_e+1)*z*z_scl # Add on inhomogeneous boundary term

    s = s.subs(alpha_grv, 1)
    s_dyn = s*alpha_omg*omega_c**2

    return s, s_dyn

def generate_t(C):

    # This likely needs to be fixed

    t = sp.zeros(6, 1)
    t_dyn = t*alpha_omg*omega_c**2

    return t, t_dyn

# Main program

if __name__ == '__main__':

    # Define variable transformation matrices

    T_gyre = sp.eye(6)

    T_dziem = sp.Matrix([
        [1, 0, 0, 0, 0, 0],
        [0, 1, 1, 0, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1]
    ])

    T_jcd = sp.Matrix([
        [1, 0, 0, 0, 0, 0],
        [0, lamda/(c_1(x)*alpha_omg*omega_c**2), alpha_grv*lamda/(c_1(x)*alpha_omg*omega_c**2), 0, 0, 0],
        [0, 0, -1, 0, 0, 0],
        [0, 0, U(x)-1, -1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1]
    ])

    T_rjcd = sp.Matrix([
        [1, 0, 0, 0, 0, 0],
        [0, 1/(c_1(x)*alpha_omg*omega_c**2), alpha_grv/(c_1(x)*alpha_omg*omega_c**2), 0, 0, 0],
        [0, 0, -1, 0, 0, 0],
        [0, 0, U(x)-1, -1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1]
    ])

    T_mix = sp.Matrix([
        [1, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0],
        [0, 0, -1, 0, 0, 0],
        [0, 0, U(x)-1, -1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1]
    ])

    T_lagp = sp.Matrix([
        [1, 0, 0, 0, 0, 0],
        [-V_2(x), V_2(x), 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 1]
    ])

    # Regenerate equation include files

    for vars, T in zip(('gyre', 'dziem', 'jcd', 'rjcd', 'mix', 'lagp'), (T_gyre, T_dziem, T_jcd, T_rjcd, T_mix, T_lagp)):

        with open(f'{vars}/A.inc', 'w') as file:
            file.write(generate_A(A, generate_r, T)+'\n')

        with open(f'{vars}/A_trb.inc', 'w') as file:
            file.write(generate_A(A_trb, generate_r, T)+'\n')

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

        with open(f'{vars}/C.inc', 'w') as file:
            file.write(generate_C(C, generate_t, T)+'\n')

        with open(f'{vars}/R.inc', 'w') as file:
            file.write(generate_R(T)+'\n')

        with open(f'{vars}/Q.inc', 'w') as f:
            f.write(generate(Q, 'Q')+'\n')
