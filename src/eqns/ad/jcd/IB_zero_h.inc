
if (trans_) then
B(1, 1) = 0
B(2, 1) = alpha_omg*c_1*omega_c**2/lambda
B(3, 1) = 0
B(4, 1) = 0
B(1, 2) = 0
B(2, 2) = 0
B(3, 2) = -2
B(4, 2) = -1
else
B(1, 1) = 0
B(2, 1) = 0
B(1, 2) = alpha_omg*c_1*omega_c**2/lambda
B(2, 2) = 0
B(1, 3) = 0
B(2, 3) = -2
B(1, 4) = 0
B(2, 4) = -1
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = -alpha_omg*omega_c**2*z*z_scl
s(2) = -alpha_omg*dz*omega_c**2*z_scl
else if (bound_force) then
s(1) = 0
s(2) = 0
else
s(1) = -z*z_scl
s(2) = -dz*z_scl
endif
endif
