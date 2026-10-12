
if (trans_) then
B(1, 1) = alpha_omg*c_1*omega_c**2
B(2, 1) = -alpha_omg*c_1*l_i*omega_c**2/lambda
B(3, 1) = 0
B(4, 1) = 0
B(5, 1) = 0
B(6, 1) = 0
B(1, 2) = 0
B(2, 2) = 0
B(3, 2) = 2 - l_i
B(4, 2) = 1
B(5, 2) = 0
B(6, 2) = 0
B(1, 3) = 0
B(2, 3) = 0
B(3, 3) = 0
B(4, 3) = 0
B(5, 3) = 1
B(6, 3) = 0
else
B(1, 1) = alpha_omg*c_1*omega_c**2
B(2, 1) = 0
B(3, 1) = 0
B(1, 2) = -alpha_omg*c_1*l_i*omega_c**2/lambda
B(2, 2) = 0
B(3, 2) = 0
B(1, 3) = 0
B(2, 3) = 2 - l_i
B(3, 3) = 0
B(1, 4) = 0
B(2, 4) = 1
B(3, 4) = 0
B(1, 5) = 0
B(2, 5) = 0
B(3, 5) = 1
B(1, 6) = 0
B(2, 6) = 0
B(3, 6) = 0
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = alpha_omg*l_i*omega_c**2*z*z_scl
s(2) = alpha_omg*omega_c**2*z_scl*(dz - l_i*z)
s(3) = 0
else
s(1) = l_i*z*z_scl
s(2) = z_scl*(dz - l_i*z)
s(3) = 0
endif
endif
