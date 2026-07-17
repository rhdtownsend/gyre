
if (trans_) then
B(1, 1) = 1
B(2, 1) = 1d0/V_2
B(3, 1) = alpha_grv
B(4, 1) = 0
B(1, 2) = U*alpha_gbc
B(2, 2) = 0
B(3, 2) = l_e + 1
B(4, 2) = 1
else
B(1, 1) = 1
B(2, 1) = U*alpha_gbc
B(1, 2) = 1d0/V_2
B(2, 2) = 0
B(1, 3) = alpha_grv
B(2, 3) = l_e + 1
B(1, 4) = 0
B(2, 4) = 1
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = -alpha_omg*omega_c**2*z*z_scl
s(2) = 0
else
s(1) = -z*z_scl
s(2) = 0
endif
endif
