
if (trans_) then
B(1, 1) = -b_11 + chi
B(2, 1) = -alpha_omg*b_12*c_1*omega_c**2/lambda
B(3, 1) = -alpha_grv*b_12 - alpha_grv*b_12*(-l_e - 1 + lambda/(alpha_omg &
      *c_1*omega_c**2))/(As + V_g)
B(4, 1) = 0
B(1, 2) = U*alpha_gbc
B(2, 2) = 0
B(3, 2) = -U - l_e
B(4, 2) = -1
else
B(1, 1) = -b_11 + chi
B(2, 1) = U*alpha_gbc
B(1, 2) = -alpha_omg*b_12*c_1*omega_c**2/lambda
B(2, 2) = 0
B(1, 3) = -alpha_grv*b_12 - alpha_grv*b_12*(-l_e - 1 + lambda/(alpha_omg &
      *c_1*omega_c**2))/(As + V_g)
B(2, 3) = -U - l_e
B(1, 4) = 0
B(2, 4) = -1
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = -alpha_omg*b_12*omega_c**2*z*z_scl*(-l_e - 1 + lambda/(alpha_omg* &
      c_1*omega_c**2))/(As + V_g)
s(2) = 0
else
s(1) = -b_12*z*z_scl*(-l_e - 1 + lambda/(alpha_omg*c_1*omega_c**2))/(As &
      + V_g)
s(2) = 0
endif
endif
