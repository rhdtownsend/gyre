
if (trans_) then
B(1, 1) = a_11 - chi
B(2, 1) = a_12*alpha_omg*c_1*omega_c**2/lambda
B(3, 1) = G_1*alpha_grv + G_2*alpha_grv*(1 - U) + a_12*alpha_grv
B(4, 1) = -G_2*alpha_grv
B(1, 2) = U*alpha_gbc
B(2, 2) = 0
B(3, 2) = -U - l_e
B(4, 2) = -1
else
B(1, 1) = a_11 - chi
B(2, 1) = U*alpha_gbc
B(1, 2) = a_12*alpha_omg*c_1*omega_c**2/lambda
B(2, 2) = 0
B(1, 3) = G_1*alpha_grv + G_2*alpha_grv*(1 - U) + a_12*alpha_grv
B(2, 3) = -U - l_e
B(1, 4) = -G_2*alpha_grv
B(2, 4) = -1
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = alpha_omg*omega_c**2*z_scl*(G_1*z - G_2*dz)
s(2) = alpha_omg*omega_c**2*(z*z_scl*(2*l_e + 1) + z_scl*(-dz - z*(l_e + &
      1)))
else if (bound_force) then
s(1) = 0
s(2) = z*z_scl*(2*l_e + 1)
else
s(1) = z_scl*(G_1*z - G_2*dz)
s(2) = z*z_scl*(2*l_e + 1) + z_scl*(-dz - z*(l_e + 1))
endif
endif
