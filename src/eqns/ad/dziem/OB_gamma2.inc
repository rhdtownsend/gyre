
if (trans_) then
B(1, 1) = V_g + l_e
B(2, 1) = lambda/(alpha_omg*c_1*omega_c**2)
B(3, 1) = -alpha_grv*lambda/(alpha_omg*c_1*omega_c**2) + lambda/( &
      alpha_omg*c_1*omega_c**2)
B(4, 1) = 0
B(1, 2) = 0
B(2, 2) = 0
B(3, 2) = l_e + 1
B(4, 2) = 1
else
B(1, 1) = V_g + l_e
B(2, 1) = 0
B(1, 2) = lambda/(alpha_omg*c_1*omega_c**2)
B(2, 2) = 0
B(1, 3) = -alpha_grv*lambda/(alpha_omg*c_1*omega_c**2) + lambda/( &
      alpha_omg*c_1*omega_c**2)
B(2, 3) = l_e + 1
B(1, 4) = 0
B(2, 4) = 1
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = -lambda*z*z_scl/c_1
s(2) = alpha_omg*omega_c**2*(z*z_scl*(2*l_e + 1) + z_scl*(-dz - z*(l_e + &
      1)))
else if (bound_force) then
s(1) = 0
s(2) = z*z_scl*(2*l_e + 1)
else
s(1) = -lambda*z*z_scl/(alpha_omg*c_1*omega_c**2)
s(2) = z*z_scl*(2*l_e + 1) + z_scl*(-dz - z*(l_e + 1))
endif
endif
