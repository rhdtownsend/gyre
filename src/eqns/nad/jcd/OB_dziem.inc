
if (trans_) then
B(1, 1) = 1 + (-alpha_omg*c_1*omega_c**2 - 4 + lambda/(alpha_omg*c_1* &
      omega_c**2))/V
B(2, 1) = -alpha_omg*c_1*omega_c**2/lambda
B(3, 1) = -alpha_grv - alpha_grv*(-l_e - 1 + lambda/(alpha_omg*c_1* &
      omega_c**2))/V
B(4, 1) = 0
B(5, 1) = 0
B(6, 1) = 0
B(1, 2) = U*alpha_gbc
B(2, 2) = 0
B(3, 2) = -U - l_e
B(4, 2) = -1
B(5, 2) = 0
B(6, 2) = 0
B(1, 3) = -4*V*nabla_ad + 2
B(2, 3) = 4*V*alpha_omg*c_1*nabla_ad*omega_c**2/lambda
B(3, 3) = 4*V*alpha_grv*nabla_ad
B(4, 3) = 0
B(5, 3) = 4*f_rht
B(6, 3) = -1
else
B(1, 1) = 1 + (-alpha_omg*c_1*omega_c**2 - 4 + lambda/(alpha_omg*c_1* &
      omega_c**2))/V
B(2, 1) = U*alpha_gbc
B(3, 1) = -4*V*nabla_ad + 2
B(1, 2) = -alpha_omg*c_1*omega_c**2/lambda
B(2, 2) = 0
B(3, 2) = 4*V*alpha_omg*c_1*nabla_ad*omega_c**2/lambda
B(1, 3) = -alpha_grv - alpha_grv*(-l_e - 1 + lambda/(alpha_omg*c_1* &
      omega_c**2))/V
B(2, 3) = -U - l_e
B(3, 3) = 4*V*alpha_grv*nabla_ad
B(1, 4) = 0
B(2, 4) = -1
B(3, 4) = 0
B(1, 5) = 0
B(2, 5) = 0
B(3, 5) = 4*f_rht
B(1, 6) = 0
B(2, 6) = 0
B(3, 6) = -1
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = -alpha_omg*omega_c**2*z*z_scl*(-l_e - 1 + lambda/(alpha_omg*c_1* &
      omega_c**2))/V
s(2) = alpha_omg*omega_c**2*(z*z_scl*(2*l_e + 1) + z_scl*(-dz - z*(l_e + &
      1)))
s(3) = 0
else
s(1) = -z*z_scl*(-l_e - 1 + lambda/(alpha_omg*c_1*omega_c**2))/V
s(2) = z*z_scl*(2*l_e + 1) + z_scl*(-dz - z*(l_e + 1))
s(3) = 0
endif
endif
