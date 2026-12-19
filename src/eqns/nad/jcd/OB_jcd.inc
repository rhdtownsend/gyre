
B(1, 1) = -b_11 + chi
B(2, 1) = -alpha_omg*b_12*c_1*omega_c**2/lambda
B(3, 1) = -alpha_grv*b_12 - alpha_grv*b_12*(-l_e - 1 + lambda/(alpha_omg &
      *c_1*omega_c**2))/(As + V_g)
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
