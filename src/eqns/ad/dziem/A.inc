
if (trans_) then
A(1, 1) = del_x*(V_g - l_i - 1)
A(2, 1) = del_x*(-V_g*alpha_gam + eta)
A(3, 1) = del_x*(alpha_grv*eta - alpha_grv*(-V_g*alpha_gam + eta))
A(4, 1) = 0
A(1, 2) = del_x*(-As_iso + om2)
A(2, 2) = del_x*(As - U - l_i + 3)
A(3, 2) = del_x*(alpha_grv*(-U - l_i + 3) - alpha_grv*(As - U - l_i + 3 &
      ))
A(4, 2) = 0
A(1, 3) = 0
A(2, 3) = 0
A(3, 3) = del_x*(-U - l_i + 3)
A(4, 3) = del_x
A(1, 4) = As*U*del_x
A(2, 4) = U*V_g*del_x
A(3, 4) = del_x*(-U*V_g*alpha_grv + lambda)
A(4, 4) = del_x*(-U - l_i + 2)
else
A(1, 1) = del_x*(V_g - l_i - 1)
A(2, 1) = del_x*(-As_iso + om2)
A(3, 1) = 0
A(4, 1) = As*U*del_x
A(1, 2) = del_x*(-V_g*alpha_gam + eta)
A(2, 2) = del_x*(As - U - l_i + 3)
A(3, 2) = 0
A(4, 2) = U*V_g*del_x
A(1, 3) = del_x*(alpha_grv*eta - alpha_grv*(-V_g*alpha_gam + eta))
A(2, 3) = del_x*(alpha_grv*(-U - l_i + 3) - alpha_grv*(As - U - l_i + 3 &
      ))
A(3, 3) = del_x*(-U - l_i + 3)
A(4, 3) = del_x*(-U*V_g*alpha_grv + lambda)
A(1, 4) = 0
A(2, 4) = 0
A(3, 4) = del_x
A(4, 4) = del_x*(-U - l_i + 2)
endif
if (PRESENT(r)) then
if (split_dynamic) then
r(1) = del_x*lambda*z*z_scl/c_1
r(2) = -alpha_omg*del_x*dz*omega_c**2*z_scl
r(3) = 0
r(4) = 0
else if (bound_force) then
r(1) = 0
r(2) = 0
r(3) = 0
r(4) = 0
else
r(1) = del_x*eta*z*z_scl
r(2) = -del_x*dz*z_scl
r(3) = 0
r(4) = 0
endif
endif
