
if (trans_) then
A(1, 1) = del_x*(V_g - l_i - om2*(-V_g*alpha_gam + eta)/(F_trb*V_g* &
      alpha_gam*om2 - F_trb*lambda - om2) + (-V_g*alpha_gam + eta)*( &
      F_trb*V_g*om2 - 2*F_trb*om2)/(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2) - 1)
A(2, 1) = -del_x*om2*(-V_g*alpha_gam + eta)/(V_2*(F_trb*V_g*alpha_gam* &
      om2 - F_trb*lambda - om2))
A(3, 1) = del_x*(F_trb*alpha_grv*lambda*(-V_g*alpha_gam + eta)/(F_trb* &
      V_g*alpha_gam*om2 - F_trb*lambda - om2) + alpha_grv*eta)
A(4, 1) = 0
A(5, 1) = del_x*(F_trb*om2*ups_T*(-V_g*alpha_gam + eta)/(F_trb*V_g* &
      alpha_gam*om2 - F_trb*lambda - om2) + ups_T)
A(6, 1) = 0
A(1, 2) = del_x*(V_2*(-As_iso + F_trb*(V_g - 2)*(As - U + V_g - l_i + 1 &
      ) + om2 - om2*(As + F_trb*(-V_g*alpha_gam + eta)*(As - U + V_g - &
      l_i + 1) - U - l_i + 3)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - &
      om2) + (F_trb*V_g*om2 - 2*F_trb*om2)*(As + F_trb*(-V_g*alpha_gam &
      + eta)*(As - U + V_g - l_i + 1) - U - l_i + 3)/(F_trb*V_g* &
      alpha_gam*om2 - F_trb*lambda - om2)) - V_2*(V_g - l_i - om2*(-V_g &
      *alpha_gam + eta)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) &
      + (-V_g*alpha_gam + eta)*(F_trb*V_g*om2 - 2*F_trb*om2)/(F_trb*V_g &
      *alpha_gam*om2 - F_trb*lambda - om2) - 1))
A(2, 2) = del_x*(V_2*(dV_2/V_2 - om2*(As + F_trb*(-V_g*alpha_gam + eta)* &
      (As - U + V_g - l_i + 1) - U - l_i + 3)/(V_2*(F_trb*V_g*alpha_gam &
      *om2 - F_trb*lambda - om2))) + om2*(-V_g*alpha_gam + eta)/(F_trb* &
      V_g*alpha_gam*om2 - F_trb*lambda - om2))
A(3, 2) = del_x*(V_2*(F_trb*alpha_grv*eta*(As - U + V_g - l_i + 1) + &
      F_trb*alpha_grv*lambda*(As + F_trb*(-V_g*alpha_gam + eta)*(As - U &
      + V_g - l_i + 1) - U - l_i + 3)/(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2)) - V_2*(F_trb*alpha_grv*lambda*(-V_g*alpha_gam + &
      eta)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + alpha_grv* &
      eta))
A(4, 2) = -V_2*alpha_grv*del_x
A(5, 2) = del_x*(-V_2*(F_trb*om2*ups_T*(-V_g*alpha_gam + eta)/(F_trb*V_g &
      *alpha_gam*om2 - F_trb*lambda - om2) + ups_T) + V_2*(F_trb*om2* &
      ups_T*(As + F_trb*(-V_g*alpha_gam + eta)*(As - U + V_g - l_i + 1 &
      ) - U - l_i + 3)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + &
      F_trb*ups_T*(As - U + V_g - l_i + 1) + ups_T))
A(6, 2) = 0
A(1, 3) = 0
A(2, 3) = 0
A(3, 3) = del_x*(-U - l_i + 3)
A(4, 3) = del_x
A(5, 3) = 0
A(6, 3) = 0
A(1, 4) = del_x*(As*U - U*V_g*om2/(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2) + U*V_g*(F_trb*V_g*om2 - 2*F_trb*om2)/(F_trb*V_g* &
      alpha_gam*om2 - F_trb*lambda - om2))
A(2, 4) = -U*V_g*del_x*om2/(V_2*(F_trb*V_g*alpha_gam*om2 - F_trb*lambda &
      - om2))
A(3, 4) = del_x*(F_trb*U*V_g*alpha_grv*lambda/(F_trb*V_g*alpha_gam*om2 - &
      F_trb*lambda - om2) + lambda)
A(4, 4) = del_x*(-U - l_i + 2)
A(5, 4) = del_x*(F_trb*U*V_g*om2*ups_T/(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2) - U*ups_T)
A(6, 4) = 0
A(1, 5) = del_x*(-V*om2*(-V*c_kap_ad*nabla - c_dif + eta*(-nabla + &
      nabla_ad))/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2 &
      )) + V*(F_trb*V_g*om2 - 2*F_trb*om2)*(-V*c_kap_ad*nabla - c_dif + &
      eta*(-nabla + nabla_ad))/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2)) + V*(V*c_kap_ad*nabla + c_dif + 4*nabla + nabla_ad &
      *(U - om2) - 4*nabla_ad)/f_rht)
A(2, 5) = -V*del_x*om2*(-V*c_kap_ad*nabla - c_dif + eta*(-nabla + &
      nabla_ad))/(V_2*f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - &
      om2))
A(3, 5) = del_x*(F_trb*V*alpha_grv*lambda*(-V*c_kap_ad*nabla - c_dif + &
      eta*(-nabla + nabla_ad))/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2)) + V*alpha_grv*eta*(-nabla + nabla_ad)/f_rht)
A(4, 5) = V*alpha_grv*del_x*nabla_ad/f_rht
A(5, 5) = del_x*(F_trb*V*om2*ups_T*(-V*c_kap_ad*nabla - c_dif + eta*( &
      -nabla + nabla_ad))/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2)) + V*nabla*(-c_kap_S + 4*f_rht)/f_rht - df_rht - &
      l_i + 2)
A(6, 5) = -V*del_x*nabla/(c_rad*f_rht)
A(1, 6) = del_x*(-V*alpha_egv*c_egv*nabla_ad - V*c_eps_ad + alpha_hfl* &
      c_rad*lambda*(-1 + nabla_ad/nabla) - om2*(V*alpha_egv*c_egv* &
      nabla_ad + V*c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/nabla + &
      eta*f_conv)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + ( &
      F_trb*V_g*om2 - 2*F_trb*om2)*(V*alpha_egv*c_egv*nabla_ad + V* &
      c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/nabla + eta*f_conv)/( &
      F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2))
A(2, 6) = -del_x*om2*(V*alpha_egv*c_egv*nabla_ad + V*c_eps_ad - &
      alpha_hfl*c_rad*lambda*nabla_ad/nabla + eta*f_conv)/(V_2*(F_trb* &
      V_g*alpha_gam*om2 - F_trb*lambda - om2))
A(3, 6) = del_x*(F_trb*alpha_grv*lambda*(V*alpha_egv*c_egv*nabla_ad + V* &
      c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/nabla + eta*f_conv)/( &
      F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + alpha_grv*eta* &
      f_conv)
A(4, 6) = 0
A(5, 6) = del_x*(F_trb*om2*ups_T*(V*alpha_egv*c_egv*nabla_ad + V* &
      c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/nabla + eta*f_conv)/( &
      F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + alpha_egv*c_egv + &
      alpha_thm*c_thk*i_omega_c + c_eps_S - alpha_hfl*c_rad*lambda/(V* &
      nabla))
A(6, 6) = del_x*(-l_i - 1)
else
A(1, 1) = del_x*(V_g - l_i - om2*(-V_g*alpha_gam + eta)/(F_trb*V_g* &
      alpha_gam*om2 - F_trb*lambda - om2) + (-V_g*alpha_gam + eta)*( &
      F_trb*V_g*om2 - 2*F_trb*om2)/(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2) - 1)
A(2, 1) = del_x*(V_2*(-As_iso + F_trb*(V_g - 2)*(As - U + V_g - l_i + 1 &
      ) + om2 - om2*(As + F_trb*(-V_g*alpha_gam + eta)*(As - U + V_g - &
      l_i + 1) - U - l_i + 3)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - &
      om2) + (F_trb*V_g*om2 - 2*F_trb*om2)*(As + F_trb*(-V_g*alpha_gam &
      + eta)*(As - U + V_g - l_i + 1) - U - l_i + 3)/(F_trb*V_g* &
      alpha_gam*om2 - F_trb*lambda - om2)) - V_2*(V_g - l_i - om2*(-V_g &
      *alpha_gam + eta)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) &
      + (-V_g*alpha_gam + eta)*(F_trb*V_g*om2 - 2*F_trb*om2)/(F_trb*V_g &
      *alpha_gam*om2 - F_trb*lambda - om2) - 1))
A(3, 1) = 0
A(4, 1) = del_x*(As*U - U*V_g*om2/(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2) + U*V_g*(F_trb*V_g*om2 - 2*F_trb*om2)/(F_trb*V_g* &
      alpha_gam*om2 - F_trb*lambda - om2))
A(5, 1) = del_x*(-V*om2*(-V*c_kap_ad*nabla - c_dif + eta*(-nabla + &
      nabla_ad))/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2 &
      )) + V*(F_trb*V_g*om2 - 2*F_trb*om2)*(-V*c_kap_ad*nabla - c_dif + &
      eta*(-nabla + nabla_ad))/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2)) + V*(V*c_kap_ad*nabla + c_dif + 4*nabla + nabla_ad &
      *(U - om2) - 4*nabla_ad)/f_rht)
A(6, 1) = del_x*(-V*alpha_egv*c_egv*nabla_ad - V*c_eps_ad + alpha_hfl* &
      c_rad*lambda*(-1 + nabla_ad/nabla) - om2*(V*alpha_egv*c_egv* &
      nabla_ad + V*c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/nabla + &
      eta*f_conv)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + ( &
      F_trb*V_g*om2 - 2*F_trb*om2)*(V*alpha_egv*c_egv*nabla_ad + V* &
      c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/nabla + eta*f_conv)/( &
      F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2))
A(1, 2) = -del_x*om2*(-V_g*alpha_gam + eta)/(V_2*(F_trb*V_g*alpha_gam* &
      om2 - F_trb*lambda - om2))
A(2, 2) = del_x*(V_2*(dV_2/V_2 - om2*(As + F_trb*(-V_g*alpha_gam + eta)* &
      (As - U + V_g - l_i + 1) - U - l_i + 3)/(V_2*(F_trb*V_g*alpha_gam &
      *om2 - F_trb*lambda - om2))) + om2*(-V_g*alpha_gam + eta)/(F_trb* &
      V_g*alpha_gam*om2 - F_trb*lambda - om2))
A(3, 2) = 0
A(4, 2) = -U*V_g*del_x*om2/(V_2*(F_trb*V_g*alpha_gam*om2 - F_trb*lambda &
      - om2))
A(5, 2) = -V*del_x*om2*(-V*c_kap_ad*nabla - c_dif + eta*(-nabla + &
      nabla_ad))/(V_2*f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - &
      om2))
A(6, 2) = -del_x*om2*(V*alpha_egv*c_egv*nabla_ad + V*c_eps_ad - &
      alpha_hfl*c_rad*lambda*nabla_ad/nabla + eta*f_conv)/(V_2*(F_trb* &
      V_g*alpha_gam*om2 - F_trb*lambda - om2))
A(1, 3) = del_x*(F_trb*alpha_grv*lambda*(-V_g*alpha_gam + eta)/(F_trb* &
      V_g*alpha_gam*om2 - F_trb*lambda - om2) + alpha_grv*eta)
A(2, 3) = del_x*(V_2*(F_trb*alpha_grv*eta*(As - U + V_g - l_i + 1) + &
      F_trb*alpha_grv*lambda*(As + F_trb*(-V_g*alpha_gam + eta)*(As - U &
      + V_g - l_i + 1) - U - l_i + 3)/(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2)) - V_2*(F_trb*alpha_grv*lambda*(-V_g*alpha_gam + &
      eta)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + alpha_grv* &
      eta))
A(3, 3) = del_x*(-U - l_i + 3)
A(4, 3) = del_x*(F_trb*U*V_g*alpha_grv*lambda/(F_trb*V_g*alpha_gam*om2 - &
      F_trb*lambda - om2) + lambda)
A(5, 3) = del_x*(F_trb*V*alpha_grv*lambda*(-V*c_kap_ad*nabla - c_dif + &
      eta*(-nabla + nabla_ad))/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2)) + V*alpha_grv*eta*(-nabla + nabla_ad)/f_rht)
A(6, 3) = del_x*(F_trb*alpha_grv*lambda*(V*alpha_egv*c_egv*nabla_ad + V* &
      c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/nabla + eta*f_conv)/( &
      F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + alpha_grv*eta* &
      f_conv)
A(1, 4) = 0
A(2, 4) = -V_2*alpha_grv*del_x
A(3, 4) = del_x
A(4, 4) = del_x*(-U - l_i + 2)
A(5, 4) = V*alpha_grv*del_x*nabla_ad/f_rht
A(6, 4) = 0
A(1, 5) = del_x*(F_trb*om2*ups_T*(-V_g*alpha_gam + eta)/(F_trb*V_g* &
      alpha_gam*om2 - F_trb*lambda - om2) + ups_T)
A(2, 5) = del_x*(-V_2*(F_trb*om2*ups_T*(-V_g*alpha_gam + eta)/(F_trb*V_g &
      *alpha_gam*om2 - F_trb*lambda - om2) + ups_T) + V_2*(F_trb*om2* &
      ups_T*(As + F_trb*(-V_g*alpha_gam + eta)*(As - U + V_g - l_i + 1 &
      ) - U - l_i + 3)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + &
      F_trb*ups_T*(As - U + V_g - l_i + 1) + ups_T))
A(3, 5) = 0
A(4, 5) = del_x*(F_trb*U*V_g*om2*ups_T/(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2) - U*ups_T)
A(5, 5) = del_x*(F_trb*V*om2*ups_T*(-V*c_kap_ad*nabla - c_dif + eta*( &
      -nabla + nabla_ad))/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb* &
      lambda - om2)) + V*nabla*(-c_kap_S + 4*f_rht)/f_rht - df_rht - &
      l_i + 2)
A(6, 5) = del_x*(F_trb*om2*ups_T*(V*alpha_egv*c_egv*nabla_ad + V* &
      c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/nabla + eta*f_conv)/( &
      F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + alpha_egv*c_egv + &
      alpha_thm*c_thk*i_omega_c + c_eps_S - alpha_hfl*c_rad*lambda/(V* &
      nabla))
A(1, 6) = 0
A(2, 6) = 0
A(3, 6) = 0
A(4, 6) = 0
A(5, 6) = -V*del_x*nabla/(c_rad*f_rht)
A(6, 6) = del_x*(-l_i - 1)
endif
if (PRESENT(r)) then
if (split_dynamic) then
r(1) = alpha_omg*del_x*omega_c**2*z*z_scl*(F_trb*lambda*(-V_g*alpha_gam &
      + eta)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + eta)
r(2) = del_x*(-V_2*alpha_omg*omega_c**2*z*z_scl*(F_trb*lambda*(-V_g* &
      alpha_gam + eta)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2) + &
      eta) + V_2*alpha_omg*omega_c**2*z_scl*(-dz + z*(F_trb*eta*(As - U &
      + V_g - l_i + 1) + F_trb*lambda*(As + F_trb*(-V_g*alpha_gam + eta &
      )*(As - U + V_g - l_i + 1) - U - l_i + 3)/(F_trb*V_g*alpha_gam* &
      om2 - F_trb*lambda - om2))))
r(3) = 0
r(4) = 0
r(5) = alpha_omg*del_x*omega_c**2*z_scl*(V*dz*nabla_ad/f_rht + z*(F_trb* &
      V*lambda*(-V*c_kap_ad*nabla - c_dif + eta*(-nabla + nabla_ad))/( &
      f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2)) + V*eta*( &
      -nabla + nabla_ad)/f_rht))
r(6) = alpha_omg*del_x*omega_c**2*z*z_scl*(F_trb*lambda*(V*alpha_egv* &
      c_egv*nabla_ad + V*c_eps_ad - alpha_hfl*c_rad*lambda*nabla_ad/ &
      nabla + eta*f_conv)/(F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2 &
      ) + eta*f_conv)
else
r(1) = del_x*lambda*z*z_scl/(-F_trb*V_g*alpha_gam*om2 + F_trb*lambda + &
      om2)
r(2) = del_x*(-V_2*lambda*z*z_scl/(-F_trb*V_g*alpha_gam*om2 + F_trb* &
      lambda + om2) + V_2*z_scl*(-F_trb*V_g*alpha_gam*dz*om2 - F_trb* &
      V_g*lambda*z + F_trb*dz*lambda + 2*F_trb*lambda*z + dz*om2)/( &
      F_trb*V_g*alpha_gam*om2 - F_trb*lambda - om2))
r(3) = 0
r(4) = 0
r(5) = V*del_x*z_scl*(-F_trb*V*c_kap_ad*lambda*nabla*z + F_trb*V_g* &
      alpha_gam*dz*nabla_ad*om2 - F_trb*V_g*alpha_gam*lambda*nabla*z + &
      F_trb*V_g*alpha_gam*lambda*nabla_ad*z - F_trb*c_dif*lambda*z - &
      F_trb*dz*lambda*nabla_ad - dz*nabla_ad*om2 + lambda*nabla*z - &
      lambda*nabla_ad*z)/(f_rht*(F_trb*V_g*alpha_gam*om2 - F_trb*lambda &
      - om2))
r(6) = del_x*lambda*z*z_scl*(F_trb*V*alpha_egv*c_egv*nabla*nabla_ad + &
      F_trb*V*c_eps_ad*nabla + F_trb*V_g*alpha_gam*f_conv*nabla - F_trb &
      *alpha_hfl*c_rad*lambda*nabla_ad - f_conv*nabla)/(nabla*(F_trb* &
      V_g*alpha_gam*om2 - F_trb*lambda - om2))
endif
endif
