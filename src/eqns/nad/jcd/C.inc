
if (trans_) then
C(1, 1) = 1
C(2, 1) = 0
C(3, 1) = 0
C(4, 1) = 0
C(5, 1) = 0
C(6, 1) = 0
C(1, 2) = -U
C(2, 2) = U*alpha_omg*c_1*omega_c**2/lambda
C(3, 2) = U*alpha_grv
C(4, 2) = 0
C(5, 2) = 0
C(6, 2) = 0
C(1, 3) = 0
C(2, 3) = 0
C(3, 3) = -1
C(4, 3) = 0
C(5, 3) = 0
C(6, 3) = 0
C(1, 4) = U
C(2, 4) = 0
C(3, 4) = 1 - U
C(4, 4) = -1
C(5, 4) = 0
C(6, 4) = 0
C(1, 5) = -V*nabla_ad
C(2, 5) = V*alpha_omg*c_1*nabla_ad*omega_c**2/lambda
C(3, 5) = V*alpha_grv*nabla_ad
C(4, 5) = 0
C(5, 5) = 1
C(6, 5) = 0
C(1, 6) = 0
C(2, 6) = 0
C(3, 6) = 0
C(4, 6) = 0
C(5, 6) = 0
C(6, 6) = 1
else
C(1, 1) = 1
C(2, 1) = -U
C(3, 1) = 0
C(4, 1) = U
C(5, 1) = -V*nabla_ad
C(6, 1) = 0
C(1, 2) = 0
C(2, 2) = U*alpha_omg*c_1*omega_c**2/lambda
C(3, 2) = 0
C(4, 2) = 0
C(5, 2) = V*alpha_omg*c_1*nabla_ad*omega_c**2/lambda
C(6, 2) = 0
C(1, 3) = 0
C(2, 3) = U*alpha_grv
C(3, 3) = -1
C(4, 3) = 1 - U
C(5, 3) = V*alpha_grv*nabla_ad
C(6, 3) = 0
C(1, 4) = 0
C(2, 4) = 0
C(3, 4) = 0
C(4, 4) = -1
C(5, 4) = 0
C(6, 4) = 0
C(1, 5) = 0
C(2, 5) = 0
C(3, 5) = 0
C(4, 5) = 0
C(5, 5) = 1
C(6, 5) = 0
C(1, 6) = 0
C(2, 6) = 0
C(3, 6) = 0
C(4, 6) = 0
C(5, 6) = 0
C(6, 6) = 1
endif
if (PRESENT(t)) then
if (split_dynamic) then
t(1) = 0
t(2) = 0
t(3) = 0
t(4) = 0
t(5) = 0
t(6) = 0
else
t(1) = 0
t(2) = 0
t(3) = 0
t(4) = 0
t(5) = 0
t(6) = 0
endif
endif
