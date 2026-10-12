
if (trans_) then
C(1, 1) = 1
C(2, 1) = 0
C(3, 1) = 0
C(4, 1) = 0
C(1, 2) = -U
C(2, 2) = U*alpha_omg*c_1*omega_c**2/lambda
C(3, 2) = U*alpha_grv
C(4, 2) = 0
C(1, 3) = 0
C(2, 3) = 0
C(3, 3) = -1
C(4, 3) = 0
C(1, 4) = U
C(2, 4) = 0
C(3, 4) = 1 - U
C(4, 4) = -1
else
C(1, 1) = 1
C(2, 1) = -U
C(3, 1) = 0
C(4, 1) = U
C(1, 2) = 0
C(2, 2) = U*alpha_omg*c_1*omega_c**2/lambda
C(3, 2) = 0
C(4, 2) = 0
C(1, 3) = 0
C(2, 3) = U*alpha_grv
C(3, 3) = -1
C(4, 3) = 1 - U
C(1, 4) = 0
C(2, 4) = 0
C(3, 4) = 0
C(4, 4) = -1
endif
if (PRESENT(t)) then
if (split_dynamic) then
t(1) = 0
t(2) = 0
t(3) = 0
t(4) = 0
else if (bound_force) then
t(1) = 0
t(2) = 0
t(3) = 0
t(4) = 0
else
t(1) = 0
t(2) = 0
t(3) = 0
t(4) = 0
endif
endif
