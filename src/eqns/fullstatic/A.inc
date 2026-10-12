
if (trans_) then
A(1, 1) = del_x*(As + V_g - l_e - 1)
A(2, 1) = del_x*lambda
A(3, 1) = del_x*(As + V_g)
A(4, 1) = 0
A(1, 2) = del_x
A(2, 2) = -del_x*l_e
A(3, 2) = 0
A(4, 2) = 0
A(1, 3) = 0
A(2, 3) = 0
A(3, 3) = del_x*(-U - l_e + 3)
A(4, 3) = del_x
A(1, 4) = 0
A(2, 4) = 0
A(3, 4) = del_x*(-U*(As + V_g) + lambda)
A(4, 4) = del_x*(-U - l_e + 2)
else
A(1, 1) = del_x*(As + V_g - l_e - 1)
A(2, 1) = del_x
A(3, 1) = 0
A(4, 1) = 0
A(1, 2) = del_x*lambda
A(2, 2) = -del_x*l_e
A(3, 2) = 0
A(4, 2) = 0
A(1, 3) = del_x*(As + V_g)
A(2, 3) = 0
A(3, 3) = del_x*(-U - l_e + 3)
A(4, 3) = del_x*(-U*(As + V_g) + lambda)
A(1, 4) = 0
A(2, 4) = 0
A(3, 4) = del_x
A(4, 4) = del_x*(-U - l_e + 2)
endif
if (PRESENT(r)) then
if (split_dynamic) then
r(1) = 0
r(2) = 0
r(3) = 0
r(4) = 0
else if (bound_force) then
r(1) = 0
r(2) = 0
r(3) = 0
r(4) = 0
else
r(1) = 0
r(2) = 0
r(3) = 0
r(4) = 0
endif
endif
