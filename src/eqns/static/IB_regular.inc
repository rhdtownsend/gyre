
if (trans_) then
B(1, 1) = l_e
B(2, 1) = -1
else
B(1, 1) = l_e
B(1, 2) = -1
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = -3*z*z_scl
else
s(1) = -3*z*z_scl
endif
endif
