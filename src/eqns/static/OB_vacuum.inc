
if (trans_) then
B(1, 1) = -U + l_e + 1
B(2, 1) = 1
else
B(1, 1) = -U + l_e + 1
B(1, 2) = 1
endif
if (PRESENT(s)) then
if (split_dynamic) then
s(1) = 0
else
s(1) = z*z_scl*(2*l_e + 1) + z_scl*(-dz - z*(-U + l_e + 1))
endif
endif
