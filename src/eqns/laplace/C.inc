
if (trans_) then
C(1, 1) = 1
C(2, 1) = 0
C(1, 2) = -U
C(2, 2) = 1
else
C(1, 1) = 1
C(2, 1) = -U
C(1, 2) = 0
C(2, 2) = 1
endif
if (PRESENT(t)) then
if (split_dynamic) then
t(1) = 0
t(2) = 0
else
t(1) = 0
t(2) = 0
endif
endif
