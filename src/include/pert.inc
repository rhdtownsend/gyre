#! File     : pert.inc
#! Purpose  : fypp macros for perturbation diagnostics
#!
#! Copyright 2026 Rich Townsend & The GYRE Team

#! Define a function pert_<name>_a_ that evaluates a diagnostic at every
#! grid point, by calling the pointwise function pert_<name>_j_

#:def PERT_PROFILE(type, name)

   function pert_${name}$_a_(pr) result(${name}$)

      class(pert_t), intent(in) :: pr
      ${type.ljust(25)}$ :: ${name}$(pr%n)

      integer :: j

      ! Evaluate the profile

      !$OMP PARALLEL DO
      do j = 1, pr%n
         ${name}$(j) = pert_${name}$_j_(pr, j)
      end do

      ! Finish

      return

   end function pert_${name}$_a_

#:enddef
