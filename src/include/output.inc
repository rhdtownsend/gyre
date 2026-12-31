#! File     : output.inc
#! Purpose  : fypp definitions of output items shared by detail and summary files
#!
#! Copyright 2026 Rich Townsend & The GYRE Team

#! Each item is a (name, expression) pair. The expressions may use the
#! dummy arguments ot_p and one of pr, md, rs, plus (for rs) a
#! pointer ml to the model

#! Scalar items for pert_t objects

#:set PERT_ITEMS = ( &
   ('n', 'pr%n'), &
   ('id', 'pr%id'), &
   ('l', 'pr%l'), &
   ('l_i', 'pr%l_i'), &
   ('m', 'pr%m'), &
   ('omega', 'pr%omega'), &
   ('freq', 'pr%freq(ot_p%freq_units, ot_p%freq_frame)'), &
   ('dfreq_rot', 'pert_dfreq_rot(pr, ot_p%freq_units)'), &
   ('freq_units', 'ot_p%freq_units'), &
   ('freq_frame', 'ot_p%freq_frame'), &
   ('x_ref', 'pr%gr%pt(pr%j_ref)%x'), &
   ('dx_min', 'grid_dx_min(pr%gr)'), &
   ('dx_max', 'grid_dx_max(pr%gr)'), &
   ('dx_rms', 'grid_dx_rms(pr%gr)'), &
   ('omega_int', 'pert_omega_int(pr)'), &
   ('domega_rot', 'pert_domega_rot(pr)'), &
   ('eta', 'pert_eta(pr)'), &
   ('f_T', 'pert_f_T(pr)'), &
   ('f_g', 'pert_f_g(pr)'), &
   ('psi_T', 'pert_psi_T(pr)'), &
   ('psi_g', 'pert_psi_g(pr)'), &
   ('E', 'pert_E(pr)'), &
   ('E_p', 'pert_E_p(pr)'), &
   ('E_g', 'pert_E_g(pr)'), &
   ('E_norm', 'pert_E_norm(pr)'), &
   ('E_ratio', 'pert_E_ratio(pr)'), &
   ('H', 'pert_H(pr)'), &
   ('W', 'pert_W(pr)'), &
   ('W_eps', 'pert_W_eps(pr)'), &
   ('Q', 'pert_Q(pr)'), &
   ('tau_ss', 'pert_tau_ss(pr)'), &
   ('tau_tr', 'pert_tau_tr(pr)'), &
   ('zeta', 'pert_zeta(pr)'), &
   ('beta', 'pert_beta(pr)'), &
   ('xi_r_ref', 'pr%xi_r(pr%j_ref)'), &
   ('xi_h_ref', 'pr%xi_h(pr%j_ref)'), &
   ('eul_Psi_ref', 'pr%eul_Psi(pr%j_ref)'), &
   ('deul_Psi_ref', 'pr%deul_Psi(pr%j_ref)'), &
   ('eul_Phi_ref', 'pr%eul_Phi(pr%j_ref)'), &
   ('deul_Phi_ref', 'pr%deul_Phi(pr%j_ref)'), &
   ('lag_S_ref', 'pr%lag_S(pr%j_ref)'), &
   ('lag_L_ref', 'pr%lag_L(pr%j_ref)'), &
   ('chi', 'pr%chi'), &
   ('n_iter', 'pr%n_iter'))

#! Additional scalar items for mode_t objects

#:set MODE_ITEMS = ( &
   ('n_p', 'md%n_p'), &
   ('n_g', 'md%n_g'), &
   ('n_pg', 'md%n_pg'))

#! Additional scalar items for resp_t objects

#:set RESP_ITEMS = ( &
   ('Phi_T_ref', 'rs%Phi_T(rs%j_ref)'), &
   ('dPhi_T_ref', 'rs%dPhi_T(rs%j_ref)'), &
   ('k', 'rs%k'), &
   ('Omega_orb', 'rs%Omega_orb(ot_p%freq_units, ot_p%freq_frame)'), &
   ('q', 'rs%or_p%q'), &
   ('e', 'rs%or_p%e'), &
   ('R_a', 'tidal_R_a(ml, rs%or_p)'), &
   ('cbar', 'tidal_cbar(ml, rs%or_p, rs%l, rs%m, rs%k)'), &
   ('Gbar_1', 'tidal_Gbar_1(ml, rs%or_p, rs%l, rs%m, rs%k)'), &
   ('Gbar_2', 'tidal_Gbar_2(ml, rs%or_p, rs%l, rs%m, rs%k)'), &
   ('Gbar_3', 'tidal_Gbar_3(ml, rs%or_p, rs%l, rs%m, rs%k)'), &
   ('Gbar_4', 'tidal_Gbar_4(ml, rs%or_p, rs%l, rs%m, rs%k)'), &
   ('Gbar_E', 'tidal_Gbar_E(ml, rs%or_p, rs%l, rs%m, rs%k)'))
