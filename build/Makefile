# File     : Makefile
# Purpose  : makefile for build subdir

# Default rule in case make is invoked in current dir

all:
	make -C ..

# Targets

LIB_TARGETS = libgyre

PKG_FILES = gyre.pc
INC_FILES = gyre_m.mod gyre.inc

ifeq ($(FRONTENDS),yes)
   BIN_TARGETS += gyre gyre_tides gyre_map gyre_force
endif

ifeq ($(TOOLS),yes)
   BIN_TARGETS += eval_lambda eval_tidal_coeff eval_love build_poly poly_to_fgong poly_to_txt build_tar_fit
endif

ifeq ($(IFACES),yes)
   BIN_TARGETS += test_gyre_mesa test_gyre_mesa_tides
   LIB_TARGETS += libgyre_mesa
   PKG_FILES += gyre_mesa.pc
   INC_FILES += gyre_mesa_m.mod
endif

# Source file lists & related variables
#
# xxx_SRCS = source files required to compile xxx
# xxx_USES = source files providing modules USE'd by xxx
# xxx_LIBS = library files required to link xxx

gyre_SRCS = gyre.fypp
gyre_USES = $(libgyre_SRCS)
gyre_LIBS = libgyre

gyre_map_SRCS = gyre_map.fypp
gyre_map_USES = $(libgyre_SRCS)
gyre_map_LIBS = libgyre

gyre_tides_SRCS = gyre_tides.fypp
gyre_tides_USES = $(libgyre_SRCS)
gyre_tides_LIBS = libgyre

gyre_force_SRCS = gyre_force.fypp
gyre_force_USES = $(libgyre_SRCS)
gyre_force_LIBS = libgyre

eval_lambda_SRCS = eval_lambda.fypp
eval_lambda_USES = $(libgyre_SRCS)
eval_lambda_LIBS = libgyre

eval_tidal_coeff_SRCS = eval_tidal_coeff.fypp
eval_tidal_coeff_USES = $(libgyre_SRCS)
eval_tidal_coeff_LIBS = libgyre

build_poly_SRCS = build_poly.fypp lane_emden_m.fypp
build_poly_USES = $(libgyre_SRCS)
build_poly_LIBS = libgyre

poly_to_fgong_SRCS = poly_to_fgong.fypp
poly_to_fgong_USES = $(libgyre_SRCS)
poly_to_fgong_LIBS = libgyre

poly_to_txt_SRCS = poly_to_txt.fypp
poly_to_txt_USES = $(libgyre_SRCS)
poly_to_txt_LIBS = libgyre

build_tar_fit_SRCS = build_tar_fit.fypp
build_tar_fit_USES = $(libgyre_SRCS)
build_tar_fit_LIBS = libgyre

eval_love_SRCS = eval_love.fypp
eval_love_USES = $(libgyre_SRCS)
eval_love_LIBS = libgyre

test_gyre_mesa_SRCS = test_gyre_mesa.fypp
test_gyre_mesa_USES = $(libgyre_mesa_SRCS) $(libgyre_SRCS)
test_gyre_mesa_LIBS = libgyre_mesa libgyre

test_gyre_mesa_tides_SRCS = test_gyre_mesa_tides.fypp
test_gyre_mesa_tides_USES = $(libgyre_mesa_SRCS) $(libgyre_SRCS)
test_gyre_mesa_tides_LIBS = libgyre_mesa libgyre

test_ext_SRCS = test_ext.fypp
test_ext_USES = $(libgyre_SRCS)
test_ext_LIBS = libgyre

ad_SRCS = ad_bvp_m.fypp ad_factory_m.fypp \
   gyre_ad_diff_eqns_m.fypp dziem_ad_diff_eqns_m.fypp jcd_ad_diff_eqns_m.fypp \
   rjcd_ad_diff_eqns_m.fypp mix_ad_diff_eqns_m.fypp lagp_ad_diff_eqns_m.fypp \
   gyre_ad_match_conds_m.fypp dziem_ad_match_conds_m.fypp jcd_ad_match_conds_m.fypp \
   rjcd_ad_match_conds_m.fypp mix_ad_match_conds_m.fypp lagp_ad_match_conds_m.fypp \
   gyre_ad_trans_m.fypp dziem_ad_trans_m.fypp jcd_ad_trans_m.fypp \
   rjcd_ad_trans_m.fypp mix_ad_trans_m.fypp lagp_ad_trans_m.fypp \
   gyre_ad_ibound_conds_m.fypp dziem_ad_ibound_conds_m.fypp jcd_ad_ibound_conds_m.fypp \
   rjcd_ad_ibound_conds_m.fypp mix_ad_ibound_conds_m.fypp lagp_ad_ibound_conds_m.fypp \
   gyre_ad_obound_conds_m.fypp dziem_ad_obound_conds_m.fypp jcd_ad_obound_conds_m.fypp \
   rjcd_ad_obound_conds_m.fypp mix_ad_obound_conds_m.fypp lagp_ad_obound_conds_m.fypp \

rad_SRCS = rad_bvp_m.fypp rad_factory_m.fypp \
   gyre_rad_diff_eqns_m.fypp dziem_rad_diff_eqns_m.fypp jcd_rad_diff_eqns_m.fypp \
   mix_rad_diff_eqns_m.fypp lagp_rad_diff_eqns_m.fypp \
   gyre_rad_match_conds_m.fypp dziem_rad_match_conds_m.fypp jcd_rad_match_conds_m.fypp \
   mix_rad_match_conds_m.fypp lagp_rad_match_conds_m.fypp \
   gyre_rad_trans_m.fypp dziem_rad_trans_m.fypp jcd_rad_trans_m.fypp \
   mix_rad_trans_m.fypp lagp_rad_trans_m.fypp \
   gyre_rad_ibound_conds_m.fypp dziem_rad_ibound_conds_m.fypp jcd_rad_ibound_conds_m.fypp \
   mix_rad_ibound_conds_m.fypp lagp_rad_ibound_conds_m.fypp \
   gyre_rad_obound_conds_m.fypp dziem_rad_obound_conds_m.fypp jcd_rad_obound_conds_m.fypp \
   mix_rad_obound_conds_m.fypp lagp_rad_obound_conds_m.fypp

nad_SRCS = nad_bvp_m.fypp nad_factory_m.fypp \
   gyre_nad_diff_eqns_m.fypp dziem_nad_diff_eqns_m.fypp jcd_nad_diff_eqns_m.fypp \
   rjcd_nad_diff_eqns_m.fypp mix_nad_diff_eqns_m.fypp lagp_nad_diff_eqns_m.fypp \
   gyre_nad_match_conds_m.fypp dziem_nad_match_conds_m.fypp jcd_nad_match_conds_m.fypp \
   rjcd_nad_match_conds_m.fypp mix_nad_match_conds_m.fypp lagp_nad_match_conds_m.fypp \
   gyre_nad_trans_m.fypp dziem_nad_trans_m.fypp jcd_nad_trans_m.fypp \
   rjcd_nad_trans_m.fypp mix_nad_trans_m.fypp lagp_nad_trans_m.fypp \
   gyre_nad_ibound_conds_m.fypp dziem_nad_ibound_conds_m.fypp jcd_nad_ibound_conds_m.fypp \
   rjcd_nad_ibound_conds_m.fypp mix_nad_ibound_conds_m.fypp lagp_nad_ibound_conds_m.fypp \
   gyre_nad_obound_conds_m.fypp dziem_nad_obound_conds_m.fypp jcd_nad_obound_conds_m.fypp \
   rjcd_nad_obound_conds_m.fypp mix_nad_obound_conds_m.fypp lagp_nad_obound_conds_m.fypp

static_SRCS = static_bvp_m.fypp \
   static_diff_eqns_m.fypp \
   static_match_conds_m.fypp \
   static_ibound_conds_m.fypp \
   static_obound_conds_m.fypp

fullstatic_SRCS = fullstatic_bvp_m.fypp \
   fullstatic_diff_eqns_m.fypp \
   fullstatic_match_conds_m.fypp \
   fullstatic_ibound_conds_m.fypp \
   fullstatic_obound_conds_m.fypp

laplace_SRCS = laplace_bvp_m.fypp \
   laplace_diff_eqns_m.fypp \
   laplace_match_conds_m.fypp \
   laplace_ibound_conds_m.fypp \
   laplace_obound_conds_m.fypp

sysmtx_SRCS = sysmtx_m.fypp sysmtx_factory_m.fypp \
   banded_sysmtx_m.fypp cyclic_sysmtx_m.fypp rowpp_sysmtx_m.fypp

block_SRCS = bound_block_m.fypp inter_block_m.fypp inter_element_m.fypp \
   diff_block_m.fypp diff_block_factory_m.fypp match_block_m.fypp \
   colloc_gl2_block_m.fypp colloc_gl4_block_m.fypp colloc_gl6_block_m.fypp \
   magnus_gl2_block_m.fypp magnus_gl4_block_m.fypp magnus_gl6_block_m.fypp \
   mirk_block_m.fypp trapz_block_m.fypp

search_SRCS = search_m.fypp bracket_search_m.fypp minmod_search_m.fypp \
   prox_search_m.fypp contour_search_m.fypp file_search_m.fypp

bvp_SRCS = bvp_m.fypp

eqns_SRCS = diff_eqns_m.fypp bound_conds_m.fypp match_conds_m.fypp

par_SRCS = force_par_m.fypp grid_par_m.fypp mode_par_m.fypp model_par_m.fypp \
   num_par_m.fypp orbit_par_m.fypp osc_par_m.fypp out_par_m.fypp rot_par_m.fypp \
   scan_par_m.fypp tide_par_m.fypp

libgyre_SRCS = \
   $(ad_SRCS) $(rad_SRCS) $(nad_SRCS) $(static_SRCS) $(fullstatic_SRCS) $(laplace_SRCS) \
   $(block_SRCS) $(sysmtx_SRCS) $(eqns_SRCS) $(search_SRCS) $(bvp_SRCS)	$(par_SRCS)    	\
   adhoc_angular_m.fypp amdl_file_m.fypp						\
   anapoly_0_model_m.fypp anapoly_1_model_m.fypp anapoly_5_model_m.fypp			\
   anapoly_5_1_model_m.fypp angular_m.fypp angular_factory_m.fypp atmos_m.fypp		\
   b3_file_m.fypp blas_lapack_m.fypp							\
   cheb_fit_m.fypp									\
   constants_m.fypp context_m.fypp							\
   contour_map_m.fypp contour_path_m.fypp						\
   cubic_interp_m.fypp seg_interp_m.fypp deriv_m.fypp detail_m.fypp 			\
   discrim_m.fypp evol_model_m.fypp							\
   ext_complex_m.fypp ext_m.fypp ext_real_m.fypp famdl_file_m.fypp			\
   fgong_file_m.fypp force_m.fypp freq_context_m.fypp freq_m.fypp gyre_m.fypp		\
   grid_m.fypp grid_refine_m.fypp					\
   grid_scaffold_m.fypp grid_spec_m.fypp grid_util_m.fypp				\
   grid_weights_m.fypp gsm_file_m.fypp hdf_writer_m.fypp				\
   hom_model_m.fypp interp_m.fypp integ_m.fypp linalg_m.fypp				\
   linear_interp_m.fypp losc_file_m.fypp math_m.fypp					\
   mesa_file_m.fypp minim_m.fypp							\
   mode_m.fypp 								\
   model_factory_m.fypp model_m.fypp 					\
   model_util_m.fypp osc_file_m.fypp 	\
   out_util_m.fypp parfait_file_m.fypp					\
   parfait_model_m.fypp parfaitd_file_m.fypp parfaitd_model_m.fypp			\
   point_m.fypp poly_file_m.fypp poly_model_m.fypp					\
   qad_eval_m.fypp 									\
   resp_m.fypp root_m.fypp  		 				\
   scan_m.fypp special_m.fypp						\
   sph_angular_m.fypp state_m.fypp status_m.fypp					\
   string_m.fypp summary_m.fypp 							\
   tar_eigen_m.fypp tar_fit_m.fypp tar_angular_m.fypp tidal_coeff_m.fypp		\
   tidal_resp_m.fypp tidal_context_m.fypp trans_m.fypp			\
   txt_writer_m.fypp util_m.fypp version_m.fypp						\
   wave_m.fypp wdec_file_m.fypp writer_m.fypp

libgyre_mesa_SRCS = gyre_mesa_m.fypp
libgyre_mesa_USES = $(libgyre_SRCS)
libgyre_mesa_LIBS = libgyre

# Build flags

PKGS = lapack lapack95 hdf5_fortran odepack blas

PKGCONF_FLAGS =

ifeq ($(EXTERNAL_FORUM),yes)
   PKGS += $(EXTERNAL_FORUM_PKG)
else
   PKGS += forum
   PKGCONF_FLAGS += --with-path=$(PKG_DIR)
endif

ifeq ($(CRMATH),yes)
   PKGS += crmath
   MATH_SLOT = crmath
else
   MATH_SLOT = default
endif

PKGCONF_FLAGS += --define-variable=math_slot=$(MATH_SLOT)

FFLAGS := `pkgconf $(PKGCONF_FLAGS) --cflags $(PKGS)`
FPPFLAGS := `pkgconf $(PKGCONF_FLAGS) --cflags-only-I $(PKGS)` -m os
LDFLAGS := `pkgconf $(PKGCONF_FLAGS) --libs $(PKGS)`

unexport MESASDK_MATH_SLOT

# Include standard rules

include Make.inc

# Target for linting

linter :
	fortitude check --file-extensions=f90

# Targets for source checking

check_src :
	@for src in $(ALL_SRCS); do \
             find $(SRC_DIRS) -path '*/forum/*' -prune -or -name $$src -print | grep -q  . || echo $$src MISSING; \
         done

build_src : $(subst .fypp,.f90,$(ALL_SRCS))

check_src : SRC_DIRS ?= ../src

build_src : SRC_DIRS := $(addprefix ../,$(SRC_DIRS))

.PHONY: all linter check_src build_src
