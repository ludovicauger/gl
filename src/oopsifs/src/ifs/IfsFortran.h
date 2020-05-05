#ifndef IFS_IFSFORTRAN_H_
#define IFS_IFSFORTRAN_H_

#include <stdint.h>

// Forward declarations
namespace eckit {
  class Configuration;
}

namespace util {
  class DateTime;
}

namespace ifs {

/// geometry key type
typedef int F90geom;
///  fortran key type ifs_3d_covar_configs::ifs_3d_covar_config
typedef int F90bmat;
/// fortran key type for localization 
typedef int F90locali;
/// Empty class to give a type to pointer to ODB
typedef int F90ODB;
/// give a type to fortran type ifs_obs_vectors::obs_vector
typedef int F90ovec;
/// fortran key type to  ALLOBS
typedef int F90obop;
/// fortran key type to type ALLOBSERROR
typedef int F90rmat;
/// obsbias key type
typedef int F90obias;
/// obsbias increment key type
typedef int F90obias_inc;
/// obsbias ctlvec key type
typedef int F90obias_ctlvec;
/// obsbias errorcovariance  key type
typedef int F90obias_cov;
/// model increment  key type
typedef int F90modinc;
/// model ctlvec  key type
typedef int F90modctlvec;
/// field  key type
typedef int F90field;
/// fullpos  key type
typedef int F90fullpos ;
/// interpolator  key type
typedef int F90adv ;
/// change of variable
typedef int F90genmat ;

/// Interface to Fortran IFS model
 /*!
  * The core of the IFS model is coded in Fortran.
  * Here we define the interfaces to the Fortran code.
  */

extern "C" {
// ---------------------------------------------------------------------------
//  Geometry
// ---------------------------------------------------------------------------
  void ifs_geo_setup_f90(F90geom &, const eckit::Configuration * const *);
  void ifs_geo_delete_f90(F90geom &);

// ---------------------------------------------------------------------------
//  Model
// ---------------------------------------------------------------------------
  void ifs_setup_f90(int &, const eckit::Configuration * const *, const F90geom &, const bool &);
  void ifs_delete_f90(int &);

  void ifs_prepare_integration_f90(const int &, const F90field &, const util::DateTime * const *);
  void ifs_propagate_f90(const int &, const F90field &, const util::DateTime * const *, int64_t &);
  void ifs_prop_traj_f90(const int &, const int &, const F90field &, const int &, const util::DateTime * const *, int64_t &);

  void ifs_check_model_f90(const int &, const char *, const int &);

// ---------------------------------------------------------------------------
//  Linear Model
// ---------------------------------------------------------------------------
  void ifs_prepare_integration_tl_f90(const int &, const F90field &,
                                      const int &, const util::DateTime * const *);
  void ifs_propagate_tl_f90(const int &, const F90field &,
                            const int &, const util::DateTime * const *, int64_t &);
  void ifs_prepare_integration_ad_f90(const int &, const F90field &,
                                      const int &, const util::DateTime * const *, int64_t &);
  void ifs_propagate_ad_f90(const int &, const F90field &,
                            const int &, const util::DateTime * const *, int64_t &);
  void ifs_finalize_integration_tlm_f90(const F90field &);
  void ifs_wipe_traj_f90(int &);

// ---------------------------------------------------------------------------
//  Fields
// ---------------------------------------------------------------------------
  void ifs_field_create_f90(F90field &, const F90geom &, const int &, const int &);
  void ifs_field_delete_f90(F90field &);
  void ifs_field_set_model_f90(const F90field &, const int &);

  void ifs_field_copy_f90(const F90field &, const F90field &);
  void ifs_field_zero_f90(const F90field &);
  void ifs_field_random_f90(const F90field &);
  void ifs_field_self_add_f90(const F90field &, const F90field &);
  void ifs_field_self_sub_f90(const F90field &, const F90field &);
  void ifs_field_self_mul_f90(const F90field &, const double &);
  void ifs_field_axpy_f90(const F90field &, const double &, const F90field &);
  void ifs_field_dot_prod_f90(const F90field &, const F90field &, double &);
  void ifs_field_schur_prod_f90(const F90field &, const F90field &);

  void ifs_field_add_incr_f90(const F90field &, const F90field &);
  void ifs_field_diff_incr_f90(const F90field &, const F90field &, const F90field &);

  void ifs_field_change_resol_f90(const F90field &, const F90field &);

  void ifs_field_read_file_f90(const F90field &, const eckit::Configuration * const *,
                               util::DateTime * const *, int64_t &);
  void ifs_field_write_file_f90(const F90field &, const eckit::Configuration * const *,
                                const util::DateTime * const *, const int64_t &, const int64_t &);

  void ifs_field_interp_f90(const F90field &, const int &, const int &);
  void ifs_field_interp_tl_f90(const F90field &, const int &, const int &, const int &);
  void ifs_field_interp_ad_f90(const F90field &, const int &, const int &, const int &);

  void ifs_field_gpnorm_f90(const F90field &, const int &, const char *);

// ---------------------------------------------------------------------------
//  Background error
// ---------------------------------------------------------------------------
  void ifs_error_covariance_3d_setup_f90(F90bmat &, const eckit::Configuration * const *,
                                         const F90geom &);
  void ifs_error_covariance_3d_delete_f90(F90bmat &);

  void ifs_error_covariance_3d_linearize_f90(const F90bmat &, const F90field &, const F90field &,
                                             const F90geom &, const eckit::Configuration * const *);

  void ifs_error_covariance_3d_mult_f90(const F90bmat &, const F90modinc &, const F90modinc &);
  void ifs_error_covariance_3d_invmult_f90(const F90bmat &, const F90modinc &, const F90modinc &);
  void ifs_error_covariance_3d_mult_sqrt_f90(const F90bmat &, const F90modctlvec &, const F90modinc &);
  void ifs_error_covariance_3d_mult_sqrt_trans_f90(const F90bmat &, const F90modinc &, const F90modctlvec &);

  void ifs_error_covariance_3d_randomize_f90(const F90bmat &, const F90modinc &);

// -----------------------------------------------------------------------------
//  Localization matrix
// -----------------------------------------------------------------------------
  void ifs_localization_setup_f90(F90locali &, const eckit::Configuration * const *,
                                  const F90geom &);
  void ifs_localization_delete_f90(F90locali &);
  void ifs_localization_mult_f90(const F90locali &, const int &);

// ---------------------------------------------------------------------------
//  Variables
// ---------------------------------------------------------------------------
  void ifs_variables_create_f90(int &, const eckit::Configuration * const *);
  void ifs_variables_setup_f90(int &, const int &, const int &);
  void ifs_variables_clone_f90(int &, const int &);
  void ifs_variables_delete_f90(int &);

// ---------------------------------------------------------------------------
//  Locations
// ---------------------------------------------------------------------------
  void ifs_obs_locations_f90(int &, const F90ODB &, const int &, const int &);
  void ifs_locations_delete_f90(int &);

// ---------------------------------------------------------------------------
//  Local Values (GOM)
// ---------------------------------------------------------------------------
  void ifs_gom_create_f90(int &, const F90ODB &, const int &, const int &);
  void ifs_gom_delete_f90(int &);
  void ifs_gom_zero_f90(const int &);
  void ifs_gom_random_f90(const int &);
  void ifs_gom_dotprod_f90(const int &, const int &, double &);

// ---------------------------------------------------------------------------
//  Observation Handler
// ---------------------------------------------------------------------------
  void odb_setup_f90(F90ODB &, const F90geom &, const int & ,
                     const eckit::Configuration * const *);
  void odb_delete_f90(F90ODB &);

  void obs_generate_f90(F90ODB &, const eckit::Configuration * const *,
                        const util::DateTime * const *, const util::DateTime * const *);
  void obs_printjo_f90(F90ODB &, const F90ovec &, const F90ovec &);

// ---------------------------------------------------------------------------
//  Observations Operators
// ---------------------------------------------------------------------------
  void obs_oper_setup_f90(F90obop &,const F90ODB &);
  void obs_oper_delete_f90(F90obop &);
  void allobs_equiv_f90(const F90obop &, const F90ODB &,
                        const int &, const F90ovec &,
                        const F90obias &,const F90obias &);
  void allobs_seterror_f90(const F90obop &,const F90ODB &,
                           const eckit::Configuration * const *);

  void ifs_obstraj_create_f90(int &);
  void ifs_obstraj_delete_f90(int &);
  void ifs_obstraj_set_f90(const int &, const int &);
  void allobs_equiv_tl_f90(const F90obop &, const F90ODB &,
                           const int &, const F90ovec &,
                           const F90obias_inc &, const int &,const F90obias &,const F90obias &);
  void allobs_equiv_ad_f90(const F90obop &, const F90ODB &,
                           const int &, const F90ovec &,
                           const F90obias_inc &, const int &,const F90obias &,const F90obias &);

// ---------------------------------------------------------------------------
//  Observation Vectors
// ---------------------------------------------------------------------------
  void ifs_obsvec_setup_f90(F90ovec &, const F90ODB &);
  void ifs_obsvec_clone_f90(F90ovec &, const F90ovec &);
  void ifs_obsvec_delete_f90(F90ovec &);

  void ifs_obsvec_assign_f90(const F90ovec &, const F90ovec &);
  void ifs_obsvec_zero_f90(const F90ovec &);
  void ifs_obsvec_mul_scal_f90(const F90ovec &, const double &);
  void ifs_obsvec_add_f90(const F90ovec &, const F90ovec &);
  void ifs_obsvec_sub_f90(const F90ovec &, const F90ovec &);
  void ifs_obsvec_mul_f90(const F90ovec &, const F90ovec &);
  void ifs_obsvec_div_f90(const F90ovec &, const F90ovec &);
  void ifs_obsvec_axpy_f90(const F90ovec &, const F90ovec &, const double &);
  void ifs_obsvec_invert_f90(const F90ovec &);
  void ifs_obsvec_random_f90(const F90ovec &);
  void ifs_obsvec_dotprod_f90(const F90ovec &, const F90ovec &, double &);
  void ifs_obsvec_minmaxavg_f90(const F90ovec &, double &, double &, double &);
  void ifs_obsvec_nobs_f90(const F90ovec &, int &);

  void ifs_obsvec_read_f90(const F90ODB &, const F90ovec &,
                           const char *, const int &);
  void ifs_obsvec_write_f90(const F90ODB &, const F90ovec &,
                            const char *, const int &);

// ---------------------------------------------------------------------------
//  Observation Errors
// ---------------------------------------------------------------------------
  void ifs_r_setup_f90(F90rmat &, const F90ODB &, const eckit::Configuration * const *);
  void ifs_r_delete_f90(F90rmat &);
  void ifs_r_linearize_f90(const F90rmat &, const F90ovec &);
  void ifs_r_mult_f90(const F90rmat &, const F90ovec &,
                      const F90ovec &);
  void ifs_r_imul_f90(const F90rmat &, const F90ovec &,
                      const F90ovec &);
  void ifs_r_rmse_f90(const F90rmat &, double &);
  void ifs_r_randomize_f90(const F90rmat &, const F90ovec &);

//----------------------------------------------------------------------------
//  Varbc 
//----------------------------------------------------------------------------

  void ifs_obs_bias_setup_f90(F90obias &, const eckit::Configuration * const *);
  void ifs_obs_bias_delete_f90(F90obias &);
  void ifs_obs_bias_write_f90(const F90obias &, const eckit::Configuration * const *);
  void ifs_obs_bias_norm_f90(const F90obias &, double &);
  void ifs_obs_bias_add_increment_f90(F90obias &, const F90obias_inc &);
  void ifs_obs_bias_print_f90(const F90obias &);
  void ifs_obs_bias_clone_f90(F90obias &, const F90obias &);

  void ifs_obs_bias_increment_setup_f90(F90obias_inc &, const eckit::Configuration * const *);
  void ifs_obs_bias_increment_clone_f90(F90obias_inc &, const F90obias_inc &);
  void ifs_obs_bias_increment_assign_f90(F90obias_inc &, const F90obias_inc &);
  void ifs_obs_bias_increment_delete_f90(F90obias_inc &);
  void ifs_obs_bias_increment_diff_f90(const F90obias_inc &, const F90obias &, const F90obias &);
  void ifs_obs_bias_increment_zero_f90(const F90obias_inc &);
  void ifs_obs_bias_increment_mul_scal_f90(const F90obias_inc &, const double &);
  void ifs_obs_bias_increment_add_f90(const F90obias_inc &, const F90obias_inc &);
  void ifs_obs_bias_increment_sub_f90(const F90obias_inc &, const F90obias_inc &);
  void ifs_obs_bias_increment_axpy_f90(const F90obias_inc &, const F90obias_inc &, const double &);
  void ifs_obs_bias_increment_dotprod_f90(const F90obias_inc &, const F90obias_inc &, double &);
  void ifs_obs_bias_increment_print_f90(const F90obias_inc &);
  void ifs_obs_bias_increment_norm_f90(const F90obias_inc &, double &);

  void ifs_obs_bias_covariance_setup_f90(F90obias_cov &,const eckit::Configuration * const *);
  void ifs_obs_bias_covariance_delete_f90(F90obias &);
  void ifs_obs_bias_covariance_mult_f90(const F90obias_cov &,const F90obias_inc &,const F90obias_inc &);
  void ifs_obs_bias_covariance_invmult_f90(const F90obias_cov &,const F90obias_inc &,const F90obias_inc &);
  void ifs_obs_bias_covariance_mult_sqrt_f90(const F90obias_cov &,const F90obias_ctlvec &,const F90obias_inc &);
  void ifs_obs_bias_covariance_mult_sqrt_trans_f90(const F90obias_cov &,const F90obias_inc &,const F90obias_ctlvec &);
  void ifs_obs_bias_covariance_param_randomize_f90(const F90obias_cov &,const F90obias_inc &);

//----------------------------------------------------------------------------
//  TOVS control vextor
//----------------------------------------------------------------------------
  void obsbias_tcv_setup_f90(F90obias &, const eckit::Configuration * const *);
  void obsbias_tcv_delete_f90(F90obias &);
  void obsbias_tcv_write_f90(const F90obias &, const eckit::Configuration * const *);
  void obsbias_tcv_read_f90(const F90obias &, const eckit::Configuration * const *);
  void obsbias_tcv_norm_f90(const F90obias &, double &);
  void obsbias_tcv_add_increment_f90(F90obias &, const F90obias_inc &);
  void obsbias_tcv_print_f90(const F90obias &);
  void obsbias_tcv_clone_f90(F90obias &, const F90obias &);
  void obsbias_tcv_copy_f90(const F90obias &, const F90obias &);

  void obsbias_tcv_increment_setup_f90(F90obias_inc &, const eckit::Configuration * const *);
  void obsbias_tcv_increment_clone_f90(F90obias_inc &, const F90obias_inc &);
  void obsbias_tcv_increment_assign_f90(F90obias_inc &, const F90obias_inc &);
  void obsbias_tcv_increment_delete_f90(F90obias_inc &);
  void obsbias_tcv_increment_diff_f90(const F90obias_inc &, const F90obias &, const F90obias &);
  void obsbias_tcv_increment_zero_f90(const F90obias_inc &);
  void obsbias_tcv_increment_mul_scal_f90(const F90obias_inc &, const double &);
  void obsbias_tcv_increment_add_f90(const F90obias_inc &, const F90obias_inc &);
  void obsbias_tcv_increment_sub_f90(const F90obias_inc &, const F90obias_inc &);
  void obsbias_tcv_increment_axpy_f90(const F90obias_inc &, const F90obias_inc &, const double &);
  void obsbias_tcv_increment_dotprod_f90(const F90obias_inc &, const F90obias_inc &, double &);
  void obsbias_tcv_increment_print_f90(const F90obias_inc &);
  void obsbias_tcv_increment_norm_f90(const F90obias_inc &, double &);
  void obsbias_tcv_increment_copy_f90(const F90obias_inc &, const F90obias_inc &);

  void obsbias_tcv_covariance_setup_f90(F90obias_cov &,const eckit::Configuration * const *);
  void obsbias_tcv_covariance_delete_f90(F90obias &);
  void obsbias_tcv_covariance_mult_f90(const F90obias_cov &,const F90obias_inc &,const F90obias_inc &);
  void obsbias_tcv_covariance_invmult_f90(const F90obias_cov &,const F90obias_inc &,const F90obias_inc &);
  void obsbias_tcv_covariance_mult_sqrt_f90(const F90obias_cov &,const F90obias_ctlvec &,const F90obias_inc &);
  void obsbias_tcv_covariance_mult_sqrt_trans_f90(const F90obias_cov &,const F90obias_inc &,const F90obias_ctlvec &);

// ---------------------------------------------------------------------------
// ---------------------------------------------------------------------------
//   OBS bias control vector
// ---------------------------------------------------------------------------
  void ifs_obsbiasctlvec_create_f90(F90obias_ctlvec &, const F90obias_cov &);
  void ifs_obsbiasctlvec_delete_f90(F90obias_ctlvec &);
  void ifs_obsbiasctlvec_clone_f90(F90obias_ctlvec &, const F90obias_ctlvec &);
  void ifs_obsbiasctlvec_copy_f90(const F90obias_ctlvec &, const F90obias_ctlvec &);
  void ifs_obsbiasctlvec_self_add_f90(const F90obias_ctlvec &, const F90obias_ctlvec &);
  void ifs_obsbiasctlvec_self_sub_f90(const F90obias_ctlvec &, const F90obias_ctlvec &);
  void ifs_obsbiasctlvec_self_mul_f90(const F90obias_ctlvec &, const double &);
  void ifs_obsbiasctlvec_zero_f90(const F90obias_ctlvec &);
  void ifs_obsbiasctlvec_axpy_f90(const F90obias_ctlvec &, const double &, const F90obias_ctlvec &);
  void ifs_obsbiasctlvec_dot_prod_f90(const F90obias_ctlvec &, const F90obias_ctlvec &, double &);
  void ifs_obsbiasctlvec_random_f90(const F90obias_ctlvec &);

// ---------------------------------------------------------------------------
//   OBS bias control vector (oart 2 TOVS control vector)
// ---------------------------------------------------------------------------
  void obsbias_tcv_ctlvec_create_f90(F90obias_ctlvec &, const F90obias_cov &);
  void obsbias_tcv_ctlvec_delete_f90(F90obias_ctlvec &);
  void obsbias_tcv_ctlvec_clone_f90(F90obias_ctlvec &, const F90obias_ctlvec &);
  void obsbias_tcv_ctlvec_copy_f90(const F90obias_ctlvec &, const F90obias_ctlvec &);
  void obsbias_tcv_ctlvec_self_add_f90(const F90obias_ctlvec &, const F90obias_ctlvec &);
  void obsbias_tcv_ctlvec_self_sub_f90(const F90obias_ctlvec &, const F90obias_ctlvec &);
  void obsbias_tcv_ctlvec_self_mul_f90(const F90obias_ctlvec &, const double &);
  void obsbias_tcv_ctlvec_zero_f90(const F90obias_ctlvec &);
  void obsbias_tcv_ctlvec_axpy_f90(const F90obias_ctlvec &, const double &, const F90obias_ctlvec &);
  void obsbias_tcv_ctlvec_dot_prod_f90(const F90obias_ctlvec &, const F90obias_ctlvec &, double &);
  void obsbias_tcv_ctlvec_random_f90(const F90obias_ctlvec &);

// ---------------------------------------------------------------------------
//  Model control vector
// ---------------------------------------------------------------------------
  void ifs_modctlvec_create_f90(F90modctlvec &, const F90geom &, const F90bmat &);
  void ifs_modctlvec_delete_f90(F90modctlvec &);
  void ifs_modctlvec_copy_f90(const F90modctlvec &, const F90modctlvec &);
  void ifs_modctlvec_self_add_f90(const F90modctlvec &, const F90modctlvec &);
  void ifs_modctlvec_self_sub_f90(const F90modctlvec &, const F90modctlvec &);
  void ifs_modctlvec_self_mul_f90(const F90modctlvec &, const double &);
  void ifs_modctlvec_zero_f90(const F90modctlvec &);
  void ifs_modctlvec_axpy_f90(const F90modctlvec &, const double &, const F90modctlvec &);
  void ifs_modctlvec_dot_prod_f90(const F90modctlvec &, const F90modctlvec &, const F90bmat &, double &);
  void ifs_modctlvec_random_f90(const F90modctlvec &);

// ---------------------------------------------------------------------------
//  FullPos
// ---------------------------------------------------------------------------
  void ifs_fullpos_create_f90(F90fullpos &, const eckit::Configuration * const *);
  void ifs_fullpos_setup_f90(const F90fullpos &, const F90field &);
  void ifs_fullpos_delete_f90(const F90fullpos &);
  void ifs_fullpos_process_f90(const F90fullpos &, const F90field &, const int &);

// ---------------------------------------------------------------------------
//  Interpolator
// ---------------------------------------------------------------------------
  void interpolator_new_f90(F90adv &, const eckit::Configuration **, const F90field &);
  void interpolator_2geos_new_f90(F90adv &, const eckit::Configuration **, const F90field &, const F90geom &);
  void interpolator_2geos_ad_new_f90(F90adv &, const eckit::Configuration **, const F90field &, const F90geom &);
  void interpolator_new_copy_f90(F90adv &, const F90adv &);
  void interpolator_copy_f90(F90adv &, const F90adv &);
  void interpolator_ad_new_f90(F90adv &, const eckit::Configuration **, const F90field &);
  void interpolator_delete_f90(F90adv &);
  void interpolator_set_vector_f90(F90adv &, const eckit::Configuration **);
  void interpolator_set_f90(F90adv &, const F90geom &, const F90geom &);
  void interpolator_interpolate_fields_f90(const F90adv &, const int &, const F90field &,
      const F90field &);
  void interpolator_smooth_f90(const F90adv &, const F90field &);
  void interpolator_save_f90(const F90adv &, const F90field &);
  void interpolator_read_f90(F90adv &, const F90field &);
  void interpolator_self_add_f90(F90adv &, const F90field &);
  void interpolator_self_sub_f90(F90adv &, const F90field &);
  void interpolator_write_f90(const F90adv &, const eckit::Configuration **);

  void ifs_change_of_variable_create_f90(F90genmat &, const eckit::Configuration **);
  void ifs_change_of_variable_mult_f90(const F90genmat &, const F90field &);
  void ifs_change_of_variable_invmult_f90(const F90genmat &, const F90field &);
  void ifs_change_of_variable_invmult_ad_f90(const F90genmat &, const F90field &);
  void ifs_vertical_profile_create_f90(F90genmat &, const eckit::Configuration **);
  void ifs_vertical_profile_mult_f90(const F90genmat &, const F90field &);
  void ifs_norm_matrix_create_f90(F90genmat &, const eckit::Configuration **);
  void ifs_norm_matrix_mult_f90(const F90genmat &, const F90field &);

// ---------------------------------------------------------------------------
//  System and other libraries
// ---------------------------------------------------------------------------
  void ifs_init_f90(const eckit::Configuration * const *);
  void mpi_init_f90();
  void mpi_finalize_f90();
}

}  // namespace ifs
#endif  // IFS_IFSFORTRAN_H_
