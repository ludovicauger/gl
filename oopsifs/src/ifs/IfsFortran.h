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

/// Empty class to give a type to fortran type ifs_geom_mod::ifs_geom
class F90geom {};
/// Empty class to give a type to fortran type ifs_3d_covar_configs::ifs_3d_covar_config
class F90bmat {};
/// Empty class to give a type to pointer to ODB
class F90ODB {};
/// Empty class to give a type to fortran type ifs_obs_vectors::obs_vect
class F90ovec {};
/// Empty class to give a type to fortran type ALLOBS
class F90obop {};
/// Empty class to give a type to fortran type ALLOBSERROR
class F90rmat {};
/// Empty class to give a type to fortran type for obs bias correction
class F90obias {};
/// Empty class to give a type to fortran type for obs bias correction
class F90dob {};

/// Interface to Fortran IFS model
 /*!
  * The core of the IFS model is coded in Fortran.
  * Here we define the interfaces to the Fortran code.
  */

extern "C" {
// ---------------------------------------------------------------------------
//  Geometry
// ---------------------------------------------------------------------------
  void ifs_geo_setup_f90(F90geom **, const eckit::Configuration * const *);
  void ifs_geo_delete_f90(F90geom **);

// ---------------------------------------------------------------------------
//  Model
// ---------------------------------------------------------------------------
  void ifs_setup_f90(int &, const eckit::Configuration * const *, const F90geom * const *);
  void ifs_delete_f90(int &);

  void ifs_prepare_integration_f90(const int &, const int &, const util::DateTime * const *);
  void ifs_propagate_f90(const int &, const int &, const util::DateTime * const *, int64_t &);
  void ifs_prop_traj_f90(const int &, const int &, const int &, const util::DateTime * const *, int64_t &);

  void ifs_check_model_f90(const int &, const char *, const int &);

// ---------------------------------------------------------------------------
//  Linear Model
// ---------------------------------------------------------------------------
  void ifs_prepare_integration_tl_f90(const int &, const int &,
                                      const int &, const util::DateTime * const *);
  void ifs_propagate_tl_f90(const int &, const int &,
                            const int &, const util::DateTime * const *, int64_t &);
  void ifs_prepare_integration_ad_f90(const int &, const int &,
                                      const int &, const util::DateTime * const *, int64_t &);
  void ifs_propagate_ad_f90(const int &, const int &,
                            const int &, const util::DateTime * const *, int64_t &);
  void ifs_finalize_integration_tlm_f90(const int &);
  void ifs_wipe_traj_f90(int &);

// ---------------------------------------------------------------------------
//  Fields
// ---------------------------------------------------------------------------
  void ifs_field_create_f90(int &, const F90geom * const *, const int &, const int &);
  void ifs_field_delete_f90(int &);
  void ifs_field_set_model_f90(const int &, const int &);

  void ifs_field_copy_f90(const int &, const int &);
  void ifs_field_zero_f90(const int &);
  void ifs_field_self_add_f90(const int &, const int &);
  void ifs_field_self_sub_f90(const int &, const int &);
  void ifs_field_self_mul_f90(const int &, const double &);
  void ifs_field_axpy_f90(const int &, const double &, const int &);
  void ifs_field_dot_prod_f90(const int &, const int &, double &);
  void ifs_field_schur_prod_f90(const int &, const int &);

  void ifs_field_add_incr_f90(const int &, const int &);
  void ifs_field_diff_incr_f90(const int &, const int &, const int &);

  void ifs_field_change_resol_f90(const int &, const int &);

  void ifs_field_read_file_f90(const int &, const eckit::Configuration * const *,
                               util::DateTime * const *, int64_t &);
  void ifs_field_write_file_f90(const int &, const eckit::Configuration * const *,
                                const util::DateTime * const *, const int64_t &);

  void ifs_field_interp_f90(const int &, const int &, const int &);
  void ifs_field_interp_tl_f90(const int &, const int &, const int &);
  void ifs_field_interp_ad_f90(const int &, const int &, const int &);

  void ifs_field_gpnorm_f90(const int &, const int &, const char *);

// ---------------------------------------------------------------------------
//  Background error
// ---------------------------------------------------------------------------
  void ifs_error_covariance_3d_setup_f90(F90bmat **, const eckit::Configuration * const *,
                                         const F90geom * const *, const int &);
  void ifs_error_covariance_3d_delete_f90(F90bmat **);

  void ifs_error_covariance_3d_linearize_f90(F90bmat * const *, const int &,
                                             const F90geom * const *, const eckit::Configuration * const *);

  void ifs_error_covariance_3d_mult_f90(const F90bmat * const *, const int &, const int &);
  void ifs_error_covariance_3d_invmult_f90(const F90bmat * const *, const int &, const int &);

  void ifs_error_covariance_3d_randomize_f90(const F90bmat * const *, const int &);

// -----------------------------------------------------------------------------
//  Localization matrix
// -----------------------------------------------------------------------------
  void ifs_localization_setup_f90(F90bmat **, const eckit::Configuration * const *,
                                  const F90geom * const *);
  void ifs_localization_delete_f90(F90bmat **);
  void ifs_localization_mult_f90(const F90bmat * const *, const int &);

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
  void ifs_obs_locations_f90(int &, const F90ODB * const *, const int &, const int &);
  void ifs_locations_delete_f90(int &);

// ---------------------------------------------------------------------------
//  Local Values (GOM)
// ---------------------------------------------------------------------------
  void ifs_gom_create_f90(int &, const F90ODB * const *, const int &, const F90geom * const *, const int &);
  void ifs_gom_delete_f90(int &);
  void ifs_gom_zero_f90(const int &);
  void ifs_gom_dotprod_f90(const int &, const int &, double &);

// ---------------------------------------------------------------------------
//  Observation Handler
// ---------------------------------------------------------------------------
  void odb_setup_f90(F90ODB **, const F90geom * const *, const int & ,
                     const eckit::Configuration * const *);
  void odb_delete_f90(F90ODB **);

  void obs_generate_f90(F90ODB * const *, const eckit::Configuration * const *,
                        const util::DateTime * const *, const util::DateTime * const *);

// ---------------------------------------------------------------------------
//  Observations Operators
// ---------------------------------------------------------------------------
  void obs_oper_setup_f90(const F90ODB * const *, F90obop **);
  void obs_oper_delete_f90(F90obop **);
  void allobs_equiv_f90(const F90obop * const *, const F90ODB * const *,
                        const int &, F90ovec * const *,
                        const F90obias * const *, const int &);
  void allobs_seterror_f90(F90ODB * const *, const F90obop * const *,
                           const eckit::Configuration * const *);

  void ifs_obstraj_create_f90(int &);
  void ifs_obstraj_delete_f90(int &);
  void ifs_obstraj_set_f90(const int &, const int &);
  void allobs_equiv_tl_f90(const F90obop * const *, const F90ODB * const *,
                           const int &, F90ovec * const *,
                           const F90obias * const *, const int &, const int &);
  void allobs_equiv_ad_f90(const F90obop * const *, const F90ODB * const *,
                           const int &, const F90ovec * const *,
                           const F90obias * const *, const int &, const int &);

// ---------------------------------------------------------------------------
//  Observation Vectors
// ---------------------------------------------------------------------------
  void ifs_obsvec_setup_f90(F90ovec **, const F90ODB * const *);
  void ifs_obsvec_clone_f90(const F90ovec * const *, F90ovec **);
  void ifs_obsvec_delete_f90(F90ovec **);

  void ifs_obsvec_assign_f90(F90ovec * const *, const F90ovec * const *);
  void ifs_obsvec_zero_f90(F90ovec * const *);
  void ifs_obsvec_mul_scal_f90(F90ovec * const *, const double &);
  void ifs_obsvec_add_f90(F90ovec * const *, const F90ovec * const *);
  void ifs_obsvec_sub_f90(F90ovec * const *, const F90ovec * const *);
  void ifs_obsvec_mul_f90(F90ovec * const *, const F90ovec * const *);
  void ifs_obsvec_div_f90(F90ovec * const *, const F90ovec * const *);
  void ifs_obsvec_axpy_f90(F90ovec * const *, const F90ovec * const *, const double &);
  void ifs_obsvec_invert_f90(F90ovec * const *);
  void ifs_obsvec_random_f90(F90ovec * const *);
  void ifs_obsvec_dotprod_f90(const F90ovec * const *, const F90ovec * const *, double &);
  void ifs_obsvec_minmaxavg_f90(const F90ovec * const *, double &, double &, double &);
  void ifs_obsvec_nobs_f90(const F90ovec * const *, int &);

  void ifs_obsvec_read_f90(const F90ODB * const *, F90ovec * const *,
                           const char *, const int &);
  void ifs_obsvec_write_f90(const F90ODB * const *, const F90ovec * const *,
                            const char *, const int &);

// ---------------------------------------------------------------------------
//  Observation Errors
// ---------------------------------------------------------------------------
  void ifs_r_setup_f90(F90rmat **, const F90ODB * const *, const eckit::Configuration * const *);
  void ifs_r_delete_f90(F90rmat **);
  void ifs_r_linearize_f90(F90rmat * const *, const F90ovec * const *);
  void ifs_r_mult_f90(const F90rmat * const *, const F90ovec * const *,
                      F90ovec * const *);
  void ifs_r_imul_f90(const F90rmat * const *, const F90ovec * const *,
                      F90ovec * const *);
  void ifs_r_rmse_f90(const F90rmat * const *, double &);
  void ifs_r_randomize_f90(const F90rmat * const *, F90ovec * const *);

//----------------------------------------------------------------------------
//  Varbc 
//----------------------------------------------------------------------------

  void ifs_obs_bias_setup_f90(F90obias **);
//  void ifs_obs_bias_increment_setup_f90(F90obias **);
  void ifs_obs_bias_delete_f90(F90obias **);
  void ifs_obs_bias_increment_clone_f90(const F90obias * const *, F90obias **);
  void ifs_obs_bias_increment_assign_f90(F90obias * const *, const F90obias * const *);
  void ifs_obs_bias_increment_zero_f90(F90obias * const *);
  void ifs_obs_bias_increment_mul_scal_f90(F90obias * const *, const double &);
  void ifs_obs_bias_increment_add_f90(F90obias * const *, const F90obias * const *);
  void ifs_obs_bias_increment_sub_f90(F90obias * const *, const F90obias * const *);
  void ifs_obs_bias_increment_mul_f90(F90obias * const *, const F90obias * const *);
  void ifs_obs_bias_increment_div_f90(F90obias * const *, const F90obias * const *);
  void ifs_obs_bias_increment_axpy_f90(F90obias * const *, const F90obias * const *, const double &);
  void ifs_obs_bias_increment_dotprod_f90(const F90obias * const *, const F90obias * const *, double &);
  void ifs_obs_bias_increment_print_f90(const F90obias * const *);
 
  void ifs_error_covariance_param_mult_f90(const F90obias * const *, F90obias * const *);
  void ifs_error_covariance_param_invmult_f90(const F90obias * const *, F90obias * const *);


// ---------------------------------------------------------------------------
//  System and other libraries
// ---------------------------------------------------------------------------
  void ifs_init_f90(const eckit::Configuration * const *);
  void mpi_init_f90();
  void mpi_finalize_f90();
}

}  // namespace ifs
#endif  // IFS_IFSFORTRAN_H_
