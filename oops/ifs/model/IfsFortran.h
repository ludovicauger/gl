/*
* Copyright 2011 ECMWF
* 
* This software was developed at ECMWF for evaluation
* and may be used for academic and research purposes only.
* The software is provided as is without any warranty.
* 
* This software can be used, copied and modified but not
* redistributed or sold. This notice must be reproduced
* on each copy made.
*/

#ifndef IFS_MODEL_IFSFORTRAN_H_
#define IFS_MODEL_IFSFORTRAN_H_

// Forward declarations

namespace util {
  class Config;
  class DateTime;
}

namespace ifs {

/// Empty class to give a type to fortran type ifs_geom_mod::ifs_geom
class F90geom {};
/// Empty class to give a type to fortran type ifs_configs::ifs_config
class F90conf {};
/// Empty class to give a type to fortran type ifs_vars_mod::ifs_vars
class F90vars {};
/// Empty class to give a type to fortran type ifs_locs_mod::ifs_locs
class F90locs {};
/// Empty class to give a type to fortran type ifs_fields::ifs_field
class F90flds {};
/// Empty class to give a type to fortran type ifs_trajectories::ifs_trajectory
class F90traj {};
/// Empty class to give a type to fortran type ifs_3d_covar_configs::ifs_3d_covar_config
class F90bmat {};
/// Empty class to give a type to fortran type ifs_goms_mod::ifs_goms
class F90goms {};
/// Empty class to give a type to fortran type ifs_obstraj
class F90otra {};
/// Empty class to give a type to fortran type ifs_obs_vectors::obs_vect
class F90ovec {};
/// Empty class to give a type to fortran type ALLOBS
class F90obop {};
/// Empty class to give a type to fortran type ALLOBSERROR
class F90rmat {};

/// Interface to Fortran IFS model
 /*!
  * The core of the IFS model is coded in Fortran.
  * Here we define the interfaces to the Fortran code.
  */

extern "C" {
// ---------------------------------------------------------------------------
//  Geometry
// ---------------------------------------------------------------------------
  void ifs_geo_setup_f90(F90geom **, const util::Config * const *);
  void ifs_geo_clone_f90(const F90geom * const *, F90geom **);
  void ifs_geo_delete_f90(F90geom **);

// ---------------------------------------------------------------------------
//  Model
// ---------------------------------------------------------------------------
  void ifs_setup_f90(const util::Config * const *, const F90geom * const *, F90conf **);
  void ifs_delete_f90(F90conf **);

  void ifs_prepare_integration_f90(const F90conf * const *, F90flds * const *);
  void ifs_propagate_f90(const F90conf * const *, F90flds * const *);
  void ifs_prop_traj_f90(const F90conf * const *, F90flds * const *, F90traj **);

  void ifs_prepare_integration_tl_f90(const F90conf * const *,
                                      F90flds * const *, const F90traj * const *);
  void ifs_propagate_tl_f90(const F90conf * const *,
                            F90flds * const *, const F90traj * const *);

  void ifs_prepare_integration_ad_f90(const F90conf * const *,
                                      F90flds * const *, const F90traj * const *);
  void ifs_propagate_ad_f90(const F90conf * const *,
                            F90flds * const *, const F90traj * const *);

  void ifs_wipe_traj_f90(F90traj **);

// ---------------------------------------------------------------------------
//  Fields
// ---------------------------------------------------------------------------
  void ifs_field_create_f90(F90flds **, const F90geom * const *, const F90vars * const *);
  void ifs_field_delete_f90(F90flds **);

  void ifs_field_copy_f90(F90flds **, const F90flds * const *);
  void ifs_field_zero_f90(F90flds * const *);
  void ifs_field_self_add_f90(F90flds * const *, const F90flds * const *);
  void ifs_field_self_sub_f90(F90flds * const *, const F90flds * const *);
  void ifs_field_self_mul_f90(F90flds * const *, const double &);
  void ifs_field_axpy_f90(F90flds * const *, const double &, const F90flds * const *);
  void ifs_field_dot_prod_f90(const F90flds * const *, const F90flds * const *, double &);
  void ifs_field_schur_prod_f90(F90flds * const *, const F90flds * const *);

  void ifs_field_add_incr_f90(F90flds * const *, const F90flds * const *);
  void ifs_field_diff_incr_f90(F90flds * const *, const F90flds * const *,
                               const F90flds * const *);

  void ifs_field_change_resol_f90(F90flds * const *, const F90flds * const *);

  void ifs_field_read_file_f90(F90flds * const *, const util::Config * const *,
                               util::DateTime * const *);
  void ifs_field_write_file_f90(const F90flds * const *, const util::Config * const *,
                                const util::DateTime * const *);

  void ifs_field_interp_f90(const F90flds * const *, const F90locs * const *,
                            F90goms * const *);
  void ifs_field_interp_tl_f90(const F90flds * const *, const F90locs * const *,
                               F90goms * const *);
  void ifs_field_interp_ad_f90(F90flds * const *, const F90locs * const *,
                               const F90goms * const *);

  void ifs_field_gpnorm_f90(const F90flds * const *, const int &, const char *);

// ---------------------------------------------------------------------------
//  Background error
// ---------------------------------------------------------------------------
  void ifs_error_covariance_3d_setup_f90(F90bmat **, const util::Config * const *,
                                         const F90geom * const *);
  void ifs_error_covariance_3d_delete_f90(F90bmat **);

  void ifs_error_covariance_3d_linearize_f90(F90bmat * const *, const F90flds * const *,
                                             const F90geom * const *);

  void ifs_error_covariance_3d_mult_f90(const F90bmat * const *,
                                        const F90flds * const *, F90flds * const *);
  void ifs_error_covariance_3d_invmult_f90(const F90bmat * const *,
                                           const F90flds * const *, F90flds * const *);

  void ifs_error_covariance_3d_randomize_f90(const F90bmat * const *, F90flds * const *);

// -----------------------------------------------------------------------------
//  Localization matrix
// -----------------------------------------------------------------------------
  void ifs_localization_setup_f90(F90bmat **, const util::Config * const *,
                                  const F90geom * const *);
  void ifs_localization_delete_f90(F90bmat **);
  void ifs_localization_mult_f90(const F90bmat * const *, F90flds * const *);

// ---------------------------------------------------------------------------
//  Variables
// ---------------------------------------------------------------------------
  void ifs_variables_create_f90(F90vars **, const util::Config * const *);
  void ifs_variables_clone_f90(const F90vars * const *, F90vars **);
  void ifs_variables_delete_f90(F90vars **);

// ---------------------------------------------------------------------------
//  Locations
// ---------------------------------------------------------------------------
  void ifs_locations_delete_f90(F90locs **);
  void ifs_locations_nobs_f90(const F90locs * const *, int &);

// ---------------------------------------------------------------------------
//  Local Values (GOM)
// ---------------------------------------------------------------------------
  void ifs_gom_create_f90(F90goms **);
  void ifs_gom_delete_f90(F90goms **);
  void ifs_gom_zero_f90(F90goms * const *);
  void ifs_gom_dotprod_f90(const F90goms * const *, const F90goms * const *, double &);

// ---------------------------------------------------------------------------
//  Observations Operators
// ---------------------------------------------------------------------------
  void obs_setup_f90(F90obop **);
  void obs_delete_f90(F90obop **);

  void obs_equiv_f90(const F90obop * const *, const F90goms * const *,
                     F90ovec * const *);
  void obs_equivtra_f90(const F90obop * const *, const F90goms * const *,
                        F90ovec * const *, F90otra **);
  void obs_equiv_tl_f90(const F90obop * const *, const F90goms * const *,
                        F90ovec * const *, const F90otra * const *);
  void obs_equiv_ad_f90(const F90obop * const *, F90goms * const *,
                        const F90ovec * const *, const F90otra * const *);

  void obs_locations_f90(const F90obop * const *, const util::DateTime * const *,
                         const util::DateTime * const *, F90locs **);
  void obs_gettra_f90(const F90obop * const *, F90otra **);
  void obs_generate_f90(const F90obop * const *, const util::Config * const *,
                        const util::DateTime * const *, const util::DateTime * const *,
                        F90ovec **);

// ---------------------------------------------------------------------------
//  Observation Vectors
// ---------------------------------------------------------------------------
  void ifs_obsvec_setup_f90(F90ovec **);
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

  void ifs_obsvec_read_f90(F90ovec * const *, const char *, const int &);
  void ifs_obsvec_write_f90(const F90ovec * const *, const char *, const int &);

// ---------------------------------------------------------------------------
//  Observation Handler
// ---------------------------------------------------------------------------
  void odb_setup_f90();
  void odb_delete_f90();

// ---------------------------------------------------------------------------
//  Observation Trajectories
// ---------------------------------------------------------------------------
  void ifs_obstraj_create_f90(F90otra **);
  void ifs_obstraj_delete_f90(F90otra **);

// ---------------------------------------------------------------------------
//  Observation Errors
// ---------------------------------------------------------------------------
  void ifs_r_setup_f90(F90rmat **, const util::Config * const *);
  void ifs_r_delete_f90(F90rmat **);
  void ifs_r_linearize_f90(F90rmat * const *, const F90ovec * const *);
  void ifs_r_mult_f90(const F90rmat * const *, const F90ovec * const *,
                      F90ovec * const *);
  void ifs_r_imul_f90(const F90rmat * const *, const F90ovec * const *,
                      F90ovec * const *);
  void ifs_r_mean_f90(const F90rmat * const *, double &);
  void ifs_r_randomize_f90(const F90rmat * const *, F90ovec * const *);

// ---------------------------------------------------------------------------
//  System and other libraries
// ---------------------------------------------------------------------------
  void ifs_init_f90(const util::Config * const *);
  void mpi_setup_f90();
  void mpi_finalize_f90();
}

}  // namespace ifs
#endif  // IFS_MODEL_IFSFORTRAN_H_
