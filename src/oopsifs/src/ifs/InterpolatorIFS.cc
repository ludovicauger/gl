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
#include "util/Logger.h"

#include "ifs/IfsFortran.h"

#include "ifs/InterpolatorIFS.h"
#include "ifs/IncrementIFS.h"
#include "ifs/StateIFS.h"

// -----------------------------------------------------------------------------
namespace ifs {

extern "C" {
//void interpolator_new_f90(F90adv **, const eckit::Configuration **, const F90field * const *);
//void interpolator_new_copy_f90(F90adv **, const F90adv **);
//void interpolator_copy_f90(F90adv **, const F90adv **);
//void interpolator_ad_new_f90(F90adv **, const eckit::Configuration **, const F90field * const *);
//void interpolator_delete_f90(F90adv **);
//void interpolator_set_vector_f90(F90adv **, const eckit::Configuration **);
//void interpolator_set_f90(F90adv **, const eckit::Configuration **);
//void interpolator_interpolate_fields_f90(const F90adv * const *, const eckit::Configuration **, const ifs::F90field *const *,
//    F90field **);
//void interpolator_smooth_f90(const F90adv * const *, F90field **);
//void interpolator_save_f90(const F90adv * const *, F90field **);
//void interpolator_read_f90(F90adv **, const ifs::F90field *const *);
//void interpolator_self_add_f90(F90adv **, const ifs::F90field *const *);
//void interpolator_self_sub_f90(F90adv **, const ifs::F90field *const *);
//void interpolator_write_f90(const F90adv * const *, const eckit::Configuration **);
}

// -----------------------------------------------------------------------------
InterpolatorIFS::InterpolatorIFS(const StateIFS & xb, const eckit::Configuration & config, const bool is_adjoint) {
  const eckit::Configuration * conf = &config;
//  if (is_adjoint) {
//    interpolator_ad_new_f90(&ftnSelf, &conf, xb.toFortran());
//  } else {
//    interpolator_new_f90(&ftnSelf, &conf, xb.toFortran());
//  }
}

InterpolatorIFS::InterpolatorIFS(const InterpolatorIFS & other) {
  const F90adv * ftn = other.ftnSelf;
  //interpolator_new_copy_f90(&ftnSelf, &ftn);
}

// -----------------------------------------------------------------------------
InterpolatorIFS::~InterpolatorIFS() {
  //interpolator_delete_f90 (&ftnSelf);
}

// -----------------------------------------------------------------------------
InterpolatorIFS & InterpolatorIFS::operator=(const InterpolatorIFS & other) {
  const F90adv * ftn = other.ftnSelf;
  //interpolator_copy_f90(&ftnSelf, &ftn);
  return *this;
}

// -----------------------------------------------------------------------------
InterpolatorIFS & InterpolatorIFS::operator+=(const StateIFS & rhs) {
  //interpolator_self_add_f90(&ftnSelf, rhs.toFortran());
  return *this;
}

// -----------------------------------------------------------------------------
InterpolatorIFS & InterpolatorIFS::operator-=(const StateIFS & rhs) {
  //interpolator_self_sub_f90(&ftnSelf, rhs.toFortran());
  return *this;
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::set_vector(const eckit::Configuration & conf_vector) {
  const eckit::Configuration * conf = &conf_vector;
  //interpolator_set_vector_f90(&ftnSelf, &conf);
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::set(const eckit::Configuration & config) {
  const eckit::Configuration * conf = &config;
  //interpolator_set_f90(&ftnSelf, &conf);
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::interpolate(const IncrementIFS & dxin,
    const eckit::Configuration & conf_param, IncrementIFS & dxout) const {
  const eckit::Configuration * conf = &conf_param;
  //interpolator_interpolate_fields_f90(&ftnSelf, &conf, dxin.toFortran(), dxout.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::interpolate(const StateIFS & xin, const eckit::Configuration & conf_param,
    StateIFS & xout) const {
  const eckit::Configuration * conf = &conf_param;
  //interpolator_interpolate_fields_f90(&ftnSelf, &conf, xin.toFortran(), xout.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::smooth(IncrementIFS & dx) const {
  //interpolator_smooth_f90(&ftnSelf, dx.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::save(IncrementIFS & dx) const {
  //interpolator_save_f90(&ftnSelf, dx.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::read(const IncrementIFS & dx)  {
  //interpolator_read_f90(&ftnSelf, dx.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::write(const eckit::Configuration & c_conf) const {
  const eckit::Configuration * conf = &c_conf;
  //interpolator_write_f90(&ftnSelf, &conf);
}

} // namespace ifs
