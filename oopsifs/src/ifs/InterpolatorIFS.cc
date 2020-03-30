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


// -----------------------------------------------------------------------------
InterpolatorIFS::InterpolatorIFS(const StateIFS & xb, const eckit::Configuration & config, const bool is_adjoint) {
  const eckit::Configuration * conf = &config;
  if (is_adjoint) {
    interpolator_ad_new_f90(ftnSelf_, &conf, xb.toFortran());
  } else {
    interpolator_new_f90(ftnSelf_, &conf, xb.toFortran());
  }
}
// -----------------------------------------------------------------------------
InterpolatorIFS::InterpolatorIFS(const StateIFS & xb, const GeometryIFS & geo, const eckit::Configuration & config,
		const bool is_adjoint) {
  const eckit::Configuration * conf = &config;
  if (is_adjoint) {
    interpolator_2geos_ad_new_f90(ftnSelf_, &conf, xb.toFortran(), geo.toFortran());
  } else {
    interpolator_2geos_new_f90(ftnSelf_, &conf, xb.toFortran(), geo.toFortran());
  }
}
InterpolatorIFS::InterpolatorIFS(const InterpolatorIFS & other) {
  const F90adv ftn = other.ftnSelf_;
  interpolator_new_copy_f90(ftnSelf_, ftn);
}

// -----------------------------------------------------------------------------
InterpolatorIFS::~InterpolatorIFS() {
  interpolator_delete_f90 (ftnSelf_);
}

// -----------------------------------------------------------------------------
InterpolatorIFS & InterpolatorIFS::operator=(const InterpolatorIFS & other) {
  const F90adv ftn = other.ftnSelf_;
  interpolator_copy_f90(ftnSelf_, ftn);
  return *this;
}

// -----------------------------------------------------------------------------
InterpolatorIFS & InterpolatorIFS::operator+=(const StateIFS & rhs) {
  interpolator_self_add_f90(ftnSelf_, rhs.toFortran());
  return *this;
}

// -----------------------------------------------------------------------------
InterpolatorIFS & InterpolatorIFS::operator-=(const StateIFS & rhs) {
  interpolator_self_sub_f90(ftnSelf_, rhs.toFortran());
  return *this;
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::set_vector(const eckit::Configuration & conf_vector) {
  const eckit::Configuration * conf = &conf_vector;
  interpolator_set_vector_f90(ftnSelf_, &conf);
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::set(const GeometryIFS & geo_in, const GeometryIFS & geo_out) {
  interpolator_set_f90(ftnSelf_, geo_in.toFortran(), geo_out.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::interpolate(const IncrementIFS & dxin,
    const VariablesIFS & vars, IncrementIFS & dxout) const {
  interpolator_interpolate_fields_f90(ftnSelf_, vars.toFortran(), dxin.toFortran(), dxout.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::interpolate(const StateIFS & xin, const VariablesIFS & vars,
    StateIFS & xout) const {
  interpolator_interpolate_fields_f90(ftnSelf_, vars.toFortran(), xin.toFortran(), xout.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::smooth(IncrementIFS & dx) const {
  interpolator_smooth_f90(ftnSelf_, dx.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::save(IncrementIFS & dx) const {
  interpolator_save_f90(ftnSelf_, dx.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::read(const IncrementIFS & dx)  {
  interpolator_read_f90(ftnSelf_, dx.toFortran());
}

// -----------------------------------------------------------------------------
void InterpolatorIFS::write(const eckit::Configuration & c_conf) const {
  const eckit::Configuration * conf = &c_conf;
  interpolator_write_f90(ftnSelf_, &conf);
}

} // namespace ifs
