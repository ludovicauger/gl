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

#ifndef INTERPOLATOR_IFS_H__H_
#define INTERPOLATOR_IFS_H__H_

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>
#include <boost/ptr_container/ptr_vector.hpp>

#include "eckit/config/Configuration.h"
#include "util/DateTime.h"
#include "util/Duration.h"

#include "ifs/IfsFortran.h"

extern "C" {
class F90adv {};
}

// Forward declarations
namespace ifs {
class IncrementIFS;
class StateIFS;
class GeometryIFS;

/// Advection operator for IFS model.

// -----------------------------------------------------------------------------
class InterpolatorIFS {
public:
  InterpolatorIFS(const StateIFS &, const eckit::Configuration &, const bool);
  explicit InterpolatorIFS(const InterpolatorIFS &);
  ~InterpolatorIFS();

  InterpolatorIFS & operator=(const InterpolatorIFS &);
  InterpolatorIFS & operator+=(const StateIFS &);
  InterpolatorIFS & operator-=(const StateIFS &);

  void set(const eckit::Configuration &);
  virtual void set_vector(const eckit::Configuration &);

  void interpolate(const IncrementIFS &, const eckit::Configuration &,  IncrementIFS &) const;
  void interpolate(const StateIFS &, const eckit::Configuration &,  StateIFS &) const;
  void smooth(IncrementIFS &) const;
  void save(IncrementIFS &) const;
  void read(const IncrementIFS &);
  void write(const eckit::Configuration &) const;

private:
  F90adv * ftnSelf;

};
// -----------------------------------------------------------------------------
}// namespace

#endif  // ifs
