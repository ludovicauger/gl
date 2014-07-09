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

#ifndef IFS_MODEL_IFSINCREMENT_H_
#define IFS_MODEL_IFSINCREMENT_H_

#include <string>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "model/FieldsIFS.h"
#include "model/LinearModelIFS.h"
#include "oops/base/GeneralizedDepartures.h"
#include "oops/base/Variables.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"
#include "util/dot_product.h"

namespace util {
  class Config;
}

namespace ifs {
  class ErrorCovariance3D;
  class GeometryIFS;
  class GomsIFS;
  class LocationsIFS;
  class ModelBiasIncrement;
  class StateIFS;

/// Increment Class: Difference between two states
/*!
 *  Some fields that are present in a State may not be present in
 *  an Increment. The Increment contains everything that is needed by
 *  the tangent-linear and adjoint models, and has methods to propagate
 *  itself using these models.
 */

// -----------------------------------------------------------------------------

class IncrementIFS : public oops::GeneralizedDepartures,
                     private util::ObjectCounter<IncrementIFS> {
 public:
  static const std::string classname() {return "ifs::IncrementIFS";}

/// Constructor, destructor
  IncrementIFS(const GeometryIFS &, const oops::Variables &, const util::DateTime &);
  IncrementIFS(const IncrementIFS &, const GeometryIFS &);
  IncrementIFS(const IncrementIFS &, const bool copy = true);
  virtual ~IncrementIFS();

/// Basic operators
  void diff(const StateIFS &, const StateIFS &);
  void zero();
  void zero(const util::DateTime &);
  IncrementIFS & operator =(const IncrementIFS &);
  IncrementIFS & operator+=(const IncrementIFS &);
  IncrementIFS & operator-=(const IncrementIFS &);
  IncrementIFS & operator*=(const double &);
  void axpy(const double &, const IncrementIFS &, const bool check = true);
  double dot_product_with(const IncrementIFS &) const;
  void schur_product_with(const IncrementIFS &);
  void timeUpdate(const util::Duration &);

/// Interpolate to observation location
  void interpolateTL(const LocationsIFS &, GomsIFS &) const;
  void interpolateAD(const LocationsIFS &, const GomsIFS &);

/// Update State fields with Increment
  void updateFields(FieldsIFS &) const;

/// I/O and diagnostics
  void read(const util::Config &);
  void write(const util::Config &) const;
  friend std::ostream & operator<< (std::ostream &, const IncrementIFS &);
  const util::DateTime validTime() const {return fields_->time();}

/// Access to data... Could we do without that?
// Only used inside error covariance matrices
  FieldsIFS & getFields() {return *fields_;}
  const FieldsIFS & getFields() const {return *fields_;}

 protected:
  void initTL(const LinearModelIFS &);
  void initAD(const LinearModelIFS &);
  void stepTL(const LinearModelIFS &, const ModelBiasIncrement &);
  void stepAD(const LinearModelIFS &, ModelBiasIncrement &);

  void accumul(const double &, const StateIFS &);

/// Data
 private:
  boost::scoped_ptr<FieldsIFS> fields_;
  boost::scoped_ptr<oops::Variables> vars_;
};

// -----------------------------------------------------------------------------

std::ostream & operator<< (std::ostream &, const IncrementIFS &);

}  // namespace ifs

#endif  // IFS_MODEL_IFSINCREMENT_H_
