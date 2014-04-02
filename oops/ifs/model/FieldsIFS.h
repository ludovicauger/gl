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

#ifndef IFS_MODEL_IFSFIELDS_H_
#define IFS_MODEL_IFSFIELDS_H_

#include <string>

#include <boost/shared_ptr.hpp>

#include "model/GeometryIFS.h"
#include "model/VariablesIFS.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace util {
  class Config;
}

namespace ifs {
  class GomsIFS;
  class LocationsIFS;

/// FieldsIFS class to handle a set of IFS fields.

class FieldsIFS : private util::ObjectCounter<FieldsIFS> {
 public:
  static const std::string classname() {return "ifs::FieldsIFS";}

// Constructors and basic operators
  FieldsIFS(const GeometryIFS &, const VariablesIFS &, const util::DateTime &);
  FieldsIFS(const FieldsIFS &, const bool copyFields = true);
  ~FieldsIFS();

  FieldsIFS & operator=(const FieldsIFS &);
  FieldsIFS & operator+=(const FieldsIFS &);
  FieldsIFS & operator-=(const FieldsIFS &);
  FieldsIFS & operator*=(const double &);
  void zero(const util::Duration & shift = util::Duration(0) );
  void axpy(const double &, const FieldsIFS &);
  double dot_product_with(const FieldsIFS &) const;
  void schur_product_with(const FieldsIFS &);

// Interpolate to given location
  void interpolate(const LocationsIFS &, GomsIFS &) const;
  void interpolateTL(const LocationsIFS &, GomsIFS &) const;
  void interpolateAD(const LocationsIFS &, const GomsIFS &);

// Interpolate full fields
  void changeResolution(const FieldsIFS &);
  void add(const FieldsIFS &);
  void diff(const FieldsIFS &, const FieldsIFS &);

// Utilities
  void read(const util::Config &);
  void write(const util::Config &) const;
  friend std::ostream & operator<< (std::ostream &, const FieldsIFS &);

  const util::DateTime time() const {return time_;}
  void timeUpdate(const util::Duration dt) {time_ += dt;}

  F90flds ** toFortran() {return &flds_;}
  const F90flds * const * toFortran() const {return &flds_;}

 private:
  F90flds * flds_;
  boost::shared_ptr<const GeometryIFS> geom_;
  boost::shared_ptr<const VariablesIFS> vars_;
  util::DateTime time_;
};

std::ostream & operator<< (std::ostream &, const FieldsIFS &);

}  // namespace ifs
#endif  // IFS_MODEL_IFSFIELDS_H_
