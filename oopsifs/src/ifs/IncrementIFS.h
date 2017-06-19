#ifndef IFS_IFSINCREMENT_H_
#define IFS_IFSINCREMENT_H_

#include <string>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "ifs/FieldsIFS.h"
#include "oops/base/GeneralizedDepartures.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"
#include "util/dot_product.h"

namespace eckit {
  class Configuration;
}

namespace ifs {
  class GeometryIFS;
  class GomsIFS;
  class LocationsIFS;
  class ModelBiasIncrement;
  class StateIFS;
  class VariablesIFS;
  class ModelIFS;

/// Increment Class: Difference between two states
/*!
 *  Some fields that are present in a State may not be present in
 *  an Increment. The Increment contains everything that is needed by
 *  the tangent-linear and adjoint models
 */

// -----------------------------------------------------------------------------

class IncrementIFS : public oops::GeneralizedDepartures,
                     private util::ObjectCounter<IncrementIFS> {
 public:
  static const std::string classname() {return "ifs::IncrementIFS";}

/// Constructor, destructor
  IncrementIFS(const GeometryIFS &, const VariablesIFS &, const util::DateTime &, ModelIFS & );
  IncrementIFS(const GeometryIFS &, const VariablesIFS &, const util::DateTime &);
  //  IncrementIFS(const GeometryIFS &, const IncrementIFS &);
  IncrementIFS(const GeometryIFS &, IncrementIFS &); // removal of const, try to put back later
  IncrementIFS(const IncrementIFS &, const bool);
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

/// Interpolate to observation location
  void interpolateTL(const LocationsIFS &, GomsIFS &) const;
  void interpolateAD(const LocationsIFS &, const GomsIFS &);

/// I/O and diagnostics
  void read(const eckit::Configuration &);
  void write(const eckit::Configuration &) const;
  util::DateTime & validTime() {return time_;}
  const util::DateTime & validTime() const {return time_;}
  util::DateTime & refTime() {return reftime_;}
  const util::DateTime & refTime() const {return reftime_;}
  void updateTime(const util::Duration & dt) {time_ += dt;}
  friend std::ostream & operator<< (std::ostream & os, const IncrementIFS & inc) {
    inc.print(os); return os;
  }
  double norm () const {return fields_.norm();}

/// Access to data
  const FieldsIFS & getFields() const {return fields_;}
  FieldsIFS & getFields_nonconst() {return fields_;}
  const int & toFortran() const {return fields_.toFortran();}
  boost::shared_ptr<const GeometryIFS> geometry() const {
    return fields_.geometry();
  }
  
  LinearModelIFS & model() {
    return (fields_.linmodel());
  }
  const LinearModelIFS & model() const {
    return (fields_.linmodel());
  }
  /*
  boost::shared_ptr<ModelIFS> model() {
    return fields_.model();
  }
  */

  void accumul(const double &, const StateIFS &);

 private:
  void print(std::ostream &) const;
  VariablesIFS vars_;
  FieldsIFS fields_;
  util::DateTime reftime_;
  util::DateTime time_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_IFSINCREMENT_H_
