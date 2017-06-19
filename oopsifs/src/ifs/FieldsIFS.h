#ifndef IFS_IFSFIELDS_H_
#define IFS_IFSFIELDS_H_

#include <string>

#include <boost/shared_ptr.hpp>

#include "ifs/GeometryIFS.h"
#include "ifs/VariablesIFS.h"
#include "ifs/ModelIFS.h"
#include "ifs/LinearModelIFS.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace eckit {
  class Configuration;
}

namespace ifs {
  class GomsIFS;
  class LocationsIFS;
  class ModelIFS;

/// FieldsIFS class to handle a set of IFS fields.

class FieldsIFS : private util::ObjectCounter<FieldsIFS> {
 public:
  static const std::string classname() {return "ifs::FieldsIFS";}

// Constructors and basic operators
  FieldsIFS(const GeometryIFS &, const VariablesIFS &,  const ModelIFS &);
  FieldsIFS(const GeometryIFS &, const VariablesIFS &,  const LinearModelIFS &);
  FieldsIFS(const GeometryIFS &, const VariablesIFS &);
  FieldsIFS(const FieldsIFS &, const bool copyFields = true);
  ~FieldsIFS();

  FieldsIFS & operator=(const FieldsIFS &);
  FieldsIFS & operator+=(const FieldsIFS &);
  FieldsIFS & operator-=(const FieldsIFS &);
  FieldsIFS & operator*=(const double &);
  void zero();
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
  //void setModel(const int ) const ; 
  void setModel(const ModelIFS & ) ; 
  void setModel(const LinearModelIFS & ) ; 
  void read(const eckit::Configuration &, util::DateTime &, util::Duration &);
  void write(const eckit::Configuration &, const util::DateTime &, const util::Duration &) const;
  double norm() const;
  friend std::ostream & operator<< (std::ostream & os, const FieldsIFS & fld) {
    fld.print(os); return os;
  }

  const int & toFortran() const {return flds_;}
  boost::shared_ptr<const GeometryIFS> geometry() const {return geom_;}
  //  ModelIFS * model() {return model_;}
  //boost::shared_ptr<ModelIFS> model() {return model_;}
  ModelIFS & model() {return *model_;}
  const ModelIFS & model() const {return *model_;}
  LinearModelIFS & linmodel() {return *linmodel_;}
  const LinearModelIFS & linmodel() const {return *linmodel_;}

 private:
  void print(std::ostream &) const;
  int flds_;
  boost::shared_ptr<const GeometryIFS> geom_;
  boost::shared_ptr<const VariablesIFS> vars_;
  //ModelIFS * model_;
//  boost::shared_ptr<ModelIFS> model_;
  boost::scoped_ptr<ModelIFS> model_;
  boost::scoped_ptr<LinearModelIFS> linmodel_;  // very ugly to have both model and linearmodel; if it works, clean up later

};

std::ostream & operator<< (std::ostream &, const FieldsIFS &);

}  // namespace ifs
#endif  // IFS_IFSFIELDS_H_
