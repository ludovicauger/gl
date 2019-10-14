#ifndef IFS_MODELBIAS_H_
#define IFS_MODELBIAS_H_

#include <iostream>
#include <string>
#include <boost/noncopyable.hpp>

#include "util/ObjectCounter.h"

namespace eckit {
  class Configuration;
}

namespace ifs {
  class GeometryIFS;
  class ModelBiasIncrement;

/// Model error for the IFS model.
/*!
 * This class is used to manipulate parameters of the model that
 * can be estimated in the assimilation. This includes model bias for
 * example but could be used for other parameters to be estimated.
 * This is sometimes referred to as augmented state or augmented
 * control variable in the litterature.
 * The augmented state is understood here as an augmented 4D state.
 */

// -----------------------------------------------------------------------------

class ModelBias : private boost::noncopyable,
                  private util::ObjectCounter<ModelBias> {
 public:
  static const std::string classname() {return "ifs::ModelBias";}

  ModelBias(const GeometryIFS &, const eckit::Configuration &) {}
  ModelBias(const GeometryIFS &, const ModelBias &) {}
  ModelBias(const ModelBias &, const bool) {}
  ~ModelBias() {}

  ModelBias & operator+=(const ModelBiasIncrement &) {return *this;}

/// I/O and diagnostics
  void read(const eckit::Configuration &) {}
  void write(const eckit::Configuration &) const {}
  double norm() const {return 0.0;}
  friend std::ostream & operator<< (std::ostream & os, const ModelBias & xx) {
    xx.print(os); return os;
  }

 private:
  void print(std::ostream &) const {}
};

// -----------------------------------------------------------------------------

std::ostream & operator<< (std::ostream &, const ModelBias &);

}  // namespace ifs

#endif  // IFS_MODELBIAS_H_
