#ifndef IFS_MODELBIASCOVARIANCE_H_
#define IFS_MODELBIASCOVARIANCE_H_

#include <boost/noncopyable.hpp>
#include "util/ObjectCounter.h"

#include "eckit/config/LocalConfiguration.h"

namespace ifs {
  class ModelBias;
  class ModelBiasIncrement;
  class GeometryIFS;

// -----------------------------------------------------------------------------

class ModelBiasCovariance: private boost::noncopyable,
                           private util::ObjectCounter<ModelBiasCovariance> {
 public:
   static const std::string classname() {return "ifs::ModelBiasCovariance";}

/// Constructor, destructor
  ModelBiasCovariance(const eckit::Configuration & conf, const GeometryIFS &): conf_(conf) {}
  ~ModelBiasCovariance() {}

/// Linear algebra operators
  void linearize(const ModelBias &, const GeometryIFS &) {}
  void multiply(const ModelBiasIncrement &, ModelBiasIncrement) const {}
  void inverseMultiply(const ModelBiasIncrement &, ModelBiasIncrement) const {}

  const eckit::Configuration & config() const {return conf_;}

  friend std::ostream & operator<< (std::ostream & os, const ModelBiasCovariance & cov) {
    cov.print(os); return os;
  }

 private:
  void print(std::ostream &) const {}
  const eckit::LocalConfiguration conf_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_MODELBIASCOVARIANCE_H_
