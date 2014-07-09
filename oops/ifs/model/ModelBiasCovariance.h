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

#ifndef IFS_MODEL_MODELBIASCOVARIANCE_H_
#define IFS_MODEL_MODELBIASCOVARIANCE_H_

namespace util {
  class Config;
}

namespace ifs {
  class ModelBias;
  class ModelBiasIncrement;
  class GeometryIFS;

// -----------------------------------------------------------------------------

class ModelBiasCovariance {
 public:
/// Constructor, destructor
  ModelBiasCovariance(const util::Config &, const GeometryIFS &) {}
  ~ModelBiasCovariance() {}

/// Linear algebra operators
  void linearize(const ModelBias &, const GeometryIFS &) {}
  void multiply(const ModelBiasIncrement &, ModelBiasIncrement) const {}
  void invMult(const ModelBiasIncrement &, ModelBiasIncrement) const {}
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_MODEL_MODELBIASCOVARIANCE_H_
