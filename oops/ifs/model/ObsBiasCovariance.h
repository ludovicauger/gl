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

#ifndef IFS_MODEL_OBSBIASCOVARIANCE_H_
#define IFS_MODEL_OBSBIASCOVARIANCE_H_

namespace util {
  class Config;
}

namespace ifs {
  class ObsBias;
  class ObsBiasIncrement;

// -----------------------------------------------------------------------------

class ObsBiasCovariance {
 public:
/// Constructor, destructor
  explicit ObsBiasCovariance(const util::Config &);
  ~ObsBiasCovariance() {}

/// Linear algebra operators
  void linearize(const ObsBias &) {}
  void multiply(const ObsBiasIncrement &, ObsBiasIncrement &) const;
  void invMult(const ObsBiasIncrement &, ObsBiasIncrement &) const;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_MODEL_OBSBIASCOVARIANCE_H_
