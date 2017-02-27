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

#ifndef IFS_MODEL_MODELBIASINCREMENT_H_
#define IFS_MODEL_MODELBIASINCREMENT_H_

#include <iostream>

namespace util {
  class Config;
}

namespace ifs {
  class ModelBias;
  class ModelBiasCovariance;

// -----------------------------------------------------------------------------

class ModelBiasIncrement {
 public:
/// Constructor, destructor
//  explicit ModelBiasIncrement(const oops::JbModelAux_ &) {}
  explicit ModelBiasIncrement(const bool) {}
  explicit ModelBiasIncrement(const ModelBiasCovariance &) {}
  ModelBiasIncrement(const ModelBiasIncrement &, const bool copy = true) {}
  ModelBiasIncrement(const ModelBiasIncrement &, const util::Config &) {}
  ~ModelBiasIncrement() {}

/// Linear algebra operators
  void diff(const ModelBias &, const ModelBias &) {}
  void zero() {}
  ModelBiasIncrement & operator=(const ModelBiasIncrement &) {return *this;}
  ModelBiasIncrement & operator+=(const ModelBiasIncrement &) {return *this;}
  ModelBiasIncrement & operator-=(const ModelBiasIncrement &) {return *this;}
  ModelBiasIncrement & operator*=(const double) {return *this;}
  void axpy(const double, const ModelBiasIncrement &) {}
  double dot_product_with(const ModelBiasIncrement &) const {return 0.0;}

/// I/O and diagnostics
  void read(const util::Config &) {}
  void write(const util::Config &) const {}
  friend std::ostream & operator<< (std::ostream &, const ModelBiasIncrement &);
};

// -----------------------------------------------------------------------------

std::ostream & operator<< (std::ostream &, const ModelBiasIncrement &);

}  // namespace ifs

#endif  // IFS_MODEL_MODELBIASINCREMENT_H_
