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

#ifndef IFS_MODEL_MODELBIAS_H_
#define IFS_MODEL_MODELBIAS_H_

#include <iostream>
#include <string>

#include "util/ObjectCounter.h"

namespace util {
  class Config;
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

class ModelBias : private util::ObjectCounter<ModelBias> {
 public:
  static const std::string classname() {return "ifs::ModelBias";}

  ModelBias(const util::Config &, const GeometryIFS &) {}
  ModelBias(const ModelBias &, const GeometryIFS &) {}
  explicit ModelBias(const ModelBias &, const bool copy = true) {}
  ~ModelBias() {}

  ModelBias & operator+=(const ModelBiasIncrement &) {return *this;}

/// I/O and diagnostics
  void read(const util::Config &) {}
  void write(const util::Config &) const {}
  friend std::ostream & operator<<(std::ostream &, const ModelBias &);
};

// -----------------------------------------------------------------------------

std::ostream & operator<< (std::ostream &, const ModelBias &);

}  // namespace ifs

#endif  // IFS_MODEL_MODELBIAS_H_
