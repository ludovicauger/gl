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

#ifndef IFS_MODEL_LOCALIZATIONMATRIXIFS_H_
#define IFS_MODEL_LOCALIZATIONMATRIXIFS_H_

#include <boost/noncopyable.hpp>

#include "model/IfsFortran.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace oops {
  class Geometry;
}

namespace util {
  class Config;
}

namespace ifs {
  class IncrementIFS;

/// Localization matrix for IFS model.

// -----------------------------------------------------------------------------

class LocalizationMatrixIFS : private boost::noncopyable,
                              private util::ObjectCounter<LocalizationMatrixIFS> {
 public:
  static const std::string classname() {return "ifs::LocalizationMatrixIFS";}

  LocalizationMatrixIFS(const oops::Geometry &, const util::Config &);
  ~LocalizationMatrixIFS();
  void multiply(IncrementIFS &) const;

 private:
  F90bmat * ftnSelf_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_MODEL_LOCALIZATIONMATRIXIFS_H_
