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

#ifndef IFS_MODEL_IFSGOMS_H_
#define IFS_MODEL_IFSGOMS_H_

#include <string>

#include "model/IfsFortran.h"
#include "util/Config.h"
#include "util/ObjectCounter.h"

namespace ifs {

/// GomsIFS class to handle local model values.

class GomsIFS : private util::ObjectCounter<GomsIFS> {
 public:
  static const std::string classname() {return "ifs::GomsIFS";}

  explicit GomsIFS(const bool linear) {
    int ii = 0;
    if (linear) ii = 1;
    ifs_gom_create_f90(&goms_, ii);
  }
  ~GomsIFS() {ifs_gom_delete_f90(&goms_);}

  void zero() {ifs_gom_zero_f90(&goms_);}
  double dot_product_with(const GomsIFS & other) const {
    double zz;
    ifs_gom_dotprod_f90(&goms_, other.toFortran(), zz);
    return zz;
  }

  F90goms ** toFortran() {return &goms_;}
  const F90goms * const * toFortran() const {return &goms_;}

 private:
  F90goms * goms_;
};

}   // namespace ifs
#endif  // IFS_MODEL_IFSGOMS_H_
