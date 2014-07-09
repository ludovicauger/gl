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

#ifndef OOPS_ASSIMILATION_ROTMAT_H_
#define OOPS_ASSIMILATION_ROTMAT_H_

#include <cmath>

namespace oops {

/*! \file rotmat.h
 * \brief Compute the Givens rotation matrix parameters 
*/

void rotmat(const double & a, const double & b,
            double & c, double & s) {
  if (b == 0.0) {
    c = 1.0;
    s = 0.0;
  } else if (std::abs(b) > std::abs(a)) {
      double temp = a/b;
      s = 1.0/sqrt(1.0 + temp*temp);
      c = temp*s;
  } else {
      double temp = b/a;
      c = 1.0/sqrt(1.0 + temp*temp);
      s = temp*c;
  }
}

}  // namespace oops

#endif  // OOPS_ASSIMILATION_ROTMAT_H_
