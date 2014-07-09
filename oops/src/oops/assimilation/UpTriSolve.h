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

#ifndef OOPS_ASSIMILATION_UPTRISOLVE_H_
#define OOPS_ASSIMILATION_UPTRISOLVE_H_

#include <vector>

namespace oops {

/*! \file UpTriSolve.h
 * \brief Solves the upper triangular system y = H \ s
*/

void UpTriSolve(const std::vector <std::vector<double> > & H,
                const std::vector <double> & s, std::vector <double> & y,
                const int & dim) {
  // Backward solve H s = y
  for (int iiter = dim - 1; iiter >= 0; iiter--) {
    y[iiter] = s[iiter];
    for (int jiter = iiter + 1; jiter < dim; jiter++) {
      y[iiter] -= H[jiter][iiter] * y[jiter];
    }
    y[iiter] *= 1/H[iiter][iiter];
  }
}
}  // namespace oops

#endif  // OOPS_ASSIMILATION_UPTRISOLVE_H_
