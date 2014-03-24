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

#ifndef OOPS_BASE_INSTANTIATEOBSERRORFACTORY_H_
#define OOPS_BASE_INSTANTIATEOBSERRORFACTORY_H_

#include "oops/base/ObsErrorBase.h"
#include "oops/base/ObsErrorDiag.h"

namespace oops {

template <typename MODEL> void instantiateObsErrorFactory() {
  static ObsErrorMaker<MODEL, ObsErrorDiag<MODEL> > makerDiag_("diagonal");
}

}  // namespace oops

#endif  // OOPS_BASE_INSTANTIATEOBSERRORFACTORY_H_
