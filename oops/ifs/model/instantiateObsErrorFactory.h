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

#ifndef IFS_MODEL_INSTANTIATEOBSERRORFACTORY_H_
#define IFS_MODEL_INSTANTIATEOBSERRORFACTORY_H_

#include "model/IfsTraits.h"
#include "model/AllObsCovariance.h"
#include "oops/base/ObsErrorBase.h"

typedef ifs::IfsTraits  IFS;

namespace ifs {
// -----------------------------------------------------------------------------

void instantiateObsErrorFactory() {
  static oops::ObsErrorMaker<IFS, AllObsCovariance> makerObsErrIFS_("AllObsError");
}

// -----------------------------------------------------------------------------
}  // namespace ifs

#endif  // IFS_MODEL_INSTANTIATEOBSERRORFACTORY_H_
