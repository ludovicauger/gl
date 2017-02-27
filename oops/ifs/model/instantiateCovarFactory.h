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

#ifndef IFS_MODEL_INSTANTIATECOVARFACTORY_H_
#define IFS_MODEL_INSTANTIATECOVARFACTORY_H_

#include "model/ErrorCovariance3D.h"
#include "model/IfsTraits.h"
#include "oops/base/ModelSpaceCovarianceBase.h"

typedef ifs::IfsTraits          IFS;

template class oops::CovarianceFactory<IFS>;

namespace ifs {
// -----------------------------------------------------------------------------

void instantiateCovarFactory() {
  static oops::CovarMaker<IFS, ErrorCovariance3D> makerCovIFS_("IFSError");
}

// -----------------------------------------------------------------------------
}  // namespace ifs

#endif  // IFS_MODEL_INSTANTIATECOVARFACTORY_H_
