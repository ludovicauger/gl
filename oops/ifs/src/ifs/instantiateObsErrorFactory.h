#ifndef IFS_INSTANTIATEOBSERRORFACTORY_H_
#define IFS_INSTANTIATEOBSERRORFACTORY_H_

#include "ifs/IfsTraits.h"
#include "ifs/AllObsCovariance.h"
#include "oops/interface/ObsErrorBase.h"

typedef ifs::IfsTraits  IFS;

namespace ifs {
// -----------------------------------------------------------------------------

void instantiateObsErrorFactory() {
  static oops::ObsErrorMaker<IFS, AllObsCovariance> makerObsErrIFS_("AllObsError");
}

// -----------------------------------------------------------------------------
}  // namespace ifs

#endif  // IFS_INSTANTIATEOBSERRORFACTORY_H_
