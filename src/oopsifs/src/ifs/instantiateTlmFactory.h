#ifndef IFS_INSTANTIATETLMFACTORY_H_
#define IFS_INSTANTIATETLMFACTORY_H_

#include "ifs/IfsTraits.h"
#include "ifs/LinearModelIFS.h"
#include "oops/interface/LinearModelBase.h"

typedef ifs::IfsTraits  IFS;

namespace ifs {
// -----------------------------------------------------------------------------

void instantiateTlmFactory() {
  static oops::LinearModelMaker<IFS, LinearModelIFS> makerObsErrIFS_("IfsTLM");
}

// -----------------------------------------------------------------------------
}  // namespace ifs

#endif  // IFS_INSTANTIATETLMFACTORY_H_
