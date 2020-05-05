#ifndef IFS_INSTANTIATEIFSMATRICESFACTORY_H_
#define IFS_INSTANTIATEIFSMATRICESFACTORY_H_

#include "oops/interface/GenericMatrix.h"

#include "ifs/IfsTraits.h"
#include "ifs/NormMatrix.h"
#include "ifs/ChangeOfVariable.h"
#include "ifs/VerticalProfileMultiplier.h"

typedef ifs::IfsTraits  IFS;

namespace ifs {
// -----------------------------------------------------------------------------

void instantiateIFSMatricesFactory() {
  static oops::GenericMatrixMaker<IFS, ChangeOfVariable> makerCOVIFS_("change_of_variable");
  static oops::GenericMatrixMaker<IFS, VerticalProfileMultiplier> makerVPMIFS_("vertical_profile_multiplier");
  static oops::GenericMatrixMaker<IFS, NormMatrix> makerNMIFS_("norm_matrix");
}

// -----------------------------------------------------------------------------
}  // namespace ifs

#endif  // IFS_INSTANTIATEIFSMATRICESFACTORY_H_
