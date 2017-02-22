#ifndef IFS_RUNIFS_H_
#define IFS_RUNIFS_H_

#include "oops/runs/Run.h"
#include "ifs/GeometryIFS.h"
#include "ifs/ModelIFS.h"
#include "ifs/FieldsIFS.h"
#include "ifs/VariablesIFS.h"

namespace ifs {


/*!
 *  RunIFS encapsulates one IFS OOPS run.
 */

// -----------------------------------------------------------------------------

class RunTestIFS : public oops::Run {

/*
  GeometryIFS geom_init_;
  ModelIFS model_init_;
  FieldsIFS fields_init_;
  VariablesIFS variables_init_;
*/

 public:
  RunTestIFS(int, char **);
  ~RunTestIFS();
};

// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_RUNIFS_H_
