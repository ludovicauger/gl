#ifndef IFS_RUNIFS_H_
#define IFS_RUNIFS_H_

#include "oops/runs/Run.h"

namespace ifs {

/*!
 *  RunIFS encapsulates one IFS OOPS run.
 */

// -----------------------------------------------------------------------------

class RunIFS : public oops::Run {
 public:
  RunIFS(int, char **);
  ~RunIFS();
};

// -----------------------------------------------------------------------------

}  // namespace ifs
#endif  // IFS_RUNIFS_H_
