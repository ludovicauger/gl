#ifndef IFS_VERTICALPROFILEMULTIPLIER_H_
#define IFS_VERTICALPROFILEMULTIPLIER_H_

#include "ifs/IfsFortran.h"
#include "ifs/IfsTraits.h"
#include "oops/interface/GenericMatrix.h"
#include "util/ObjectCounter.h"

namespace eckit {
  class Configuration;
}

namespace ifs {
class IncrementIFS;
class StateIFS;

// -----------------------------------------------------------------------------
/// VerticalProfileMultiplier matrix.

class VerticalProfileMultiplier : public oops::GenericMatrix<IfsTraits>,
                         private util::ObjectCounter<VerticalProfileMultiplier> {

 public:
  static const std::string classname() {return "ifs::VerticalProfileMultiplier";}

  VerticalProfileMultiplier(const eckit::Configuration &);
  ~VerticalProfileMultiplier();

  void multiply(StateIFS &) const;

  void multiply(IncrementIFS &) const;
  void inverseMultiply(IncrementIFS &) const;
  void transposeInverseMultiply(IncrementIFS &) const;

 private:
  void print(std::ostream &) const;

  F90genmat self_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_VERTICALPROFILEMULTIPLIER_H_
