#ifndef IFS_CHANGEOFVARIABLE_H_
#define IFS_CHANGEOFVARIABLE_H_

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
/// ChangeOfVariable matrix.

class ChangeOfVariable : public oops::GenericMatrix<IfsTraits>,
                         private util::ObjectCounter<ChangeOfVariable> {

 public:
  static const std::string classname() {return "ifs::ChangeOfVariable";}

  ChangeOfVariable(const eckit::Configuration &);
  ~ChangeOfVariable();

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

#endif  // IFS_CHANGEOFVARIABLE_H_
