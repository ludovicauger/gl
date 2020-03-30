#ifndef IFS_NORMMATRIX_H_
#define IFS_NORMMATRIX_H_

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
/// NormMatrix matrix.

class NormMatrix: public oops::GenericMatrix<IfsTraits>,
    private util::ObjectCounter<NormMatrix> {

public:
  static const std::string classname() {
    return "ifs::NormMatrix";
  }

  NormMatrix(const eckit::Configuration &);
  ~NormMatrix();

  void multiply(StateIFS &) const;

  void multiply(IncrementIFS &) const;
  void inverseMultiply(IncrementIFS &) const {}
  void transposeInverseMultiply(IncrementIFS &) const {}

private:
  void print(std::ostream &) const;

  F90genmat self_;
};

// -----------------------------------------------------------------------------

}// namespace ifs

#endif  // IFS_NORMMATRIX_H_
