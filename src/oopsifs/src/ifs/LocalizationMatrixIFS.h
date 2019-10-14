#ifndef IFS_LOCALIZATIONMATRIXIFS_H_
#define IFS_LOCALIZATIONMATRIXIFS_H_

#include <boost/noncopyable.hpp>

#include "ifs/IfsFortran.h"
#include "util/ObjectCounter.h"

// Forward declarations
namespace eckit {
  class Configuration;
}

namespace ifs {
  class GeometryIFS;
  class IncrementIFS;
  class IncrEnsCtlVecIFS;

/// Localization matrix for IFS model.

// -----------------------------------------------------------------------------

class LocalizationMatrixIFS : private boost::noncopyable,
                              private util::ObjectCounter<LocalizationMatrixIFS> {
 public:
  static const std::string classname() {return "ifs::LocalizationMatrixIFS";}

  LocalizationMatrixIFS(const GeometryIFS &, const eckit::Configuration &);
  ~LocalizationMatrixIFS();
  void multiply(IncrementIFS &) const;
  void multiplySqrt(const IncrEnsCtlVecIFS &, IncrementIFS &) const {}
  void multiplySqrtTrans(const IncrementIFS &, IncrEnsCtlVecIFS &) const {}

  friend std::ostream & operator<< (std::ostream & os, const LocalizationMatrixIFS & cov) {
    cov.print(os); return os;
  }

 private:
  void print(std::ostream &) const;
  F90locali  ftnSelf_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_LOCALIZATIONMATRIXIFS_H_
