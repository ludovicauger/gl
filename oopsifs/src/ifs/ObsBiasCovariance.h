#ifndef IFS_OBSBIASCOVARIANCE_H_
#define IFS_OBSBIASCOVARIANCE_H_

#include <boost/noncopyable.hpp>

#include "eckit/config/LocalConfiguration.h"
#include "util/ObjectCounter.h"
#include "ifs/IfsFortran.h"

namespace ifs {
  class ObsBias;
  class ObsBiasIncrement;

// -----------------------------------------------------------------------------

class ObsBiasCovariance : private boost::noncopyable,
                          private util::ObjectCounter<ObsBiasCovariance> {
 public:
  static const std::string classname() {return "ifs::ObsBiasCovariance";}

/// Constructor, destructor
  explicit ObsBiasCovariance(const eckit::Configuration &);
  ~ObsBiasCovariance() {}

/// Linear algebra operators
  void linearize(const ObsBias &) { }; 
  void multiply(const ObsBiasIncrement &, ObsBiasIncrement &) const;
  void inverseMultiply(const ObsBiasIncrement &, ObsBiasIncrement &) const;
  void randomize(ObsBiasIncrement &) const;

  const eckit::Configuration & config() const {return conf_;}

  friend std::ostream & operator<< (std::ostream & os, const ObsBiasCovariance & cov) {
    cov.print(os); return os;
  }

 private:
  void print(std::ostream &) const;
  const eckit::LocalConfiguration conf_;
  //F90obias * ftnSelf_; 
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_OBSBIASCOVARIANCE_H_
