#ifndef IFS_OBSBIASCOVARIANCE_H_
#define IFS_OBSBIASCOVARIANCE_H_

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "eckit/config/LocalConfiguration.h"
#include "util/ObjectCounter.h"
#include "ifs/IfsFortran.h"

namespace ifs {
  class ObsBias;
  class ObsBiasIncrement;
  class ObsBiasCtlVec;
// -----------------------------------------------------------------------------

class ObsBiasCovariance : private boost::noncopyable,
                          private util::ObjectCounter<ObsBiasCovariance> {
 public:
  static const std::string classname() {return "ifs::ObsBiasCovariance";}

/// Constructor, destructor
  explicit ObsBiasCovariance(const eckit::Configuration &);
  ~ObsBiasCovariance();

/// Linear algebra operators
  void linearize(const ObsBias &); 
  void multiply(const ObsBiasIncrement &, ObsBiasIncrement &) const;
  void inverseMultiply(const ObsBiasIncrement &, ObsBiasIncrement &) const;
  void multiplySqrt(const ObsBiasCtlVec &,ObsBiasIncrement &) const;
  void multiplySqrtTrans(const ObsBiasIncrement &,ObsBiasCtlVec &) const;
  void randomize(ObsBiasIncrement &) const;
  void update(const ObsBias &, const eckit::Configuration &);

  const eckit::Configuration & config() const {return *conf_;}

  friend std::ostream & operator<< (std::ostream & os, const ObsBiasCovariance & cov) {
    cov.print(os); return os;
  }
  F90obias_cov & toFortran() {return f90obias_cov_;}
  const F90obias_cov &  toFortran() const {return f90obias_cov_;}
  const F90obias_cov &  toFortran2() const {return f90obias_cov2_;}

 private:
  void print(std::ostream &) const;
  boost::scoped_ptr<eckit::LocalConfiguration> conf_;
  F90obias_cov  f90obias_cov_;
  F90obias_cov  f90obias_cov2_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_OBSBIASCOVARIANCE_H_
