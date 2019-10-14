#ifndef IFS_OBSBIASINCREMENT_H_
#define IFS_OBSBIASINCREMENT_H_

#include <iostream>

#include "ifs/IfsFortran.h"

namespace eckit {
  class Configuration;
}

namespace ifs {
  class ObsBias;

// -----------------------------------------------------------------------------

class ObsBiasIncrement {
 public:
/// Constructor, destructor
  explicit ObsBiasIncrement(const eckit::Configuration &);
  ObsBiasIncrement(const ObsBiasIncrement &, const bool copy = true);
  ObsBiasIncrement(const ObsBiasIncrement &, const eckit::Configuration &);
  ~ObsBiasIncrement(); 

/// Linear algebra operators
  void diff(const ObsBias &, const ObsBias &);
  void zero();
  ObsBiasIncrement & operator=(const ObsBiasIncrement &);
  ObsBiasIncrement & operator+=(const ObsBiasIncrement &);
  ObsBiasIncrement & operator-=(const ObsBiasIncrement &);
  ObsBiasIncrement & operator*=(const double);
  void axpy(const double, const ObsBiasIncrement &);
  double dot_product_with(const ObsBiasIncrement &) const;

/// I/O and diagnostics
  void read(const eckit::Configuration &) {}
  void write(const eckit::Configuration &) const; 
  double norm() const;
  friend std::ostream & operator<< (std::ostream & os, const ObsBiasIncrement & inc) {
    inc.print(os); return os;
  }

  F90obias_inc toFortran() {return f90binc_;}
  const F90obias_inc toFortran() const {return f90binc_;}
  const F90obias_inc toFortran2() const {return f90binc2_;}

 private:
  void print(std::ostream &) const;
  F90obias_inc f90binc_;
  F90obias_inc f90binc2_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_OBSBIASINCREMENT_H_
