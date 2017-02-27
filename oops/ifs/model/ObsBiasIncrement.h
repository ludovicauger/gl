/*
* Copyright 2011 ECMWF
* 
* This software was developed at ECMWF for evaluation
* and may be used for academic and research purposes only.
* The software is provided as is without any warranty.
* 
* This software can be used, copied and modified but not
* redistributed or sold. This notice must be reproduced
* on each copy made.
*/

#ifndef IFS_MODEL_OBSBIASINCREMENT_H_
#define IFS_MODEL_OBSBIASINCREMENT_H_

#include <iostream>

namespace util {
  class Config;
}

namespace ifs {
  class ObsBias;
  class ObsBiasCovariance;

// -----------------------------------------------------------------------------

class ObsBiasIncrement {
 public:
/// Constructor, destructor
  explicit ObsBiasIncrement();
  explicit ObsBiasIncrement(const ObsBiasCovariance &);
  ObsBiasIncrement(const ObsBiasIncrement &, const bool copy = true);
  ObsBiasIncrement(const ObsBiasIncrement &, const util::Config &);
  ~ObsBiasIncrement() {}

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
  void read(const util::Config &) {}
  void write(const util::Config &) const {}
  friend std::ostream & operator<< (std::ostream &, const ObsBiasIncrement &);
};

// -----------------------------------------------------------------------------

std::ostream & operator<< (std::ostream &, const ObsBiasIncrement &);

}  // namespace ifs

#endif  // IFS_MODEL_OBSBIASINCREMENT_H_
