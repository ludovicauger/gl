/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef IFS_OBSBIASVECIFS_H_
#define IFS_OBSBIASVECIFS_H_

#include <ostream>
#include <string>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

//#include "ifs/GenericCtlVecIFS.h"

#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"
#include "util/Printable.h"
#include "util/dot_product.h"

namespace eckit {
  class Configuration;
}

namespace ifs {
  class ObsBiasCovariance;

/// ObsBiasCtlVec Class: control verctor corresponding to the increment (modelled part)
/*!
 * To be added..
 */

// -----------------------------------------------------------------------------

class ObsBiasCtlVec : public util::Printable,
                        private util::ObjectCounter<ObsBiasCtlVec> {
 public:
  static const std::string classname() {return "ifs::ObsBiasCtlVec";}

/// Constructor, destructor
  ObsBiasCtlVec();  
  ObsBiasCtlVec(const ObsBiasCovariance &);
  ObsBiasCtlVec(const ObsBiasCovariance &, const ObsBiasCtlVec &);
  ObsBiasCtlVec(const ObsBiasCtlVec &, const bool=true);
  virtual ~ObsBiasCtlVec();

/// Basic operators
  void zero();
  //void zero(const util::DateTime &);
  ObsBiasCtlVec & operator =(const ObsBiasCtlVec &);
  ObsBiasCtlVec & operator+=(const ObsBiasCtlVec &);
  ObsBiasCtlVec & operator-=(const ObsBiasCtlVec &);
  ObsBiasCtlVec & operator*=(const double &);
  void axpy(const double &, const ObsBiasCtlVec &, const bool check = true);
  double dot_product_with(const ObsBiasCtlVec &) const;
  //  void schur_product_with(const ObsBiasCtlVec &);
  void random();

/// I/O and diagnostics
//  void read(const eckit::Configuration &);
//  void write(const eckit::Configuration &) const;
  double norm() const;

/// Access to ctlvec
  int & toFortran() {return ctlvec_;}
  const int & toFortran() const {return ctlvec_;}
  const int & toFortran2() const {return ctlvec2_;}

/// Data
 private:
  void print(std::ostream &) const;
  int ctlvec_;
  int ctlvec2_;
};
// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_OBSBIASVECQG_H_
