/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef IFS_INCRENSCTLVECIFS_H_
#define IFS_INCRENSCTLVECIFS_H_

#include <ostream>
#include <string>

#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"
#include "util/Printable.h"
#include "util/dot_product.h"

namespace eckit {
  class Configuration;
}

namespace ifs {
  class LocalizationMatrixIFS;
  class GeometryIFS;

/// IncrEnsCtlVecIFS Class: control verctor corresponding to the increment (augmented part)
/*!
 * To be added..
 */

// -----------------------------------------------------------------------------

class IncrEnsCtlVecIFS : public util::Printable,
                        private util::ObjectCounter<IncrEnsCtlVecIFS> {
 public:
  static const std::string classname() {return "ifs::IncrEnsCtlVecIFS";}

/// Constructor, destructor
  IncrEnsCtlVecIFS();  
  IncrEnsCtlVecIFS(const GeometryIFS &, const LocalizationMatrixIFS &);  
  IncrEnsCtlVecIFS(const GeometryIFS &, const LocalizationMatrixIFS &, const IncrEnsCtlVecIFS &);  
  IncrEnsCtlVecIFS(const IncrEnsCtlVecIFS &, const bool);
  virtual ~IncrEnsCtlVecIFS();

/// Basic operators
  void zero();
  //void zero(const util::DateTime &);
  IncrEnsCtlVecIFS & operator =(const IncrEnsCtlVecIFS &);
  IncrEnsCtlVecIFS & operator+=(const IncrEnsCtlVecIFS &);
  IncrEnsCtlVecIFS & operator-=(const IncrEnsCtlVecIFS &);
  IncrEnsCtlVecIFS & operator*=(const double &);
  void axpy(const double &, const IncrEnsCtlVecIFS &, const bool check = true);
  double dot_product_with(const IncrEnsCtlVecIFS &) const;
  //  void schur_product_with(const IncrEnsCtlVecIFS &);
  void random();

/// I/O and diagnostics
  void read(const eckit::Configuration &);
  void write(const eckit::Configuration &) const; 
  double norm() const;

/// Access to ctlvec
  int & toFortran() {return ctlvec_;}
  const int & toFortran() const {return ctlvec_;}

/// Data
 private:
  void print(std::ostream &) const;
  int ctlvec_;
};
// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_INCRENSCTLVECQG_H_
