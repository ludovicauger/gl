/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef IFS_INCRMODCTLVECIFS_H_
#define IFS_INCRMODCTLVECIFS_H_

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
  class ErrorCovariance3D;
  class GeometryIFS;

/// IncrModCtlVecIFS Class: control verctor corresponding to the increment (modelled part)
/*!
 * To be added..
 */

// -----------------------------------------------------------------------------

class IncrModCtlVecIFS : public util::Printable,
                        private util::ObjectCounter<IncrModCtlVecIFS> {
 public:
  static const std::string classname() {return "ifs::IncrModCtlVecIFS";}

/// Constructor, destructor
  IncrModCtlVecIFS();  
  IncrModCtlVecIFS(const GeometryIFS &, const ErrorCovariance3D &);
  IncrModCtlVecIFS(const GeometryIFS &, const ErrorCovariance3D &, const IncrModCtlVecIFS &);
  IncrModCtlVecIFS(const IncrModCtlVecIFS &, const bool=true);
  virtual ~IncrModCtlVecIFS();

/// Basic operators
  void zero();
  //void zero(const util::DateTime &);
  IncrModCtlVecIFS & operator =(const IncrModCtlVecIFS &);
  IncrModCtlVecIFS & operator+=(const IncrModCtlVecIFS &);
  IncrModCtlVecIFS & operator-=(const IncrModCtlVecIFS &);
  IncrModCtlVecIFS & operator*=(const double &);
  void axpy(const double &, const IncrModCtlVecIFS &, const bool check = true);
  double dot_product_with(const IncrModCtlVecIFS &) const;
  //  void schur_product_with(const IncrModCtlVecIFS &);
  void random();

/// I/O and diagnostics
//  void read(const eckit::Configuration &);
//  void write(const eckit::Configuration &) const;
  double norm() const;

/// Access to ctlvec
  int & toFortran() {return ctlvec_;}
  const int & toFortran() const {return ctlvec_;}

/// Data
 private:
  void print(std::ostream &) const;
  int ctlvec_;
  const GeometryIFS & resol_;
  const ErrorCovariance3D & covar_;
};
// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_INCRMODCTLVECQG_H_
