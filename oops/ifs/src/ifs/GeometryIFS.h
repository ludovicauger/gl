#ifndef IFS_GEOMETRYIFS_H_
#define IFS_GEOMETRYIFS_H_

#include <string>
#include <boost/noncopyable.hpp>
#include <boost/shared_ptr.hpp>

#include "ifs/IfsFortran.h"
#include "eckit/config/Configuration.h"
#include "util/ObjectCounter.h"

namespace ifs {

// -----------------------------------------------------------------------------

/// GeometryIFS handles geometry for IFS model.

class GeometryF90 : private boost::noncopyable,
                    private util::ObjectCounter<GeometryF90> {
 public:
  static const std::string classname() {return "ifs::GeometryF90";}

  explicit GeometryF90(const eckit::Configuration & conf) {
    const eckit::Configuration * configc = &conf;
    ifs_geo_setup_f90(&f90geom_, &configc);
  }

  ~GeometryF90() {
    ifs_geo_delete_f90(&f90geom_);
  }

  void print(std::ostream & os) const {
    os << "GeometryIFS should print something here.";
  }

  const F90geom * const * toFortran() const {return &f90geom_;}
 private:
  F90geom * f90geom_;
};

// -----------------------------------------------------------------------------

class GeometryIFS : private util::ObjectCounter<GeometryIFS> {
 public:
  static const std::string classname() {return "ifs::GeometryIFS";}

  explicit GeometryIFS(const eckit::Configuration & conf): geom_(new GeometryF90(conf)) {}
  GeometryIFS(const GeometryIFS & other): geom_(other.geom_) {}
  ~GeometryIFS() {}

  const F90geom * const * toFortran() const {return geom_->toFortran();}

  friend std::ostream & operator<< (std::ostream & os, const GeometryIFS & res) {
    res.geom_->print(os); return os;
  }

 private:
  boost::shared_ptr<const GeometryF90> geom_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_GEOMETRYIFS_H_
