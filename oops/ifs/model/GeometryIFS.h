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

#ifndef IFS_MODEL_GEOMETRYIFS_H_
#define IFS_MODEL_GEOMETRYIFS_H_

#include <string>
#include <boost/noncopyable.hpp>
#include <boost/shared_ptr.hpp>

#include "model/IfsFortran.h"
#include "util/Config.h"
#include "util/ObjectCounter.h"

namespace ifs {

// -----------------------------------------------------------------------------

/// GeometryIFS handles geometry for IFS model.

class GeometryF90 : private boost::noncopyable,
                    private util::ObjectCounter<GeometryF90> {
 public:
  static const std::string classname() {return "ifs::GeometryF90";}

  explicit GeometryF90(const util::Config & conf) {
    const util::Config * configc = &conf;
    ifs_geo_setup_f90(&f90geom_, &configc);
  }

  ~GeometryF90() {
    ifs_geo_delete_f90(&f90geom_);
  }

  const F90geom * const * toFortran() const {return &f90geom_;}
 private:
  F90geom * f90geom_;
};

// -----------------------------------------------------------------------------

class GeometryIFS {
 public:
  explicit GeometryIFS(const util::Config & conf): geom_(new GeometryF90(conf)) {}
  GeometryIFS(const GeometryIFS & other): geom_(other.geom_) {}
  ~GeometryIFS() {}

  const F90geom * const * toFortran() const {return geom_->toFortran();}

  friend std::ostream & operator<< (std::ostream &, const GeometryIFS &);

 private:
  boost::shared_ptr<const GeometryF90> geom_;
};

inline std::ostream & operator<< (std::ostream & outs, const GeometryIFS &) {
  outs << "GeometryF90 should print something here.";
  return outs;
}

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_MODEL_GEOMETRYIFS_H_
