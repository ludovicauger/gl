/*
 * (C) Copyright 2009-2016 ECMWF.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 * In applying this licence, ECMWF does not waive the privileges and immunities 
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_BASE_ENSEMBLESCOLLECTION_H_
#define OOPS_BASE_ENSEMBLESCOLLECTION_H_

#include <boost/foreach.hpp>
#include <boost/shared_ptr.hpp>
#include <boost/unordered_map.hpp>

#include "oops/base/Ensemble.h"
#include "util/DateTime.h"

namespace oops {

// -----------------------------------------------------------------------------

/// This class handles access to the ensembles of perturbation with a
/// DateTime

template<typename MODEL> class EnsemblesCollection {
  typedef std::pair<util::DateTime, int> Key_;
  typedef boost::unordered_map< Key_,
                               boost::shared_ptr<Ensemble<MODEL> > > EnsemblesMap_;
 public:
/// Constructor

/// Destructor
  virtual ~EnsemblesCollection() {
  }

/// Accessors
  boost::shared_ptr<Ensemble<MODEL> > operator[](const Key_ k) const {
    return ensMap_.at(k);
  }

  void put(const Key_& k, boost::shared_ptr<Ensemble<MODEL> > e) {
    ensMap_[k] = e;
  }

  boost::shared_ptr<Ensemble<MODEL> > operator[](const util::DateTime d) const {
    Key_ k = std::make_pair(d,0);
    return ensMap_.at(k);
  }

  void put(const util::DateTime d, boost::shared_ptr<Ensemble<MODEL> > e) {
    Key_ k = std::make_pair(d,0);
    ensMap_[k] = e;
  }

  const unsigned int size(const util::DateTime d) const {
    if(ensMap_.size() != 0) {
      return ensMap_.at(std::make_pair(d,0))->size();
    } else {
      return 0;
    }
  }

  static EnsemblesCollection<MODEL>& getInstance() {
    static boost::shared_ptr<EnsemblesCollection<MODEL> > instance_;
    if ( instance_.use_count() == 0 )
      instance_.reset(new EnsemblesCollection<MODEL>());
    return *instance_;
  }

  bool isEmpty() {
    return ensMap_.empty();
  }

  bool has(const Key_ k) {
    bool have = false;
    if (ensMap_.count(k)) have = true;
    return have;
  }

  bool has(const util::DateTime d) {
    return has(std::make_pair(d,0));
  }

 private:
  EnsemblesCollection() {
  }

  EnsemblesMap_ ensMap_;
};

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_ENSEMBLESCOLLECTION_H_
