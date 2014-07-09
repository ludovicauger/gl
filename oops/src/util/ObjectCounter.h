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

#ifndef UTIL_OBJECTCOUNTER_H_
#define UTIL_OBJECTCOUNTER_H_

#include <algorithm>
#include <iomanip>
#include <string>

#include <boost/noncopyable.hpp>

#include "logger/Logger.h"

namespace util {

// -----------------------------------------------------------------------------

class CountHelper : private boost::noncopyable {
 public:
  explicit CountHelper(const std::string & name)
    : current_(0), created_(0), max_(0), name_(name) {}
  ~CountHelper() {
    LOG(Statistics) << "Object count " << std::setw(24) << std::left << name_
                    << ": total created = "   << std::setw(6) << created_
                    << ", high water mark = " << std::setw(5) << max_;
  }
  CountHelper & operator++() {
    ++current_;
    ++created_;
    max_ = std::max(max_, current_);
    return *this;
  }
  CountHelper & operator--() {
    --current_;
    return *this;
  }
 private:
  size_t current_;
  size_t created_;
  size_t max_;
  std::string name_;
};

// -----------------------------------------------------------------------------

template<typename T>
class ObjectCounter {
 public:
  ObjectCounter() {++count_;}
  ObjectCounter(const ObjectCounter &) {++count_;}
  ~ObjectCounter() {--count_;}

 private:
  static CountHelper count_;
};

// -----------------------------------------------------------------------------

template<typename T>
CountHelper ObjectCounter<T>::count_(T::classname());

// -----------------------------------------------------------------------------

}  // namespace util

#endif  // UTIL_OBJECTCOUNTER_H_
