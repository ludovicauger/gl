#ifndef IFS_OBSBIAS_H_
#define IFS_OBSBIAS_H_

#include <iostream>
#include <string>
#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "ifs/IfsFortran.h"
#include "util/ObjectCounter.h"

namespace eckit {
  class Configuration;
}

namespace ifs {
  class ObsBiasIncrement;

/// Class to handle observation bias parameters.

// -----------------------------------------------------------------------------

class ObsBias : private boost::noncopyable,
                private util::ObjectCounter<ObsBias> {
 public:
  static const std::string classname() {return "ifs::ObsBias";}

  explicit ObsBias(const eckit::Configuration &);
  explicit ObsBias(const ObsBias &, const bool);
  ~ObsBias(); 

  ObsBias & operator+=(const ObsBiasIncrement &);

/// I/O and diagnostics
  void read(const eckit::Configuration &);
  void write(const eckit::Configuration &) const; 
  double norm() const;
  friend std::ostream & operator<< (std::ostream & os, const ObsBias & xx) {
    xx.print(os); return os;
  }

  int toFortran() {return f90bias_;}
  const int toFortran() const {return f90bias_;}
  const int toFortran2() const {return f90bias2_;}
 private:
  void print(std::ostream &) const;
  int f90bias_;
  int f90bias2_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_OBSBIAS_H_
