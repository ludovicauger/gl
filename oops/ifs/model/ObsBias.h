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

#ifndef IFS_MODEL_OBSBIAS_H_
#define IFS_MODEL_OBSBIAS_H_

#include <iostream>
#include <string>

#include "util/ObjectCounter.h"

namespace util {
  class Config;
}

namespace ifs {
  class ObsBiasIncrement;

/// Class to handle observation bias parameters.

// -----------------------------------------------------------------------------

class ObsBias : private util::ObjectCounter<ObsBias> {
 public:
  static const std::string classname() {return "ifs::ObsBias";}

  explicit ObsBias(const util::Config &);
  explicit ObsBias(const ObsBias &, const bool copy = true);
  ~ObsBias() {}

  ObsBias & operator+=(const ObsBiasIncrement &);

/// I/O and diagnostics
  void read(const util::Config &) {}
  void write(const util::Config &) const {}
  friend std::ostream & operator<<(std::ostream &, const ObsBias &);
};

// -----------------------------------------------------------------------------

std::ostream & operator<< (std::ostream &, const ObsBias &);

}  // namespace ifs

#endif  // IFS_MODEL_OBSBIAS_H_
