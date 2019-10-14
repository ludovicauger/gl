#ifndef IFS_FULLPOSIFS_H_
#define IFS_FULLPOSIFS_H_

#include <boost/noncopyable.hpp>

#include "eckit/config/Configuration.h"
#include "ifs/IfsFortran.h"
#include "util/ObjectCounter.h"

namespace ifs {
  class StateIFS;

/// FullPos for IFS model.

// -----------------------------------------------------------------------------

class FullPosIFS : private boost::noncopyable,
                              private util::ObjectCounter<FullPosIFS> {
 public:
  static const std::string classname() {return "ifs::FullPosIFS";}

  FullPosIFS(const eckit::Configuration &);
  ~FullPosIFS();

  void initialize(const StateIFS &);
  void process(const StateIFS &, int);


 private:
  F90fullpos ftnSelf_;
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_FULLPOSIFS_H_
