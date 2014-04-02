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

#ifndef OOPS_RUNS_RUN_H_
#define OOPS_RUNS_RUN_H_

#include <string>

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "logger/Logger.h"
#include "logger/setLogging.h"
#include "util/Config.h"
#include "util/XmlDom.h"
#include "util/abor1_cpp.h"

extern "C" {
  void c_logger_init_();
  void set_err_trap_();
}

namespace oops {

/*!
 *  Run encapsulates one OOPS run.
 */

// -----------------------------------------------------------------------------

template <typename TASK> class Run : private boost::noncopyable {
 public:
  Run(int, char **);
  virtual ~Run() {}
  int execute() {
    this->setup(*config_);
    TASK app;
    return app.execute(*config_);
  };
 private:
  virtual void setup(const util::Config &) =0;
  boost::scoped_ptr<util::Config> config_;
};

// =============================================================================

template <typename TASK>
Run<TASK>::Run(int argc, char ** argv) {
  set_err_trap_();

// Get configuration file from command line
  if (argc < 2) {
    ABORT("Expected argc==2. Command line argument missing.");
  }
  std::string configfile = argv[1];

// Read configuration
  config_.reset(new util::Config(configfile, new util::XmlDom()));
  config_->setCurrentNode("config");

  const util::Config logConfig(*config_, "logging");
  logger::setLogging(logConfig);
  c_logger_init_();  // initialise Fortran interface to Logger
  LOG(Info) << "Configuration input file is: " << configfile;
  LOG(Trace) << "Run constructed";

  LOG(Info) << "Full configuration is:" << "\n" << *config_;

// Ignore additional arguments
  if (argc > 2) {
    LOG(Error) << "Expected argc==2, got argc=" << argc << ".";
    LOG(Error) << "The following additional command line arguments are ignored:";
    for (int jj = 2; jj < argc; ++jj) {
      LOG(Error) << "Argument " << jj << ": " << argv[jj] << "  *** IGNORED ***";
    }
  }
}

// -----------------------------------------------------------------------------

}  // namespace oops
#endif  // OOPS_RUNS_RUN_H_
