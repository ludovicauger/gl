
#include "ifs/RunTestIFS.h"

#include "ifs/IfsFortran.h"
#include "util/Logger.h"
#include "oops/runs/Run.h"
#include "eckit/config/Configuration.h"
#include "eckit/config/LocalConfiguration.h"
#include "ifs/GeometryIFS.h"
#include "ifs/ModelIFS.h"
#include "ifs/FieldsIFS.h"
#include "ifs/VariablesIFS.h"

extern "C" {
  void set_err_trap_();
}

using oops::Log;

namespace ifs {

// -----------------------------------------------------------------------------

RunTestIFS::RunTestIFS(int argc, char ** argv) : oops::Run(argc, argv) {
  set_err_trap_();
//  *************************************
//  *** ifs_init_f90 should disappear ***
//  *************************************
  Log::trace() << "Setup IFS" << std::endl;
// Config is used only to get expver
  const eckit::Configuration * confptr = &config();
  ifs_init_f90(&confptr);
  Log::trace() << "Setup IFS done" << std::endl;
//  *************************************
//  *** ifs_init_f90 should disappear ***
//  *************************************


  const eckit::LocalConfiguration geomConfig(this->config(), "Geometry");
  const GeometryIFS * geom_init_ = new GeometryIFS(geomConfig);
  Log::trace() << "Temporary hack-geometry created " << geomConfig  << std::endl;

  const eckit::LocalConfiguration modelConfig(this->config(), "Model");
                             //  const GeometryIFS &sillytest = (*geom_init_);
                             //  const ModelIFS * model_init_ = new ModelIFS( geom_init_, modelConfig)
  ModelIFS * model_init_ = new ModelIFS( (*geom_init_), modelConfig);
  Log::trace() << "Temporary hack-model created: " << modelConfig  << std::endl;

  const eckit::LocalConfiguration varsConfig(this->config(), "Variables");
  const VariablesIFS * variables_init_ = new VariablesIFS(varsConfig);

  const FieldsIFS * fields_init_ = new FieldsIFS( (*geom_init_), (*variables_init_), (*model_init_));

/*
//  *************************************
//  *** ifs_fullinit_f90 should disappear even faster ! ***
//  *************************************
  Log::trace() << "Setup IFS" << std::endl;
  ifs_fullinit_f90(&confptr);
  Log::trace() << "Setup IFS done" << std::endl;
//  *************************************
//  *** ifs_fullinit_f90 should disappear even faster ! ***
//  *************************************
*/

}

// -----------------------------------------------------------------------------

RunTestIFS::~RunTestIFS() {
  Log::trace() << "Destructing RunIFS" << std::endl;
  mpi_finalize_f90();
  Log::trace() << "MPI finalized" << std::endl;
}

// -----------------------------------------------------------------------------

}  // namespace ifs
