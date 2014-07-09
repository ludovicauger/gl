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

#ifndef OOPS_ASSIMILATION_INSTANTIATEMINFACTORY_H_
#define OOPS_ASSIMILATION_INSTANTIATEMINFACTORY_H_

#include "oops/assimilation/DGMRESRMinimizer.h"
#include "oops/assimilation/DIPCGMinimizer.h"
#include "oops/assimilation/DPCGMinimizer.h"
#include "oops/assimilation/DPLanczosMinimizer.h"
#include "oops/assimilation/FGMRESMinimizer.h"
#include "oops/assimilation/GMRESRMinimizer.h"
#include "oops/assimilation/IPCGMinimizer.h"
#include "oops/assimilation/MINRESMinimizer.h"
#include "oops/assimilation/RPCGMinimizer.h"
#include "oops/assimilation/PCGMinimizer.h"
#include "oops/assimilation/PLanczosMinimizer.h"
#include "oops/assimilation/RPLanczosMinimizer.h"
#include "oops/assimilation/SaddlePointMinimizer.h"
#include "oops/assimilation/Minimizer.h"


namespace oops {

template <typename MODEL> void instantiateMinFactory() {
  static MinMaker<MODEL, DGMRESRMinimizer<MODEL> >      makerDGMRESR_("DGMRESR");
  static MinMaker<MODEL, DIPCGMinimizer<MODEL> >        makerDIPCG_("DIPCG");
  static MinMaker<MODEL, GMRESRMinimizer<MODEL> >       makerGMRESR_("GMRESR");
  static MinMaker<MODEL, IPCGMinimizer<MODEL> >         makerIPCG_("IPCG");
  static MinMaker<MODEL, SaddlePointMinimizer<MODEL> >  makerSADDLE_("SaddlePoint");
  static MinMaker<MODEL, RPCGMinimizer<MODEL> >         makerRPCG_("RPCG");
  static MinMaker<MODEL, DPCGMinimizer<MODEL> >         makerDPCG_("DPCG");
  static MinMaker<MODEL, DPLanczosMinimizer<MODEL> >    makerDPLanczos_("DPLanczos");
  static MinMaker<MODEL, PCGMinimizer<MODEL> >          makerPCG_("PCG");
  static MinMaker<MODEL, PLanczosMinimizer<MODEL> >     makerPLanczos_("PLanczos");
  static MinMaker<MODEL, RPLanczosMinimizer<MODEL> >    makerRPLanczos_("RPLanczos");
  static MinMaker<MODEL, MINRESMinimizer<MODEL> >       makerMINRES_("MINRES");
  static MinMaker<MODEL, FGMRESMinimizer<MODEL> >       makerFGMRES_("FGMRES");
}

}  // namespace oops

#endif  // OOPS_ASSIMILATION_INSTANTIATEMINFACTORY_H_
