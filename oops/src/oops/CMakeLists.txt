list( APPEND oops_core_src_files
assimilation/BMatrix.h
assimilation/ControlIncrement.h
assimilation/ControlVariable.h
assimilation/CostFct3DVar.h
assimilation/CostFct4DVar.h
assimilation/CostFctWeak.h
assimilation/CostFunction.h
assimilation/CostJb.h
assimilation/CostJbBase.h
assimilation/CostJo.h
assimilation/DGMRESR.h
assimilation/DGMRESRMinimizer.h
assimilation/DIPCG.h
assimilation/DIPCGMinimizer.h
assimilation/GMRESR.h
assimilation/GMRESRMinimizer.h
assimilation/HessianMatrix.h
assimilation/HtRinvHMatrix.h
assimilation/IPCG.h
assimilation/IPCGMinimizer.h
assimilation/CostJbJq.h
assimilation/IncrementalAssimilation.h
assimilation/Minimizer.h
assimilation/SaddlePointMatrix.h
assimilation/SaddlePointMinimizer.h
assimilation/SaddlePointPrecondMatrix.h
assimilation/SaddlePointVector.h
assimilation/instantiateCostFactory.h
assimilation/instantiateMinFactory.h
assimilation/CostFct4DEnsVar.h
assimilation/CostJb4D.h
assimilation/CostJcDFI.h
assimilation/CostTermBase.h
assimilation/DualVector.h
assimilation/HBHtMatrix.h
assimilation/HMatrix.h
assimilation/HtMatrix.h
assimilation/DPCGMinimizer.h
assimilation/DPLanczos.h
assimilation/DPLanczosMinimizer.h
assimilation/FMatrix.h
assimilation/RPCG.h
assimilation/RPCGMinimizer.h
assimilation/RinvMatrix.h
assimilation/DPCG.h

base/Departures.h
oops/base/Ensemble.h
oops/base/EnsembleCovariance.h
oops/base/EnsemblesCollection.h
base/Geometry.h
base/ModelIncrement.h
base/ModelSpaceCovarianceBase.h
base/NullModelAux.h
base/NullObsAux.h
base/NullObsTraj.h
base/ObsErrorBase.h
base/ObsErrorCovariance.h
base/ObsErrorDiag.h
base/Observations.h
base/Observer.h
base/ObserverTL.h
base/ObserverAD.h
base/PostProcessor.h
base/PostProcessorTL.h
base/PostProcessorAD.h
base/ProcessorBase.h
base/ProcessorBaseTL.h
base/ProcessorBaseAD.h
base/ModelState.h
base/StateInfo.h
base/StateWriter.h
base/TrajSaver.h
base/instantiateCovarFactory.h
base/instantiateObsErrorFactory.h
base/GeneralizedDepartures.h
base/Variables.h
base/WeightedDiff.h
base/WeightedDiffTL.h
base/WeightedDiffAD.h
base/WeightedMean.h

runs/Forecast.h
runs/GenEnsPertB.h
runs/HofX.h
runs/MakeObs.h
runs/Run.h
runs/Task.cc
runs/Task.h
runs/Test.h
runs/Variational.h
runs/ExternalDFI.h
)

list( APPEND oops_core_template_files

)

ecbuild_add_library( TARGET oops_core
                     SOURCES
                          ${oops_core_src_files}
                     TEMPLATES
                          ${oops_core_template_files}
                     LIBS
                          oops_util oops_logger
                     INSTALL_HEADERS LISTED
                    )
