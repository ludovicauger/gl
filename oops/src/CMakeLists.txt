include_directories( ${CMAKE_CURRENT_SOURCE_DIR} )

list( APPEND oops_src_files
  
logger/c_logger_mod.f90
logger/ftn_c_string_conversion.f90
logger/ftn_logger.h
logger/ftn_logger.cc
logger/Logger.h
logger/Logger.cc
logger/setLogging.cc
logger/setLogging.h
  
util/abor1_cpp.h
util/abor1_cpp.cc
util/abor1_ftn.f90
util/Accumulator.h
util/asser1.h
util/asser1.cc
util/c_config_mod.f90
util/Config.h
util/Config.cc
util/ConfigImplBase.h
util/dateFunctions.h
util/dateFunctions.cc
util/DateTime.h
util/DateTime.cc
util/datetime_f.h
util/datetime_f.cc
util/datetime.intfb.h
util/datetime_mod.F90
util/DiagonalMatrix.h
util/DolphChebyshev.h
util/DolphChebyshev.cc
util/dot_product.h
util/Duration.h
util/Duration.cc
util/duration.intfb.h
util/duration_f.h
util/duration_f.cc
util/duration_mod.F90
#util/ftn_c_string_conversion.f90 --> moved to logging
util/ftn_config.h
util/ftn_config.cc
util/FtnTriDiagSpectrum.f90
util/IdentityMatrix.h
util/kinds.f90
util/PostTimer.h
util/PostTimer.cc
util/random_vector_f90.h
util/random_vectors_mod.f90
util/random_vectors_gauss_mod.f90
util/set_err_trap.f90
util/signal_trap.c
util/string_f_c_mod.f90
util/utilNamespaceDoc.h
util/WeightingFct.h
util/WeightingFct.cc
util/XmlDom.h
util/XmlDom.cc

oops/assimilation/BMatrix.h
oops/assimilation/ControlIncrement.h
oops/assimilation/ControlVariable.h
oops/assimilation/CostFct3DVar.h
oops/assimilation/CostFct4DVar.h
oops/assimilation/CostFctWeak.h
oops/assimilation/CostFunction.h
oops/assimilation/CostJb.h
oops/assimilation/CostJbBase.h
oops/assimilation/CostJo.h
oops/assimilation/DGMRESR.h
oops/assimilation/DGMRESRMinimizer.h
oops/assimilation/DIPCG.h
oops/assimilation/DIPCGMinimizer.h
oops/assimilation/GMRESR.h
oops/assimilation/GMRESRMinimizer.h
oops/assimilation/HessianMatrix.h
oops/assimilation/HtRinvHMatrix.h
oops/assimilation/IPCG.h
oops/assimilation/IPCGMinimizer.h
oops/assimilation/CostJbJq.h
oops/assimilation/IncrementalAssimilation.h
oops/assimilation/Minimizer.h
oops/assimilation/SaddlePointMatrix.h
oops/assimilation/SaddlePointMinimizer.h
oops/assimilation/SaddlePointPrecondMatrix.h
oops/assimilation/SaddlePointVector.h
oops/assimilation/instantiateCostFactory.h
oops/assimilation/instantiateMinFactory.h
oops/assimilation/CostFct4DEnsVar.h
oops/assimilation/CostJb4D.h
oops/assimilation/CostJcDFI.h
oops/assimilation/CostTermBase.h
oops/assimilation/DualVector.h
oops/assimilation/HBHtMatrix.h
oops/assimilation/HMatrix.h
oops/assimilation/HtMatrix.h
oops/assimilation/DPCGMinimizer.h
oops/assimilation/DPLanczos.h
oops/assimilation/DPLanczosMinimizer.h
oops/assimilation/FMatrix.h
oops/assimilation/TriDiagSpectrum.h
oops/assimilation/RPCG.h
oops/assimilation/RPCGMinimizer.h
oops/assimilation/RinvMatrix.h
oops/assimilation/DPCG.h

oops/base/Departures.h
oops/base/Ensemble.h
oops/base/EnsembleCovariance.h
oops/base/EnsemblesCollection.h
oops/base/HybridCovariance.h
oops/base/Geometry.h
oops/base/ModelIncrement.h
oops/base/ModelSpaceCovarianceBase.h
oops/base/NullModelAux.h
oops/base/NullObsAux.h
oops/base/NullObsTraj.h
oops/base/ObsErrorBase.h
oops/base/ObsErrorCovariance.h
oops/base/ObsErrorDiag.h
oops/base/Observations.h
oops/base/Observer.h
oops/base/ObserverTL.h
oops/base/ObserverAD.h
oops/base/PostProcessor.h
oops/base/PostProcessorTL.h
oops/base/PostProcessorAD.h
oops/base/PostBase.h
oops/base/PostBaseTL.h
oops/base/PostBaseAD.h
oops/base/ModelState.h
oops/base/StateInfo.h
oops/base/StateWriter.h
oops/base/TrajSaver.h
oops/base/instantiateCovarFactory.h
oops/base/instantiateObsErrorFactory.h
oops/base/GeneralizedDepartures.h
oops/base/Variables.h
oops/base/WeightedDiff.h
oops/base/WeightedDiffTL.h
oops/base/WeightedDiffAD.h
oops/base/WeightedMean.h

oops/runs/Forecast.h
oops/runs/GenEnsPertB.h
oops/runs/HofX.h
oops/runs/MakeObs.h
oops/runs/Run.h
oops/runs/Test.h
oops/runs/Variational.h
oops/runs/ExternalDFI.h
)

ecbuild_add_library( TARGET     oops
                     SOURCES    ${oops_src_files}
                     LIBS       ${LIBXML2_LIBRARIES} ${LAPACK_LIBRARIES}
                     INSTALL_HEADERS LISTED
                   )

ecbuild_add_test( TARGET   test_util.x
                  SOURCES
                          util/test/Config.cc
                          util/test/DateTime.cc
                          util/test/Duration.cc
                          util/test/test_main.cc
                          util/test/XmlDom.cc
                  LIBS
                          oops
                          ${Boost_LIBRARIES}
                      )

add_subdirectory( test )
