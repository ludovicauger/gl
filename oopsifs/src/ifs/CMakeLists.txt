
list( APPEND ifs_model_files
    AllObs.cc
    AllObs.h
    AllObs.interface.F90
    AllObsCovariance.cc
    AllObsCovariance.h
    AllObsCovariance.interface.F90
    AllObsTLAD.cc
    AllObsTLAD.h
    AllObsTLAD.interface.F90
    ErrorCovariance3D.cc
    ErrorCovariance3D.h
    ErrorCovariance3D.interface.F90
    FieldsIFS.cc
    FieldsIFS.h
    FieldsIFS.interface.F90
    GeometryIFS.h
    GeometryIFS.interface.F90
    GomData.cc
    GomData.h
    GomData.interface.F90
    GomsIFS.h
    IfsFortran.h
    IfsTraits.h
    IncrementIFS.cc
    IncrementIFS.h
    LinearModelIFS.cc
    LinearModelIFS.h
    LinearModelIFS.interface.F90
    LocalizationMatrixIFS.cc
    LocalizationMatrixIFS.h
    LocalizationMatrixIFS.interface.F90
    LocationsIFS.cc
    LocationsIFS.h
    LocationsIFS.interface.F90
    ModelBias.h
    ModelBiasCovariance.h
    ModelBiasIncrement.h
    ModelIFS.cc
    ModelIFS.h
    ModelIFS.interface.F90
    ModelIFS.list.F90
    ObsBias.cc
    ObsBias.h
    ObsBias.interface.F90
    ObsBiasCovariance.cc
    ObsBiasCovariance.h
    ObsBiasCovariance.interface.F90
    ObsBiasIncrement.cc
    ObsBiasIncrement.h
    ObsBiasIncrement.interface.F90
    ObsSpaceODB.cc
    ObsSpaceODB.h
    ObsSpaceODB.interface.F90
    ObsTraj.h
    ObsVector.cc
    ObsVector.h
    ObsVector.interface.F90
    pm_link_mod.F90
    pm_linked_list_mod.F90
    RunIFS.cc
    RunIFS.h
    RunTestIFS.cc
    RunTestIFS.h
    StateIFS.cc
    StateIFS.h
    Trajectory.list.F90
    VariablesIFS.h
    VariablesIFS.interface.F90
    ifs_init_wrapper.F90
    instantiateObsErrorFactory.h
    mpi_wrapper.F90
)

ecbuild_add_library( TARGET   oopsifs
                     SOURCES  ${ifs_model_files} 
                     LIBS     ${OOPS_LIBRARIES} ${IFS_LIBRARIES}
                     INCLUDES ${OOPS_INCLUDE_DIRS} ${IFS_INCLUDE_DIRS}
                    )

