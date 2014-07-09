
add_custom_command(
    OUTPUT _odb_glue.c
    COMMAND  /usr/local/apps/odb/CY40R1.001/CRAY/82/bin/create_odbglue CCMA ECMA
    COMMENT "Generating odb glue..."
)

list( APPEND ifs_model_files
    AllObs.cc
    AllObs.h
    AllObsCovariance.cc
    AllObsCovariance.h
    AllObsTraj.h
    ErrorCovariance3D.cc
    ErrorCovariance3D.h
    ErrorCovariance3D.test.cc
    FieldsIFS.cc
    FieldsIFS.h
    GeometryIFS.h
    GomsIFS.h
    IfsFortran.h
    IfsTraits.h
    IncrementIFS.cc
    IncrementIFS.h
    LinearModelIFS.cc
    LinearModelIFS.h
    LocalizationMatrixIFS.h
    LocalizationMatrixIFS.cc
    LocationsIFS.h
    ModelBias.cc
    ModelBias.h
    ModelBiasCovariance.h
    ModelBiasIncrement.cc
    ModelBiasIncrement.h
    ModelIFS.cc
    ModelIFS.h
    ObsBias.cc
    ObsBias.h
    ObsBiasCovariance.cc
    ObsBiasCovariance.h
    ObsBiasIncrement.cc
    ObsBiasIncrement.h
    ObsVector.cc
    ObsVector.h
    StateIFS.cc
    StateIFS.h
    VariablesIFS.h
    instantiateCovarFactory.h
    instantiateObsErrorFactory.h
    AllObs.interface.F90
    AllObsCovariance.interface.F90
    AllObsTraj.interface.F90
    ErrorCovariance3D.interface.F90
    FieldsIFS.interface.F90
    GeometryIFS.interface.F90
    GomsIFS.interface.F90
    LocalizationMatrixIFS.interface.F90
    LocationsIFS.interface.F90
    ModelIFS.interface.F90
    ObsVector.interface.F90
    VariablesIFS.interface.F90
    ifs_init_wrapper.F90
    mpi_wrapper.F90
    odb_wrapper.F90

    ${CMAKE_CURRENT_BINARY_DIR}/_odb_glue.c
)

#link_libraries( mass massvp6 essl )

ecbuild_add_library( TARGET   oopsifs
                     SOURCES  ${ifs_model_files} 
                     LIBS     ${OOPS_LIBRARIES} ${IFS_LIBRARIES}
                     INCLUDES ${OOPS_INCLUDE_DIRS} ${IFS_INCLUDE_DIRS}
                     DEPENDS  odb_glue
                    )
