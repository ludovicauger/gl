ecbuild_add_library( TARGET oops_util
                     SOURCES
                          abor1_cpp.h
                          abor1_cpp.cc
                          abor1_ftn.f90
                          Accumulator.h
                          asser1.h
                          asser1.cc
                          c_config_mod.f90
                          Config.h
                          Config.cc
                          ConfigImplBase.h
                          dateFunctions.h
                          dateFunctions.cc
                          DateTime.h
                          DateTime.cc
                          datetime_f.h
                          datetime_f.cc
                          datetime.intfb.h
                          datetime_mod.F90
                          DiagonalMatrix.h
                          DolphChebyshev.h
                          DolphChebyshev.cc
                          dot_product.h
                          Duration.h
                          Duration.cc
                          duration.intfb.h
                          duration_f.h
                          duration_f.cc
                          duration_mod.F90
                          #ftn_c_string_conversion.f90 --> moved to logging
                          ftn_config.h
                          ftn_config.cc
                          IdentityMatrix.h
                          kinds.f90
                          PostTimer.h
                          PostTimer.cc
                          random_vector_f90.h
                          random_vectors_mod.f90
                          random_vectors_gauss_mod.f90                         
                          set_err_trap.f90
                          signal_trap.c
                          string_f_c_mod.f90
                          utilNamespaceDoc.h
                          WeightingFct.h
                          WeightingFct.cc
                          XmlDom.h
                          XmlDom.cc
                      LIBS
                          oops_logger
                          ${LIBXML2_LIBRARIES}
                      INSTALL_HEADERS LISTED
                    )


ecbuild_add_test( TARGET   test_util.x
                  SOURCES
                           test/test_main.cc
                           test/Config.cc
                           test/DateTime.cc
                           test/Duration.cc
                           test/XmlDom.cc
                  LIBS
                           oops_util
                           ${Boost_LIBRARIES}
                       )
