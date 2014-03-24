ecbuild_add_library( TARGET oops_logger
                     SOURCES
                          c_logger_mod.f90
                          ftn_c_string_conversion.f90
                          ftn_logger.h
                          ftn_logger.cc
                          Logger.h
                          Logger.cc
                          setLogging.cc
                          setLogging.h
                     INSTALL_HEADERS LISTED
                    )
