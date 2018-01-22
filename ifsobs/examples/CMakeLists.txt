ecbuild_add_executable(TARGET                    example_open_existing
                       SOURCES                   example_open_existing.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)


ecbuild_add_executable(TARGET                    example_convert_format
                       SOURCES                   example_convert_format.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    example_interact_view
                       SOURCES                   example_interact_view.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    example_report_datum
                       SOURCES                   example_report_datum.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)

ecbuild_add_executable(TARGET                    example_create_dbase
                       SOURCES                   example_create_dbase.F90
                       LIBS                      ${REQD_LIBS}
                       CONDITION                 HAVE_FORTRAN)


