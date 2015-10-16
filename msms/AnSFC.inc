# Include for surface analysis (before or after upper air assimilation)
               complete [ &Env('ANASURF','@EEE@') eq 'none' ]
    if( &Env('ANASURF','@EEE@') eq 'CANARI_EKF_SURFEX' )
               family AnSFC_prep
                  complete [ &Env('ANASURF','@EEE@') ne 'CANARI_OI_MAIN' and &Env('ANASURF','@EEE@') ne 'CANARI_EKF_SURFEX' ]
                  task OFFLINE_SURFEX_forcing
                    edit ARGS $ENV{FCINT} $ENV{FCINT}
                  task EKF_SURFEX_ref
                     trigger ( OFFLINE_SURFEX_forcing == complete )
                  family EKF_SURFEX_perturbations
      loop(PERT,1,4)
                     family EKF_SURFEX_pert@PERT@
                        task EKF_SURFEX_perturbed
        if ( @PERT@ > 1 )
                           trigger ( ../EKF_SURFEX_pert@PERT-1@ == complete )
        else
                           trigger ( ../../EKF_SURFEX_ref == complete )
        endif
                     endfamily # EKF_SURFEX_pert@PERT@
      endloop
                  endfamily # EKF_SURFEX_perturbations
               endfamily # AnSFC_prep
    endif

    if( $ENV{HOST_MODEL} eq "ifs" and $ENV{SST} eq 'BOUNDARY' )
               task Interpol_ec_sst
    endif
    if( &Env('ANAATMO','@EEE@') eq '4DVAR' )
               task Addsurfcan
    else
               task Canari
    endif
    if( &Env('ANASURF','@EEE@') eq 'CANARI_EKF_SURFEX' )
     if( $ENV{HOST_MODEL} eq "ifs" and $ENV{SST} eq 'BOUNDARY' )
                 trigger ( Interpol_ec_sst == complete and \
                                AnSFC_prep == complete )
     else
                 trigger ( AnSFC_prep == complete )
     endif
    else
     if( $ENV{HOST_MODEL} eq "ifs" and $ENV{SST} eq 'BOUNDARY' )
                 trigger ( Interpol_ec_sst == complete )
     endif
    endif
    if( &Env('ANAATMO','@EEE@') eq '4DVAR' )
               task Canari
                 trigger ( Addsurfcan == complete )
    endif
    
    # Offline assimilation
    if( &Env('ANASURF_INLINE','@EEE@') eq 'no'  )
      if( &Env('ANASURF','@EEE@') eq 'CANARI_OI_MAIN' )
                  task Soda_oi_main
                    trigger ( Canari == complete )
      endif
      if( &Env('ANASURF','@EEE@') eq 'CANARI_EKF_SURFEX' )
                  task EKF_SURFEX
                    trigger ( ./AnSFC_prep/OFFLINE_SURFEX_forcing == complete and \
                                      ./AnSFC_prep/EKF_SURFEX_ref == complete and \
                            ./AnSFC_prep/EKF_SURFEX_perturbations == complete and \
                                                           Canari == complete )
      endif
    endif

