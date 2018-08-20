# Include for surface analysis (before or after upper air assimilation)
    if( &Env('ANASURF','@EEE@') eq "CANARI_EKF_SURFEX" or &Env('ANASURF','@EEE@') eq "EKF" )
               family AnSFC_prep
                  complete [ &Env('ANASURF','@EEE@') ne 'CANARI_OI_MAIN' and &Env('ANASURF','@EEE@') ne 'CANARI_EKF_SURFEX' and &Env('ANASURF','@EEE@') ne 'EKF' ]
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

    if ( &Env('ANASURF','@EEE@') eq "OI" or &Env('ANASURF','@EEE@') eq "EKF" )
               family AnSFC_titan
                 task FirstGuess4gridpp
!                 !family t2m
!                 !  edit ARGS t2m
!                 !  task netatmo2titan
!                 !  task bufr2titan
!                 !  task TITAN
!                 !     trigger ( netatmo2titan == complete and bufr2titan == complete )
!                 !endfamily
!                 !family rh2m
!                 !  edit ARGS rh2m
!                 !  task netatmo2titan
!                 !  task bufr2titan
!                 !  task TITAN
!                 !     trigger ( netatmo2titan == complete and bufr2titan == complete )
!                 !endfamily
                 family sd
                   edit ARGS sd
!                   task bufr2titan
                   task TITAN
                      trigger ( ../FirstGuess4gridpp == complete )
                 endfamily
               endfamily # AnSFC_titan
    endif
    if( $ENV{HOST_MODEL} eq "ifs" )
               task Interpol_ec_sst
    endif
    if( &Env('ANAATMO','@EEE@') eq '4DVAR' )
               task Addsurfcan
    else
       if ( &Env('ANASURF','@EEE@') eq "OI" or &Env('ANASURF','@EEE@') eq "EKF" )
               task gridPP_t2m
                 edit ARGS t2m
                 trigger ( AnSFC_titan/FirstGuess4gridpp == complete )
               task gridPP_rh2m
                 edit ARGS rh2m
                 trigger ( AnSFC_titan/FirstGuess4gridpp == complete )
               task gridPP_sd
                 edit ARGS sd
                 trigger ( AnSFC_titan/sd/TITAN == complete )
               task Soda
               if ( &Env('ANASURF','@EEE@') ne "EKF" )
                 if( $ENV{HOST_MODEL} eq "ifs" )
                   trigger ( Interpol_ec_sst == complete and gridPP_t2m == complete and gridPP_rh2m == complete and gridPP_sd == complete ) 
                 else
                    trigger ( gridPP_t2m == complete and gridPP_rh2m == complete and gridPP_sd == complete )
                 endif
               else
                if( $ENV{HOST_MODEL} eq "ifs" )
                   trigger ( AnSFC_prep == complete and Interpol_ec_sst == complete and gridPP_t2m == complete and gridPP_rh2m == complete and gridPP_sd == complete )
                 else
                    trigger ( AnSFC_prep == complete and gridPP_t2m == complete and gridPP_rh2m == complete and gridPP_sd == complete )
                 endif
               endif
       else
               task Canari
    endif
    endif
    if ( &Env('ANASURF','@EEE@') ne "OI" and &Env('ANASURF','@EEE@') ne "EKF" )
    if( &Env('ANASURF','@EEE@') eq "CANARI_EKF_SURFEX" )
     if( $ENV{HOST_MODEL} eq "ifs" )
                 trigger ( Interpol_ec_sst == complete and \
                                AnSFC_prep == complete )
     else
                 trigger ( AnSFC_prep == complete )
     endif
    else
     if( $ENV{HOST_MODEL} eq "ifs" )
                 trigger ( Interpol_ec_sst == complete )
     endif
    endif
    if( &Env('ANAATMO','@EEE@') eq '4DVAR' )
               task Canari
                 trigger ( Addsurfcan == complete )
    endif
    endif
    
