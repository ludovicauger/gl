!##########################
MODULE MODI_VEGETATION_UPDATE
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##########################
!
INTERFACE
!
    SUBROUTINE VEGETATION_UPDATE(HPROGRAM,PTSTEP,TTIME,PCOVER,      &
                     HISBA,OECOCLIMAP, HPHOTO,                      &
                     PLAI,PVEG,PZ0,                                 &
                     PALBNIR,PALBVIS,PALBUV,PEMIS,                  &
                     PRSMIN,PGAMMA,PWRMAX_CF,                       &
                     PRGL,PCV,PDG,PZ0_O_Z0H,                        &
                     PVEGTYPE,PROOTFRAC,                            &
                     PGMES,PBSLAI,PLAIMIN,PSEFOLD,PGC,PDMAX,        &
                     PF2I, OSTRESS,                                 &
                     PH_TREE,                                       &
                     PAOSIP,PAOSIM,PAOSJP,PAOSJM,                   &
                     PHO2IP,PHO2IM,PHO2JP,PHO2JM,                   &
                     PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,           &
                     HALBEDO, PALBNIR_VEG, PALBVIS_VEG, PALBUV_VEG, &
                     PALBNIR_SOIL, PALBVIS_SOIL, PALBUV_SOIL,PRE25, &
                     PCE_NITRO, PCF_NITRO, PCNA_NITRO,              &
                     TPSEED, TPREAP, PWATSUP, PIRRIG                )
!
USE MODD_TYPE_DATE_SURF
!
CHARACTER(LEN=6),     INTENT(IN)    :: HPROGRAM! program calling surf. schemes
REAL,                 INTENT(IN)    :: PTSTEP  ! time step
TYPE(DATE_TIME),      INTENT(IN)    :: TTIME   ! UTC time
REAL,   DIMENSION(:,:), INTENT(IN)  :: PCOVER  ! cover types
CHARACTER(LEN=*),     INTENT(IN)    :: HISBA   ! type of soil (Force-Restore OR Diffusion)
CHARACTER(LEN=*),     INTENT(IN)    :: HPHOTO  ! type of photosynthesis
LOGICAL,              INTENT(IN)    :: OECOCLIMAP ! T if ecoclimap is used

!
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PLAI    ! leaf area index (LAI) 
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PVEG    ! vegetation fraction
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PZ0     ! roughness length: momentum
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBNIR ! snow-free near-infra-red albedo
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBVIS ! snow-free visible albedo
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBUV  ! snow-free UV albedo
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PEMIS   ! snow-free emissivity
!
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PRSMIN  ! minimal stomatal resistance
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PGAMMA  ! 
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PWRMAX_CF ! 
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PRGL
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PCV
REAL, DIMENSION(:,:,:), INTENT(INOUT) :: PDG
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PZ0_O_Z0H
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PVEGTYPE
REAL, DIMENSION(:,:,:), INTENT(INOUT) :: PROOTFRAC
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PGMES
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PRE25
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PCE_NITRO
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PCF_NITRO
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PCNA_NITRO
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PBSLAI
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PLAIMIN
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PSEFOLD
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PGC
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PF2I
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PDMAX
LOGICAL,DIMENSION(:,:), INTENT(INOUT) :: OSTRESS
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PH_TREE
!
CHARACTER(LEN=4),     INTENT(IN)    :: HALBEDO ! albedo type
!                                              ! 'DRY ' 
!                                              ! 'EVOL' 
!                                              ! 'WET ' 
!                                              ! 'USER'
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBVIS_VEG ! visible, near infra-red and UV
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBNIR_VEG ! albedo of the vegetation
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBUV_VEG  !
REAL,   DIMENSION(:,:), INTENT(IN)    :: PALBVIS_SOIL! visible, near infra-red and UV
REAL,   DIMENSION(:,:), INTENT(IN)    :: PALBNIR_SOIL! soil albedo
REAL,   DIMENSION(:,:), INTENT(IN)    :: PALBUV_SOIL !

REAL, DIMENSION(:), INTENT(IN)  :: PAOSIP  ! A/S for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIM  ! A/S for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJP  ! A/S for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJM  ! A/S for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IP  ! h/2 for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IM  ! h/2 for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JP  ! h/2 for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JM  ! h/2 for decreasing y
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFIP! roughness length for increasing x
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFIM! roughness length for decreasing x
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFJP! roughness length for increasing y
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFJM! roughness length for decreasing y
!
TYPE(DATE_TIME), DIMENSION(:,:), INTENT(INOUT) :: TPSEED   ! seeding date
TYPE(DATE_TIME), DIMENSION(:,:), INTENT(INOUT) :: TPREAP   ! seeding date
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PWATSUP  ! water supply during irrigation
REAL, DIMENSION(:,:), INTENT(INOUT) :: PIRRIG   ! irrigated fraction
!
END SUBROUTINE VEGETATION_UPDATE
!
END INTERFACE
!
END MODULE MODI_VEGETATION_UPDATE
!   ###############################################################
    SUBROUTINE VEGETATION_UPDATE(HPROGRAM,PTSTEP,TTIME,PCOVER,      &
                     HISBA,OECOCLIMAP, HPHOTO,                      &
                     PLAI,PVEG,PZ0,                                 &
                     PALBNIR,PALBVIS,PALBUV,PEMIS,                  &
                     PRSMIN,PGAMMA,PWRMAX_CF,                       &
                     PRGL,PCV,PDG,PZ0_O_Z0H,                        &
                     PVEGTYPE,PROOTFRAC,                            &
                     PGMES,PBSLAI,PLAIMIN,PSEFOLD,PGC,PDMAX,        &
                     PF2I,OSTRESS,                                  &
                     PH_TREE,                                       &
                     PAOSIP,PAOSIM,PAOSJP,PAOSJM,                   &
                     PHO2IP,PHO2IM,PHO2JP,PHO2JM,                   &
                     PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM,           &
                     HALBEDO, PALBNIR_VEG, PALBVIS_VEG, PALBUV_VEG, &
                     PALBNIR_SOIL, PALBVIS_SOIL, PALBUV_SOIL, PRE25,&
                     PCE_NITRO, PCF_NITRO, PCNA_NITRO,              &
                     TPSEED, TPREAP, PWATSUP, PIRRIG                )
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ###############################################################
!!****  *VEGETATION EVOL*
!!
!!    PURPOSE
!!    -------
!
!     performs the time evolution of vegetation parameters
!       at UTC midnight for prescribed parameters, with effective change each ten days
!              
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      
!!    none
!!
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!
!!	V. Masson          * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/03/03 
!!
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_TYPE_DATE_SURF
!
USE MODI_CONVERT_COVER_ISBA
USE MODI_INIT_FROM_DATA_ISBA_n
USE MODI_ISBA_SUBSCALE_Z0EFF
USE MODI_ALBEDO
USE MODI_UPDATE_DATA_COVER
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
CHARACTER(LEN=6),     INTENT(IN)    :: HPROGRAM! program calling surf. schemes
REAL,                 INTENT(IN)    :: PTSTEP  ! time step
TYPE(DATE_TIME),      INTENT(IN)    :: TTIME   ! UTC time
REAL,   DIMENSION(:,:), INTENT(IN)  :: PCOVER  ! cover types
CHARACTER(LEN=*),     INTENT(IN)    :: HISBA   ! type of soil (Force-Restore OR Diffusion)
CHARACTER(LEN=*),     INTENT(IN)    :: HPHOTO  ! type of photosynthesis
LOGICAL,              INTENT(IN)    :: OECOCLIMAP ! T if ecoclimap is used
!
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PLAI    ! leaf area index (LAI) 
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PVEG    ! vegetation fraction
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PZ0     ! roughness length: momentum
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBNIR ! snow-free near-infra-red albedo
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBVIS ! snow-free visible albedo
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBUV  ! snow-free UV albedo
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PEMIS   ! snow-free emissivity
!
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PRSMIN  ! minimal stomatal resistance
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PGAMMA  ! 
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PWRMAX_CF ! 
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PRGL
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PCV
REAL, DIMENSION(:,:,:), INTENT(INOUT) :: PDG
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PZ0_O_Z0H
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PVEGTYPE
REAL, DIMENSION(:,:,:), INTENT(INOUT) :: PROOTFRAC
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PGMES
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PRE25
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PCE_NITRO
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PCF_NITRO
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PCNA_NITRO
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PBSLAI
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PLAIMIN
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PSEFOLD
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PGC
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PF2I
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PDMAX
LOGICAL,DIMENSION(:,:), INTENT(INOUT) :: OSTRESS
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PH_TREE
!
CHARACTER(LEN=4),     INTENT(IN)    :: HALBEDO ! albedo type
!                                              ! 'DRY ' 
!                                              ! 'EVOL' 
!                                              ! 'WET ' 
!                                              ! 'USER'
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBVIS_VEG ! visible, near infra-red and UV
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBNIR_VEG ! albedo of the vegetation
REAL,   DIMENSION(:,:), INTENT(INOUT) :: PALBUV_VEG  !
REAL,   DIMENSION(:,:), INTENT(IN)    :: PALBVIS_SOIL! visible, near infra-red and UV
REAL,   DIMENSION(:,:), INTENT(IN)    :: PALBNIR_SOIL! soil albedo
REAL,   DIMENSION(:,:), INTENT(IN)    :: PALBUV_SOIL !

REAL, DIMENSION(:), INTENT(IN)  :: PAOSIP  ! A/S for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSIM  ! A/S for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJP  ! A/S for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PAOSJM  ! A/S for decreasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IP  ! h/2 for increasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2IM  ! h/2 for decreasing x
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JP  ! h/2 for increasing y
REAL, DIMENSION(:), INTENT(IN)  :: PHO2JM  ! h/2 for decreasing y
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFIP! roughness length for increasing x
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFIM! roughness length for decreasing x
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFJP! roughness length for increasing y
REAL, DIMENSION(:,:), INTENT(INOUT) :: PZ0EFFJM! roughness length for decreasing y
!
TYPE(DATE_TIME), DIMENSION(:,:), INTENT(INOUT) :: TPSEED   ! seeding date
TYPE(DATE_TIME), DIMENSION(:,:), INTENT(INOUT) :: TPREAP   ! seeding date
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PWATSUP  ! water supply during irrigation
REAL, DIMENSION(:,:), INTENT(INOUT) :: PIRRIG   ! irrigated fraction
!
!*      0.2    declarations of local variables
!
INTEGER                                  :: IDECADE  ! decade of simulation
!-----------------------------------------------------------------
!
!*      2.     Non-interactive vegetation
!              --------------------------
!
!*      2.1    Decade
!              ------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('VEGETATION_UPDATE',0,ZHOOK_HANDLE)
IDECADE = 3 * ( TTIME%TDATE%MONTH - 1 ) + MIN(TTIME%TDATE%DAY-1,29) / 10 + 1
!
!*      2.2    From ecoclimap
!              --------------
!
!* new decade?
  IF ( MOD(TTIME%TDATE%DAY,10)==1 .AND. TTIME%TIME - PTSTEP < 0.) THEN
!* new year ? --> recomputes data LAI and derivated parameters (usefull in case of ecoclimap2)
    CALL UPDATE_DATA_COVER(HPROGRAM,TTIME%TDATE%YEAR)
!* time varying parameters
    IF (OECOCLIMAP) THEN
      CALL CONVERT_COVER_ISBA(HISBA,IDECADE,PCOVER,HPHOTO,   &
                         PVEG,                               &
                         PLAI,PRSMIN,PGAMMA,PWRMAX_CF,       &
                         PRGL,PCV,PDG,PZ0,PZ0_O_Z0H,         &
                         PALBNIR_VEG,PALBVIS_VEG,PALBUV_VEG, &
                         PEMIS,                              &
                         PVEGTYPE,PROOTFRAC,                 &
                         PGMES,PBSLAI,PLAIMIN,PSEFOLD,PGC,   &
                         PDMAX,PF2I,OSTRESS,PH_TREE, PRE25,  &
                         PCE_NITRO, PCF_NITRO, PCNA_NITRO,   &
                         TPSEED, TPREAP, PWATSUP, PIRRIG     )
    ELSE
      CALL INIT_FROM_DATA_ISBA_n(IDECADE,HPHOTO,             &
                         PVEG,                               &
                         PLAI,PRSMIN,PGAMMA,PWRMAX_CF,       &
                         PRGL,PCV,PDG,PZ0,PZ0_O_Z0H,         &
                         PALBNIR_VEG,PALBVIS_VEG,PALBUV_VEG, &
                         PEMIS,                              &
                         PVEGTYPE,PROOTFRAC,                 &
                         PGMES,PBSLAI,PLAIMIN,PSEFOLD,PGC,   &
                         PDMAX,PF2I,OSTRESS,PH_TREE, PRE25,  &
                         PCE_NITRO, PCF_NITRO, PCNA_NITRO    )
    END IF
!* albedo
    CALL ALBEDO(HALBEDO,                                   &
                PALBVIS_VEG,PALBNIR_VEG,PALBUV_VEG,PVEG,   &
                PALBVIS_SOIL,PALBNIR_SOIL,PALBUV_SOIL,     &
                PALBVIS ,PALBNIR, PALBUV                   )
!
!* effective roughness length
    CALL SUBSCALE_Z0EFF(PAOSIP,PAOSIM,PAOSJP,PAOSJM,         &
                        PHO2IP,PHO2IM,PHO2JP,PHO2JM,PZ0,     &
                        PZ0EFFIP,PZ0EFFIM,PZ0EFFJP,PZ0EFFJM  )
  END IF
!
!*      2.3    Prescribed vegetation
!              ---------------------
!
!-----------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('VEGETATION_UPDATE',1,ZHOOK_HANDLE)
END SUBROUTINE VEGETATION_UPDATE
