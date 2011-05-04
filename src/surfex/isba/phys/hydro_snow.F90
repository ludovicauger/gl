!     #################
      MODULE MODI_HYDRO_SNOW
!     #################
!
!
!
INTERFACE
!
!
!
      SUBROUTINE HYDRO_SNOW(HISBA, HSNOW_ISBA, OGLACIER, PTSTEP,  &
                             PVEGTYPE,                             &
                             PSR, PLES, PMELT, PCT, PTG,           &
                             PSNOWSWE, PSNOWALB, PSNOWRHO, PPG,    &
                             PSNOW_THRUFAL) 
!
!
!*      0.1    declarations of arguments
!
!
CHARACTER(LEN=*),     INTENT(IN)  :: HISBA      ! type of ISBA soil version:
!                                               ! '2-L' (default)
!                                               ! '3-L'
!                                               ! 'DIF'
!
CHARACTER(LEN=*),     INTENT(IN)  :: HSNOW_ISBA ! 'DEF' = Default F-R snow scheme
!                                               !         (Douville et al. 1995)
!                                               ! '3-L' = 3-L snow scheme (option)
!                                               !         (Boone and Etchevers 2000)
LOGICAL, INTENT(IN)               :: OGLACIER   ! True = Over permanent snow and ice, 
!                                                     initialise WGI=WSAT,
!                                                     Hsnow>=10m and allow 0.8<SNOALB<0.85
                                                ! False = No specific treatment
!
REAL, INTENT(IN)                  :: PTSTEP
!                                      timestep of the integration
!
REAL, DIMENSION(:,:), INTENT(IN)  :: PVEGTYPE ! fraction of each vegetation
!
REAL, DIMENSION(:), INTENT(IN)    :: PSR,  PLES
!                                      PSR = snow rate
!                                      PLES = latent heat of sublimation over the snow
!
REAL, DIMENSION(:), INTENT(IN)    :: PSNOW_THRUFAL   
!                                    PSNOW_THRUFAL = rate that liquid water leaves snow pack: 
!                                               *ISBA-ES* [kg/(m2 s)]
!
REAL, DIMENSION(:), INTENT(INOUT) :: PMELT
!                                      PMELT = melting rate of snow
!
REAL, DIMENSION(:), INTENT(IN)    :: PCT
!                                      PCT = heat coefficient of total soil
!
REAL, DIMENSION(:), INTENT(INOUT) :: PTG
!                                      PTG = surface temperature at 't'
!
REAL, DIMENSION(:), INTENT(INOUT) :: PPG, PSNOWSWE, PSNOWALB, PSNOWRHO
!                                      PSNOWSWE = equivalent water content of the
!                                             snow reservoir at time 't+dt'
!                                      PSNOWALB = albedo of the snow at 't+dt'
!                                      PSNOWRHO = density of the snow at 't+dt'
!                                      PPG = total water reaching the ground
!
!
!
!
END SUBROUTINE HYDRO_SNOW
!
!
!
END INTERFACE
!
!
!
END MODULE MODI_HYDRO_SNOW
!
!
!     #####################################################################
      SUBROUTINE HYDRO_SNOW(HISBA, HSNOW_ISBA, OGLACIER, PTSTEP, PVEGTYPE,&
                             PSR, PLES, PMELT, PCT, PTG,                   &
                             PSNOWSWE, PSNOWALB, PSNOWRHO, PPG,            &
                             PSNOW_THRUFAL                          ) 
!     #####################################################################
!
!!****  *HYDRO_SNOW*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates i) Snow water transfer to soil for both snow scheme options.
!     ii) the evolution of the snowpack using the Force-Restore
!     option of Douville et al. (1995): 'DEF'
!     Calculate the snow cover liquid water equivalent (Ws), the albedo and density of
!     the snow (i.e., SNOWALB and SNOWRHO).  Also determine the runoff and drainage
!     into the soil.
!         
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!    Noilhan and Planton (1989)
!!    Belair (1995)
!!      
!!    AUTHOR
!!    ------
!!
!!	S. Belair           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      Original    14/03/95 
!!                  31/08/98 (V. Masson and F. Habets) add Dumenil et Todini
!!                           runoff scheme
!!                  31/08/98 (V. Masson and A. Boone) add the third soil-water
!!                           reservoir (WG3,D3)
!!                  14/05/02 (A. Boone) snow only, and skip code if '3-L' option in force
!!                   03/2009 (B. Decharme) Consistency with Arpege permanent snow/ice treatment
!!                                          (LGLACIER)
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,        ONLY : XLSTT, XLMTT, XDAY
USE MODD_SNOW_PAR,    ONLY : XANS_T, XANS_TODRY, XANSMIN, XANSMAX, &
                              XRHOSMAX, XRHOSMIN, XWCRN, XAGLAMIN,  &
                              XAGLAMAX 
USE MODD_SURF_PAR,    ONLY : XUNDEF
USE MODD_DATA_COVER_PAR, ONLY : NVT_SNOW
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!
CHARACTER(LEN=*),     INTENT(IN)  :: HISBA      ! type of ISBA soil version:
!                                               ! '2-L' (default)
!                                               ! '3-L'
!                                               ! 'DIF'
!
CHARACTER(LEN=*),     INTENT(IN)  :: HSNOW_ISBA ! 'DEF' = Default F-R snow scheme
!                                               !         (Douville et al. 1995)
!                                               ! '3-L' = 3-L snow scheme (option)
!                                               !         (Boone and Etchevers 2000)
LOGICAL, INTENT(IN)               :: OGLACIER   ! True = Over permanent snow and ice, 
!                                                     initialise WGI=WSAT,
!                                                     Hsnow>=10m and allow 0.8<SNOALB<0.85
                                                ! False = No specific treatment
!
REAL, INTENT(IN)                  :: PTSTEP
!                                      timestep of the integration
!
REAL, DIMENSION(:,:), INTENT(IN)  :: PVEGTYPE ! fraction of each vegetation
!
REAL, DIMENSION(:), INTENT(IN)    :: PSR,  PLES
!                                      PSR = snow rate
!                                      PLES = latent heat of sublimation over the snow
!
REAL, DIMENSION(:), INTENT(IN)    :: PSNOW_THRUFAL   
!                                    PSNOW_THRUFAL = rate that liquid water leaves snow pack: 
!                                               *ISBA-ES* [kg/(m2 s)]
!
REAL, DIMENSION(:), INTENT(INOUT) :: PMELT
!                                      PMELT = melting rate of snow
!
REAL, DIMENSION(:), INTENT(IN)    :: PCT
!                                      PCT = heat coefficient of total soil
!
REAL, DIMENSION(:), INTENT(INOUT) :: PTG
!                                      PTG = surface temperature at 't'
!
REAL, DIMENSION(:), INTENT(INOUT) :: PPG, PSNOWSWE, PSNOWALB, PSNOWRHO
!                                      PSNOWSWE = equivalent water content of the
!                                             snow reservoir at time 't+dt'
!                                      PSNOWALB = albedo of the snow at 't+dt'
!                                      PSNOWRHO = density of the snow at 't+dt'
!                                      PPG = total water reaching the ground
!
!
!*      0.2    declarations of local variables
!
!
!
REAL, DIMENSION(:), ALLOCATABLE :: ZSNOWSWEM, ZSNOWALBM, ZES, ZFNS, ZWSX
!                                      Prognostic variables of ISBA at 't-dt'
!                                      ZSNOWSWEM = equivalent water content of the
!                                             snow reservoir
!                                      ZSNOWALBM = albedo of snow
!                                      ZES = evaporation over snow
!                                      ZFNS = melting of the snow
REAL, DIMENSION(:), ALLOCATABLE :: ZANSMIN, ZANSMAX
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!                                  ZANSMIN = Minimum glacier albedo
!                                  ZANSMAX = Maximum glacier albedo
!
!-------------------------------------------------------------------------------
!
!*              ISBA-ES ('3-L' option) soil hydrology:
!               --------------------------------------
!
! add snow throughfall to water reaching the surface
!
IF (LHOOK) CALL DR_HOOK('MODI_HYDRO_SNOW:HYDRO_SNOW',0,ZHOOK_HANDLE)
IF(HSNOW_ISBA == '3-L' .OR. HSNOW_ISBA == 'CRO' .OR. HISBA == 'DIF')THEN        ! Boone and Etchevers '3-L' snow option
!
   PPG(:)   = PPG(:)   + PSNOW_THRUFAL(:)          ! [kg/(m2 s)]
!
! Note that 'melt' is referred to as rain and meltwater
! running off from the snowpack in a timestep for ISBA-ES,
! not the actual amount of ice converted to liquid.
!
   PMELT(:) = PMELT(:) + PSNOW_THRUFAL(:)          ! [kg/(m2 s)]

!
ELSE                                                          
!-------------------------------------------------------------------------------
!
!*              Douville et al. (1995) 'DEF' snow option
!               ----------------------------------------
!        
!*       0.     Allocate:
!               ---------
!
   ALLOCATE(ZSNOWSWEM(SIZE(PTG)))
   ALLOCATE(ZSNOWALBM(SIZE(PTG)))
   ALLOCATE(ZES      (SIZE(PTG)))
   ALLOCATE(ZFNS     (SIZE(PTG)))
   ALLOCATE(ZWSX     (SIZE(PTG)))
   ALLOCATE(ZANSMIN  (SIZE(PTG)))
   ALLOCATE(ZANSMAX  (SIZE(PTG)))
!        
!*       1.     Initialize:
!               -----------
!
   ZFNS(:)       = PMELT(:)
   ZES(:)        = 0.0
   ZWSX(:)       = 0.0
   ZANSMIN(:)    = XANSMIN
   ZANSMAX(:)    = XANSMAX
!
!
!*       2.     Fields at time t-dt
!               -------------------
!
   ZSNOWSWEM (:) = PSNOWSWE(:)
   ZSNOWALBM (:) = PSNOWALB(:)      
!
!*       3.     EVOLUTION OF THE SNOWPACK ('DEF' OPTION)
!               ----------------------------------------
!
!*       3.A    EVOLUTION OF THE EQUIVALENT WATER CONTENT snowSWE ('DEF' option)
!               --------------------------------------------------------------
!
!                                           evaporation over snow
!
   ZES(:) = PLES(:) / XLSTT
!
!                                           evolution of Ws (without melting)
!
   PSNOWSWE(:) = ZSNOWSWEM(:) + PTSTEP * ( PSR(:) - ZES(:) - PMELT(:))
!
!                                           melting of snow: more liquid water
!                                                            reaches the surface
!
   PPG(:)     = PPG(:) + PMELT(:)  
!   
! removes very small values due to computation precision
!
   WHERE(PSNOWSWE(:) < 1.0E-10) PSNOWSWE(:) = 0.
!
!-------------------------------------------------------------------------------
!
!*       3.B    EVOLUTION OF SNOW ALBEDO 
!               ------------------------
!
   IF(OGLACIER)THEN
     ZANSMIN(:) = XAGLAMIN * PVEGTYPE(:,NVT_SNOW) + XANSMIN * (1.0-PVEGTYPE(:,NVT_SNOW))
     ZANSMAX(:) = XAGLAMAX * PVEGTYPE(:,NVT_SNOW) + XANSMAX * (1.0-PVEGTYPE(:,NVT_SNOW))
   ELSE
     ZANSMIN(:) = XANSMIN
     ZANSMAX(:) = XANSMAX
   ENDIF
!                                       the evolution of the snow albedo differs
!                                       if there is melting or not
!
!                                       when there is melting 
!
   WHERE ( ZSNOWSWEM > 0.0 .AND. PSNOWSWE > 0.0 .AND. PMELT > 0.0 )                  &
       PSNOWALB(:) = (ZSNOWALBM(:)-ZANSMIN(:))*EXP(-XANS_T*PTSTEP/XDAY) + ZANSMIN(:) &
                      + PSR(:)*PTSTEP/XWCRN*(ZANSMAX(:)-ZANSMIN(:)) 
!
!                                       when there is no melting
!
   WHERE ( ZSNOWSWEM > 0.0 .AND. PSNOWSWE > 0.0 .AND. PMELT <= 0.0 )               &
       PSNOWALB(:) = ZSNOWALBM(:) - XANS_TODRY*PTSTEP/XDAY                          &
                  + PSR(:)*PTSTEP/XWCRN*(ZANSMAX(:)-ZANSMIN(:)) 
!
!                                       new snow covered surface
!
   WHERE ( ZSNOWSWEM == 0.0 .AND. PSNOWSWE > 0.0 )PSNOWALB(:) = ZANSMAX(:)
!
!                                       limits of the albedo
!
   WHERE ( PSNOWSWE > 0.0 )
      PSNOWALB(:) = MIN( ZANSMAX(:), PSNOWALB(:) )
      PSNOWALB(:) = MAX( ZANSMIN(:), PSNOWALB(:) )
   END WHERE
!
!-------------------------------------------------------------------------------
!
!*       3.C    EVOLUTION OF SNOW DENSITY 
!               -------------------------
!
!                                      as for the snow albedo, the density's
!                                      evolution will depend whether or not
!                                      the snow is melting
!
   WHERE ( ZSNOWSWEM > 0.0  .AND. PSNOWSWE > 0.0 ) 
      ZWSX(:)     = MAX( PSNOWSWE(:),PSR(:)*PTSTEP)
      PSNOWRHO(:) = (PSNOWRHO(:)-XRHOSMAX)*EXP(-XANS_T*PTSTEP/XDAY) + XRHOSMAX
      PSNOWRHO(:) = ( (ZWSX(:)-PSR(:)*PTSTEP) * PSNOWRHO(:)                      &
                     + (PSR(:)*PTSTEP) * XRHOSMIN ) / ZWSX(:) 
   END WHERE
   WHERE ( ZSNOWSWEM == 0.0 .AND. PSNOWSWE > 0.0 ) 
      PSNOWRHO(:) = XRHOSMIN
   END WHERE
!
!-------------------------------------------------------------------------------
!
!*       4.     No SNOW
!               -------
!
   WHERE ( PSNOWSWE == 0.0 ) 
      PSNOWRHO(:) = XUNDEF 
      PSNOWALB(:) = XUNDEF 
   END WHERE
!
!-------------------------------------------------------------------------------
!        
!*       5.     deallocate:
!               -----------
!
   DEALLOCATE(ZSNOWSWEM)
   DEALLOCATE(ZSNOWALBM)
   DEALLOCATE(ZES      )
   DEALLOCATE(ZFNS     )
   DEALLOCATE(ZWSX     )
   DEALLOCATE(ZANSMIN  )
   DEALLOCATE(ZANSMAX  )
!
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_HYDRO_SNOW:HYDRO_SNOW',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE HYDRO_SNOW








