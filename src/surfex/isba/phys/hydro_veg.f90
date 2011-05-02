!     #################
      MODULE MODI_HYDRO_VEG
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################
!
!
!
INTERFACE
!
!
!
      SUBROUTINE HYDRO_VEG(HRAIN, PTSTEP, PMUF, PRR, PLEV, PLETR,    &
                            PVEG, PPSNV, PWR, PWRMAX, PPG, PDRIP      )
!
!
!*      0.1    declarations of arguments
!
!
CHARACTER(LEN=*),     INTENT(IN)   :: HRAIN   ! Rainfall spatial distribution
                                             ! 'DEF' = No rainfall spatial distribution
                                              ! 'SGH' = Rainfall exponential spatial distribution
                                              ! 
!
REAL, INTENT(IN)                    :: PTSTEP
!                                      timestep of the integration
!
REAL, DIMENSION(:), INTENT(IN)    :: PRR,  PLEV, PLETR, PMUF
!                                      PRR   = rain rate
!                                      PLEV = latent heat of evaporation over vegetation
!                                      PLETR = evapotranspiration of the vegetation
!                                      PMUF   = fraction of the grid cell reached by the precipitation
!
REAL, DIMENSION(:), INTENT(IN)    :: PVEG, PWRMAX
!                                      PVEG   = fraction of vegetation
!                                      PWRMAX = maximum equivalent water content
!                                               in the vegetation canopy
!
REAL, DIMENSION(:), INTENT(IN)    :: PPSNV
!                                      PPSNV = vegetation covered by snow
!
REAL, DIMENSION(:), INTENT(INOUT) ::  PPG, PWR
!                                      PWR = liquid water retained on the foliage
!                                             of the vegetation at time 't+dt'
!                                      PPG = total water reaching the ground
!
REAL, DIMENSION(:), INTENT(OUT)  ::  PDRIP
!                                    PDRIP = Dripping from the vegetation
!
!
!
END SUBROUTINE HYDRO_VEG
!
!
!
END INTERFACE
!
!
!
END MODULE MODI_HYDRO_VEG
!
!
!     #####################################################################
      SUBROUTINE HYDRO_VEG(HRAIN, PTSTEP, PMUF, PRR, PLEV, PLETR,    &
                            PVEG, PPSNV, PWR, PWRMAX, PPG, PDRIP     )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################################################################
!
!!****  *HYDRO_VEG*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the evolution of the liquid water retained in the vegetation 
!     canopy (Wr). Also determine the runoff from the canopy that reaches the
!     ground (Mahfouf et al. 1995). This routine take into account the spatially 
!     exponential distribution of precip introduced by Entekhabi and Eagleson (1989).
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
!!    USE MODD_CST
!!      
!!    REFERENCE
!!    ---------
!!
!!    Noilhan and Planton (1989)
!!    Belair (1995)
!!    Mahfouf et al. 1995
!!    Decharme and Douville (2006)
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
!!                  31/05/04 (B. Decharme) add the rainfall spatial distribution
!!                      2008 (B. Decharme) add the dripping rate as new diag

!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,ONLY : XLVTT
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*),     INTENT(IN)   :: HRAIN   ! Rainfall spatial distribution
                                              ! 'DEF' = No rainfall spatial distribution
                                              ! 'SGH' = Rainfall exponential spatial distribution
                                              ! 
!
REAL, INTENT(IN)                    :: PTSTEP
!                                      timestep of the integration
!
REAL, DIMENSION(:), INTENT(IN)    :: PRR,  PLEV, PLETR, PMUF
!                                      PRR   = rain rate
!                                      PLEV = latent heat of evaporation over vegetation
!                                      PLETR = evapotranspiration of the vegetation
!                                      PMUF   = fraction of the grid cell reached by the precipitation
!
REAL, DIMENSION(:), INTENT(IN)    :: PVEG, PWRMAX
!                                      PVEG   = fraction of vegetation
!                                      PWRMAX = maximum equivalent water content
!                                               in the vegetation canopy
!
REAL, DIMENSION(:), INTENT(IN)    :: PPSNV
!                                      PPSNV = vegetation covered by snow
!
REAL, DIMENSION(:), INTENT(INOUT) ::  PPG, PWR
!                                      PWR = liquid water retained on the foliage
!                                             of the vegetation at time 't+dt'
!                                      PPG = total water reaching the ground
!
REAL, DIMENSION(:), INTENT(OUT)  ::  PDRIP
!                                    PDRIP = Dripping from the vegetation
!
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PVEG)) :: ZER
!                                  ZER = evaporation rate from the canopy
!
REAL, DIMENSION(SIZE(PVEG)) :: ZRRVEG
!                                  ZRRVEG = intercepted rainfall rate
!
REAL, DIMENSION(SIZE(PVEG)) :: ZWR ! for time stability scheme
!
REAL, DIMENSION(SIZE(PVEG)) :: ZRUIR, ZRUIR2 ! dripping from the vegetation
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('HYDRO_VEG',0,ZHOOK_HANDLE)
ZRUIR (:) = 0.
ZRUIR2(:) = 0.
PDRIP (:) = 0.
ZWR   (:) = 0.
!
!*       1.     EVOLUTION OF THE EQUIVALENT WATER CONTENT Wr
!               --------------------------------------------
!
!evaporation rates
!
ZER(:)    = (PLEV(:)-PLETR(:))  / XLVTT
!
!intercepted rainfall rate
!
ZRRVEG(:) = PVEG(:) * (1.-PPSNV(:)) * PRR(:)
!
!evolution of the intercepted water
!(if we don't consider the runoff)
!
PWR(:)  = PWR(:) - PTSTEP * (ZER(:) - ZRRVEG(:))
!
!When Wr < 0, the direct evaporation
!(i.e., EV-ETR) removes too much
!liquid water from the vegetation
!reservoir.  This is considered as
!negative runoff, and it is stocked
!in ZRUIR2.
!
ZRUIR2(:) = MIN(0.,PWR(:)/PTSTEP)
!
!Wr must be positive
!
PWR(:)    = MAX(0., PWR(:))
!
IF(HRAIN=='SGH')THEN
!        
!*       2.     SPATIALLY EXPONENTIAL DISTRIBUTION OF PRECIPITATION
!               ---------------------------------------------------
!
!  Subgrid dripping from Wr
!
   WHERE(ZRRVEG(:)/=0.0.AND.PWR(:)>0.0)
        ZRUIR(:) = ZRRVEG(:)*EXP(PMUF(:)*(PWR(:)-PWRMAX(:))/(ZRRVEG(:)*PTSTEP))
        ZRUIR(:) = MIN(ZRUIR(:),PWR(:)/PTSTEP) 
   ENDWHERE
!
   IF(PTSTEP>300.)THEN
!
!    if the isba time step is coarser than 5min, the "prediction/correction" method is applied
!    to Wr using the predicted Wr* at the end of the time step for time numerical stability
!
     ZWR(:)   = PWR(:)-PTSTEP*ZRUIR(:)
     ZRUIR(:) = 0.0
!
!    if the dripping is too big, the "prediction/correction" method is applied to Wr using
!    the predicted Wr* at the midle of the time step for time numerical stability 
!    (<=> Runge-Kutta order 1 rang 1)
!
     WHERE(ZRRVEG(:)/=0.0.AND.ZWR(:)<=0.0)
           ZRUIR(:) = ZRRVEG(:)*EXP(PMUF(:)*(PWR(:)-PWRMAX(:))/(ZRRVEG(:)*PTSTEP/2.))
           ZRUIR(:) = MIN(ZRUIR(:),PWR(:)/(PTSTEP/2.))
           ZWR  (:) = PWR(:)-PTSTEP*ZRUIR(:)/2.
           ZRUIR(:) = 0.0
     ENDWHERE
!
!    Calculate the corrected dripping from the predicted Wr*
!
     WHERE(ZRRVEG(:)/=0.0.AND.ZWR(:)>0.0)
          ZRUIR(:) = ZRRVEG(:)*EXP(PMUF(:)*(ZWR(:)-PWRMAX(:))/(ZRRVEG(:)*PTSTEP))
          ZRUIR(:) = MIN(ZRUIR(:),PWR(:)/PTSTEP) 
     ENDWHERE
!
   ENDIF
!
   PWR(:)   = PWR(:)-PTSTEP*ZRUIR(:)  
!
!  As previously Wr must be positive (numerical artefact)
!
   ZRUIR2(:) = ZRUIR2(:) + MIN(0.,PWR(:)/PTSTEP)
   PWR(:)    = MAX( 0., PWR(:) )
!
!  Wr must be smaller then Wrmax
!  Then if Wr remain > Wrmax, there is runoff
!
   ZRUIR(:) = ZRUIR(:) + MAX(0., (PWR(:) - PWRMAX(:)) / PTSTEP )
!   
ELSE
!
! if Wr > Wrmax, there is runoff
!
  ZRUIR(:) = MAX(0., (PWR(:) - PWRMAX(:)) / PTSTEP )
!
ENDIF
!
!Wr must be smaller then Wrmax
!
PWR(:)   = MIN(PWR(:), PWRMAX(:))
!
!
!*       3.     LIQUID WATER REACHING THE GROUND Pg
!               -----------------------------------
!
!Thus, the rate of liquid water reaching the ground is the 
!precipitation plus the vegetation runoff (we also consider the
!negative runoff).
!
PPG(:) = PPG(:) + (1.-PVEG(:)*(1-PPSNV(:))) * PRR(:) + ZRUIR(:) + ZRUIR2(:)
!
PDRIP(:) = ZRUIR(:) + ZRUIR2(:)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('HYDRO_VEG',1,ZHOOK_HANDLE)
END SUBROUTINE HYDRO_VEG
