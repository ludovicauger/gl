!     ######spl
      MODULE MODI_HYDRO_SOIL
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
      SUBROUTINE HYDRO_SOIL(HISBA,                                        &
                       PTSTEP,                                            &
                       PLETR, PLEG, PPG, PEVAPCOR,                        &
                       PWDRAIN,                                           &
                       PC1, PC2, PC3, PC4B, PC4REF, PWGEQ,                &
                       PD_G2, PD_G3, PWSAT, PWFC,                         &
                       PDWGI1, PDWGI2, PLEGI, PD_G1, PCT,                 &
                       PTG,                                               &
                       PWG1, PWG2, PWG3, PWGI1, PWGI2,                    &
                       PDRAIN, HKSAT, PWWILT                              )
!
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*),     INTENT(IN)   :: HISBA   ! type of ISBA version:
!                                             ! '2-L' (default)
!                                             ! '3-L'
!
REAL, INTENT(IN)                  :: PTSTEP
!                                      timestep of the integration (s)
!
REAL, DIMENSION(:), INTENT(IN)    :: PD_G1
!                                      depth of surface ice reservoir (m)
!
REAL, DIMENSION(:), INTENT(IN)    :: PLETR, PLEG, PPG, PEVAPCOR
!                                      PLETR    = evapotranspiration of the vegetation (W m-2)
!                                      PLEG     = latent heat of evaporation over the ground (W m-2)
!                                      PPG      = total water reaching the ground (kg m-2 s-1)
!                                      PEVAPCOR = correction for any excess evaporation 
!                                                from snow as it completely ablates (kg m-2 s-1)
!
REAL, DIMENSION(:), INTENT(IN)    :: PWDRAIN  ! minimum Wg for drainage (m3 m-3)
!
REAL, DIMENSION(:), INTENT(IN)    :: PC1, PC2, PWGEQ, PCT
REAL, DIMENSION(:,:), INTENT(IN)  :: PC3
!                                      soil coefficients
!                                      C1, C2 = coefficients for the moisture calculations (-)
!                                      C3     = coefficient for drainage calculation (m)
!                                      PWGEQ  = equilibrium surface volumetric moisture (m3 m-3)
!                                      PCT    = grid-averaged heat capacity (K m2 J-1)
!
REAL, DIMENSION(:), INTENT(IN)    :: PD_G2, PD_G3, PWSAT, PWFC
!                                      PD_G2 = root depth (m)
!                                      PD_G3 = depth of the soil column (m)
!                                      PWSAT = saturation volumetric water content
!                                              of the soil (m3 m-3)
!                                      PWFC  = field capacity volumetric water
!                                              content (m3 m-3)
!
REAL, DIMENSION(:), INTENT(IN)    :: PC4B, PC4REF
!                                      PC4REF, PC4B = fiiting soil paramter for vertical 
!                                      diffusion (C4) (-)
!
REAL, DIMENSION(:), INTENT(IN)    :: PDWGI1, PDWGI2, PLEGI
!                                      PDWGI1 = surface layer liquid water equivalent 
!                                               volumetric ice content time tendency (m3 m-3)
!                                      PDWGI2 = deep-soil layer liquid water equivalent  
!                                               volumetric ice content time tendency  (m3 m-3)
!                                      PLEGI  = surface soil ice sublimation (W m-2)
!
!
REAL, DIMENSION(:), INTENT(INOUT) :: PTG
!                                      PTG = surface temperature at 't' (K)
!
REAL, DIMENSION(:), INTENT(INOUT) :: PWG1, PWG2, PWG3, PWGI1, PWGI2
REAL, DIMENSION(:), INTENT(OUT)   :: PDRAIN
!                                      PWG1   = near-surface soil moisture at 't+dt' (m3 m-3)
!                                      PWG2   = bulk root-soil moisture at 't+dt' (m3 m-3)
!                                      PWG3   = bulk deep-soil moisture at 't+dt' (m3 m-3)
!                                      PWGI1  = bulk surface-soil ice at 't+dt' (m3 m-3)
!                                      PWGI2  = bulk deep-soil ice at 't+dt' (m3 m-3)
!                                      PDRAIN = drainage (kg m-2 s-1)
!
CHARACTER(LEN=*),     INTENT(IN)  :: HKSAT      ! soil hydraulic profil option
!                                               ! 'DEF'  = ISBA homogenous soil
!                                               ! 'SGH'  = ksat exponential decay
!
REAL, DIMENSION(:), INTENT(IN)    :: PWWILT
!                                    PWWILT = wilting point volumetric water
!                                             content (m3 m-3)
!
!
END SUBROUTINE HYDRO_SOIL
!
!
!
END INTERFACE
!
!
!
END MODULE MODI_HYDRO_SOIL
!     ######spl
      SUBROUTINE HYDRO_SOIL(HISBA,                                        &
                       PTSTEP,                                            &
                       PLETR, PLEG, PPG, PEVAPCOR,                        &
                       PWDRAIN,                                           &
                       PC1, PC2, PC3, PC4B, PC4REF, PWGEQ,                &
                       PD_G2, PD_G3, PWSAT, PWFC,                         &
                       PDWGI1, PDWGI2, PLEGI, PD_G1, PCT,                 &
                       PTG,                                               &
                       PWG1, PWG2, PWG3, PWGI1, PWGI2,                    &
                       PDRAIN, HKSAT, PWWILT                              )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################################################################
!
!!****  *HYDRO_SOIL*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the evolution of the water variables, i.e., the superficial
!     and deep-soil volumetric water content (wg and w2), the equivalent
!     liquid water retained in the vegetation canopy (Wr), the equivalent
!     water of the snow canopy (Ws), and also of the albedo and density of
!     the snow (i.e., ALBS and RHOS).  Also determine the runoff and drainage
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
!!                  15/03/99 A. Boone soil ice modification: advance
!!                           soil ice and liquid water, do budget checks
!!                  25/01/00 A. Boone : fully implicit method for WG2, WG3
!!                  05/03/07 A. Boone : changed drainage diagnostic computation for
!!                                      single bulk-soil option...i.e. for
!!                                      cases when HISBA=2-L or d2>=d3 (HISBA=3-L)
!!                                      for tighter water budget closure 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,     ONLY : XLVTT, XRHOLW, XLMTT, XLSTT, XDAY
USE MODD_ISBA_PAR, ONLY : XWGMIN
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
CHARACTER(LEN=*),     INTENT(IN)   :: HISBA   ! type of ISBA version:
!                                             ! '2-L' (default)
!                                             ! '3-L'
!
REAL, INTENT(IN)                  :: PTSTEP
!                                      timestep of the integration (s)
!
REAL, DIMENSION(:), INTENT(IN)    :: PD_G1
!                                      depth of surface ice reservoir (m)
!
REAL, DIMENSION(:), INTENT(IN)    :: PLETR, PLEG, PPG, PEVAPCOR
!                                      PLETR    = evapotranspiration of the vegetation (W m-2)
!                                      PLEG     = latent heat of evaporation over the ground (W m-2)
!                                      PPG      = total water reaching the ground (kg m-2 s-1)
!                                      PEVAPCOR = correction for any excess evaporation 
!                                                from snow as it completely ablates (kg m-2 s-1)
!
REAL, DIMENSION(:), INTENT(IN)    :: PWDRAIN  ! minimum Wg for drainage (m3 m-3)
!
REAL, DIMENSION(:), INTENT(IN)    :: PC1, PC2, PWGEQ, PCT
REAL, DIMENSION(:,:), INTENT(IN)  :: PC3
!                                      soil coefficients
!                                      C1, C2 = coefficients for the moisture calculations (-)
!                                      C3     = coefficient for drainage calculation (m)
!                                      PWGEQ  = equilibrium surface volumetric moisture (m3 m-3)
!                                      PCT    = grid-averaged heat capacity (K m2 J-1)
!
REAL, DIMENSION(:), INTENT(IN)    :: PD_G2, PD_G3, PWSAT, PWFC
!                                      PD_G2 = root depth (m)
!                                      PD_G3 = depth of the soil column (m)
!                                      PWSAT = saturation volumetric water content
!                                              of the soil (m3 m-3)
!                                      PWFC  = field capacity volumetric water
!                                              content (m3 m-3)
!
REAL, DIMENSION(:), INTENT(IN)    :: PC4B, PC4REF
!                                      PC4REF, PC4B = fiiting soil paramter for vertical 
!                                      diffusion (C4) (-)
!
REAL, DIMENSION(:), INTENT(IN)    :: PDWGI1, PDWGI2, PLEGI
!                                      PDWGI1 = surface layer liquid water equivalent 
!                                               volumetric ice content time tendency (m3 m-3)
!                                      PDWGI2 = deep-soil layer liquid water equivalent  
!                                               volumetric ice content time tendency  (m3 m-3)
!                                      PLEGI  = surface soil ice sublimation (W m-2)
!
!
REAL, DIMENSION(:), INTENT(INOUT) :: PTG
!                                      PTG = surface temperature at 't' (K)
!
REAL, DIMENSION(:), INTENT(INOUT) :: PWG1, PWG2, PWG3, PWGI1, PWGI2
REAL, DIMENSION(:), INTENT(OUT)   :: PDRAIN
!                                      PWG1   = near-surface soil moisture at 't+dt' (m3 m-3)
!                                      PWG2   = bulk root-soil moisture at 't+dt' (m3 m-3)
!                                      PWG3   = bulk deep-soil moisture at 't+dt' (m3 m-3)
!                                      PWGI1  = bulk surface-soil ice at 't+dt' (m3 m-3)
!                                      PWGI2  = bulk deep-soil ice at 't+dt' (m3 m-3)
!                                      PDRAIN = drainage (kg m-2 s-1)
!
CHARACTER(LEN=*),     INTENT(IN)  :: HKSAT      ! soil hydraulic profil option
!                                               ! 'DEF'  = ISBA homogenous soil
!                                               ! 'SGH'  = ksat exponential decay
!
REAL, DIMENSION(:), INTENT(IN)    :: PWWILT
!                                    PWWILT = wilting point volumetric water
!                                             content (m3 m-3)
!
!*      0.2    declarations of local variables
!
!
REAL, DIMENSION(SIZE(PTG))   :: ZWGI1M, ZWG2M, ZWG3M, ZWGI2M
!                                      Prognostic variables of ISBA at 't-dt'
!                                      ZWG2M = root-soil volumetric water content
!                                      ZWG3M = deep-soil volumetric water content
!                                      ZWGI1M = surface-soil volumetric ice content
!                                      ZWGI2M = deep-soil volumetric ice content
!
REAL, DIMENSION(SIZE(PTG))   :: ZETR, ZEG
!                                             ZETR = evapotranspiration rate
!                                             ZEG = evaporation rate from the ground
!
! 
REAL, DIMENSION(SIZE(PTG))   :: ZWSAT, ZWFC
!                                             ZWSAT = Wsat  when ice is present
!                                             ZWFC  = Wfc   when ice is present
!
REAL, DIMENSION(SIZE(PWG3))  :: ZC4
REAL, DIMENSION(SIZE(PWG3))  :: ZWAVG, ZSINK2,                                    &
                                ZFACTOR, ZDRAINCF2, ZDRAINCF3, ZDRAIN2,           &
                                ZDELTA2, ZDELTA3, ZDELTA22, ZDELTA33,             &
                                ZWDRAIN2, ZWDRAIN3
!
REAL, DIMENSION(SIZE(PWG3))  :: ZEXCESSF, ZA2, ZB2, ZC2, ZA3, ZB3, ZC3, ZWDRAIN, ZEXCESSFC
!
REAL, DIMENSION(SIZE(PWG3))  :: ZWLIM2, ZWLIM3, ZWWILT
!
!-------------------------------------------------------------------------------
!
!*       0.     Initialization
!               --------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('HYDRO_SOIL',0,ZHOOK_HANDLE)
ZWSAT(:)     = 0.
ZWFC(:)      = 0.
ZWWILT(:)    = 0.
!
PDRAIN(:)    = 0.
!
ZDRAIN2(:)   = 0.
ZDRAINCF2(:) = 0.
ZDRAINCF3(:) = 0.
ZDELTA2(:)   = 0.0
ZDELTA3(:)   = 0.0
ZDELTA22(:)  = 0.0
ZDELTA33(:)  = 0.0
ZSINK2(:)    = 0.
ZWDRAIN(:)   = 0.0
ZWDRAIN2(:)  = 0.0
ZWDRAIN3(:)  = 0.0
ZA2(:)       = 0.0
ZB2(:)       = 0.0
ZC2(:)       = 0.0
ZA3(:)       = 0.0
ZB3(:)       = 0.0
ZC3(:)       = 0.0
!
ZEXCESSF(:)  = 0.0
!
! Fields at time t-dt
!
ZWG2M(:)     = PWG2(:)
ZWG3M(:)     = PWG3(:)
ZWGI1M(:)    = PWGI1(:)
ZWGI2M(:)    = PWGI2(:)
!-------------------------------------------------------------------------------
!
!
!*       1.     New Wsat
!               --------
!
ZWSAT (:) = PWSAT(:) - ZWGI2M(:)      ! per definition ZWGI2M<PWSAT-0.001
!                                             ! then ZWSAT>0.001
!
ZWFC(:)   = PWFC(:)   * ZWSAT(:) / PWSAT(:)
!
ZWWILT(:) = PWWILT(:) * ZWSAT(:) / PWSAT(:)
!
IF(HKSAT=='SGH')THEN
  ZWLIM2(:)=ZWWILT(:)
  ZWLIM3(:)=PWWILT(:)
ELSE
  ZWLIM2(:)=XWGMIN
  ZWLIM3(:)=XWGMIN
ENDIF
!
!                                           evaporation rates
!
ZETR(:) = PLETR(:) / XLVTT
!
! Remove sublimation from total soil evaporation: this is done
! because ZEG is a liquid water sink term. Sublimation
! is removed from the surface ice tendency equation (below):
! PLEG represents the total of sublimation and evaporation.
! Also, add an additional possible correction which is used if
! evaporation from the snow surface exceeds the last amount of
! snow on the surface as the snow completely ablates (this
! is a very small term and is generally negligible HOWEVER
! it is retained here for a high order water budget):
!
ZEG(:)  = PLEG(:) / XLVTT + PEVAPCOR(:)
!
!-------------------------------------------------------------------------------
!
!*       4.     EVOLUTION OF THE SUPERFICIAL WATER CONTENT WG1
!               ----------------------------------------------
!
!                                           updated values for wg 
!
PWG1(:) = (PWG1(:) - PTSTEP * (PC1(:) * (ZEG(:) - PPG(:)) / XRHOLW    &
                            -  PC2(:) * PWGEQ(:) / XDAY) )            &
          / (1. + PTSTEP * PC2(:) / XDAY)
!
!  
!-------------------------------------------------------------------------------
!
!*       5.     EVOLUTION OF THE DEEP WATER CONTENT WG2 and WG3
!               -----------------------------------------------
!
!*       5.1    2-L ISBA version
!               ----------------
!
IF (HISBA=='2-L') THEN
! 
!
   PWG2(:) = ZWG2M(:) - PTSTEP*(ZEG(:) + ZETR(:) - PPG(:))   &
              / (PD_G2(:) * XRHOLW)
!
ELSE
!
!*       5.2    3-L ISBA version (with only 2 active layers)
!               ----------------
!
  WHERE (PD_G2(:) >= PD_G3(:))
    PWG2(:) = ZWG2M(:) - PTSTEP*(ZEG(:) + ZETR(:) - PPG(:))   &
                / (PD_G2(:) * XRHOLW)
  END WHERE
!
!
!*       5.3    3-L ISBA version (with 3 active layers)
!               ----------------
!
! Linear drainage term check (m3 m-3):
! Use a linear scaling to prevent it from completely drying out the soil. This
! term will, under most conditions, not result in such a drying. Until a more
! rhobust (but more complicated) method is developed for maintaining a minimum river
! flow under dry conditions, this method will be used.
!
  ZWDRAIN2(:)   = PWDRAIN(:)* MAX(0.0, MIN(ZWFC(:),ZWG2M(:))-ZWLIM2)/(ZWFC(:)-ZWLIM2)
  ZWDRAIN3(:)   = PWDRAIN(:)* MAX(0.0, MIN(PWFC(:),ZWG3M(:))-ZWLIM3)/(PWFC(:)-ZWLIM3)
!
! Delta functions:
!
  ZDELTA2(:)    = 0.0
  WHERE( ZWG2M(:) - ZWFC(:) > ZWDRAIN2(:) ) ZDELTA2(:) = 1.0
  !
  ZDELTA3(:)    = 0.0
  WHERE( ZWG3M(:) - PWFC(:) > ZWDRAIN3(:) ) ZDELTA3(:) = 1.0
  !
  !
  WHERE( PD_G2(:) < PD_G3(:))

! evaluate inter-facial water content, grid factor, and diffusion coefficient:

    ZWAVG(:)     = ( ( (ZWG2M(:)**6)* PD_G2(:)          +                       &
                       (ZWG3M(:)**6)*(PD_G3(:)-PD_G2(:)) )/PD_G3(:) )**(1./6.)

    ZFACTOR(:)   = PD_G2(:)/(PD_G3(:)-PD_G2(:))

    ZC4    (:)   = PC4REF(:)*(ZWAVG(:)**PC4B(:))                &
                   *(10.**(-PC4B(:)*PWGI2(:)/(PWSAT(:)-XWGMIN)))
!
! calculate sources/sinks
!
    ZSINK2 (:)   = -(ZEG(:) + ZETR(:) - PPG(:) )/(PD_G2(:)*XRHOLW)

! Compute evolution of water content using linearized equations
! (see Boone 2000, Appendix F.2 for details)
!
! sink terms are treated explicitly, other terms are implicit
!
    ZDRAINCF2(:) = PC3(:,1) / (PD_G2(:) * XDAY)
    ZDELTA22(:)  = ZDELTA2(:)*ZWFC(:) - (1.0-ZDELTA2(:))*ZWDRAIN2(:)
    ZC2(:)       = 1.0 + PTSTEP*(ZDELTA2(:)*ZDRAINCF2(:) + (ZC4(:)/XDAY)) 
    ZB2(:)       = PTSTEP*ZC4(:)/(XDAY*ZC2(:))
    ZA2(:)       = ( ZWG2M(:) + PTSTEP*(ZSINK2(:) + ZDRAINCF2(:)*ZDELTA22(:)) )/ZC2(:)
!
    ZDRAINCF3(:) = PC3(:,2) / ( (PD_G3(:)-PD_G2(:)) * XDAY)
    ZDELTA33(:)  = ZDELTA3(:)*PWFC(:) - (1.0-ZDELTA3(:))*ZWDRAIN3(:)
    ZC3(:)       = 1.0 + PTSTEP*(ZDELTA3(:)*ZDRAINCF3(:) + ZFACTOR(:)*(ZC4(:)/XDAY)) 
    ZB3(:)       = PTSTEP*ZFACTOR(:)*(ZDELTA2(:)*ZDRAINCF2(:) + (ZC4(:)/XDAY) )/ZC3(:)
    ZA3(:)       = ( ZWG3M(:) + PTSTEP*(                                                 &
                     - ZFACTOR(:)*ZDRAINCF2(:)*ZDELTA22(:)                               &
                     +            ZDRAINCF3(:)*ZDELTA33(:)) )/ZC3(:)
!
! Advance volumetric water content values in time:
! system of 2 linear equations:
!
    PWG2(:)      = ( ZA2(:)+ZB2(:)*ZA3(:) )/(1.0 - ZB2(:)*ZB3(:))
    PWG3(:)      = ZA3(:) + ZB3(:)*PWG2(:)
!
! Drainage (kg m-2 s-1): this term is implicit and is extracted directly from
!                        the drainage computation in the above equations.
!
    ZWDRAIN(:)   = (XRHOLW*PC3(:,2)/XDAY)*                                                 &
                   ( ZDELTA3(:)*(PWG3(:)-PWFC(:)) + (1.0-ZDELTA3(:))*ZWDRAIN3(:) )
!
! As drainage is implicit, perform a check to prevent any negative drainage
! (can arise rarely and is generally negligible, but to ensure a high order conservation):
!
    PDRAIN(:)    = MAX(0.0, ZWDRAIN(:))
    PWG3(:)      = PWG3(:) + (PDRAIN(:) - ZWDRAIN(:))*PTSTEP/((PD_G3(:)-PD_G2(:))*XRHOLW)
!
  END WHERE
END IF
!
!-------------------------------------------------------------------------------
!
!*       6.     DRAINAGE FROM THE DEEP SOIL
!               ---------------------------
!
!*       6.1    '2-L' ISBA version
!               ------------------
!
IF (HISBA=='2-L') THEN
!
  ZWDRAIN(:)   = PWDRAIN(:) * MAX(0.0, MIN(ZWFC(:),PWG2(:))-ZWLIM2)/(ZWFC(:)-ZWLIM2)

  ZDRAIN2(:)   =  MAX( MIN(ZWDRAIN(:),PWG2(:)) , PWG2(:)-ZWFC(:) )*PC3(:,1)    &  
                  / (PD_G2(:)*XDAY) * PTSTEP
!
!                                      the deep-soil volumetric water content w2
!                                      is modified consequently
!
  PWG2(:)    = PWG2(:) - ZDRAIN2(:)

  PDRAIN(:)  = ZDRAIN2(:)*PD_G2(:)*XRHOLW/PTSTEP  ! Final output units: kg m-2 s-1
!
!
!*       6.2    '3-L' ISBA version (with only 2 active layers)
!               ------------------
!
ELSE
!
!                                      when w2 > wfc, there is drainage
!
  WHERE (PD_G2(:) >= PD_G3(:))
    ZWDRAIN(:) = PWDRAIN(:) * MAX(0.0, MIN(ZWFC(:),PWG2(:))-ZWLIM2)/(ZWFC(:)-ZWLIM2)

    ZDRAIN2(:) = MAX( MIN(ZWDRAIN(:),PWG2(:)) , PWG2(:)-ZWFC(:) )*PC3(:,1)    &    
                 / (PD_G2(:)*XDAY) * PTSTEP

    PWG2(:)    = PWG2(:) -  ZDRAIN2(:)
    PWG3(:)    = PWG2(:)

    PDRAIN(:)  = ZDRAIN2(:)*PD_G2(:)*XRHOLW/PTSTEP  ! Final output units: kg m-2 s-1
  END WHERE
!
END IF
!
!-------------------------------------------------------------------------------
!
!*       7.     EFFECT OF THE MELTING/FREEZING ON THE SOIL WATER CONTENT
!               --------------------------------------------------------
!
!*       7.1    Effect on surface water liquid and ice reservoirs
!               -------------------------------------------------
!
! First, advance the surface layer ice content using the time tendency
! and sublimation (*heat effect* of sublimation already accounted
! for in latent heat flux calculation):
!           
PWGI1(:) = ZWGI1M(:) + PDWGI1(:) - PLEGI(:)*PTSTEP/(XLSTT*PD_G1(:)*XRHOLW)
!
! Next, update the liquid water content:
!
PWG1(:)  = PWG1(:)  - PDWGI1(:) 
!
! Make sure that ice has not dropped below
! zero due to sublimation (the ONLY way
! it can drop below 0). If it has, then
! freeze the needed liquid water (thus warming the
! layer) to ensure sublimation is accomodated,
! then extract this from liquid water store.
! This is a correction used ONLY when last traces
! of soil ice sublimate within a model time step.
!
ZEXCESSFC(:)= 0.0
!
ZEXCESSF(:) = MAX(0.0, - PWGI1(:))
PWG1(:)     = PWG1(:)  - ZEXCESSF(:)
PWGI1(:)    = PWGI1(:) + ZEXCESSF(:)
ZEXCESSFC(:)= ZEXCESSFC(:) - ZEXCESSF(:)
!
! Modif H.Douville 26/08/03 (global scale)
! Make sure that ice has not raised above 
! saturation (minus XWGMIN) due to sublimation.
! If it has, then melt the needed frozen water 
! (thus cooling the layer) to ensure sublimation 
! is accomodated, then extract this from frozen water store.
!
ZEXCESSF(:) = MIN(0.0, PWSAT(:) - XWGMIN - PWGI1(:))
PWG1(:)     = PWG1(:)  - ZEXCESSF(:)
PWGI1(:)    = PWGI1(:) + ZEXCESSF(:)
ZEXCESSFC(:)= ZEXCESSFC(:) - ZEXCESSF(:)
!
! Make sure that liquid has not dropped below
! minimum threshold: this could arise due to
! evaporation and ice formation. Melt the needed water.
! Normally simply a budget check, i.e. usually small but accounted
! for none-the-less to assure high accuracy.
!
ZEXCESSF(:) = MAX(0.0, XWGMIN - PWG1(:))
PWGI1(:)    = PWGI1(:)  - ZEXCESSF(:)
PWG1(:)     = PWG1(:)   + ZEXCESSF(:)
ZEXCESSFC(:)= ZEXCESSFC(:) + ZEXCESSF(:)
!
! removes very small values due to computation precision
!
WHERE(PWGI1 < 1.0E-10)
   ZEXCESSF(:) = PWGI1(:)
   PWG1(:)     = PWG1(:) + ZEXCESSF(:)
   PWGI1(:)    = 0.0
   ZEXCESSFC(:)= ZEXCESSFC(:) + ZEXCESSF(:)
END WHERE
!
! Cummulative phase change for the ice/liquid budget corrections:
!
PTG(:)        = PTG(:) - ZEXCESSFC(:)*XLMTT*PCT(:)*XRHOLW*PD_G1(:)
!
!
!*       7.2    Effect on deep-soil liquid and ice reservoirs
!               ---------------------------------------------
!
! Update the ice content using the ice tendency:
! Since this reservoir includes surface reservoir, add
! any changes in ice content due to sublimation:
!
PWGI2(:) = ZWGI2M(:) + PDWGI2(:) - PLEGI(:)*PTSTEP/(XLSTT*PD_G2(:)*XRHOLW)
!
! Update the liquid water content:
!
PWG2(:)   = PWG2(:)   - PDWGI2(:)
!
! Make sure that ice has not dropped below
! zero due to sublimation (as above).
!
ZEXCESSF(:) = MAX(0.0, -PWGI2(:))
PWG2(:)     = PWG2(:)  - ZEXCESSF(:)
PWGI2(:)    = PWGI2(:) + ZEXCESSF(:)
!
! Budget check of minimum threshold for liquid
! water as for surface: MUCH LESS likely
! to be utilized, but retained for accuracy
! in energy and water balance (as above).
!
ZEXCESSF(:) = MAX(0.0, XWGMIN - PWG2(:))
PWGI2(:)    = PWGI2(:)  - ZEXCESSF(:)
PWG2(:)     = PWG2(:)   + ZEXCESSF(:)
!
! removes very small values due to computation precision
!
WHERE(PWGI2 < 1.0E-10 * PTSTEP) PWGI2 = 0.
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('HYDRO_SOIL',1,ZHOOK_HANDLE)
END SUBROUTINE HYDRO_SOIL


