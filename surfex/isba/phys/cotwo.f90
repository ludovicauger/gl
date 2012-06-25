!     ######spl
MODULE MODI_COTWO
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!################
!
INTERFACE
!
    SUBROUTINE COTWO(PAN, PPST, PGS, PGC, PCSP,                             &
                     PDS, PDMAX, PIA, PF2, PGAMMT,                          &
                     PFZERO, PGMEST, PEPSO, PANMAX ,PGPP, PRD               )
!
!                                      Atmospheric forcing:
REAL, DIMENSION(:),   INTENT(IN):: PCSP, PF2, PIA, PDS,PGAMMT
!                                      PCSP  = atmospheric concentration of CO2
!                                      PF2   = normalized soil water stress
!                                      PIA   = incident solar radiation
!	                               PDS   = saturation deficit of atmosphere
!                                              verses the leaf surface (with correction)
!                                      PGAMMT = compensation point
!
!                                      Time constants:
!
REAL, DIMENSION(:), INTENT(IN)  :: PFZERO, PEPSO, PANMAX, PGMEST, PGC, PDMAX
!                                      PFZERO    = ideal value of F, no photorespiration 
!                                                  or saturation deficit
!                                      PEPSO     = maximum initial quantum use efficiency 
!                                                  (kgCO2 J-1 PAR)
!                                      PGAMM     = CO2 conpensation concentration (kgCO2 kgAir-1)
!                                      PQDGAMM   = Q10 function for CO2 conpensation 
!                                                  concentration
!                                      PANMAX    = maximum net assimilation
!                                      PGMEST    = temperature response 
!                                                  of mesophyll conductance
!                                      PGC       = cuticular conductance (m s-1)
!                                      PDMAX     = maximum saturation deficit of 
!                                                  atmosphere tolerate by vegetation
!
!                                      CO2 model outputs:
REAL, DIMENSION(:),  INTENT(OUT):: PAN, PGS, PPST
!                                      PAN   = Net assimilation of CO2
!                                      PGS   = Leaf conductance
!                                      PPST  = Photosynthesis
REAL, DIMENSION(:),  INTENT(OUT):: PGPP,PRD
!                                      PGPP  = Gross Primary Production
!                                      PRD   = Dark Respiration
!
END SUBROUTINE COTWO
!
END INTERFACE
!
END MODULE MODI_COTWO
!     ######spl
    SUBROUTINE COTWO(PAN, PPST, PGS, PGC, PCSP,                      &
                     PDS, PDMAX, PIA, PF2, PGAMMT,                   &
                     PFZERO, PGMEST, PEPSO, PANMAX, PGPP, PRD        )
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   #########################################################################
!
!!****  *COTWO*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates net assimilation of CO2 and leaf conductance.
!              
!!**  METHOD
!!    ------
!     Calvet et al. 1998 Forr. Agri. Met. [from model of Jacobs(1994)]
!!
!!    EXTERNAL
!!    --------
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      
!!    USE MODD_CO2V_PAR
!!
!!    REFERENCE
!!    ---------
!!
!!    Calvet et al. 1998 Forr. Agri. Met. 
!!      
!!    AUTHOR
!!    ------
!!
!!	A. Boone           * Meteo-France *
!!      (following Belair)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    27/10/97 
!!    L. Jarlan     27/10/04 : Add of photosynthesis (PPST variable) as output
!!                              of the routine in order to manage the calculation
!!                              of Soil respiration in cotwores and cotworestress
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!!
!-------------------------------------------------------------------------------
!
USE MODD_CSTS,     ONLY : XMV, XMD, XRHOLW
USE MODD_CO2V_PAR, ONLY : XRDCF, XAIRTOH2O, XCO2TOH2O, XCONDSTMIN
!
!*       0.     DECLARATIONS
!               ------------
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!                                      Atmospheric forcing:
REAL, DIMENSION(:),   INTENT(IN):: PCSP, PF2, PIA, PDS,PGAMMT
!                                      PCSP  = atmospheric concentration of CO2
!                                      PF2   = normalized soil water stress
!                                      PIA   = incident solar radiation
!	                               PDS   = saturation deficit of atmosphere
!                                              verses the leaf surface (with correction)
!                                      PGAMMT = compensation point
!
!                                      Time constants:
!
REAL, DIMENSION(:), INTENT(IN)  :: PFZERO, PEPSO, PANMAX, PGMEST, PGC, PDMAX
!                                      PFZERO    = ideal value of F, no photorespiration 
!                                                  or saturation deficit
!                                      PEPSO     = maximum initial quantum use efficiency 
!                                                  (kgCO2 J-1 PAR)
!                                      PGAMM     = CO2 conpensation concentration (kgCO2 kgAir-1)
!                                      PQDGAMM   = Q10 function for CO2 conpensation 
!                                                  concentration
!                                      PANMAX    = maximum net assimilation
!                                      PGMEST    = temperature response 
!                                                  of mesophyll conductance
!                                      PGC       = cuticular conductance (m s-1)
!                                      PDMAX     = maximum saturation deficit of 
!                                                  atmosphere tolerate by vegetation       
!
!                                      CO2 model outputs:
REAL, DIMENSION(:),  INTENT(OUT) :: PAN, PGS, PPST
REAL, DIMENSION(:),  INTENT(OUT) :: PGPP, PRD
!                                      PAN   = Net assimilation of CO2
!                                      PGS   = Leaf conductance
!                                      PPST  = Photosynthesis
!
!
!*      0.2    declarations of local variables
!
!
!
REAL, DIMENSION(SIZE(PAN)) :: ZLEF, ZRD, ZAMIN
!	                                    ZLEF    = leaf transpiration 
!                                       ZRD     = dark respiration
!                                       ZAMIN   = minimum net 
!                                                       assimilation
!
REAL, DIMENSION(SIZE(PAN)) :: ZGSC, ZAM, ZCI, ZCSP, ZGS
!                                       ZGSC    = stomatal conductance to CO2
!                                       ZAM     = net assimilation as a 
!                                                 function of CO2 deficit
!                                       ZCI     = Leaf Internal concentration 
!                                                       of CO2
!                                       ZCSP    = atmospheric concentration 
!                                                       of CO2
!
REAL, DIMENSION(SIZE(PAN)) :: ZGC
!                                       ZGC     = cuticular conductance (m s-1)
!
!-------------------------------------------------------------------------------
!
!*       X.     COMPUTE PRELIMINARY QUANITIES NEEDED FOR CO2 MODEL
!               --------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COTWO',0,ZHOOK_HANDLE)
ZLEF(:)    = 0.0                                  ! initialize leaf transpiration
!
!
!
!*       X.     BEGIN CO2 MODEL:
!               ----------------
!
!                                                          Equation #s in 
!                                                          Jacob's Thesis:
ZGC(:)   = PGC(:)
ZCSP(:)  = MAX(PCSP(:),PGAMMT(:)+1.e-6)
!
CALL CCRAPC1(ZCI,PGAMMT,ZCSP,PDS,PDMAX,                  & ! Eq. 3.21 
             PF2,PGMEST,PFZERO,ZGC                       )
!
CALL CCPHOTON(ZGC,ZAMIN,ZCSP,PGMEST,PGAMMT)                ! Eq. 3.23 
!
CALL CCPHOTO(PAN,PPST, ZAM,PRD,ZCI,PIA,                  & ! Eq. 3.12 
             PGAMMT,PGMEST,                              &
             PEPSO,PANMAX,ZAMIN, PGPP                          )
!             
CALL CCSTOM2(ZGSC,ZCSP,PDS,ZAMIN,ZLEF,ZCI,PAN,           & ! Eq. 3.28 
             PRD,ZAM,PDMAX)
!
!   Iterate bewteen GSC and LEF:
!
! Iterations are for stomatal conductance and stomatal evaporation only
!
ZGS(:) = 1.6*ZGSC(:)
!
CALL CCTRANSP(ZLEF,ZGS,PDS)                                ! Eq. 3.5 
!
CALL CCSTOM2(ZGSC,ZCSP,PDS,ZAMIN,ZLEF,ZCI,PAN,           & ! Eq. 3.28 
             PRD,ZAM,PDMAX)
!             
ZGS(:) = 1.6*ZGSC(:)
!
CALL CCTRANSP(ZLEF,ZGS,PDS)                                ! Eq. 3.5 
!
CALL CCSTOM2(ZGSC,ZCSP,PDS,ZAMIN,ZLEF,ZCI,PAN,           & ! Eq. 3.28 
             PRD,ZAM,PDMAX)
!
!   End of iterations
!
! Final calculation of leaf conductance (stomatal AND cuticular)
!
CALL CCSTOM(ZGC,PGS,ZGSC)
!
!*       X.     CONTAINS INTERNAL FUNCTIONS
!               ---------------------------
!
IF (LHOOK) CALL DR_HOOK('COTWO',1,ZHOOK_HANDLE)
CONTAINS
!
   SUBROUTINE CCRAPC1(PCI,PGAMMT,PCSP,PDS,PDMAX,            &
                      PF2,PGMEST,PFZERO,PGC                )
   ! Eq. 3.21 in Jacobs' thesis
   !
   !
   !*      0.1    declarations of arguments
   !
   !
   REAL, DIMENSION(:), INTENT(IN)      :: PCSP, PDS, PF2, PGAMMT
   !                                      PCSP   = atmospheric concentration 
   !                                              of CO2
   !    	                          PDS    = saturation deficit of 
   !                                      atmosphere versus the leaf surface 
   !                                      (with correction)
   !                                      PF2    = soil water stress factor
   !                                      PGAMMT = compensation point
   !
   REAL, DIMENSION(:), INTENT(IN)      :: PFZERO, PGMEST, PGC, PDMAX
   !                                      PFZERO = ideal value of F, no photorespiration
   !                                               or saturation deficit 
   !                                      PGMEST = temperature response 
   !                                               of mesophyll conductance
   !                                      PGC    = cuticular conductance (m s-1)
   !                                      PDMAX  = maximum saturation deficit of 
   !                                               atmosphere tolerate by vegetation
   !
   REAL, DIMENSION(:), INTENT(OUT)      :: PCI
   !                                       PCI   = Leaf Internal concentration 
   !                                                of CO2 
   !
   !*      0.2    declarations of local variables
   !
   REAL, DIMENSION(SIZE(PF2)) :: ZF, ZFMIN, ZDRAP
   !                                       ZF    = factor related to diffusion
   !                                       ZFMIN = minimum f factor
   !                                       ZDRAP = ratio Ds/Dmax
   !
   !--------------------------------------------------------------------------------
   !
   !
   REAL(KIND=JPRB) :: ZHOOK_HANDLE
   IF (LHOOK) CALL DR_HOOK('COTWO:CCRAPC1',0,ZHOOK_HANDLE)
   ZFMIN(:) = PGC(:)/(PGC(:)+PGMEST(:))                                  ! fmin
   !
   ! fmin <= f0, and so f <= f0
   ZFMIN(:) = MIN(ZFMIN(:),PFZERO(:))
   !
   ! fmin > 0, and so PCI > PGAMMT
   ZFMIN(:) = MAX(ZFMIN(:),1.E-10)
   !
   ! f from specific humidity deficit ds (g kg-1)
   !
   ZDRAP(:)=MIN(1.0,PDS(:)/PDMAX(:))
   ZF(:)  = PFZERO(:)*(1.0-ZDRAP(:)) + ZFMIN(:)*ZDRAP(:)
   !
   ! ci/cs ratio = f+(1.-f)*gammt/cs ; internal leaf CO2 concentration:
   !
   PCI(:) = PCSP(:)*(ZF(:)+(1.0-ZF(:))*PGAMMT(:)/PCSP(:))
   !
   IF (LHOOK) CALL DR_HOOK('COTWO:CCRAPC1',1,ZHOOK_HANDLE)
   END SUBROUTINE CCRAPC1
   !
   !
   !
   SUBROUTINE CCPHOTO(PAN,PPST, PAM,PRD,PCI,PIA,                  &
                      PGAMMT,PGMEST,                              &
                      PEPSO,PANMAX, PAMIN, PGPP                    )            
   ! Eq. 3.12 in Jacobs' thesis
   !
   !
   !*      0.1    declarations of arguments
   !
   !
   REAL, DIMENSION(:), INTENT(IN)      :: PCI, PIA,               &
                                          PGAMMT, PGMEST
   !                                      PCI      = Leaf Internal concentration 
   !                                                 of CO2
   !                                      PIA      = incident solar radiation
   !                                      PGAMMT   = compensation point
   !                                      PGMEST   = temperature response of 
   !                                                 mesophyll conductance
   REAL, DIMENSION(:), INTENT(IN)      :: PEPSO,PANMAX, PAMIN
   !                                      PEPSO     = maximum initial quantum use 
   !                                       efficiency (kgCO2 J-1 PAR m3 kgAir-1) 
   !                                      PANMAX    = maximum net assimilation
   !                                      PAMIN     = minimum net assimilation
   !
   REAL, DIMENSION(:), INTENT(OUT)      ::PAN, PPST, PRD, PAM, PGPP
   !                                      PAN      = Net assimilation of CO2            
   !                                      PPST     = Photosynthesis
   !                                      PRD      = Dark respiration
   !                                      PAM      = net assimilation as a 
   !                                                 function of CO2 deficit
   !                                      PGPP     = Gross Primary Production
   !*      0.2    declarations of local variables
   !
   REAL, DIMENSION(SIZE(PAN)) :: ZEPS
   !                                       ZEPS   = initial quantum 
   !                                                use efficiency
   !
   !--------------------------------------------------------------------------------
   !
   ! Initial quantum use efficiency (kgCO2 J-1 PAR m3 kgAir-1):
   ! 
     REAL(KIND=JPRB) :: ZHOOK_HANDLE
     IF (LHOOK) CALL DR_HOOK('COTWO:CCPHOTO',0,ZHOOK_HANDLE)
     ZEPS(:)   = PEPSO(:)*(PCI(:) - PGAMMT(:))/(PCI(:) + 2.0*PGAMMT(:))
   !
   ! light response curve (kgCO2 kgAir-1 m s-1)
   !
     PAM(:) = PGMEST(:)*(PCI(:)-PGAMMT(:))
   !
     PAM(:) = PANMAX(:)*(1.0 - EXP(-PAM(:)/PANMAX(:)))
     PAM(:) = MAX(PAM(:),PAMIN(:))
     PRD(:) = PAM(:)*XRDCF
     PAN(:) = (PAM(:) + PRD(:))*( 1.0 - EXP(-ZEPS(:)*PIA(:) &
                /(PAM(:) + PRD(:))) ) - PRD(:)
     PAN(:) = MAX(-PRD(:),PAN(:))
     PGPP(:)=PRD(:)+PAN(:)
     PPST(:)= (PAM(:) + PRD(:))*( 1.0 - EXP(-ZEPS(:)*PIA(:) &
                /(PAM(:) + PRD(:))) )
     PPST(:)= MAX(-PRD(:),PPST(:))
   !
   IF (LHOOK) CALL DR_HOOK('COTWO:CCPHOTO',1,ZHOOK_HANDLE)
   END SUBROUTINE CCPHOTO
   !
   !
   SUBROUTINE CCPHOTON(PGC,PAMIN,PCSP,PGMEST,PGAMMT)
   ! Eq. 3.23 in Jacobs' thesis
   !
   !
   !
   !*      0.1    declarations of arguments
   !
   !  
   REAL, DIMENSION(:), INTENT(IN)      :: PCSP, PGAMMT, PGMEST, PGC
   !                                      PCSP     = atmospheric concentration of CO2
   !                                      PGAMMT   = compensation point
   !                                      PGMEST   = temperature response of 
   !                                                 mesophyll conductance
   !                                      PGC      = cuticular conductance (m s-1)
   !
   REAL, DIMENSION(:), INTENT(OUT)     :: PAMIN
   !                                      PAMIN    = Minimum net assimilation of CO2            
   !
   !*      0.2    declarations of local variables
   !
   REAL, DIMENSION(SIZE(PCSP)) :: ZCMIN
   !                                       ZCMIN = minimim internal leaf
   !                                               CO2 concentration
   !
   !--------------------------------------------------------------------------------
   !
   !
   REAL(KIND=JPRB) :: ZHOOK_HANDLE
   IF (LHOOK) CALL DR_HOOK('COTWO:CCPHOTON',0,ZHOOK_HANDLE)
   ZCMIN(:) = (PGC(:)*PCSP(:) + PGMEST(:)*PGAMMT(:))/         &
                  (PGMEST(:)+PGC(:))
   !
   ! residual photosynthesis rate (kgCO2 kgAir-1 m s-1)
   !
   PAMIN(:) = PGMEST(:)*(ZCMIN(:)-PGAMMT(:))
   !
   !
   IF (LHOOK) CALL DR_HOOK('COTWO:CCPHOTON',1,ZHOOK_HANDLE)
   END SUBROUTINE CCPHOTON
   !
   !
   SUBROUTINE CCSTOM2(PGSC,PCSP,PDS,PAMIN,PLEF,PCI,PAN,PRD,PAM,PDMAX)
   !
   ! Eq. 3.28 in Jacobs' thesis
   !
   !
   !*      0.1    declarations of arguments
   !
   REAL, DIMENSION(:), INTENT(IN)      :: PCSP, PDS, PDMAX
   !                                      PCSP  = atmospheric concentration of CO2
   !    	                              PDS   = saturation deficit of atmosphere
   !                                              verses the leaf surface (with correction)
   !                                      PDMAX = maximum saturation deficit of 
   !                                              atmosphere tolerate by vegetation
   !
   !
   !
   REAL, DIMENSION(:), INTENT(IN)      :: PAMIN, PLEF, PCI, PAN, PRD, PAM
   !                                      PAMIN    = minimum net assimilation
   !	                                  PLEF     = leaf transpiration (kgH20 kgAir-1 m s-1)
   !                                      PCI      = Leaf Internal concentration 
   !                                                 of CO2
   !                                      PAN      = Net assimilation of CO2            
   !                                      PRD      = Dark respiration
   !                                      PAM      = net assimilation as a 
   !                                                 function of CO2 deficit
   !
   REAL, DIMENSION(:), INTENT(OUT)    :: PGSC
   !                                      PGSC    = stomatal conductance to CO2
   !
   !*      0.2    declarations of local variables
   !
   !
   REAL, DIMENSION(SIZE(PAN)) :: ZAGR, ZAG, ZDRAP
   !                                        ZAGR = assimilation rate ratio
   !                                        ZAG  = modified gross assimilation 
   !                                               rate
   !
   !--------------------------------------------------------------------------------
   !
   !
   REAL(KIND=JPRB) :: ZHOOK_HANDLE
   IF (LHOOK) CALL DR_HOOK('COTWO:CCSTOM2',0,ZHOOK_HANDLE)
   ZAGR(:) = (PAN(:) + PRD(:))/(PAM(:) + PRD(:))   
   !
   ZDRAP(:)=MIN(1.0,PDS(:)/PDMAX(:))
   ZAG(:)  = PAN(:) - PAMIN(:)*ZDRAP(:)*ZAGR(:) +     &
                 PRD(:)*(1.0-ZAGR(:))
   !
   ! stomatal conductance for CO2 (m s-1):
   !
   PGSC(:) = ZAG(:)/(PCSP(:) - PCI(:))
   !
   PGSC(:) = MAX( XCONDSTMIN, PGSC(:))
   !
   PGSC(:) = PGSC(:) + XAIRTOH2O*PLEF(:)*( (PCSP(:) +      &
             PCI(:))/(2.0*(PCSP(:) - PCI(:))) )
   !

   IF (LHOOK) CALL DR_HOOK('COTWO:CCSTOM2',1,ZHOOK_HANDLE)
   END SUBROUTINE CCSTOM2
   !
   !
   !
   SUBROUTINE CCSTOM(PGC,PGS,PGSC)
   ! Eq. 3.16 in Jacobs' thesis
   !
   !
   !*      0.1    declarations of arguments
   !
   !
   REAL, DIMENSION(:), INTENT(IN)      :: PGSC, PGC
   !                                      PGSC = stomatal conductance to CO2
   !                                      PGC  = cuticular conductance (m s-1)
   !
   REAL, DIMENSION(:), INTENT(OUT)     :: PGS
   !                                      PGS  = leaf conductance for H2O
   !
   !--------------------------------------------------------------------------------
   !
   ! leaf conductance:
   !
   !
   REAL(KIND=JPRB) :: ZHOOK_HANDLE
   IF (LHOOK) CALL DR_HOOK('COTWO:CCSTOM',0,ZHOOK_HANDLE)
   PGS(:) = XCO2TOH2O*PGSC(:) + PGC(:)
   !
   IF (LHOOK) CALL DR_HOOK('COTWO:CCSTOM',1,ZHOOK_HANDLE)
   END SUBROUTINE CCSTOM
   !
   !
   !
   SUBROUTINE CCTRANSP(PLEF,PGS,PDS)
   ! Eq. 3.5 in Jacobs' thesis
   !
   !
   !*      0.1    declarations of arguments
   !
   !
   REAL, DIMENSION(:), INTENT(IN)      :: PDS, PGS
     !    	                          PDS   = saturation deficit of atmosphere
   !                                      versus the leaf surface (with correction)
   !                                      PGS   = leaf conductance to H2O
   !
   REAL, DIMENSION(:), INTENT(OUT)     :: PLEF
   !                                      PLEF  = transpiration 
   !
   !--------------------------------------------------------------------------------
   !
   ! compute transpiration (kgH2O kgAir-1 m s-1) from specific
   ! humidity deficit
   !
   REAL(KIND=JPRB) :: ZHOOK_HANDLE
   IF (LHOOK) CALL DR_HOOK('COTWO:CCTRANSP',0,ZHOOK_HANDLE)
   PLEF(:) = PGS(:)*PDS(:)
   !
   IF (LHOOK) CALL DR_HOOK('COTWO:CCTRANSP',1,ZHOOK_HANDLE)
   END SUBROUTINE CCTRANSP
!	
END SUBROUTINE COTWO
