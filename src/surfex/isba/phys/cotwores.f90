!      #############
MODULE MODI_COTWORES
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!      #############
!
INTERFACE
!
    SUBROUTINE COTWORES(CRESPSL,PTSTEP, PANF, PPSTF, PABC, PPOI, PAN, PPST, PANDAY, &
               PANFM,PCSP, PTG, PT2, PWG1,                                          &
               PSW_RAD, PRA, PQA, PQSAT, PLE, PPSNV, PDELTA, PF2,                   &
               PLAI, PVEG, PRS, PZENITH, PCO2FLUX, PGC, PRHOA,                      &
               PFZERO, PEPSO, PGAMM, PQDGAMM, PGMES, PQDGMES,                       &
               PT1GMES, PT2GMES, PAMAX, PQDAMAX, PT1AMAX, PT2AMAX, PIACAN, PRE25,   &
               PGPP, PRDK)
!
!
CHARACTER(LEN=*), INTENT(IN) :: CRESPSL    ! Soil Respiration
!                                            ! 'DEF' = Norman 1992
!                                            ! 'PRM' = Rivalland PhD Thesis (2003)
REAL,              INTENT(IN)  :: PTSTEP     ! time-step
REAL, DIMENSION(:),INTENT(IN)  :: PABC       ! abscissa needed for integration
!                                            ! of net assimilation and stomatal
!                                            ! conductance over canopy depth
REAL, DIMENSION(:),INTENT(IN)  :: PPOI       ! Gaussian weights (as above)
!
REAL,DIMENSION(:),INTENT(IN):: PCSP, PTG, PT2, PWG1, PF2, PSW_RAD, PRA
!                                    PCSP  = atmospheric concentration of CO2
!                                    PTG   = updated leaf temperature
!                                    PT2   = root-zone temperature
!                                    PWG1  = surface soil water content
!                                    PF2   = normalized soil water stress factor
!                                    PSW_RAD = incident solar radiation
!                                    PRA   = aerodynamic resistance
!
REAL,DIMENSION(:),INTENT(IN):: PQA, PQSAT, PLE, PPSNV, PDELTA, PLAI, PVEG, PRHOA
!                                    PQA   = atmospheric mixing ratio
!                                    PQSAT = surface saturation mixing ratio
!                                    PLE   = evapotranspiration (kgH2O kgAir-1 m s-1)
!                                    PPSNV = snow cover fraction
!                                    PDELTA= fraction of the foliage covered
!                                        by intercepted water
!                                    PLAI  = leaf area index
!                                    PVEG  = vegetation fraction
!                                    PRHOA = air density
!
REAL,DIMENSION(:),INTENT(IN):: PZENITH
!	                             PZENITH = solar zenith angle needed 
!                                    for computation of diffusuion of solar
!                                    radiation: for CO2 model.
!
REAL,DIMENSION(:),INTENT(IN):: PFZERO, PEPSO, PGAMM, PQDGAMM, PGMES, PGC,           &
                               PQDGMES, PT1GMES, PT2GMES, PAMAX, PQDAMAX,           &
                               PT1AMAX, PT2AMAX, PRE25    
!                                    PFZERO    = ideal value of F, no photorespiration or 
!                                                saturation deficit
!                                    PEPSO     = maximum initial quantum use efficiency 
!                                                (kgCO2 J-1 PAR m3 kgAir-1)
!                                    PGAMM     = CO2 conpensation concentration (kgCO2 kgAir-1)
!                                    PQDGAMM   = Q10 function for CO2 conpensation 
!                                                concentration
!                                    PGMES     = mesophyll conductance (m s-1)
!                                    PGC       = cuticular conductance (m s-1)
!                                    PQDGMES   = Q10 function for mesophyll conductance 
!                                    PT1GMES   = reference temperature for computing 
!                                                compensation concentration function for 
!                                                mesophyll conductance: minimum temperature 
!                                    PT2GMES   = reference temperature for computing 
!                                                compensation concentration function for 
!                                                mesophyll conductance: maximum temperature
!                                    PAMAX     = leaf photosynthetic capacity (kg m-2 s-1)
!                                    PQDAMAX   = Q10 function for leaf photosynthetic capacity
!                                    PT1AMAX   = reference temperature for computing 
!                                                compensation concentration function for leaf 
!                                                photosynthetic capacity: minimum temperature
!                                    PT2AMAX   = reference temperature for computing 
!                                                compensation concentration function for leaf 
!                                                photosynthetic capacity: maximum temperature
!                                    PRE25     =Ecosystem respiration parameter (kg/kg.m.s-1)
!
REAL,DIMENSION(:),INTENT(INOUT):: PAN, PPST, PANDAY, PRS, PANFM, PGPP, PRDK
!                                    PAN   = Net assimilation of CO2
!                                    PPST  = Photosynthesis
!                                    PANDAY= Daily Net assimilation of CO2
!                                    PRS   = stomatal resistance
!                                    PANFM = maximum leaf assimilation
!                                    PGPP  = Gross Primary Production
!                                    PRDK  = Dark Respiration
!
REAL,DIMENSION(:),INTENT(OUT):: PANF,PPSTF
!	                             PANF  = total assimilation over canopy
!	                             PPSTF  = total photosynthesis over canopy
!
REAL,DIMENSION(:),INTENT(OUT):: PCO2FLUX
!	                             PCO2FLUX  = CO2 flux towards atmosphere
!
REAL, DIMENSION(:,:), INTENT(OUT) :: PIACAN ! PAR in the canopy at different gauss level

END SUBROUTINE COTWORES
!
END INTERFACE
!
END MODULE MODI_COTWORES
!
!     ######spl
SUBROUTINE COTWORES(CRESPSL,PTSTEP, PANF, PPSTF,PABC, PPOI, PAN, PPST, PANDAY, &
          PANFM,PCSP, PTG, PT2, PWG1,                                          &
          PSW_RAD, PRA, PQA, PQSAT, PLE, PPSNV, PDELTA, PF2,                   &
          PLAI, PVEG, PRS, PZENITH, PCO2FLUX, PGC, PRHOA,                      &
          PFZERO, PEPSO, PGAMM, PQDGAMM, PGMES, PQDGMES,                       &
          PT1GMES, PT2GMES, PAMAX, PQDAMAX, PT1AMAX, PT2AMAX, PIACAN, PRE25,   &
          PGPP, PRDK)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   #########################################################################
!
!!****  *COTWORES*  
!!
!!    PURPOSE
!!    -------
!!
!!    Calculates net assimilation of CO2 and leaf conductance.
!!              
!!**  METHOD
!!    ------
!!    Calvet et al. 1998 Forr. Agri. Met. [from model of Jacobs(1994)]
!!
!!    EXTERNAL
!!    --------
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      
!!    USE MODD_CST
!!    USE MODD_CO2V_PAR
!!    USE MODI_COTWO
!!    USE MODI_CCETR
!!    USE MODE_THERMOS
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
!!      V. Masson and V. Rivailland 12/2003 modificatino of ISBA routines order
!!      L. Jarlan   27/10/04 : add of T2 to calculate soil respiration and use
!!                              of CRESPSL key to manage the calculation of soil
!!                              respiration
!!                             PAN et PPST in kgCO2 m-2 s-1 to be fully
!!                              compatible with vegetation growth module (lailoss.f90)
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!-------------------------------------------------------------------------------
!
!
USE MODD_CSTS,     ONLY : XMD, XTT, XRHOLW, XLVTT
USE MODD_CO2V_PAR, ONLY : XPARCF,XRDCF, XRACCF, XCONDCTMIN, XDMAX_AGS
!
USE MODI_CCETR
USE MODI_COTWO
!
!
!*       0.     DECLARATIONS
!               ------------
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!
CHARACTER(LEN=*), INTENT(IN) :: CRESPSL    ! Soil Respiration
!                                            ! 'DEF' = Norman 1992
!                                            ! 'PRM' = Rivalland PhD Thesis (2003)
REAL,              INTENT(IN)  :: PTSTEP     ! time-step
REAL, DIMENSION(:),INTENT(IN)  :: PABC       ! abscissa needed for integration
!                                            ! of net assimilation and stomatal
!                                            ! conductance over canopy depth
REAL, DIMENSION(:),INTENT(IN)  :: PPOI       ! Gaussian weights (as above)
!
REAL,DIMENSION(:),INTENT(IN):: PCSP, PTG, PT2, PWG1, PF2, PSW_RAD, PRA 
!                                    PCSP  = atmospheric concentration of CO2
!                                    PTG   = updated leaf temperature
!                                    PT2   = root-zone temperature
!                                    PWG1  = surface soil water content
!                                    PF2   = normalized soil water stress factor
!                                    PSW_RAD = incident solar radiation
!                                    PRA   = aerodynamic resistance
!
REAL,DIMENSION(:),INTENT(IN):: PQA,  PQSAT, PLE, PPSNV, PDELTA, PLAI, PVEG, PRHOA
!                                    PQA   = atmospheric mixing ratio
!                                    PQSAT = surface saturation mixing ratio
!                                    PLE   = evapotranspiration (kgH2O kgAir-1 m s-1)
!                                    PPSNV = snow cover fraction
!                                    PDELTA= fraction of the foliage covered
!                                        by intercepted water
!                                    PLAI  = leaf area index
!                                    PVEG  = vegetation fraction
!                                    PRHOA = air density
!
REAL,DIMENSION(:),INTENT(IN):: PZENITH
!	                             PZENITH = solar zenith angle needed 
!                                    for computation of diffusuion of solar
!                                    radiation: for CO2 model.
!
REAL,DIMENSION(:),INTENT(IN):: PFZERO, PEPSO, PGAMM, PQDGAMM, PGMES, PGC,           &
                               PQDGMES, PT1GMES, PT2GMES, PAMAX, PQDAMAX,           &
                               PT1AMAX, PT2AMAX, PRE25    
!                                    PFZERO    = ideal value of F, no photorespiration or 
!                                                saturation deficit
!                                    PEPSO     = maximum initial quantum use efficiency 
!                                                (kgCO2 J-1 PAR m3 kgAir-1)
!                                    PGAMM     = CO2 conpensation concentration (kgCO2 kgAir-1)
!                                    PQDGAMM   = Q10 function for CO2 conpensation 
!                                                concentration
!                                    PGMES     = mesophyll conductance (m s-1)
!                                    PGC       = cuticular conductance (m s-1)
!                                    PQDGMES   = Q10 function for mesophyll conductance 
!                                    PT1GMES   = reference temperature for computing 
!                                                compensation concentration function for 
!                                                mesophyll conductance: minimum temperature 
!                                    PT2GMES   = reference temperature for computing 
!                                                compensation concentration function for 
!                                                mesophyll conductance: maximum temperature
!                                    PAMAX     = leaf photosynthetic capacity (kg m-2 s-1)
!                                    PQDAMAX   = Q10 function for leaf photosynthetic capacity
!                                    PT1AMAX   = reference temperature for computing 
!                                                compensation concentration function for leaf 
!                                                photosynthetic capacity: minimum temperature
!                                    PT2AMAX   = reference temperature for computing 
!                                                compensation concentration function for leaf 
!                                                photosynthetic capacity: maximum temperature
!                                    PRE25     =Ecosystem respiration parameter (kg/kg.m.s-1)
!
REAL,DIMENSION(:),INTENT(INOUT):: PAN, PPST, PANDAY, PRS, PANFM, PGPP, PRDK
!                                    PAN   = Net assimilation of CO2
!                                    PPST  = Photosynthesis
!                                    PANDAY= Daily Net assimilation of CO2
!                                    PRS   = stomatal resistance
!                                    PANFM = maximum leaf assimilation
!                                    PGPP  = Gross Primary Production
!                                    PRDK  = Dark Respiration
!
REAL,DIMENSION(:),INTENT(OUT):: PANF,PPSTF
!	                             PANF  = total assimilation over canopy
!	                             PPSTF  = total photosynthesis over canopy
!
REAL,DIMENSION(:),INTENT(OUT):: PCO2FLUX
!	                             PCO2FLUX  = CO2 flux towards atmosphere
!
REAL, DIMENSION(:,:), INTENT(OUT) :: PIACAN ! PAR in the canopy at different gauss level
!
!*      0.2    declarations of local variables
!
REAL, PARAMETER                :: ZDENOM_MIN  = 1.E-6 ! minimum denominator:
!                                                     ! numerical factor to prevent division by 0
REAL, PARAMETER                :: ZRS_MAX     = 5000. ! maximum canopy resistance (s m-1)
REAL, PARAMETER                :: ZRS_MIN     = 1.E-4 ! minimum canopy resistance (s m-1)
!
INTEGER                     :: JINT ! index for loops
!
REAL, DIMENSION(SIZE(PLAI)) :: ZGAMMT, ZDSP, ZCSP, ZANMAX, ZGMEST, ZDMAX
!                                  ZGAMMT  = compensation point  
!	                               ZDSP    = saturation deficit of atmosphere 
!                                            verses the leaf surface (with correction)
!                                  ZCSP    = aerodynamic resistance for CO2
!
!
REAL, DIMENSION(SIZE(PLAI)) :: ZIA, ZTSPC, ZT2, ZXMUS, ZTAN, ZTPST, ZTGS,    &
                               ZXIA, ZAN0, ZPST0, ZGS0, ZXTGS
!	                                    ZIA   = absorbed PAR
!                                           ZTSPC = temperature conversion (K to C) 
!                                           ZT2 = temperature conversion (K to C) 
!                                           ZXMUS = cosine of solar zenith angle
!                                           ZTAN  = sum for integrated net assimilation 
!                                           ZTPST = sum for integrated photosynthesis
!                                           ZTGS  = sum for integrated leaf conductance
!                                           ZXIA  = incident radiation after diffusion
!                                           ZAN0  = net asimilation at each interval
!                                                   in the canopy
!                                           ZPST0 = Photosynthesis at each interval
!                                                   in the canopy
!                                           ZGS0  = leaf conductance at each interval
!                                                   in the canopy        
!                                           ZXTGS = total canopy conductance
!
REAL, DIMENSION(SIZE(PLAI)) :: ZRSOIL
!                                           ZRSOIL = soil CO2 respiration
!
!
REAL ZABC
!                                           ZABC    = abscissa needed for integration
!                                                     of net assimilation and stomatal 
!                                                     conductance over canopy depth 
!                                                     (working scalar)
!-------------------------------------------------------------------------------
!
! STOMATAL RESISTANCE: ENTRY VARIABLES TO CO2 ROUTINE:
!   CS        = CO2 concentration (ppm) cs
!   DSP       = specific humidity deficit (g kg-1) ds
!   TSM       = surface temperature (C) ts
!   RG        = global radiation (W m-2) rg
!
! Initialization for current time step:
!
!
!
!
! initialisation: convert from K to C
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COTWORES',0,ZHOOK_HANDLE)
ZTSPC(:)   = PTG(:) - XTT               
ZT2(:)   = PT2(:) - XTT               
!
! absorbed PAR
!
ZIA(:)     = PSW_RAD(:)*XPARCF               
!
! End of initialization block.
!
!    See (Varlet-Granchet C., M. Chartier, G. Gosse,  and R. Bonhomme, 1981: 
!    Rayonnement utilise pour la photosynthese des vegetaux en
!    conditions naturelles: caracterisation et variations. 
!    Oecol. Plant. 2(16), 189-202.)
!
!
! compensation point: temperature response
!
ZGAMMT(:) = PGAMM(:)*PQDGAMM(:)**(0.1*(ZTSPC(:)-25.0))
!
! specific humidity deficit (kg kg-1)
!
ZDSP(:)   = MAX( 0.0, PQSAT(:) - PQA(:) - PLE(:)*PRA(:)/(PRHOA*XLVTT) )
!
! soil respiration for CO2 (from Norman et al 1992) 
!
IF(CRESPSL=='DEF') THEN

ZRSOIL(:) = 3.667E-8*(13.5+5.4*PLAI(:))*PWG1(:) * 2.**(0.1*(ZT2(:)-25.0))
!
ELSEIF(CRESPSL=='PRM') THEN


!
! soil respiration Simple calibration on Bray Forest with Q10 (=2) model: for all
! ecosystem : Rvegetation + Rsoil
!ZRSOIL(:) = 1.412E-7*2.**(0.1*(ZTSPC(:)-25.0))
!ZRSOIL(:) = 3.225E-6*2.2**(0.1*(ZTSPC(:)-25.0))
!ZRSOIL(:) = 3.0E-7*2.**(0.1*(ZTSPC(:)-25.0))
!ZRSOIL(:) = 4.0E-7*2.**(0.1*(ZTSPC(:)-25.0))
!
!Valeur de RE25 These V. RIVALLAND = 0.388mg/s = 3.2E-7 kg/kg.m.s-1

!ZRSOIL(:) = 2.5E-7*2.**(0.1*(ZTSPC(:)-25.0))

ZRSOIL(:) = PRE25(:)*2.**(0.1*(ZT2(:)-25.0))
!
END IF  

! aerodynamic resistance for CO2
!
ZCSP(:)    =  PCSP(:)-                      &
                 PRA(:)*XRACCF*(PAN(:)-ZRSOIL(:))
! Avoid irrealistic concentrations due to high values of aerodynamic resistance   
ZCSP(:)    =  MIN(ZCSP(:),4*PCSP(:))
!
! CO2 flux towards atmosphere
!
! cosine of solar zenith angle 
!
ZXMUS(:) = MAX(COS(PZENITH),0.01)
!
!
! Compute temperature response functions:
!
ZANMAX(:) = ( PAMAX(:)*PQDAMAX(:)**(0.1*(ZTSPC(:)-25.0)) )    &
               /( (1.0+EXP(0.3*(PT1AMAX(:)-ZTSPC(:))))*       &
                  (1.0+EXP(0.3*(ZTSPC(:)-PT2AMAX(:)))) )
!
ZGMEST(:) = ( PGMES(:)*PQDGMES(:)**(0.1*(ZTSPC(:)-25.0)) )    &
             /( (1.0+EXP(0.3*(PT1GMES(:)-ZTSPC(:))))*               &
                (1.0+EXP(0.3*(ZTSPC(:)-PT2GMES(:)))) )
!
! Add soil moisture stress effect to leaf conductance:
!
ZGMEST(:) = ZGMEST(:)*PF2(:)
!
!
! Integration over the canopy: SIZE(PABC) increments
! are used to approximate the integral.
!
ZTAN(:) = 0.0
ZTPST(:) = 0.0
ZTGS(:) = 0.0
!
DO JINT = 1, SIZE(PABC)
!
!  Diffusion of incident radiation:
!
   ZABC = PABC(JINT)
!
   CALL CCETR(ZXIA,ZIA,ZXMUS,ZABC,PLAI)
!
!  PAR at different Gauss  level in micmolphot/m2/s
!
   PIACAN(:,JINT)= ZXIA(:) 
!
!  Compute conductance and assimilation of CO2: 
!
   ZDMAX = XDMAX_AGS
!
   CALL COTWO(ZAN0,ZPST0,ZGS0,PGC,ZCSP,        &
              ZDSP,ZDMAX,ZXIA,PF2,ZGAMMT,      &
              PFZERO, ZGMEST, PEPSO, ZANMAX,   &
              PGPP, PRDK   )
!
  ZTAN(:) = ZTAN(:) + ZAN0(:)*PPOI(JINT) 
  ZTPST(:) = ZTPST(:) + ZPST0(:)*PPOI(JINT) 
  ZTGS(:) = ZTGS(:) + ZGS0(:)*PPOI(JINT) 

END DO

!
!
! Total assimilation
!
PANF(:)= ZTAN(:)
!
!
! Total photosynthesis
!
PPSTF(:)= ZTPST(:)
!
! Net assimilation over canopy
!
PAN(:) = (1.0-PDELTA(:))*(1.0-PPSNV(:))*PANF(:)*PLAI(:)
!
! Net photosynthesis over canopy
!
PPST(:) = (1.0-PDELTA(:))*(1.0-PPSNV(:))*PPSTF(:)*PLAI(:)
!
! Daily Net assimilation over canopy (kgCO2 kgAir-1 m)
!
PANDAY(:) = PANDAY(:) + PAN(:) * PTSTEP
!
! Adjust maximum leaf assimilation:
!
PANFM(:) = MAX( PANF(:), PANFM(:) )
!
! Total conductance over canopy 
!
ZXTGS(:) = ZTGS(:)*PLAI(:)
!
! Canopy resistance from Ags:
!
PRS(:) = MIN( 1.0/(ZXTGS(:)+ZDENOM_MIN), ZRS_MAX)
PRS(:) = MAX( PRS(:), ZRS_MIN)
!
! CO2 flux towards atmosphere
!
IF(CRESPSL=='DEF') THEN
   PCO2FLUX(:) = ZRSOIL(:) - PVEG(:) * PAN(:)
ELSEIF(CRESPSL=='PRM') THEN
   PCO2FLUX(:) = ZRSOIL(:) - PVEG(:) * PPST(:)
ENDIF        
!
IF (LHOOK) CALL DR_HOOK('COTWORES',1,ZHOOK_HANDLE)
END SUBROUTINE COTWORES
