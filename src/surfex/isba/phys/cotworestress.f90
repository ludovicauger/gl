!      ##################
MODULE MODI_COTWORESTRESS
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!      ##################
!
INTERFACE
!
SUBROUTINE COTWORESTRESS(CRESPSL,PTSTEP, PVEGTYPE, OSTRESSDEF, PAH, PBH, PF2I, &
          PANF, PPSTF, PABC, PPOI, PAN, PPST, PANDAY, PANFM, PCSP, PTG, PT2,   &
          PWG1,PSW_RAD, PRA, PQA, PQSAT, PLE, PPSNV, PDELTA, PF2,              &
          PLAI, PVEG, PRS, PZENITH, PCO2FLUX, PGC, PRHOA, PDMAX,               &
          PFZERO, PEPSO, PGAMM, PQDGAMM, PGMES, PQDGMES,                       &
          PT1GMES, PT2GMES, PAMAX, PQDAMAX, PT1AMAX, PT2AMAX, PIACAN, PRE25,   & 
          PGPP, PRDK)
!   #########################################################################
!
!
CHARACTER(LEN=*), INTENT(IN) :: CRESPSL    ! Soil Respiration
!                                            ! 'DEF' = Norman 1992
!                                            ! 'PRM' = Rivalland PhD Thesis (2003)
REAL,                INTENT(IN) :: PTSTEP    ! time step
REAL, DIMENSION(:,:),INTENT(IN) :: PVEGTYPE
!                                PVEGTYPE  = type de vegetation (1 a 12)
!
REAL, DIMENSION(:),INTENT(IN)  :: PABC       ! abscissa needed for integration
!                                            ! of net assimilation and stomatal
!                                            ! conductance over canopy depth
REAL, DIMENSION(:),INTENT(IN)  :: PPOI       ! Gaussian weights (as above)
!
LOGICAL,DIMENSION(:),INTENT(IN):: OSTRESSDEF
REAL,DIMENSION(:),INTENT(IN):: PAH, PBH, PF2I
!                                    PAH, PBH  = coefficients for universal herbaceous
!                                                stress relation 
!                                    OSTRESSDEF   = water stress vegetation comportement 
!                                                (true:defensif false:offensif)
!                                    PF2I      = critical normalized soil water stress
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
!                                    PLE   = evapotranspiration  (kgH2O kgAir-1 m s-1)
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
REAL,DIMENSION(:),INTENT(IN):: PFZERO, PEPSO, PGAMM, PQDGAMM, PGMES, PGC, PDMAX,    &
                               PQDGMES, PT1GMES, PT2GMES, PAMAX, PQDAMAX,           &
                               PT1AMAX, PT2AMAX, PRE25    
!                                    PFZERO    = ideal value of F, no photorespiration or 
!                                                saturation deficit
!                                    PEPSO     = maximum initial quantum use efficiency 
!                                                (mg J-1 PAR)
!                                    PGAMM     = CO2 conpensation concentration (kgCO2 kgAir-1)
!                                    PQDGAMM   = Q10 function for CO2 conpensation 
!                                                concentration
!                                    PGMES     = mesophyll conductance (m s-1)
!                                    PGC       = cuticular conductance (m s-1)
!                                    PDMAX     = maximum saturation deficit of 
!                                                  atmosphere tolerate by vegetation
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
END SUBROUTINE COTWORESTRESS
!
END INTERFACE
!
END MODULE MODI_COTWORESTRESS
!
!     ######
SUBROUTINE COTWORESTRESS(CRESPSL,PTSTEP, PVEGTYPE, OSTRESSDEF, PAH, PBH, PF2I, &
          PANF, PPSTF, PABC, PPOI, PAN, PPST, PANDAY, PANFM, PCSP, PTG, PT2,   &
          PWG1,PSW_RAD, PRA, PQA, PQSAT, PLE, PPSNV, PDELTA, PF2,              &
          PLAI, PVEG, PRS, PZENITH, PCO2FLUX, PGC, PRHOA, PDMAX,               &
          PFZERO, PEPSO, PGAMM, PQDGAMM, PGMES, PQDGMES,                       &
          PT1GMES, PT2GMES, PAMAX, PQDAMAX, PT1AMAX, PT2AMAX, PIACAN, PRE25,   & 
          PGPP, PRDK)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   #########################################################################
!
!!****  *COTWORESTRESS*  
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
USE MODD_CSTS,           ONLY : XMD, XTT, XRHOLW, XLVTT
USE MODD_CO2V_PAR,       ONLY : XPARCF, XDMAXX, XDMAXN, XAW, XBW, XASW, &
                                XRACCF, XCONDCTMIN
USE MODD_DATA_COVER_PAR, ONLY : NVT_TREE, NVT_EVER, NVT_CONI
!
USE MODI_COTWO
USE MODI_CCETR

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
CHARACTER(LEN=*), INTENT(IN) :: CRESPSL    ! Soil Respiration
!                                            ! 'DEF' = Norman 1992
!                                            ! 'PRM' = Rivalland PhD Thesis (2003)
REAL,                INTENT(IN) :: PTSTEP    ! time step
REAL, DIMENSION(:,:),INTENT(IN) :: PVEGTYPE
!                                PVEGTYPE  = type de vegetation (1 a 9)
!
REAL, DIMENSION(:),INTENT(IN)  :: PABC       ! abscissa needed for integration
!                                            ! of net assimilation and stomatal
!                                            ! conductance over canopy depth
REAL, DIMENSION(:),INTENT(IN)  :: PPOI       ! Gaussian weights (as above)
!
LOGICAL,DIMENSION(:),INTENT(IN):: OSTRESSDEF
REAL,DIMENSION(:),INTENT(IN):: PAH, PBH, PF2I
!                                    PAH, PBH  = coefficients for universal herbaceous
!                                                stress relation 
!                                    OSTRESSDEF   = water stress vegetation comportement 
!                                                (true:defensif false:offensif)
!                                    PF2I      = critical normalized soil water stress
!
REAL,DIMENSION(:),INTENT(IN):: PCSP, PTG, PT2, PWG1, PF2, PSW_RAD, PRA 
!                                    PCSP  = atmospheric concentration of CO2
!                                    PTG   = updated leaf temperature
!                                    PT2   = root zone temperature
!!                                    PWG1  = surface soil water content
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
REAL,DIMENSION(:),INTENT(IN):: PFZERO, PEPSO, PGAMM, PQDGAMM, PGMES, PGC, PDMAX,    &
                               PQDGMES, PT1GMES, PT2GMES, PAMAX, PQDAMAX,           &
                               PT1AMAX, PT2AMAX, PRE25    
!                                    PFZERO    = ideal value of F, no photorespiration or 
!                                                saturation deficit
!                                    PEPSO     = maximum initial quantum use efficiency 
!                                                (kgCO2 J-1 PAR)
!                                    PGAMM     = CO2 conpensation concentration (kg CO2 kgAir-1)
!                                    PQDGAMM   = Q10 function for CO2 conpensation 
!                                                concentration
!                                    PGMES     = mesophyll conductance (m s-1)
!                                    PGC       = cuticular conductance (m s-1)
!                                    PDMAX     = maximum saturation deficit of 
!                                                  atmosphere tolerate by vegetation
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
!
REAL,DIMENSION(:),INTENT(INOUT):: PAN, PPST, PANDAY, PRS, PANFM, PGPP, PRDK
!                                    PAN   = Net assimilation of CO2
!                                    PPST  = Net assimilation of CO2
!                                    PANDAY= Daily Net assimilation of CO2
!                                    PRS   = stomatal resistance
!                                    PANFM = maximum leaf assimilation
!                                    PGPP  = Gross Primary Production
!                                    PRDK  = Dark Respiration
!
REAL,DIMENSION(:),INTENT(OUT):: PANF, PPSTF
!	                             PANF  = total assimilation over canopy
!	                             PPSTF  = total assimilation over canopy
!
REAL,DIMENSION(:),INTENT(OUT):: PCO2FLUX
!	                             PCO2FLUX  = CO2 flux towards atmosphere
!
REAL, DIMENSION(:,:), INTENT(OUT) :: PIACAN ! PAR in the canopy at different gauss level
!
!
!*      0.2    declarations of local variables
!
REAL, PARAMETER                :: ZDENOM_MIN  = 1.E-8 ! minimum denominator:
!                                                     ! numerical factor to prevent division by 0
REAL, PARAMETER                :: ZRS_MAX     = 5000. ! maximum canopy resistance (s m-1)
REAL, PARAMETER                :: ZRS_MIN     = 1.E-10 ! minimum canopy resistance (s m-1)
!
INTEGER                     :: JINT ! index for loops
!
REAL, DIMENSION(SIZE(PLAI,1)) :: ZDMAXT, ZDMAXSTAR, ZFZEROSTAR, &
                                 ZFZERON, ZGMESTN, ZFZEROT
!                                 ZDMAXT     = maximum saturation deficit of atmosphere
!                                              tolerate by vegetation
!                                 ZDMAXSTAR  = maximum saturation deficit of atmosphere
!                                              tolerate by vegetation without soil water stress
!                                 ZFZEROSTAR = initial optimal ratio Ci/Cs for woody vegetation
!                                 ZFZERON  = minimum value for "fzero" in defensive woody strategy
!                                 ZGMESTN  = gmest value at zf2=zf2i in offensive woody strategy
!                                 ZFZEROT  = ideal value of F, no photorespiration or 
!                                            saturation deficit
!
REAL, DIMENSION(SIZE(PLAI,1)) :: ZGAMMT, ZDSP, ZCSP, ZANMAX, ZGMEST
!                                  ZGAMMT  = compensation point 
!	                               ZDSP    = saturation deficit of atmosphere 
!                                            verses the leaf surface (with correction)
!                                  ZCSP    = aerodynamic resistance for CO2
!
!
REAL, DIMENSION(SIZE(PLAI,1)) :: ZIA, ZTSPC, ZT2, ZXMUS, ZTAN, ZTPST, ZTGS,    &
                               ZXIA, ZAN0, ZPST0, ZGS0, ZXTGS
!	                                        ZIA   = absorbed PAR
!                                           ZTSPC = temperature conversion (K to C) 
!                                           ZXMUS = cosine of solar zenith angle
!                                           ZTAN  = sum for integrated net assimilation 
!                                           ZTPST  = sum for integrated photosynthesis 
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
REAL, DIMENSION(SIZE(PLAI,1)) :: ZRSOIL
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
!   CS        = CO2 concentration (kgCO2 kgAir-1) cs
!   DSP       = specific humidity deficit (kgH2O kgAir-1) ds
!   TSM       = surface temperature (C) ts
!   RG        = global radiation (W m-2) rg
!
! Initialization for current time step:
!
!
!
! initialisation: convert from K to C
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COTWORESTRESS',0,ZHOOK_HANDLE)
ZTSPC(:)   = PTG(:) - XTT               
ZT2(:)   = PT2(:) - XTT               

!
! absorbed PAR
!
ZIA(:)     = PSW_RAD(:)*XPARCF               
!

!    See (Varlet-Granchet C., M. Chartier, G. Gosse,  and R. Bonhomme, 1981: 
!    Rayonnement utilise pour la photosynthese des vegetaux en
!    conditions naturelles: caracterisation et variations. 
!    Oecol. Plant. 2(16), 189-202.)
!
!-------------------------------------
! Add soil moisture stress effect to leaf conductance:
! OFFENSIVE and DEFENSIVE water stress response
!
ZGMEST(:)  = PGMES(:)
ZFZEROT(:) = PFZERO(:)
ZDMAXT(:)  = PDMAX(:)
!-------------------
!
! -HERBACEOUS-
!
! DEFENSIVE soil water stress response: 
! PAH and PBH are original coefficients of Calvet 2000
!
ZDMAXSTAR(:) = EXP((LOG(ZGMEST(:)*1000.)-PAH(:))/PBH(:))/1000.
!
WHERE( OSTRESSDEF(:) .AND. (PF2(:) >= PF2I(:))&
 .AND.(PVEGTYPE(:,NVT_TREE) + PVEGTYPE(:,NVT_EVER) + PVEGTYPE(:,NVT_CONI)<0.5))
  ZDMAXT(:) = ZDMAXSTAR(:) - (ZDMAXSTAR(:)-XDMAXN)* &
              (1.-PF2(:))/(1.-PF2I(:)) 
  ZGMEST(:) = EXP(PAH(:)+PBH(:)*LOG(ZDMAXT(:)*1000.))/1000.
END WHERE
WHERE( OSTRESSDEF(:) .AND. (PF2(:) < PF2I(:))&
 .AND.(PVEGTYPE(:,NVT_TREE) + PVEGTYPE(:,NVT_EVER) + PVEGTYPE(:,NVT_CONI)<0.5))
  ZDMAXT(:)  = XDMAXN
  ZGMEST(:) = (EXP(PAH(:)+PBH(:)*LOG(XDMAXN*1000.))/1000.)*PF2(:)/PF2I(:)
END WHERE
! 
! OFFENSIVE soil water stress response:
!
WHERE ( (.NOT. OSTRESSDEF(:)) .AND. (PF2(:) >= PF2I(:))&
 .AND.(PVEGTYPE(:,NVT_TREE) + PVEGTYPE(:,NVT_EVER) + PVEGTYPE(:,NVT_CONI)<0.5))
  ZDMAXT(:) = XDMAXX+(ZDMAXSTAR(:)-XDMAXX)*&
              (PF2(:)-PF2I(:))/(1.-PF2I(:)) 
  ZGMEST(:) = EXP(PAH(:)+PBH(:)*LOG(ZDMAXT(:)*1000.))/1000.
END WHERE
WHERE ( (.NOT. OSTRESSDEF(:)) .AND. (PF2(:) < PF2I(:))&
 .AND.(PVEGTYPE(:,NVT_TREE) + PVEGTYPE(:,NVT_EVER) + PVEGTYPE(:,NVT_CONI)<0.5))
  ZDMAXT(:)  = XDMAXX*PF2(:)/PF2I(:)
  ZGMEST(:)  = EXP(PAH(:)+PBH(:)*LOG(XDMAXX*1000.))/1000.
END WHERE
!
!-------------------
!
! -WOODY-
!
! DEFENSIVE soil water stress response:
!
ZFZEROSTAR(:) = ( XAW - LOG(ZGMEST(:)*1000.) )/XBW
ZFZERON(:)    = ( XASW - LOG(ZGMEST(:)*1000.) )/XBW
ZGMESTN(:)    = EXP(XASW - XBW*ZFZEROSTAR(:))/1000.
!
WHERE ( OSTRESSDEF(:) .AND. (PF2(:) >= PF2I(:)) &
 .AND. (PVEGTYPE(:,NVT_TREE) + PVEGTYPE(:,NVT_EVER) + PVEGTYPE(:,NVT_CONI)>0.5))
  ZFZEROT(:) = ZFZEROSTAR(:) - (ZFZEROSTAR(:)-ZFZERON(:))* &
               (1.-PF2(:))/(1.-PF2I(:))
END WHERE
WHERE ( OSTRESSDEF(:) .AND. (PF2(:) < PF2I(:)) &
 .AND. (PVEGTYPE(:,NVT_TREE) + PVEGTYPE(:,NVT_EVER) + PVEGTYPE(:,NVT_CONI)>0.5))
  ZGMEST(:)  = MAX( 1.0E-10,ZGMEST(:)*PF2(:)/PF2I(:) )
  ZFZEROT(:) = MIN( .95,( XASW-LOG(ZGMEST(:)*1000.) )/XBW )
END WHERE
!
! OFFENSIVE soil water stress response:
!
WHERE ( (.NOT. OSTRESSDEF(:)) .AND. (PF2(:) >= PF2I(:))&
 .AND. (PVEGTYPE(:,NVT_TREE) + PVEGTYPE(:,NVT_EVER) + PVEGTYPE(:,NVT_CONI)>0.5))
 ZGMEST(:) = ZGMEST(:) - (ZGMEST(:)-ZGMESTN(:))* &
             (1.-PF2(:))/(1.-PF2I(:))
  ZFZEROT(:) = ZFZEROSTAR(:)
END WHERE 
WHERE ( (.NOT. OSTRESSDEF(:)) .AND. (PF2(:) < PF2I(:))&
 .AND. (PVEGTYPE(:,NVT_TREE) + PVEGTYPE(:,NVT_EVER) + PVEGTYPE(:,NVT_CONI)>0.5))
  ZGMEST(:) = ZGMESTN(:)*PF2(:)/PF2I(:)
  ZFZEROT(:) = MIN( .95,( XASW-LOG(ZGMEST(:)*1000.) )/XBW )
END WHERE
! 
!-------------------------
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
! soil respiration Simple calibration on Bray Forest with Q10 model
!ZRSOIL(:) = 1.412E-7*2.**(0.1*(ZTSPC(:)-25.0))
ZRSOIL(:) = PRE25(:)*2.**(0.1*(ZT2(:)-25.0))
!
END IF
!
! aerodynamic resistance for CO2
!
ZCSP(:)    =  PCSP(:)-                      &
                 PRA(:)*XRACCF*(PAN(:)-ZRSOIL(:))
! Avoid irrealistic concentrations dur to high values of aerodynamic resistance
!
ZCSP(:) = MIN(ZCSP(:),4*PCSP(:))
!
! cosine of solar zenith angle 
!
ZXMUS(:) = MAX(COS(PZENITH(:)),0.)
!
!
! Compute temperature response functions:
!
ZANMAX(:) = ( PAMAX(:)*PQDAMAX(:)**(0.1*(ZTSPC(:)-25.0)) )    &
               /( (1.0+EXP(0.3*(PT1AMAX(:)-ZTSPC(:))))*       &
                  (1.0+EXP(0.3*(ZTSPC(:)-PT2AMAX(:)))) )
!
ZGMEST(:) = ( ZGMEST(:)*PQDGMES(:)**(0.1*(ZTSPC(:)-25.0)) )    &
             /( (1.0+EXP(0.3*(PT1GMES(:)-ZTSPC(:))))*          &
                (1.0+EXP(0.3*(ZTSPC(:)-PT2GMES(:)))) )
!
!
! Integration over the canopy: SIZE(PABC) increments
! are used to approximate the integral.
!
ZTAN(:) = 0.0
ZTPST(:) = 0.0
ZTGS(:) = 0.0
!
DO JINT = 1, SIZE(PABC,1)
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
   CALL COTWO(ZAN0,ZPST0,ZGS0,PGC,ZCSP,                      &
              ZDSP,ZDMAXT,ZXIA,PF2,ZGAMMT,                   &
              ZFZEROT, ZGMEST, PEPSO, ZANMAX, PGPP, PRDK     )
 !
   ZTAN(:) = ZTAN(:) + ZAN0(:)*PPOI(JINT) 
   ZTPST(:) = ZTPST(:) + ZPST0(:)*PPOI(JINT) 
   ZTGS(:) = ZTGS(:) + ZGS0(:)*PPOI(JINT) 
!
END DO

!
!
! Total assimilation
!
PANF(:)= ZTAN(:)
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
! Daily Net assimilation over canopy (kgC02 kgAir-1 m)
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
! C02 flux towards atmosphere
!
IF(CRESPSL=='DEF') THEN
   PCO2FLUX(:) = ZRSOIL(:) - PVEG(:) * PAN(:)
ELSEIF(CRESPSL=='PRM') THEN
   PCO2FLUX(:) = ZRSOIL(:) - PVEG(:) * PPST(:)
END IF
!
!
IF (LHOOK) CALL DR_HOOK('COTWORESTRESS',1,ZHOOK_HANDLE)
END SUBROUTINE COTWORESTRESS
