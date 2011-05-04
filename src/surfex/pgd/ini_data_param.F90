!     #########################
      SUBROUTINE INI_DATA_PARAM
!     #########################
!
!!**** *INI_DATA_PARAM* initializes secondary cover-field correspondance arrays
!!                      from VEGTYPE and LAI
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    06/01/2000
!!    F.solmon    01/06/2000 adaptation for patch approach: calculation of parameters 
!!                for each vegtypes of basic covers
!!    V Masson    03/04/2002 set RSMIN value to 120 for NVT_TROG and NVT_C4
!!    L Jarlan    15/10/2004 modify xdata_gmes following Gibelin
!!    P Le Moigne 09/2005 AGS modifs of L. Jarlan (duplicate arrays for ast, lst or nit options)
!!    S. Lafont      03/09 : change unit of RE25
!!    S. Faroux      03/09 : irrigated crops are assumed C4 crops
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_CSTS,           ONLY : XDAY
USE MODD_DATA_COVER_PAR, ONLY : NVT_TREE, NVT_CONI, NVT_EVER, NVT_C3, &
                                 NVT_C4, NVT_IRR, NVT_TROG, NVT_GRAS,  &
                                 NVT_PARK, NVT_ROCK, NVT_NO, NVT_SNOW, &
                                 NVEGTYPE, JPCOVER 
USE MODD_DATA_COVER,     ONLY : XDATA_NATURE, XDATA_GARDEN,                       &
                                 XDATA_LAI, XDATA_VEGTYPE, XDATA_H_TREE,           &
                                 XDATA_ALBNIR_VEG, XDATA_ALBVIS_VEG,               &
                                 XDATA_ALBUV_VEG, XDATA_RSMIN,                     &
                                 XDATA_RGL, XDATA_CV, XDATA_GAMMA, XDATA_GMES,     &
                                 XDATA_GC, XDATA_BSLAI, XDATA_SEFOLD, XDATA_LAIMIN,&
                                 XDATA_DMAX, XDATA_STRESS, XDATA_F2I,              &
                                 XDATA_VEG, XDATA_GREEN, XDATA_Z0, XDATA_Z0_O_Z0H, &
                                 XDATA_EMIS_ECO, XDATA_WRMAX_CF,                   &
                                 XDATA_ROOT_LIN, XDATA_ROOT_EXTINCTION,            &
                                 XDATA_SOILRC_SO2, XDATA_SOILRC_O3, XDATA_RE25,    &
                                 XDATA_CE_NITRO,XDATA_CF_NITRO,XDATA_CNA_NITRO,    &
                                 XDATA_GMES_ST, XDATA_GC_ST, XDATA_BSLAI_ST,       &
                                 XDATA_SEFOLD_ST, XDATA_DMAX_ST  
!
USE MODI_VEG_FROM_LAI
USE MODI_GREEN_FROM_LAI
USE MODI_Z0V_FROM_LAI
USE MODI_EMIS_FROM_VEG
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!*    0.2    Declaration of local variables
!      ------------------------------
!
!
INTEGER            :: JCOVER                     ! class loop counter
!
INTEGER            :: JMONTH                     ! month loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
! 
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!
!*    7.     Secondary variables on natural covers
!            -------------------------------------
!
!*    7.1    loop on cover types
!            -------------------
!
IF (LHOOK) CALL DR_HOOK('INI_DATA_PARAM',0,ZHOOK_HANDLE)
DO JCOVER=1,JPCOVER
!  
!
!-------------------------------------------------------------------------------
!
!* nature exists for this cover type
!
  IF ( XDATA_NATURE(JCOVER)>0. .OR. XDATA_GARDEN(JCOVER)>0.) THEN
!
!-------------------------------------------------------------------------------
!
!*    7.5    albnir (veg only)
!            ------
!
        XDATA_ALBNIR_VEG(JCOVER,:)= 0.30
        IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_ALBNIR_VEG(JCOVER,NVT_TREE)= 0.25
        IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_ALBNIR_VEG(JCOVER,NVT_CONI)= 0.15
        IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_ALBNIR_VEG(JCOVER,NVT_EVER)= 0.21
!-------------------------------------------------------------------------------
!
!*    7.6    albvis (veg only)
!            ------

        XDATA_ALBVIS_VEG(JCOVER,:)= 0.10        
        IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_ALBVIS_VEG(JCOVER,NVT_TREE)= 0.05
        IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_ALBVIS_VEG(JCOVER,NVT_CONI)= 0.05
        IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_ALBVIS_VEG(JCOVER,NVT_EVER)= 0.05   
!-------------------------------------------------------------------------------
!
!*    7.6    albUV (veg only)
!            -----

        XDATA_ALBUV_VEG(JCOVER,:)= 0.06        
        IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_ALBUV_VEG(JCOVER,NVT_TREE)= 0.0525
        IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_ALBUV_VEG(JCOVER,NVT_CONI)= 0.0425
        IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_ALBUV_VEG(JCOVER,NVT_EVER)= 0.038
        IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. )  XDATA_ALBUV_VEG(JCOVER,NVT_GRAS)= 0.08
        IF(XDATA_VEGTYPE(JCOVER,NVT_TROG)>0. )  XDATA_ALBUV_VEG(JCOVER,NVT_TROG)= 0.125
        IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_ALBUV_VEG(JCOVER,NVT_IRR )= 0.045
        IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. )  XDATA_ALBUV_VEG(JCOVER,NVT_PARK)= 0.045
!
!-------------------------------------------------------------------------------
!
!*    7.7    Rsmin
!            -----
!
!   
    XDATA_RSMIN(JCOVER,:)= 40.
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_RSMIN(JCOVER,NVT_TREE)= 150.
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_RSMIN(JCOVER,NVT_CONI)= 150.
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_RSMIN(JCOVER,NVT_EVER)= 250.
    IF(XDATA_VEGTYPE(JCOVER,NVT_TROG)>0. )  XDATA_RSMIN(JCOVER,NVT_TROG)= 120.
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_RSMIN(JCOVER,NVT_C4  )= 120.
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_RSMIN(JCOVER,NVT_IRR )= 120.
!
!-------------------------------------------------------------------------------
!
!*    7.8    Gamma
!            -----
!
     XDATA_GAMMA(JCOVER,:)= 0.  
     IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_GAMMA(JCOVER,NVT_TREE)= 0.04
     IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_GAMMA(JCOVER,NVT_CONI)= 0.04
     IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_GAMMA(JCOVER,NVT_EVER)= 0.04
        
!-------------------------------------------------------------------------------
!
!*    7.8    Wrmax_cf
!            --------
!
     XDATA_WRMAX_CF(JCOVER,:)= 0.2
     IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_WRMAX_CF(JCOVER,NVT_TREE)=0.1
     IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_WRMAX_CF(JCOVER,NVT_CONI)=0.1
     IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_WRMAX_CF(JCOVER,NVT_EVER)=0.1
!
!-------------------------------------------------------------------------------
!
!*    7.9    Rgl
!            ---
!
    XDATA_RGL(JCOVER,:)= 100.
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_RGL(JCOVER,NVT_TREE)= 30.
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_RGL(JCOVER,NVT_CONI)= 30.
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_RGL(JCOVER,NVT_EVER)= 30.  

!-------------------------------------------------------------------------------
!
!*    7.10   Cv
!            --
!
    XDATA_CV(JCOVER,:)=2.E-5
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_CV(JCOVER,NVT_TREE)= 1.E-5
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_CV(JCOVER,NVT_CONI)= 1.E-5
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_CV(JCOVER,NVT_EVER)= 1.E-5
!
!-------------------------------------------------------------------------------
!
!*    7.11   mesophyll conductance (m s-1)
!            -----------------------------
!
    XDATA_GMES(JCOVER,:)=0.020
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_GMES(JCOVER,NVT_TREE)= 0.001
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_GMES(JCOVER,NVT_CONI)= 0.001
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_GMES(JCOVER,NVT_EVER)= 0.001
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_GMES(JCOVER,NVT_C3  )= 0.003
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_GMES(JCOVER,NVT_C4  )= 0.003
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_GMES(JCOVER,NVT_IRR )= 0.003
!
    XDATA_GMES_ST(JCOVER,:)=0.003
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_GMES_ST(JCOVER,NVT_TREE)= 0.003
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_GMES_ST(JCOVER,NVT_CONI)= 0.002
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_GMES_ST(JCOVER,NVT_EVER)= 0.002
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_GMES_ST(JCOVER,NVT_C3  )= 0.001
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_GMES_ST(JCOVER,NVT_C4  )= 0.009
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_GMES_ST(JCOVER,NVT_IRR )= 0.009
    IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. ) XDATA_GMES_ST(JCOVER,NVT_GRAS )= 0.001
    IF(XDATA_VEGTYPE(JCOVER,NVT_TROG)>0. ) XDATA_GMES_ST(JCOVER,NVT_TROG )= 0.006
    IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. ) XDATA_GMES_ST(JCOVER,NVT_PARK )= 0.006
!        
!-------------------------------------------------------------------------------
!
!*    7.11   Ecosystem Respiration (kg m-2 s-1)
!            -----------------------------------
!
     XDATA_RE25(JCOVER,:)= 3.6E-7  
     IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_RE25(JCOVER,NVT_CONI)= 1.8E-7
     IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_RE25(JCOVER,NVT_C4  )= 3.0E-7
     IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_RE25(JCOVER,NVT_IRR )= 3.0E-7

!-------------------------------------------------------------------------------
!
!*    7.11   cuticular conductance (m s-1)
!            -----------------------------
!
    XDATA_GC(JCOVER,:)=0.00025
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_GC(JCOVER,NVT_TREE)= 0.00015
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_GC(JCOVER,NVT_CONI)= 0.
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_GC(JCOVER,NVT_EVER)= 0.00015        
!
    XDATA_GC_ST(JCOVER,:)=0.00015
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_GC_ST(JCOVER,NVT_CONI)= 0.
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_GC_ST(JCOVER,NVT_C3  )= 0.00025
    IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. )  XDATA_GC_ST(JCOVER,NVT_GRAS)= 0.00025
    IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. )  XDATA_GC_ST(JCOVER,NVT_PARK)= 0.00025
! 
!-------------------------------------------------------------------------------
!
!*    7.11   critical normilized soil water content for stress parameterisation
!            ------------------------------------------------------------------
!
    XDATA_F2I(JCOVER,:)=0.3
!   
!-------------------------------------------------------------------------------
!
!*    7.12   ratio d(biomass)/d(lai) (kg/m2)
!            -----------------------
!
    XDATA_BSLAI(JCOVER,:)=0.36 
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_BSLAI(JCOVER,NVT_TREE)= 0.25
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_BSLAI(JCOVER,NVT_CONI)= 0.25
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_BSLAI(JCOVER,NVT_EVER)= 0.25
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_BSLAI(JCOVER,NVT_C3  )= 0.06
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_BSLAI(JCOVER,NVT_C4  )= 0.06
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_BSLAI(JCOVER,NVT_IRR )= 0.06
!    
    XDATA_BSLAI_ST(JCOVER,:)=0.08 
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_BSLAI_ST(JCOVER,NVT_TREE)= 0.125
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_BSLAI_ST(JCOVER,NVT_CONI)= 0.50
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_BSLAI_ST(JCOVER,NVT_EVER)= 0.25
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_BSLAI_ST(JCOVER,NVT_C3  )= 0.06
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_BSLAI_ST(JCOVER,NVT_C4  )= 0.06
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_BSLAI_ST(JCOVER,NVT_IRR )= 0.06
!    
!-------------------------------------------------------------------------------
!
!*    7.12   maximum air saturation deficit tolerate by vegetation (kg/kg)
!            -----------------------------------------------------
!
    XDATA_DMAX(JCOVER,:) = 0.1
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_DMAX(JCOVER,NVT_TREE)= 0.1
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_DMAX(JCOVER,NVT_CONI)= 0.1
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_DMAX(JCOVER,NVT_EVER)= 0.1
!
    XDATA_DMAX_ST(JCOVER,:) = 0.05
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_DMAX_ST(JCOVER,NVT_C4  )= 0.033
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_DMAX_ST(JCOVER,NVT_IRR )= 0.033
    IF(XDATA_VEGTYPE(JCOVER,NVT_TROG)>0. )  XDATA_DMAX_ST(JCOVER,NVT_TROG)= 0.052
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_DMAX_ST(JCOVER,NVT_CONI)= 0.124
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_DMAX_ST(JCOVER,NVT_EVER)= 0.124
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_DMAX_ST(JCOVER,NVT_TREE)= 0.109
!
!-------------------------------------------------------------------------------
!
!*    7.12   Defensive/offensive strategy (1/0)
!            ----------------------------
!
    XDATA_STRESS(JCOVER,:) = 1. 
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_STRESS(JCOVER,NVT_TREE)= 0.
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_STRESS(JCOVER,NVT_EVER)= 0.
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_STRESS(JCOVER,NVT_C4  )= 0.
    IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. )  XDATA_STRESS(JCOVER,NVT_GRAS)= 0.
    IF(XDATA_VEGTYPE(JCOVER,NVT_TROG)>0. )  XDATA_STRESS(JCOVER,NVT_TROG)= 0.
    IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. )  XDATA_STRESS(JCOVER,NVT_PARK)= 0.
!
!-------------------------------------------------------------------------------
!
!*    7.13   e-folding time for senescence (days)
!            ------------------------------------
! parameters use in case HPHOTO == 'AST','LST' 'NIT', 'NCB'
    XDATA_SEFOLD(JCOVER,:)=90. * XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_SEFOLD(JCOVER,NVT_TREE)= 365.* XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_SEFOLD(JCOVER,NVT_CONI)= 365.* XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_SEFOLD(JCOVER,NVT_EVER)= 365.* XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_SEFOLD(JCOVER,NVT_C3  )= 60.* XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_SEFOLD(JCOVER,NVT_C4  )= 60.* XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_SEFOLD(JCOVER,NVT_IRR )= 60.* XDAY
!
!in case HPHOTO == 'NONE' 'AGS' 'LAI'
    XDATA_SEFOLD_ST(JCOVER,:)=150. * XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_SEFOLD_ST(JCOVER,NVT_TREE)= 230.* XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_SEFOLD_ST(JCOVER,NVT_CONI)= 365.* XDAY
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_SEFOLD_ST(JCOVER,NVT_EVER)= 365.* XDAY
!
!-------------------------------------------------------------------------------
!
!*    7.14   Minimum LAI (m2/m2)
!            -------------------
! Modi lai/patch defined
!  
   XDATA_LAIMIN (JCOVER,:) = 0.3
   IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_LAIMIN (JCOVER,NVT_CONI) = 1.0
   IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_LAIMIN (JCOVER,NVT_EVER) = 1.0
!
!------------------------------------------------------------------------
!
!*    2.20   leaf aera ratio sensitivity to nitrogen concentration
!            ----------
!
    XDATA_CE_NITRO(JCOVER,:)=7.68
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_CE_NITRO(JCOVER,NVT_TREE)= 4.83
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_CE_NITRO(JCOVER,NVT_CONI)= 4.85
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_CE_NITRO(JCOVER,NVT_EVER)= 4.83
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_CE_NITRO(JCOVER,NVT_C3  )= 3.79
    IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. )  XDATA_CE_NITRO(JCOVER,NVT_GRAS)= 5.56
    IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. )  XDATA_CE_NITRO(JCOVER,NVT_PARK)= 5.56
!
!-------------------------------------------------------------------------------
!
!*    2.21   lethal minimum value of leaf area ratio
!            ----------
!
    XDATA_CF_NITRO(JCOVER,:)=-4.33
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_CF_NITRO(JCOVER,NVT_TREE)= 2.53
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_CF_NITRO(JCOVER,NVT_CONI)= -0.24
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_CF_NITRO(JCOVER,NVT_EVER)= 2.53
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_CF_NITRO(JCOVER,NVT_C3  )= 9.84
    IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. )  XDATA_CF_NITRO(JCOVER,NVT_GRAS)= 6.73
    IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. )  XDATA_CF_NITRO(JCOVER,NVT_PARK)= 6.73
!
!-------------------------------------------------------------------------------
!
!*    2.22   nitrogen concentration of active biomass (assimilated to N
!            concentration of leaf biomass following Gibelin)
!            ----------
!
    XDATA_CNA_NITRO(JCOVER,:)=1.3
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_CNA_NITRO(JCOVER,NVT_C4  )= 1.9
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_CNA_NITRO(JCOVER,NVT_IRR) = 1.9
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_CNA_NITRO(JCOVER,NVT_CONI)= 2.8
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_CNA_NITRO(JCOVER,NVT_TREE)= 2.0
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_CNA_NITRO(JCOVER,NVT_EVER)= 2.5
!-------------------------------------------------------------------------------
!
!*    7.15   Jackson (1996) coefficient for cumulative root fraction
!            -------------------------------------------------------
!
    XDATA_ROOT_EXTINCTION(JCOVER,:)= 0.961
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_ROOT_EXTINCTION(JCOVER,NVT_TREE)= 0.966
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_ROOT_EXTINCTION(JCOVER,NVT_CONI)= 0.943
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_ROOT_EXTINCTION(JCOVER,NVT_EVER)= 0.962
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_ROOT_EXTINCTION(JCOVER,NVT_C4  )= 0.972
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_ROOT_EXTINCTION(JCOVER,NVT_IRR )= 0.972
    IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. )  XDATA_ROOT_EXTINCTION(JCOVER,NVT_GRAS)= 0.943
    IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. )  XDATA_ROOT_EXTINCTION(JCOVER,NVT_PARK)= 0.943
    IF(XDATA_VEGTYPE(JCOVER,NVT_TROG)>0. )  XDATA_ROOT_EXTINCTION(JCOVER,NVT_TROG)= 0.972
    
!-------------------------------------------------------------------------------
!
!*    7.16   Ponderation coefficient between formulations for cumulative root fraction
!            -------------------------------------------------------------------------
!
    XDATA_ROOT_LIN(JCOVER,:)= 0.05
    
!
!-------------------------------------------------------------------------------
!
!*    7.17   Coefficient for chemistry deposition of SO2
!            -------------------------------------------
!
    XDATA_SOILRC_SO2(JCOVER,:)= 9999.
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_TREE)= 500.
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_CONI)= 500.
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_EVER)= 200.
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_C3  )= 150.
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_C4  )= 150.
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_IRR )= 0.001
    IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_GRAS)= 350.
    IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_PARK)= 100.
    IF(XDATA_VEGTYPE(JCOVER,NVT_TROG)>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_TROG)= 350.
    IF(XDATA_VEGTYPE(JCOVER,NVT_NO  )>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_NO  )=1000.
    IF(XDATA_VEGTYPE(JCOVER,NVT_ROCK)>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_ROCK)= 400.
    IF(XDATA_VEGTYPE(JCOVER,NVT_SNOW)>0. )  XDATA_SOILRC_SO2(JCOVER,NVT_SNOW)= 100.
    
!
!-------------------------------------------------------------------------------
!
!*    7.18   Coefficient for chemistry deposition of O3
!            ------------------------------------------
!
    XDATA_SOILRC_O3(JCOVER,:)= 9999.
    IF(XDATA_VEGTYPE(JCOVER,NVT_TREE)>0. )  XDATA_SOILRC_O3(JCOVER,NVT_TREE)= 200.
    IF(XDATA_VEGTYPE(JCOVER,NVT_CONI)>0. )  XDATA_SOILRC_O3(JCOVER,NVT_CONI)= 200.
    IF(XDATA_VEGTYPE(JCOVER,NVT_EVER)>0. )  XDATA_SOILRC_O3(JCOVER,NVT_EVER)= 500.
    IF(XDATA_VEGTYPE(JCOVER,NVT_C3  )>0. )  XDATA_SOILRC_O3(JCOVER,NVT_C3  )= 150.
    IF(XDATA_VEGTYPE(JCOVER,NVT_C4  )>0. )  XDATA_SOILRC_O3(JCOVER,NVT_C4  )= 150.
    IF(XDATA_VEGTYPE(JCOVER,NVT_IRR )>0. )  XDATA_SOILRC_O3(JCOVER,NVT_IRR )=1000.
    IF(XDATA_VEGTYPE(JCOVER,NVT_GRAS)>0. )  XDATA_SOILRC_O3(JCOVER,NVT_GRAS)= 200.
    IF(XDATA_VEGTYPE(JCOVER,NVT_PARK)>0. )  XDATA_SOILRC_O3(JCOVER,NVT_PARK)= 700.
    IF(XDATA_VEGTYPE(JCOVER,NVT_TROG)>0. )  XDATA_SOILRC_O3(JCOVER,NVT_TROG)= 200.
    IF(XDATA_VEGTYPE(JCOVER,NVT_NO  )>0. )  XDATA_SOILRC_O3(JCOVER,NVT_NO  )= 400.
    IF(XDATA_VEGTYPE(JCOVER,NVT_ROCK)>0. )  XDATA_SOILRC_O3(JCOVER,NVT_ROCK)= 200.
    IF(XDATA_VEGTYPE(JCOVER,NVT_SNOW)>0. )  XDATA_SOILRC_O3(JCOVER,NVT_SNOW)=3500.
    
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
  END IF
!---------------------------------------------------------------------

!
!* natural continental land exists for this cover type
!
  IF ( XDATA_NATURE(JCOVER)>0. .OR. XDATA_GARDEN(JCOVER)>0.) THEN
!
!-------------------------------------------------------------------------------
!
!*    7.15   vegetation and greeness fractions
!            ---------------------------------
!  
! 
     DO JMONTH=1,36
          XDATA_VEG(JCOVER,JMONTH,:) = VEG_FROM_LAI(XDATA_LAI(JCOVER,JMONTH,:),   &
                                        XDATA_VEGTYPE(JCOVER,:)) 
     END DO
! 
     DO JMONTH=1,36
          XDATA_GREEN(JCOVER,JMONTH,:) = GREEN_FROM_LAI(XDATA_LAI(JCOVER,JMONTH,:),   &
                                          XDATA_VEGTYPE(JCOVER,:)) 
     END DO
!-------------------------------------------------------------------------------
!
!*    7.16   z0
!            --
!
   DO JMONTH=1,36
     
       XDATA_Z0(JCOVER,JMONTH,:) = Z0V_FROM_LAI(XDATA_LAI(JCOVER,JMONTH,:),   &
                                                 XDATA_H_TREE(JCOVER,:),       &
                                                 XDATA_VEGTYPE(JCOVER,:)       ) 
   END DO
!

!-------------------------------------------------------------------------------
!
!*    7.17   z0/z0h
!            ------
!
    XDATA_Z0_O_Z0H (JCOVER,:) = 10.
!
!
!-------------------------------------------------------------------------------
!
!*    7.18   emissivity
!            ----------
!
  
    DO JMONTH=1,36

       XDATA_EMIS_ECO(JCOVER,JMONTH,:) = EMIS_FROM_VEG(XDATA_VEG(JCOVER,JMONTH,:),  &
                                                        XDATA_VEGTYPE(JCOVER,:)) 
    END DO
!  
!-------------------------------------------------------------------------------
  END IF
!
END DO
IF (LHOOK) CALL DR_HOOK('INI_DATA_PARAM',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE INI_DATA_PARAM
