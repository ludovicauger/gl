!############################
MODULE MODI_PACK_ISBA_PATCH_n
!############################
!
INTERFACE
!
SUBROUTINE PACK_ISBA_PATCH_n(KMASK,KSIZE,KPATCH)
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
END SUBROUTINE PACK_ISBA_PATCH_n
!
END INTERFACE
!
END MODULE MODI_PACK_ISBA_PATCH_n
!
!##############################################
SUBROUTINE PACK_ISBA_PATCH_n(KMASK,KSIZE,KPATCH)
!##############################################
!
!
!!****  *PACK_ISBA_PATCH_n * - packs ISBA variables
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson and A. boone
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      B. Decharme    2008 floodplains
!!      B. Decharme 01/2009 Good dim for XP_TG
!!      A.L. Gibelin 04/2009 : BIOMASS and RESP_BIOMASS arrays 
!!      A.L. Gibelin 04/2009 : TAU_WOOD for NCB option 
!!      A.L. Gibelin 05/2009 : Add carbon spinup
!!      A.L. Gibelin 06/2009 : Soil carbon variables for CNT option
!!      A.L. Gibelin 07/2009 : Suppress RDK and transform GPP as a diagnostic
!!      A.L. Gibelin 07/2009 : Suppress PPST and PPSTF as outputs
!!
!!------------------------------------------------------------------
!
USE MODD_DATA_COVER_PAR,  ONLY : NVEGTYPE
USE MODD_ISBA_n,      ONLY : NGROUND_LAYER,  NNBIOMASS, NNLITTER, NNSOILCARB,     &
                              NNLITTLEVS, CISBA, CPHOTO, CSCOND, CRESPSL, LGLACIER,&
                              XZ0_O_Z0H, XEMIS, XZ0, XWRMAX_CF, XGAMMA,            &
                              XCV, XRGL, XVEGTYPE_PATCH, XDG, XRUNOFFD, XRUNOFFB,  &
                              XWDRAIN, XTAUICE, XZ0REL, XGAMMAT,                   &
                              XC1SAT, XC2REF, XC3, XC4B, XC4REF, XACOEF, XPCOEF,   &
                              XWFC, XWWILT, XWSAT, XBCOEF, XWR, XTG, XWG, XWGI,    &
                              XLAI, XRESA, XVEG, XTDEEP, TSNOW, XROOTFRAC,         &
                              XCONDSAT, XMPOTSAT, XCGSAT, XHCAPSOIL,               &
                              XCONDDRY, XCONDSLD, XRSMIN, XBSLAI, XLAIMIN,         &
                              XSEFOLD, XH_TREE, XANMAX, XFZERO, XEPSO,             &
                              XGAMM, XQDGAMM, XGMES, XRE25, XQDGMES, XT1GMES,      &
                              XT2GMES, XTAU_WOOD,                                  &
                              XAMAX, XQDAMAX, XT1AMAX, XT2AMAX, XAN, XANFM,        &
                              XLE, LSTRESS, XF2I, XGC, XAH, XBH, XDMAX,            &
                              XANDAY, XZ0EFFIP,XZ0EFFIM,XZ0EFFJP,XZ0EFFJM,         &
                              XAOSIP,XAOSIM,XAOSJP,XAOSJM,                         &
                              XHO2IP,XHO2IM,XHO2JP,XHO2JM, XSSO_SLOPE,             &
                              XALBNIR, XALBVIS, XALBUV,                            &
                              XALBNIR_VEG, XALBVIS_VEG, XALBUV_VEG,                &
                              XALBNIR_DRY, XALBVIS_DRY, XALBUV_DRY,                &
                              XALBNIR_WET, XALBVIS_WET, XALBUV_WET,                &
                              XALBNIR_SOIL, XALBVIS_SOIL, XALBUV_SOIL,             &
                              XCLAY, XSAND, NPATCH, XBIOMASS, XRESP_BIOMASS,       &
                              XLITTER, XSOILCARB, XLIGNIN_STRUC,                   &
                              XCE_NITRO,XCF_NITRO,XCNA_NITRO,XBSLAI_NITRO,         &
                              XWATSUP,XIRRIG,TSEED,TREAP,                          &
                              CRUNOFF, CRAIN, CHORT, XMUF, XFSAT, XKSAT_ICE,       &
                              XD_ICE, LFLOOD, XFFLOOD, XPIFLOOD, XZ0_FLOOD,        &
                              XPCPS, XPLVTT, XPLSTT, XINCREASE, XTURNOVER,         &
                              XPSN, XPSNG, XPSNV, XPSNV_A, XFF, XFFG, XFFV, XALBF, &
                              XEMISF, XDIR_ALB_WITH_SNOW, XSCA_ALB_WITH_SNOW,      &
                              XICE_STO, XFFROZEN 
                             

USE MODD_AGRI,        ONLY : LAGRIP
USE MODD_AGRI_n,      ONLY : LIRRIDAY, XTHRESHOLDSPT, LIRRIGATE
                             
USE MODD_ISBA_GRID_n, ONLY : XLAT

USE MODD_PACK_ISBA,  ONLY :  XP_Z0_O_Z0H, XP_EMIS, XP_Z0, XP_WRMAX_CF, XP_GAMMA,               &
                              XP_CV, XP_RGL, XP_VEGTYPE_PATCH, XP_DG, XP_RUNOFFD, XP_RUNOFFB,   &
                              XP_WDRAIN, XP_TAUICE, XP_Z0REL, XP_GAMMAT,                        &
                              XP_C1SAT, XP_C2REF, XP_C3, XP_C4B, XP_C4REF, XP_ACOEF, XP_PCOEF,  &
                              XP_WFC, XP_WWILT, XP_WSAT, XP_BCOEF, XP_WR, XP_TG, XP_WG, XP_WGI, &
                              XP_LAI, XP_RESA, XP_VEG, XP_TDEEP, XP_ROOTFRAC,                   &
                              XP_CONDSAT, XP_MPOTSAT, XP_CGSAT, XP_HCAPSOIL,                    &
                              XP_CONDDRY, XP_CONDSLD, XP_RSMIN, XP_BSLAI, XP_LAIMIN,            &
                              XP_SEFOLD, XP_H_TREE, XP_ANF, XP_ANMAX, XP_FZERO, XP_EPSO,        &
                              XP_GAMM, XP_QDGAMM, XP_GMES, XP_RE25, XP_QDGMES, XP_T1GMES,       &
                              XP_T2GMES, XP_TAU_WOOD,                                           &
                              XP_AMAX, XP_QDAMAX, XP_T1AMAX, XP_T2AMAX, XP_AN, XP_ANFM,         &
                              LP_STRESS, XP_F2I, XP_GC, XP_AH, XP_BH, XP_DMAX, XP_ANDAY,        &
                              XP_Z0EFFIP,XP_Z0EFFIM,XP_Z0EFFJP,XP_Z0EFFJM,                      &
                              XP_AOSIP,XP_AOSIM,XP_AOSJP,XP_AOSJM,                              &
                              XP_HO2IP,XP_HO2IM,XP_HO2JP,XP_HO2JM, XP_SSO_SLOPE,                &
                              XP_SNOWSWE, XP_SNOWRHO, XP_SNOWALB, XP_SNOWHEAT, XP_SNOWEMIS,     &
                              XP_SNOWGRAN1, XP_SNOWGRAN2, XP_SNOWHIST, XP_SNOWAGE,              &
                              XP_LE, XP_ALBNIR, XP_ALBVIS, XP_ALBUV,                            &
                              XP_ALBNIR_VEG, XP_ALBUV_VEG, XP_ALBVIS_VEG,                       &
                              XP_ALBNIR_DRY, XP_ALBVIS_DRY, XP_ALBUV_DRY,                       &
                              XP_ALBNIR_WET, XP_ALBVIS_WET, XP_ALBUV_WET,                       &
                              XP_ALBNIR_SOIL, XP_ALBVIS_SOIL, XP_ALBUV_SOIL,                    &
                              XP_CLAY, XP_SAND, XP_LAT,  XP_BIOMASS, XP_RESP_BIOMASS,           &
                              XP_LITTER, XP_SOILCARB, XP_LIGNIN_STRUC,                          &
                              XP_CE_NITRO, XP_CF_NITRO, XP_CNA_NITRO, XP_BSLAI_NITRO,            &
                              TP_SEED,TP_REAP,XP_IRRIG,XP_WATSUP,XP_LIRRIDAY,XP_THRESHOLD,      &
                              XP_LIRRIGATE, XP_MUF, XP_FSAT, XP_KSAT_ICE, XP_D_ICE,             &
                              XP_FFLOOD, XP_Z0FLOOD, XP_PIFLOOD, XP_INCREASE, XP_TURNOVER,      &
                              XP_PSN, XP_PSNG, XP_PSNV, XP_PSNV_A, XP_FF, XP_FFG, XP_FFV,       &
                              XP_CPS, XP_LVTT, XP_LSTT, XP_ALBF, XP_EMISF, XP_DIR_ALB_WITH_SNOW,&
                              XP_SCA_ALB_WITH_SNOW, XP_ICE_STO, XP_FFROZEN 
!
USE MODD_CSTS,       ONLY : XLVTT, XLSTT, XCPD
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH
!
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
INTEGER JJ, JI, JK, JL !
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!------------------------------------------------------------------------
!
!
IF (LHOOK) CALL DR_HOOK('MODI_PACK_ISBA_PATCH_N:PACK_ISBA_PATCH_N',0,ZHOOK_HANDLE)
ALLOCATE(XP_Z0_O_Z0H     (KSIZE))
ALLOCATE(XP_EMIS         (KSIZE))
ALLOCATE(XP_ALBNIR       (KSIZE))
ALLOCATE(XP_ALBVIS       (KSIZE))
ALLOCATE(XP_ALBUV        (KSIZE))
ALLOCATE(XP_ALBNIR_VEG   (KSIZE))
ALLOCATE(XP_ALBVIS_VEG   (KSIZE))
ALLOCATE(XP_ALBUV_VEG    (KSIZE))
ALLOCATE(XP_ALBNIR_DRY   (KSIZE))
ALLOCATE(XP_ALBVIS_DRY   (KSIZE))
ALLOCATE(XP_ALBUV_DRY    (KSIZE))
ALLOCATE(XP_ALBNIR_WET   (KSIZE))
ALLOCATE(XP_ALBVIS_WET   (KSIZE))
ALLOCATE(XP_ALBUV_WET    (KSIZE))
ALLOCATE(XP_ALBNIR_SOIL  (KSIZE))
ALLOCATE(XP_ALBVIS_SOIL  (KSIZE))
ALLOCATE(XP_ALBUV_SOIL   (KSIZE))
ALLOCATE(XP_CLAY         (KSIZE,NGROUND_LAYER))
ALLOCATE(XP_SAND         (KSIZE,NGROUND_LAYER))
ALLOCATE(XP_Z0           (KSIZE)) 
ALLOCATE(XP_WRMAX_CF     (KSIZE))
ALLOCATE(XP_GAMMA        (KSIZE))
ALLOCATE(XP_CV           (KSIZE))
ALLOCATE(XP_RGL          (KSIZE))
ALLOCATE(XP_VEGTYPE_PATCH(KSIZE, NVEGTYPE))
ALLOCATE(XP_DG           (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_RUNOFFD      (KSIZE))
ALLOCATE(XP_RUNOFFB      (KSIZE))
ALLOCATE(XP_WDRAIN       (KSIZE))
ALLOCATE(XP_TAUICE       (KSIZE))
ALLOCATE(XP_Z0REL        (KSIZE))
ALLOCATE(XP_AOSIP        (KSIZE))
ALLOCATE(XP_AOSIM        (KSIZE))
ALLOCATE(XP_AOSJP        (KSIZE))
ALLOCATE(XP_AOSJM        (KSIZE))
ALLOCATE(XP_HO2IP        (KSIZE))
ALLOCATE(XP_HO2IM        (KSIZE))
ALLOCATE(XP_HO2JP        (KSIZE))
ALLOCATE(XP_HO2JM        (KSIZE))
ALLOCATE(XP_Z0EFFIP      (KSIZE))
ALLOCATE(XP_Z0EFFIM      (KSIZE))
ALLOCATE(XP_Z0EFFJP      (KSIZE))
ALLOCATE(XP_Z0EFFJM      (KSIZE))
ALLOCATE(XP_SSO_SLOPE    (KSIZE))
ALLOCATE(XP_GAMMAT       (KSIZE))
ALLOCATE(XP_WFC          (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_WWILT        (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_WSAT         (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_BCOEF        (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_WR           (KSIZE)) 
ALLOCATE(XP_TG           (KSIZE, SIZE(XTG,2)))
ALLOCATE(XP_WG           (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_WGI          (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_LAI          (KSIZE)) 
ALLOCATE(XP_RESA         (KSIZE)) 
ALLOCATE(XP_VEG          (KSIZE)) 
ALLOCATE(XP_TDEEP        (KSIZE)) 
ALLOCATE(XP_SNOWSWE      (KSIZE, TSNOW%NLAYER))
ALLOCATE(XP_SNOWRHO      (KSIZE, TSNOW%NLAYER))
ALLOCATE(XP_SNOWALB      (KSIZE)) 
ALLOCATE(XP_LE           (KSIZE)) 
ALLOCATE(XP_CPS          (KSIZE))
ALLOCATE(XP_LVTT         (KSIZE))
ALLOCATE(XP_LSTT         (KSIZE))
ALLOCATE(XP_PSN          (KSIZE))
ALLOCATE(XP_PSNG         (KSIZE))
ALLOCATE(XP_PSNV         (KSIZE))
ALLOCATE(XP_FF           (KSIZE))
ALLOCATE(XP_FFG          (KSIZE))
ALLOCATE(XP_FFV          (KSIZE))
ALLOCATE(XP_FFROZEN      (KSIZE))
ALLOCATE(XP_ALBF         (KSIZE))
ALLOCATE(XP_EMISF        (KSIZE))
!
ALLOCATE(XP_DIR_ALB_WITH_SNOW(KSIZE,SIZE(XDIR_ALB_WITH_SNOW,2)))
ALLOCATE(XP_SCA_ALB_WITH_SNOW(KSIZE,SIZE(XDIR_ALB_WITH_SNOW,2)))
!
!IF(TSNOW%SCHEME=='EBA') THEN
!   ALLOCATE(XP_PSNV_A      (KSIZE))
!ELSE
!  ALLOCATE(XP_PSNV_A(0))
!ENDIF
!
!IF (TSNOW%SCHEME=='3-L' .OR. TSNOW%SCHEME=='CRO') THEN
!  ALLOCATE(XP_SNOWHEAT   (KSIZE, TSNOW%NLAYER))
!  ALLOCATE(XP_SNOWEMIS   (KSIZE))
!ELSE
!  ALLOCATE(XP_SNOWHEAT   (0,0))
!  ALLOCATE(XP_SNOWEMIS   (0))
!END IF
!
!IF(TSNOW%SCHEME=='CRO') THEN
!  ALLOCATE(XP_SNOWGRAN1  (KSIZE, TSNOW%NLAYER))
!  ALLOCATE(XP_SNOWGRAN2  (KSIZE, TSNOW%NLAYER))  
!  ALLOCATE(XP_SNOWHIST   (KSIZE, TSNOW%NLAYER))
!  ALLOCATE(XP_SNOWAGE  (KSIZE, TSNOW%NLAYER))
!ELSE
!  ALLOCATE(XP_SNOWGRAN1  (0,0))
!  ALLOCATE(XP_SNOWGRAN2  (0,0))  
!  ALLOCATE(XP_SNOWHIST   (0,0)) 
!  ALLOCATE(XP_SNOWAGE    (0,0)) 
!END IF
!
!IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
!  ALLOCATE(XP_C1SAT        (KSIZE)) 
!  ALLOCATE(XP_C2REF        (KSIZE)) 
!  ALLOCATE(XP_C3           (KSIZE,2)) 
!  ALLOCATE(XP_C4B          (KSIZE)) 
!  ALLOCATE(XP_C4REF        (KSIZE)) 
!  ALLOCATE(XP_ACOEF        (KSIZE)) 
!  ALLOCATE(XP_PCOEF        (KSIZE))
!  ALLOCATE(XP_CGSAT        (KSIZE)) 
!ELSE
!  ALLOCATE(XP_C1SAT        (0)) 
!  ALLOCATE(XP_C2REF        (0)) 
!  ALLOCATE(XP_C3           (0,0)) 
!  ALLOCATE(XP_C4B          (0)) 
!  ALLOCATE(XP_C4REF        (0)) 
!  ALLOCATE(XP_ACOEF        (0)) 
!  ALLOCATE(XP_PCOEF        (0))
!  ALLOCATE(XP_CGSAT      (0)) 
!END IF
!
!IF (CSCOND=='PL98'.OR.CISBA=='DIF') THEN
!  ALLOCATE(XP_HCAPSOIL   (KSIZE, NGROUND_LAYER))
!ELSE
!  ALLOCATE(XP_HCAPSOIL   (0,1))
!END IF

!IF (CSCOND=='PL98') THEN
!  ALLOCATE(XP_CONDDRY    (KSIZE, NGROUND_LAYER))
!  ALLOCATE(XP_CONDSLD    (KSIZE, NGROUND_LAYER))
!ELSE
!  ALLOCATE(XP_CONDDRY    (0,1))
!  ALLOCATE(XP_CONDSLD    (0,1))
!END IF

ALLOCATE(XP_CONDSAT    (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_MPOTSAT    (KSIZE, NGROUND_LAYER))
!IF (CISBA=='DIF') THEN
!  ALLOCATE(XP_ROOTFRAC   (KSIZE, NGROUND_LAYER))
!ELSE
!  ALLOCATE(XP_ROOTFRAC   (0,1))
!END IF
!
!IF (CPHOTO=='NON') THEN
!  ALLOCATE(XP_RSMIN      (KSIZE))
!ELSE
!  ALLOCATE(XP_RSMIN      (0))
!END IF
!
IF (CPHOTO/='NON') THEN
  ALLOCATE(XP_BSLAI      (KSIZE))
  ALLOCATE(XP_LAIMIN     (KSIZE))
  ALLOCATE(XP_SEFOLD     (KSIZE))
  ALLOCATE(XP_H_TREE     (KSIZE))
  ALLOCATE(XP_ANF        (KSIZE))
  ALLOCATE(XP_ANMAX      (KSIZE))
  ALLOCATE(XP_FZERO      (KSIZE))
  ALLOCATE(XP_EPSO       (KSIZE))
  ALLOCATE(XP_GAMM       (KSIZE))
  ALLOCATE(XP_QDGAMM     (KSIZE))
  ALLOCATE(XP_GMES       (KSIZE))
  ALLOCATE(XP_RE25       (KSIZE))
  ALLOCATE(XP_QDGMES     (KSIZE))
  ALLOCATE(XP_T1GMES     (KSIZE))
  ALLOCATE(XP_T2GMES     (KSIZE))
  ALLOCATE(XP_AMAX       (KSIZE))
  ALLOCATE(XP_QDAMAX     (KSIZE))
  ALLOCATE(XP_T1AMAX     (KSIZE))
  ALLOCATE(XP_T2AMAX     (KSIZE))
  ALLOCATE(XP_AN         (KSIZE)) 
  ALLOCATE(XP_ANDAY      (KSIZE)) 
  ALLOCATE(XP_ANFM       (KSIZE)) 
  ALLOCATE(XP_GC         (KSIZE))
  ALLOCATE(XP_LAT        (KSIZE))
  ALLOCATE(XP_BIOMASS        (KSIZE,NNBIOMASS))
  ALLOCATE(XP_RESP_BIOMASS   (KSIZE,NNBIOMASS))
ELSE
  ALLOCATE(XP_BSLAI      (0))
  ALLOCATE(XP_LAIMIN     (0))
  ALLOCATE(XP_SEFOLD     (0))
  ALLOCATE(XP_H_TREE     (0))
  ALLOCATE(XP_ANF        (0))
  ALLOCATE(XP_ANMAX      (0))
  ALLOCATE(XP_FZERO      (0))
  ALLOCATE(XP_EPSO       (0))
  ALLOCATE(XP_GAMM       (0))
  ALLOCATE(XP_QDGAMM     (0))
  ALLOCATE(XP_GMES       (0))
  ALLOCATE(XP_RE25       (0))
  ALLOCATE(XP_QDGMES     (0))
  ALLOCATE(XP_T1GMES     (0))
  ALLOCATE(XP_T2GMES     (0))
  ALLOCATE(XP_AMAX       (0))
  ALLOCATE(XP_QDAMAX     (0))
  ALLOCATE(XP_T1AMAX     (0))
  ALLOCATE(XP_T2AMAX     (0))
  ALLOCATE(XP_AN         (0)) 
  ALLOCATE(XP_ANDAY      (0)) 
  ALLOCATE(XP_ANFM       (0)) 
  ALLOCATE(XP_GC         (0))
  ALLOCATE(XP_LAT        (0))
  ALLOCATE(XP_BIOMASS        (0,0))
  ALLOCATE(XP_RESP_BIOMASS   (0,0))
END IF
!
!IF (CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
!  ALLOCATE(LP_STRESS     (KSIZE))
!  ALLOCATE(XP_F2I        (KSIZE))
!  ALLOCATE(XP_AH         (KSIZE))
!  ALLOCATE(XP_BH         (KSIZE))
!  ALLOCATE(XP_DMAX       (KSIZE))
!ELSE
!  ALLOCATE(LP_STRESS     (0))
!  ALLOCATE(XP_F2I        (0))
!  ALLOCATE(XP_AH         (0))
!  ALLOCATE(XP_BH         (0))
!  ALLOCATE(XP_DMAX       (0))
!END IF
!
!IF(CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
!  ALLOCATE(XP_CE_NITRO       (KSIZE))
!  ALLOCATE(XP_CF_NITRO       (KSIZE))
!  ALLOCATE(XP_CNA_NITRO      (KSIZE))
!  ALLOCATE(XP_BSLAI_NITRO    (KSIZE))
!ELSE
!  ALLOCATE(XP_CE_NITRO       (0))
!  ALLOCATE(XP_CF_NITRO       (0))
!  ALLOCATE(XP_CNA_NITRO      (0))
!  ALLOCATE(XP_BSLAI_NITRO    (0))
!END IF
!
!IF (CPHOTO=='NCB') THEN
!  ALLOCATE(XP_INCREASE     (KSIZE,NNBIOMASS))
!ELSE
!  ALLOCATE(XP_INCREASE     (0,0))
!ENDIF
!
!IF (CRESPSL=='CNT') THEN
!  ALLOCATE(XP_LITTER         (KSIZE,NNLITTER,NNLITTLEVS))
!  ALLOCATE(XP_SOILCARB       (KSIZE,NNSOILCARB))
!  ALLOCATE(XP_LIGNIN_STRUC   (KSIZE,NNLITTLEVS))
!  ALLOCATE(XP_TURNOVER       (KSIZE,NNBIOMASS))
!ELSE
!  ALLOCATE(XP_LITTER         (0,0,0))
!  ALLOCATE(XP_SOILCARB       (0,0))
!  ALLOCATE(XP_LIGNIN_STRUC   (0,0))
!  ALLOCATE(XP_TURNOVER       (0,0))
!END IF
!!
!IF (CPHOTO=='LAI' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
!  ALLOCATE(TP_SEED           (KSIZE))
!  ALLOCATE(TP_REAP           (KSIZE))
!  ALLOCATE(XP_IRRIG          (KSIZE))
!  ALLOCATE(XP_WATSUP         (KSIZE))
!  IF (LAGRIP) THEN
!     ALLOCATE(XP_LIRRIDAY       (KSIZE))
!     ALLOCATE(XP_THRESHOLD      (KSIZE))
!     ALLOCATE(XP_LIRRIGATE      (KSIZE))
!  ELSE
!     ALLOCATE(XP_LIRRIDAY       (0))
!     ALLOCATE(XP_THRESHOLD      (0))
!     ALLOCATE(XP_LIRRIGATE      (0))
!  ENDIF
!ELSE
!  ALLOCATE(TP_SEED           (0))
!  ALLOCATE(TP_REAP           (0))
!  ALLOCATE(XP_IRRIG          (0))
!  ALLOCATE(XP_WATSUP         (0))
!  ALLOCATE(XP_LIRRIDAY       (0))
!  ALLOCATE(XP_THRESHOLD      (0))
!  ALLOCATE(XP_LIRRIGATE      (0))
!ENDIF        
!
!IF (CPHOTO=='NCB') THEN
!  ALLOCATE(XP_TAU_WOOD       (KSIZE))
!ELSE
!  ALLOCATE(XP_TAU_WOOD       (0))
!END IF
!!
!IF (CRUNOFF=='SGH ')THEN
!  ALLOCATE(XP_FSAT(KSIZE))
!ELSE
!  ALLOCATE(XP_FSAT(0))
!ENDIF
!!
!IF (CRAIN=='SGH')THEN
!  ALLOCATE(XP_MUF(KSIZE))
!ELSE
!  ALLOCATE(XP_MUF(0))
!ENDIF
!
ALLOCATE(XP_KSAT_ICE(KSIZE))
ALLOCATE(XP_D_ICE   (KSIZE))
!
ALLOCATE(XP_FFLOOD (KSIZE))
ALLOCATE(XP_PIFLOOD(KSIZE))
ALLOCATE(XP_Z0FLOOD(KSIZE))
!
!IF(LGLACIER.AND.TSNOW%SCHEME=='D95')THEN
!  ALLOCATE(XP_ICE_STO(KSIZE))
!ELSE
!  ALLOCATE(XP_ICE_STO(0))
!ENDIF
!
!------------------------------------------------------------------------
!
IF (NPATCH==1) THEN

  XP_Z0_O_Z0H     (:)    =    XZ0_O_Z0H     (:, 1)
  XP_EMIS         (:)    =    XEMIS         (:, 1)
  XP_ALBNIR       (:)    =    XALBNIR       (:, 1)
  XP_ALBVIS       (:)    =    XALBVIS       (:, 1)
  XP_ALBUV        (:)    =    XALBUV        (:, 1)
  XP_ALBNIR_VEG   (:)    =    XALBNIR_VEG   (:, 1)
  XP_ALBVIS_VEG   (:)    =    XALBVIS_VEG   (:, 1)
  XP_ALBUV_VEG    (:)    =    XALBUV_VEG    (:, 1)
  XP_ALBNIR_DRY   (:)    =    XALBNIR_DRY   (:)
  XP_ALBVIS_DRY   (:)    =    XALBVIS_DRY   (:)
  XP_ALBUV_DRY    (:)    =    XALBUV_DRY    (:)
  XP_ALBNIR_WET   (:)    =    XALBNIR_WET   (:)
  XP_ALBVIS_WET   (:)    =    XALBVIS_WET   (:)
  XP_ALBUV_WET    (:)    =    XALBUV_WET    (:)
  XP_ALBNIR_SOIL  (:)    =    XALBNIR_SOIL  (:, 1)
  XP_ALBVIS_SOIL  (:)    =    XALBVIS_SOIL  (:, 1)
  XP_ALBUV_SOIL   (:)    =    XALBUV_SOIL   (:, 1)
  XP_CLAY         (:,:)  =    XCLAY         (:, :)
  XP_SAND         (:,:)  =    XSAND         (:, :)
  XP_Z0           (:)    =    XZ0           (:, 1)
  XP_WRMAX_CF     (:)    =    XWRMAX_CF     (:, 1)
  XP_GAMMA        (:)    =    XGAMMA        (:, 1)
  XP_CV           (:)    =    XCV           (:, 1)
  XP_RGL          (:)    =    XRGL          (:, 1)
  XP_VEGTYPE_PATCH(:, :) =    XVEGTYPE_PATCH(:, :, 1)
  XP_DG           (:, :) =    XDG           (:, :, 1)  
  XP_RUNOFFD      (:)    =    XRUNOFFD      (:, 1)
  XP_RUNOFFB      (:)    =    XRUNOFFB      (:)
  XP_WDRAIN       (:)    =    XWDRAIN       (:)
  XP_TAUICE       (:)    =    XTAUICE       (:)
  XP_Z0REL        (:)    =    XZ0REL        (:)
  XP_AOSIP        (:)    =    XAOSIP        (:)
  XP_AOSIM        (:)    =    XAOSIM        (:)
  XP_AOSJP        (:)    =    XAOSJP        (:)
  XP_AOSJM        (:)    =    XAOSJM        (:)
  XP_HO2IP        (:)    =    XHO2IP        (:)
  XP_HO2IM        (:)    =    XHO2IM        (:)
  XP_HO2JP        (:)    =    XHO2JP        (:)
  XP_HO2JM        (:)    =    XHO2JM        (:)
  XP_Z0EFFIP      (:)    =    XZ0EFFIP      (:,1)
  XP_Z0EFFIM      (:)    =    XZ0EFFIM      (:,1)
  XP_Z0EFFJP      (:)    =    XZ0EFFJP      (:,1)
  XP_Z0EFFJM      (:)    =    XZ0EFFJM      (:,1)
  XP_SSO_SLOPE    (:)    =    XSSO_SLOPE    (:)
  XP_GAMMAT       (:)    =    XGAMMAT       (:)
  XP_WFC          (:, :) =    XWFC          (:, :)
  XP_WWILT        (:, :) =    XWWILT        (:, :)
  XP_WSAT         (:, :) =    XWSAT         (:, :)
  XP_BCOEF        (:, :) =    XBCOEF        (:, :)
  XP_WR           (:)    =    XWR           (:, 1) 
  XP_TG           (:, :) =    XTG           (:, :, 1)
  XP_WG           (:, :) =    XWG           (:, :, 1)
  XP_WGI          (:, :) =    XWGI          (:, :, 1)
  XP_LAI          (:)    =    XLAI          (:, 1) 
  XP_RESA         (:)    =    XRESA         (:, 1)
  XP_CPS          (:)    =    XPCPS         (:, 1)
  XP_LVTT         (:)    =    XPLVTT        (:, 1)
  XP_LSTT         (:)    =    XPLSTT        (:, 1) 
  XP_VEG          (:)    =    XVEG          (:, 1) 
  XP_TDEEP        (:)    =    XTDEEP        (:) 
  XP_SNOWSWE      (:, :) =    TSNOW%WSNOW   (:, :, 1)
  XP_SNOWRHO      (:, :) =    TSNOW%RHO     (:, :, 1)
  XP_SNOWALB      (:)    =    TSNOW%ALB     (:, 1) 
  XP_LE           (:)    =    XLE           (:, 1) 
  XP_CONDSAT      (:, :) =    XCONDSAT      (:, :,1)
  XP_MPOTSAT      (:, :) =    XMPOTSAT      (:, :) 
  XP_PSN          (:)    =    XPSN          (:, 1)
  XP_PSNG         (:)    =    XPSNG         (:, 1)
  XP_PSNV         (:)    =    XPSNV         (:, 1)
!  
  XP_DIR_ALB_WITH_SNOW (:,:)= XDIR_ALB_WITH_SNOW(:, :, 1)
  XP_SCA_ALB_WITH_SNOW (:,:)= XSCA_ALB_WITH_SNOW(:, :, 1)
!
  IF(TSNOW%SCHEME=='EBA') THEN
     ALLOCATE(XP_PSNV_A      (KSIZE))
     XP_PSNV_A (:)    = XPSNV_A(:, 1)
  ELSE
    ALLOCATE(XP_PSNV_A(0))
  ENDIF
!
  IF (TSNOW%SCHEME=='3-L' .OR. TSNOW%SCHEME=='CRO') THEN
     ALLOCATE(XP_SNOWHEAT   (KSIZE, TSNOW%NLAYER))
     ALLOCATE(XP_SNOWEMIS   (KSIZE))
     XP_SNOWHEAT   (:, :) =    TSNOW%HEAT   (:, :, 1)
  ELSE
    ALLOCATE(XP_SNOWHEAT   (0,0))
    ALLOCATE(XP_SNOWEMIS   (0))
  END IF


  IF(TSNOW%SCHEME=='CRO') THEN
     ALLOCATE(XP_SNOWGRAN1  (KSIZE, TSNOW%NLAYER))
     ALLOCATE(XP_SNOWGRAN2  (KSIZE, TSNOW%NLAYER))  
     ALLOCATE(XP_SNOWHIST   (KSIZE, TSNOW%NLAYER))
     ALLOCATE(XP_SNOWAGE  (KSIZE, TSNOW%NLAYER))
     XP_SNOWGRAN1  (:,:) =     TSNOW%GRAN1  (:,:,1)
     XP_SNOWGRAN2  (:,:) =     TSNOW%GRAN2  (:,:,1)
     XP_SNOWHIST   (:,:) =     TSNOW%HIST   (:,:,1)  
     XP_SNOWAGE    (:,:) =     TSNOW%AGE    (:,:,1)  
   ELSE
     ALLOCATE(XP_SNOWGRAN1  (0,0))
     ALLOCATE(XP_SNOWGRAN2  (0,0))  
     ALLOCATE(XP_SNOWHIST   (0,0)) 
     ALLOCATE(XP_SNOWAGE    (0,0)) 
  END IF

  IF (CSCOND=='PL98'.OR.CISBA=='DIF') THEN
    ALLOCATE(XP_HCAPSOIL   (KSIZE, NGROUND_LAYER))
    XP_HCAPSOIL   (:, :) =    XHCAPSOIL    (:, :)
  ELSE
    ALLOCATE(XP_HCAPSOIL   (0,1))  
  END IF
  
  IF (CSCOND=='PL98') THEN
    ALLOCATE(XP_CONDDRY    (KSIZE, NGROUND_LAYER))
    ALLOCATE(XP_CONDSLD    (KSIZE, NGROUND_LAYER))
    XP_CONDDRY    (:, :) =    XCONDDRY     (:, :)
    XP_CONDSLD    (:, :) =    XCONDSLD     (:, :)
  ELSE
    ALLOCATE(XP_CONDDRY    (0,1))
    ALLOCATE(XP_CONDSLD    (0,1))
  END IF

  IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
    ALLOCATE(XP_C1SAT        (KSIZE)) 
    ALLOCATE(XP_C2REF        (KSIZE)) 
    ALLOCATE(XP_C3           (KSIZE,2)) 
    ALLOCATE(XP_C4B          (KSIZE)) 
    ALLOCATE(XP_C4REF        (KSIZE)) 
    ALLOCATE(XP_ACOEF        (KSIZE)) 
    ALLOCATE(XP_PCOEF        (KSIZE))
    ALLOCATE(XP_CGSAT        (KSIZE)) 
    XP_C1SAT      (:)    =    XC1SAT        (:,1)
    XP_C2REF      (:)    =    XC2REF        (:,1)
    XP_C3         (:,:)  =    XC3           (:,:,1)
    XP_C4B        (:)    =    XC4B          (:)
    XP_C4REF      (:)    =    XC4REF        (:, 1)
    XP_ACOEF      (:)    =    XACOEF        (:)
    XP_PCOEF      (:)    =    XPCOEF        (:)
    XP_CGSAT      (:)    =    XCGSAT        (:) 
  ELSE
    ALLOCATE(XP_C1SAT        (0)) 
    ALLOCATE(XP_C2REF        (0)) 
    ALLOCATE(XP_C3           (0,0)) 
    ALLOCATE(XP_C4B          (0)) 
    ALLOCATE(XP_C4REF        (0)) 
    ALLOCATE(XP_ACOEF        (0)) 
    ALLOCATE(XP_PCOEF        (0))
    ALLOCATE(XP_CGSAT      (0))   
  END IF
!
  IF (CISBA=='DIF') THEN
    ALLOCATE(XP_ROOTFRAC   (KSIZE, NGROUND_LAYER))
    XP_ROOTFRAC   (:, :) =    XROOTFRAC   (:, :, 1)
  ELSE
    ALLOCATE(XP_ROOTFRAC   (0,1))  
  END IF
!
  IF (CPHOTO=='NON') THEN
     ALLOCATE(XP_RSMIN      (KSIZE))
    XP_RSMIN      (:)    =    XRSMIN      (:, 1)
  ELSE
    ALLOCATE(XP_RSMIN      (0))  
  END IF
!
  IF (CPHOTO/='NON') THEN
    XP_BSLAI      (:)    =    XBSLAI      (:, 1)
    XP_LAIMIN     (:)    =    XLAIMIN     (:, 1)
    XP_SEFOLD     (:)    =    XSEFOLD     (:, 1)
    XP_H_TREE     (:)    =    XH_TREE     (:, 1)
    XP_ANMAX      (:)    =    XANMAX      (:, 1)
    XP_FZERO      (:)    =    XFZERO      (:, 1)
    XP_EPSO       (:)    =    XEPSO       (:, 1)
    XP_GAMM       (:)    =    XGAMM       (:, 1)
    XP_QDGAMM     (:)    =    XQDGAMM     (:, 1)
    XP_GMES       (:)    =    XGMES       (:, 1)
    XP_RE25       (:)    =    XRE25       (:, 1)
    XP_QDGMES     (:)    =    XQDGMES     (:, 1)
    XP_T1GMES     (:)    =    XT1GMES     (:, 1)
    XP_T2GMES     (:)    =    XT2GMES     (:, 1)
    XP_AMAX       (:)    =    XAMAX       (:, 1)
    XP_QDAMAX     (:)    =    XQDAMAX     (:, 1)
    XP_T1AMAX     (:)    =    XT1AMAX     (:, 1)
    XP_T2AMAX     (:)    =    XT2AMAX     (:, 1)
    XP_AN         (:)    =    XAN         (:, 1) 
    XP_ANDAY      (:)    =    XANDAY      (:, 1) 
    XP_ANFM       (:)    =    XANFM       (:, 1) 
    XP_GC         (:)    =    XGC         (:, 1)
    XP_LAT        (:)    =    XLAT        (:)
    XP_BIOMASS        (:,:)  =    XBIOMASS        (:,:,1)
    XP_RESP_BIOMASS   (:,:)  =    XRESP_BIOMASS   (:,:,1)
  END IF
  !
  IF (CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
    ALLOCATE(LP_STRESS     (KSIZE))
    ALLOCATE(XP_F2I        (KSIZE))
    ALLOCATE(XP_AH         (KSIZE))
    ALLOCATE(XP_BH         (KSIZE))
    ALLOCATE(XP_DMAX       (KSIZE))      
    LP_STRESS     (:)    =    LSTRESS     (:, 1)
    XP_F2I        (:)    =    XF2I        (:, 1)
    XP_AH         (:)    =    XAH         (:, 1)
    XP_BH         (:)    =    XBH         (:, 1)
    XP_DMAX       (:)    =    XDMAX       (:, 1)
  ELSE
    ALLOCATE(LP_STRESS     (0))
    ALLOCATE(XP_F2I        (0))
    ALLOCATE(XP_AH         (0))
    ALLOCATE(XP_BH         (0))
    ALLOCATE(XP_DMAX       (0))  
  END IF
  !
  IF(CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
     ALLOCATE(XP_CE_NITRO       (KSIZE))
     ALLOCATE(XP_CF_NITRO       (KSIZE))
     ALLOCATE(XP_CNA_NITRO      (KSIZE))
     ALLOCATE(XP_BSLAI_NITRO    (KSIZE))      
     XP_CE_NITRO       (:)  =    XCE_NITRO       (:,1)
     XP_CF_NITRO       (:)  =    XCF_NITRO       (:,1)
     XP_CNA_NITRO      (:)  =    XCNA_NITRO      (:,1)
     XP_BSLAI_NITRO    (:)    =    XBSLAI_NITRO  (:,1)
  ELSE
    ALLOCATE(XP_CE_NITRO       (0))
    ALLOCATE(XP_CF_NITRO       (0))
    ALLOCATE(XP_CNA_NITRO      (0))
    ALLOCATE(XP_BSLAI_NITRO    (0))   
  END IF
!
  IF (CRESPSL=='CNT') THEN
    ALLOCATE(XP_LITTER         (KSIZE,NNLITTER,NNLITTLEVS))
    ALLOCATE(XP_SOILCARB       (KSIZE,NNSOILCARB))
    ALLOCATE(XP_LIGNIN_STRUC   (KSIZE,NNLITTLEVS))
    ALLOCATE(XP_TURNOVER       (KSIZE,NNBIOMASS))
    XP_LITTER         (:,:,:) =    XLITTER         (:,:,:,1)
    XP_SOILCARB       (:,:)   =    XSOILCARB       (:,:,1)
    XP_LIGNIN_STRUC   (:,:)   =    XLIGNIN_STRUC   (:,:,1)
    XP_TURNOVER       (:,:)   =    XTURNOVER       (:,:,1)
  ELSE
    ALLOCATE(XP_LITTER         (0,0,0))
    ALLOCATE(XP_SOILCARB       (0,0))
    ALLOCATE(XP_LIGNIN_STRUC   (0,0))
    ALLOCATE(XP_TURNOVER       (0,0))
  END IF

  IF(CPHOTO=='LAI' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
    ALLOCATE(TP_SEED           (KSIZE))
    ALLOCATE(TP_REAP           (KSIZE))
    ALLOCATE(XP_IRRIG          (KSIZE))
    ALLOCATE(XP_WATSUP         (KSIZE))
    TP_SEED     (:) = TSEED     (:,1)
    TP_REAP     (:) = TREAP     (:,1)
    XP_IRRIG    (:) = XIRRIG    (:,1)
    XP_WATSUP   (:) = XWATSUP   (:,1)
    IF (LAGRIP) THEN
       ALLOCATE(XP_LIRRIDAY       (KSIZE))
       ALLOCATE(XP_THRESHOLD      (KSIZE))
       ALLOCATE(XP_LIRRIGATE      (KSIZE))
       XP_LIRRIDAY (:) = LIRRIDAY  (:,1)
       XP_THRESHOLD(:) = XTHRESHOLDSPT(:,1)
       XP_LIRRIGATE(:) = LIRRIGATE (:,1)
     ELSE
       ALLOCATE(XP_LIRRIDAY       (0))
       ALLOCATE(XP_THRESHOLD      (0))
       ALLOCATE(XP_LIRRIGATE      (0))
    END IF
  ELSE
    ALLOCATE(TP_SEED           (0))
    ALLOCATE(TP_REAP           (0))
    ALLOCATE(XP_IRRIG          (0))
    ALLOCATE(XP_WATSUP         (0))
    ALLOCATE(XP_LIRRIDAY       (0))
    ALLOCATE(XP_THRESHOLD      (0))
    ALLOCATE(XP_LIRRIGATE      (0))
  ENDIF

  IF (CPHOTO=='NCB') THEN
     ALLOCATE(XP_INCREASE     (KSIZE,NNBIOMASS))
     ALLOCATE(XP_TAU_WOOD       (KSIZE))
     XP_TAU_WOOD       (:)    =    XTAU_WOOD       (:,1)
     XP_INCREASE       (:,:)   =    XINCREASE       (:,:,1)
  ELSE
    ALLOCATE(XP_INCREASE     (0,0))  
    ALLOCATE(XP_TAU_WOOD       (0))
  END IF

!
  IF (CRUNOFF=='SGH ') THEN
    ALLOCATE(XP_FSAT(KSIZE))
    XP_FSAT(:)=XFSAT(:)
  ELSE
    ALLOCATE(XP_FSAT(0))
  ENDIF
!
  IF (CRAIN=='SGH') THEN
    ALLOCATE(XP_MUF(KSIZE))
    XP_MUF(:)=XMUF(:)
  ELSE
    ALLOCATE(XP_MUF(0))
  ENDIF
!
  XP_KSAT_ICE(:)=XKSAT_ICE(:,1)
  XP_D_ICE   (:)=XD_ICE   (:,1)
!
  IF(LFLOOD)THEN
    XP_FFLOOD  (:)=XFFLOOD  (:)
    XP_PIFLOOD (:)=XPIFLOOD (:)
    XP_Z0FLOOD (:)=XZ0_FLOOD(:,1)
    XP_FF      (:)=XFF      (:, 1)
    XP_FFG     (:)=XFFG     (:, 1)
    XP_FFV     (:)=XFFV     (:, 1)    
    XP_FFROZEN (:)=XFFROZEN (:, 1)    
    XP_ALBF    (:)=XALBF    (:, 1)
    XP_EMISF   (:)=XEMISF   (:, 1)
  ELSE
    XP_FFLOOD  (:)= 0.0
    XP_PIFLOOD (:)= 0.0
    XP_FF      (:)= 0.0
    XP_FFG     (:)= 0.0
    XP_FFV     (:)= 0.0
    XP_FFROZEN (:)= 0.0   
    XP_ALBF    (:)= 0.0
    XP_EMISF   (:)= 0.0
  ENDIF
!
  IF(LGLACIER.AND.TSNOW%SCHEME=='D95')THEN
    ALLOCATE(XP_ICE_STO(KSIZE))
    XP_ICE_STO (:)= XICE_STO  (:,1)
  ELSE
    ALLOCATE(XP_ICE_STO(0))
  ENDIF
!
!------------------------------------------------------------------------
ELSE
!------------------------------------------------------------------------
!
  DO JJ=1,KSIZE
    JI                      =    KMASK(JJ)
    XP_Z0_O_Z0H     (JJ)    =    XZ0_O_Z0H     (JI, KPATCH)
    XP_EMIS         (JJ)    =    XEMIS         (JI, KPATCH)
    XP_ALBNIR       (JJ)    =    XALBNIR       (JI, KPATCH)
    XP_ALBVIS       (JJ)    =    XALBVIS       (JI, KPATCH)
    XP_ALBUV        (JJ)    =    XALBUV        (JI, KPATCH)
    XP_ALBNIR_VEG   (JJ)    =    XALBNIR_VEG   (JI, KPATCH)
    XP_ALBVIS_VEG   (JJ)    =    XALBVIS_VEG   (JI, KPATCH)
    XP_ALBUV_VEG    (JJ)    =    XALBUV_VEG    (JI, KPATCH)
    XP_ALBNIR_DRY   (JJ)    =    XALBNIR_DRY   (JI)
    XP_ALBVIS_DRY   (JJ)    =    XALBVIS_DRY   (JI)
    XP_ALBUV_DRY    (JJ)    =    XALBUV_DRY    (JI)
    XP_ALBNIR_WET   (JJ)    =    XALBNIR_WET   (JI)
    XP_ALBVIS_WET   (JJ)    =    XALBVIS_WET   (JI)
    XP_ALBUV_WET    (JJ)    =    XALBUV_WET    (JI)
    XP_ALBNIR_SOIL  (JJ)    =    XALBNIR_SOIL  (JI, KPATCH)
    XP_ALBVIS_SOIL  (JJ)    =    XALBVIS_SOIL  (JI, KPATCH)
    XP_ALBUV_SOIL   (JJ)    =    XALBUV_SOIL   (JI, KPATCH)
    XP_Z0           (JJ)    =    XZ0           (JI, KPATCH)
    XP_WRMAX_CF     (JJ)    =    XWRMAX_CF     (JI, KPATCH)
    XP_GAMMA        (JJ)    =    XGAMMA        (JI, KPATCH)
    XP_CV           (JJ)    =    XCV           (JI, KPATCH)
    XP_RGL          (JJ)    =    XRGL          (JI, KPATCH)
    XP_RUNOFFD      (JJ)    =    XRUNOFFD      (JI, KPATCH)
    XP_RUNOFFB      (JJ)    =    XRUNOFFB      (JI)
    XP_WDRAIN       (JJ)    =    XWDRAIN       (JI)
    XP_TAUICE       (JJ)    =    XTAUICE       (JI)
    XP_Z0REL        (JJ)    =    XZ0REL        (JI)
    XP_AOSIP        (JJ)    =    XAOSIP        (JI)
    XP_AOSIM        (JJ)    =    XAOSIM        (JI)
    XP_AOSJP        (JJ)    =    XAOSJP        (JI)
    XP_AOSJM        (JJ)    =    XAOSJM        (JI)
    XP_HO2IP        (JJ)    =    XHO2IP        (JI)
    XP_HO2IM        (JJ)    =    XHO2IM        (JI)
    XP_HO2JP        (JJ)    =    XHO2JP        (JI)
    XP_HO2JM        (JJ)    =    XHO2JM        (JI)
    XP_Z0EFFIP      (JJ)    =    XZ0EFFIP      (JI,KPATCH)
    XP_Z0EFFIM      (JJ)    =    XZ0EFFIM      (JI,KPATCH)
    XP_Z0EFFJP      (JJ)    =    XZ0EFFJP      (JI,KPATCH)
    XP_Z0EFFJM      (JJ)    =    XZ0EFFJM      (JI,KPATCH)
    XP_SSO_SLOPE    (JJ)    =    XSSO_SLOPE    (JI)
    XP_GAMMAT       (JJ)    =    XGAMMAT       (JI)
    XP_WR           (JJ)    =    XWR           (JI, KPATCH) 
    XP_LAI          (JJ)    =    XLAI          (JI, KPATCH) 
    XP_RESA         (JJ)    =    XRESA         (JI, KPATCH) 
    XP_CPS          (JJ)    =    XPCPS         (JI, KPATCH)
    XP_LVTT         (JJ)    =    XPLVTT        (JI, KPATCH)
    XP_LSTT         (JJ)    =    XPLSTT        (JI, KPATCH)
    XP_VEG          (JJ)    =    XVEG          (JI, KPATCH) 
    XP_TDEEP        (JJ)    =    XTDEEP        (JI) 
    XP_SNOWALB      (JJ)    =    TSNOW%ALB     (JI, KPATCH) 
    XP_LE           (JJ)    =    XLE           (JI, KPATCH) 
    XP_PSN          (JJ)    =    XPSN          (JI, KPATCH)
    XP_PSNG         (JJ)    =    XPSNG         (JI, KPATCH)
    XP_PSNV         (JJ)    =    XPSNV         (JI, KPATCH)
  ENDDO
  !  
  DO JK=1,SIZE(XP_DIR_ALB_WITH_SNOW,2)
    DO JJ=1,KSIZE
      JI                      =    KMASK(JJ)
      XP_DIR_ALB_WITH_SNOW (JJ,JK)= XDIR_ALB_WITH_SNOW(JI,JK,KPATCH)
      XP_SCA_ALB_WITH_SNOW (JJ,JK)= XSCA_ALB_WITH_SNOW(JI,JK,KPATCH)
    ENDDO
  ENDDO
  !
  DO JK=1,NGROUND_LAYER
    DO JJ=1,KSIZE
      JI                      =    KMASK(JJ)
      XP_CLAY         (JJ,JK)  =    XCLAY         (JI, JK)
      XP_SAND         (JJ,JK)  =    XSAND         (JI, JK)
      XP_DG           (JJ,JK)  =    XDG           (JI, JK, KPATCH)  
      XP_WFC          (JJ,JK)  =    XWFC          (JI, JK)
      XP_WWILT        (JJ,JK)  =    XWWILT        (JI, JK)
      XP_WSAT         (JJ,JK)  =    XWSAT         (JI, JK)
      XP_BCOEF        (JJ,JK)  =    XBCOEF        (JI, JK)
      XP_WG           (JJ,JK)  =    XWG           (JI, JK, KPATCH)
      XP_WGI          (JJ,JK)  =    XWGI          (JI, JK, KPATCH)
      XP_CONDSAT      (JJ,JK)  =    XCONDSAT      (JI, JK, KPATCH)
      XP_MPOTSAT      (JJ,JK)  =    XMPOTSAT      (JI, JK)
    ENDDO    
  ENDDO  
  DO JK=1,NVEGTYPE
    DO JJ=1,KSIZE
      JI                      =    KMASK(JJ)
      XP_VEGTYPE_PATCH(JJ,JK)  =    XVEGTYPE_PATCH(JI, JK, KPATCH)
    ENDDO
  ENDDO
  DO JK=1,SIZE(XTG,2)
    DO JJ=1,KSIZE
      JI                      =    KMASK(JJ)
      XP_TG           (JJ,JK)  =    XTG           (JI, JK, KPATCH)  
    ENDDO
  ENDDO
  DO JK=1,TSNOW%NLAYER
    DO JJ=1,KSIZE
      JI                      =    KMASK(JJ)
      XP_SNOWSWE      (JJ,JK)  =    TSNOW%WSNOW   (JI, JK, KPATCH)
      XP_SNOWRHO      (JJ,JK)  =    TSNOW%RHO     (JI, JK, KPATCH)
    ENDDO
  ENDDO  
  !
  IF(TSNOW%SCHEME=='EBA') THEN
    ALLOCATE(XP_PSNV_A      (KSIZE))
    DO JJ=1,KSIZE
       JI                = KMASK(JJ)
       XP_PSNV_A (JJ)    = XPSNV_A(JI, KPATCH)
    END DO
  ELSE
    ALLOCATE(XP_PSNV_A(0))
  END IF
  !
  IF (TSNOW%SCHEME=='3-L' .OR. TSNOW%SCHEME=='CRO') THEN
    ALLOCATE(XP_SNOWHEAT   (KSIZE, TSNOW%NLAYER))
    ALLOCATE(XP_SNOWEMIS   (KSIZE))
    DO JK=1,SIZE(XP_SNOWHEAT,2)
      DO JJ=1,KSIZE
        JI                    =    KMASK(JJ)
        XP_SNOWHEAT   (JJ, JK) =    TSNOW%HEAT   (JI, JK, KPATCH)
      ENDDO
    END DO
  ELSE
    ALLOCATE(XP_SNOWHEAT   (0,0))
    ALLOCATE(XP_SNOWEMIS   (0))
  END IF

  IF (TSNOW%SCHEME=='CRO') THEN
    ALLOCATE(XP_SNOWGRAN1  (KSIZE, TSNOW%NLAYER))
    ALLOCATE(XP_SNOWGRAN2  (KSIZE, TSNOW%NLAYER))  
    ALLOCATE(XP_SNOWHIST   (KSIZE, TSNOW%NLAYER))
    ALLOCATE(XP_SNOWAGE  (KSIZE, TSNOW%NLAYER))
    DO JK=1,SIZE(XP_SNOWGRAN1,2)
      DO JJ=1,KSIZE
        JI                     =    KMASK(JJ)  
        XP_SNOWGRAN1  (JJ, JK) =    TSNOW%GRAN1  (JI, JK, KPATCH)
        XP_SNOWGRAN2  (JJ, JK) =    TSNOW%GRAN2  (JI, JK, KPATCH)
        XP_SNOWHIST   (JJ, JK) =    TSNOW%HIST   (JI, JK, KPATCH)
        XP_SNOWAGE    (JJ, JK) =    TSNOW%AGE    (JI, JK, KPATCH)
      ENDDO
    END DO
  ELSE
    ALLOCATE(XP_SNOWGRAN1  (0,0))
    ALLOCATE(XP_SNOWGRAN2  (0,0))  
    ALLOCATE(XP_SNOWHIST   (0,0)) 
    ALLOCATE(XP_SNOWAGE    (0,0))
  END IF

  IF (CSCOND=='PL98'.OR.CISBA=='DIF') THEN
    ALLOCATE(XP_HCAPSOIL   (KSIZE, NGROUND_LAYER))
    DO JK=1,SIZE(XHCAPSOIL,2)
      DO JJ=1,KSIZE
        JI                    =    KMASK(JJ)
        XP_HCAPSOIL   (JJ, JK) =    XHCAPSOIL    (JI, JK)
      ENDDO
    ENDDO
  ELSE
    ALLOCATE(XP_HCAPSOIL   (0,1))
  END IF
  
  IF (CSCOND=='PL98') THEN
    ALLOCATE(XP_CONDDRY    (KSIZE, NGROUND_LAYER))
    ALLOCATE(XP_CONDSLD    (KSIZE, NGROUND_LAYER))
    DO JK=1,SIZE(XCONDDRY,2)
      DO JJ=1,KSIZE
        JI                    =    KMASK(JJ)
        XP_CONDDRY    (JJ, JK) =    XCONDDRY     (JI, JK)
        XP_CONDSLD    (JJ, JK) =    XCONDSLD     (JI, JK)
      ENDDO
    ENDDO
  ELSE
    ALLOCATE(XP_CONDDRY    (0,1))
    ALLOCATE(XP_CONDSLD    (0,1))
  END IF

  IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
    ALLOCATE(XP_C1SAT        (KSIZE)) 
    ALLOCATE(XP_C2REF        (KSIZE)) 
    ALLOCATE(XP_C3           (KSIZE,2)) 
    ALLOCATE(XP_C4B          (KSIZE)) 
    ALLOCATE(XP_C4REF        (KSIZE)) 
    ALLOCATE(XP_ACOEF        (KSIZE)) 
    ALLOCATE(XP_PCOEF        (KSIZE))
    ALLOCATE(XP_CGSAT        (KSIZE))
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_C1SAT      (JJ)    =    XC1SAT        (JI, KPATCH)
      XP_C2REF      (JJ)    =    XC2REF        (JI, KPATCH)
      XP_C4B        (JJ)    =    XC4B          (JI)
      XP_C4REF      (JJ)    =    XC4REF        (JI, KPATCH)
      XP_ACOEF      (JJ)    =    XACOEF        (JI)
      XP_PCOEF      (JJ)    =    XPCOEF        (JI)
      XP_CGSAT      (JJ)    =    XCGSAT        (JI) 
    ENDDO
    !
    DO JK=1,SIZE(XC3,2)
      DO JJ=1,KSIZE
        JI                    =    KMASK(JJ)
        XP_C3         (JJ,JK)  =    XC3           (JI, JK, KPATCH)
      ENDDO
    ENDDO
  ELSE
    ALLOCATE(XP_C1SAT        (0)) 
    ALLOCATE(XP_C2REF        (0)) 
    ALLOCATE(XP_C3           (0,0)) 
    ALLOCATE(XP_C4B          (0)) 
    ALLOCATE(XP_C4REF        (0)) 
    ALLOCATE(XP_ACOEF        (0)) 
    ALLOCATE(XP_PCOEF        (0))
    ALLOCATE(XP_CGSAT      (0))
  END IF
  !
  IF (CISBA=='DIF') THEN
    ALLOCATE(XP_ROOTFRAC   (KSIZE, NGROUND_LAYER))
    DO JK=1,SIZE(XROOTFRAC,2)
      DO JJ=1,KSIZE
        JI                    =    KMASK(JJ)
        XP_ROOTFRAC   (JJ, JK) =    XROOTFRAC   (JI, JK, KPATCH)
      ENDDO
    ENDDO
  ELSE
    ALLOCATE(XP_ROOTFRAC   (0,1))
  END IF
  !
  IF (CPHOTO=='NON') THEN
    ALLOCATE(XP_RSMIN      (KSIZE))
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_RSMIN      (JJ)    =    XRSMIN      (JI, KPATCH)
    END DO
  ELSE
    ALLOCATE(XP_RSMIN      (0))
  END IF
  !
  IF (CPHOTO/='NON') THEN
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_BSLAI      (JJ)    =    XBSLAI      (JI, KPATCH)
      XP_LAIMIN     (JJ)    =    XLAIMIN     (JI, KPATCH)
      XP_SEFOLD     (JJ)    =    XSEFOLD     (JI, KPATCH)
      XP_H_TREE     (JJ)    =    XH_TREE     (JI, KPATCH)
      XP_ANMAX      (JJ)    =    XANMAX      (JI, KPATCH)
      XP_FZERO      (JJ)    =    XFZERO      (JI, KPATCH)
      XP_EPSO       (JJ)    =    XEPSO       (JI, KPATCH)
      XP_GAMM       (JJ)    =    XGAMM       (JI, KPATCH)
      XP_QDGAMM     (JJ)    =    XQDGAMM     (JI, KPATCH)
      XP_GMES       (JJ)    =    XGMES       (JI, KPATCH)
      XP_RE25       (JJ)    =    XRE25       (JI, KPATCH)
      XP_QDGMES     (JJ)    =    XQDGMES     (JI, KPATCH)
      XP_T1GMES     (JJ)    =    XT1GMES     (JI, KPATCH)
      XP_T2GMES     (JJ)    =    XT2GMES     (JI, KPATCH)
      XP_AMAX       (JJ)    =    XAMAX       (JI, KPATCH)
      XP_QDAMAX     (JJ)    =    XQDAMAX     (JI, KPATCH)
      XP_T1AMAX     (JJ)    =    XT1AMAX     (JI, KPATCH)
      XP_T2AMAX     (JJ)    =    XT2AMAX     (JI, KPATCH)
      XP_AN         (JJ)    =    XAN         (JI, KPATCH) 
      XP_ANDAY      (JJ)    =    XANDAY      (JI, KPATCH) 
      XP_ANFM       (JJ)    =    XANFM       (JI, KPATCH) 
      XP_GC         (JJ)    =    XGC         (JI, KPATCH)
      XP_LAT        (JJ)    =    XLAT        (JI)
    ENDDO
    DO JK=1,SIZE(XBIOMASS,2)
      DO JJ=1,KSIZE
        JI                    =    KMASK(JJ)
        XP_BIOMASS        (JJ,JK)  =    XBIOMASS        (JI,JK,KPATCH)
        XP_RESP_BIOMASS   (JJ,JK)  =    XRESP_BIOMASS   (JI,JK,KPATCH)
      ENDDO
    END DO
  END IF
  !
  IF (CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
    ALLOCATE(LP_STRESS     (KSIZE))
    ALLOCATE(XP_F2I        (KSIZE))
    ALLOCATE(XP_AH         (KSIZE))
    ALLOCATE(XP_BH         (KSIZE))
    ALLOCATE(XP_DMAX       (KSIZE))
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      LP_STRESS     (JJ)    =    LSTRESS     (JI, KPATCH)
      XP_F2I        (JJ)    =    XF2I        (JI, KPATCH)
      XP_AH         (JJ)    =    XAH         (JI, KPATCH)
      XP_BH         (JJ)    =    XBH         (JI, KPATCH)
      XP_DMAX       (JJ)    =    XDMAX       (JI, KPATCH)
    END DO
  ELSE
    ALLOCATE(LP_STRESS     (0))
    ALLOCATE(XP_F2I        (0))
    ALLOCATE(XP_AH         (0))
    ALLOCATE(XP_BH         (0))
    ALLOCATE(XP_DMAX       (0))
  END IF
  !
  IF(CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
    ALLOCATE(XP_CE_NITRO       (KSIZE))
    ALLOCATE(XP_CF_NITRO       (KSIZE))
    ALLOCATE(XP_CNA_NITRO      (KSIZE))
    ALLOCATE(XP_BSLAI_NITRO    (KSIZE))
    DO JJ=1,KSIZE
      JI                      =    KMASK(JJ)
      XP_CE_NITRO       (JJ)  =    XCE_NITRO       (JI,KPATCH)
      XP_CF_NITRO       (JJ)  =    XCF_NITRO       (JI,KPATCH)
      XP_CNA_NITRO      (JJ)  =    XCNA_NITRO      (JI,KPATCH)
      XP_BSLAI_NITRO    (JJ)  =    XBSLAI_NITRO    (JI,KPATCH)      
    END DO
  ELSE
    ALLOCATE(XP_CE_NITRO       (0))
    ALLOCATE(XP_CF_NITRO       (0))
    ALLOCATE(XP_CNA_NITRO      (0))
    ALLOCATE(XP_BSLAI_NITRO    (0))
  END IF
    !
  IF (CPHOTO=='NCB') THEN
    ALLOCATE(XP_INCREASE     (KSIZE,NNBIOMASS))
    ALLOCATE(XP_TAU_WOOD       (KSIZE))
    DO JK=1,SIZE(XINCREASE,2)
      DO JJ=1,KSIZE
        JI                      =    KMASK(JJ)
        XP_INCREASE       (JJ,JK)   =    XINCREASE       (JI,JK,KPATCH)
      ENDDO
    END DO
    DO JJ=1,KSIZE
      JI                      =    KMASK(JJ)
      XP_TAU_WOOD       (JJ)  =    XTAU_WOOD       (JI,KPATCH)
    END DO
  ELSE
    ALLOCATE(XP_INCREASE     (0,0))
    ALLOCATE(XP_TAU_WOOD       (0))    
  END IF
  !
  IF (CRESPSL=='CNT') THEN
    ALLOCATE(XP_LITTER         (KSIZE,NNLITTER,NNLITTLEVS))
    ALLOCATE(XP_SOILCARB       (KSIZE,NNSOILCARB))
    ALLOCATE(XP_LIGNIN_STRUC   (KSIZE,NNLITTLEVS))
    ALLOCATE(XP_TURNOVER       (KSIZE,NNBIOMASS))
    DO JL=1,SIZE(XP_LITTER,3)
      DO JK=1,SIZE(XP_LITTER,2)
        DO JJ=1,KSIZE
          JI                      =    KMASK(JJ)
          XP_LITTER         (JJ,JK,JL) =    XLITTER         (JI,JK,JL,KPATCH)
        ENDDO
      ENDDO
    ENDDO
    DO JK=1,SIZE(XP_SOILCARB,2)
      DO JJ=1,KSIZE
        JI                      =    KMASK(JJ)
        XP_SOILCARB       (JJ,JK)   =    XSOILCARB       (JI,JK,KPATCH)
      ENDDO
    ENDDO
     DO JK=1,SIZE(XP_LIGNIN_STRUC,2)
      DO JJ=1,KSIZE
        JI                      =    KMASK(JJ)
        XP_LIGNIN_STRUC  (JJ,JK)   =    XLIGNIN_STRUC  (JI,JK,KPATCH)
      ENDDO
    ENDDO
    DO JK=1,SIZE(XP_TURNOVER,2)
      DO JJ=1,KSIZE
        JI                      =    KMASK(JJ)
        XP_TURNOVER      (JJ,JK)   =    XTURNOVER       (JI,JK,KPATCH)
      ENDDO
    ENDDO
  ELSE
    ALLOCATE(XP_LITTER         (0,0,0))
    ALLOCATE(XP_SOILCARB       (0,0))
    ALLOCATE(XP_LIGNIN_STRUC   (0,0))
    ALLOCATE(XP_TURNOVER       (0,0))
  END IF
  
  IF(CPHOTO=='LAI' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT' .OR. CPHOTO=='NCB') THEN
    ALLOCATE(TP_SEED           (KSIZE))
    ALLOCATE(TP_REAP           (KSIZE))
    ALLOCATE(XP_IRRIG          (KSIZE))
    ALLOCATE(XP_WATSUP         (KSIZE))
    DO JJ=1,KSIZE
      JI               =    KMASK(JJ)
      TP_SEED     (JJ) = TSEED     (JI,KPATCH)
      TP_REAP     (JJ) = TREAP     (JI,KPATCH)
      XP_IRRIG    (JJ) = XIRRIG    (JI,KPATCH)
      XP_WATSUP   (JJ) = XWATSUP   (JI,KPATCH)
    ENDDO
    IF (LAGRIP) THEN
      ALLOCATE(XP_LIRRIDAY       (KSIZE))
      ALLOCATE(XP_THRESHOLD      (KSIZE))
      ALLOCATE(XP_LIRRIGATE      (KSIZE))
      DO JJ=1,KSIZE
        XP_LIRRIDAY (JJ) = LIRRIDAY  (JI,KPATCH)
        XP_THRESHOLD(JJ) = XTHRESHOLDSPT(JI,KPATCH)
        XP_LIRRIGATE(JJ) = LIRRIGATE (JI,KPATCH)
      ENDDO
    ELSE
      ALLOCATE(XP_LIRRIDAY       (0))
      ALLOCATE(XP_THRESHOLD      (0))
      ALLOCATE(XP_LIRRIGATE      (0))
    END IF
  ELSE
    ALLOCATE(TP_SEED           (0))
    ALLOCATE(TP_REAP           (0))
    ALLOCATE(XP_IRRIG          (0))
    ALLOCATE(XP_WATSUP         (0))
    ALLOCATE(XP_LIRRIDAY       (0))
    ALLOCATE(XP_THRESHOLD      (0))
    ALLOCATE(XP_LIRRIGATE      (0))
  ENDIF
!
  IF (CRUNOFF=='SGH ')THEN
    ALLOCATE(XP_FSAT(KSIZE))
    DO JJ=1,KSIZE
       JI          = KMASK(JJ)
       XP_FSAT(JJ) = XFSAT(JI)
    END DO
  ELSE
    ALLOCATE(XP_FSAT(0))
  ENDIF
!
  IF (CRAIN=='SGH')THEN
    ALLOCATE(XP_MUF(KSIZE))
    DO JJ=1,KSIZE
       JI         = KMASK(JJ)
       XP_MUF(JJ) = XMUF(JI)
    END DO
  ELSE
    ALLOCATE(XP_MUF(0))
  ENDIF
!
  DO JJ=1,KSIZE
     JI             = KMASK(JJ)
     XP_KSAT_ICE(JJ) = XKSAT_ICE(JI,KPATCH)
     XP_D_ICE   (JJ) = XD_ICE   (JI,KPATCH)
  END DO
!
  IF (LFLOOD)THEN
    DO JJ=1,KSIZE
       JI             = KMASK(JJ)
       XP_FFLOOD  (JJ)=XFFLOOD  (JI)
       XP_PIFLOOD (JJ)=XPIFLOOD (JI)
       XP_Z0FLOOD (JJ)=XZ0_FLOOD(JI,KPATCH)
       XP_FF      (JJ)=XFF      (JI,KPATCH)
       XP_FFG     (JJ)=XFFG     (JI,KPATCH)
       XP_FFV     (JJ)=XFFV     (JI,KPATCH)
       XP_FFROZEN (JJ)=XFFROZEN (JI,KPATCH)    
       XP_ALBF    (JJ)=XALBF    (JI,KPATCH)
       XP_EMISF   (JJ)=XEMISF   (JI,KPATCH)       
    END DO
  ELSE
       XP_FFLOOD  (:) = 0.0
       XP_PIFLOOD (:) = 0.0
       XP_FF      (:) = 0.0
       XP_FFG     (:) = 0.0
       XP_FFROZEN (:) = 0.0
       XP_FFV     (:) = 0.0
       XP_ALBF    (:) = 0.0
       XP_EMISF   (:) = 0.0
  ENDIF
!
  IF(LGLACIER.AND.TSNOW%SCHEME=='D95')THEN
    ALLOCATE(XP_ICE_STO(KSIZE))
    DO JJ=1,KSIZE
       JI             = KMASK(JJ)
       XP_ICE_STO(JJ) = XICE_STO  (JI,KPATCH)
    ENDDO
  ELSE
    ALLOCATE(XP_ICE_STO(0))
  ENDIF
!
!------------------------------------------------------------------------
END IF
IF (LHOOK) CALL DR_HOOK('MODI_PACK_ISBA_PATCH_N:PACK_ISBA_PATCH_N',1,ZHOOK_HANDLE)
!------------------------------------------------------------------------
!
END SUBROUTINE PACK_ISBA_PATCH_n
