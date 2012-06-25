!############################
MODULE MODI_PACK_ISBA_PATCH_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!!------------------------------------------------------------------
!
USE MODD_DATA_COVER_PAR,  ONLY : NVEGTYPE
USE MODD_ISBA_n,      ONLY : NGROUND_LAYER, CISBA, CPHOTO, CSCOND,                &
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
                             XT2GMES,                                             &
                             XAMAX, XQDAMAX, XT1AMAX, XT2AMAX, XAN, XPST, XANFM,  &
                             XLE, LSTRESS, XF2I, XGC, XAH, XBH, XDMAX, XANDAY,    &
                             XZ0EFFIP,XZ0EFFIM,XZ0EFFJP,XZ0EFFJM,                 &
                             XAOSIP,XAOSIM,XAOSJP,XAOSJM,                         &
                             XHO2IP,XHO2IM,XHO2JP,XHO2JM, XSSO_SLOPE,             &
                             XALBNIR, XALBVIS, XALBUV,                            &
                             XALBNIR_VEG, XALBVIS_VEG, XALBUV_VEG,                &
                             XALBNIR_DRY, XALBVIS_DRY, XALBUV_DRY,                &
                             XALBNIR_WET, XALBVIS_WET, XALBUV_WET,                &
                             XALBNIR_SOIL, XALBVIS_SOIL, XALBUV_SOIL,             &
                             XCLAY, XSAND, NPATCH,XBIOMASSTR2_LAST,XBIOMASSTR2,   &
                             XBIOMASS_LAST,XBIOMASSTR_LAST,XRESPBSTR,XRESPBSTR2,  &
                             XCE_NITRO,XCF_NITRO,XCNA_NITRO,XBSL_INIT_NITRO,      &
                             XWATSUP,XIRRIG,TSEED,TREAP,                          &
                             CRUNOFF, CRAIN, CHORT, XMUF, XFSAT, XKSAT_ICE,       &
                             XD_ICE, XGPP, XRDK, LFLOOD, XHFLOOD, XFFLOOD,        &
                             XZ0_FLOOD, XPCPS, XPLVTT, XPLSTT
                             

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
                             XP_T2GMES, XP_PSTF,                                               &
                             XP_AMAX, XP_QDAMAX, XP_T1AMAX, XP_T2AMAX, XP_AN, XP_PST, XP_ANFM, &
                             LP_STRESS, XP_F2I, XP_GC, XP_AH, XP_BH, XP_DMAX, XP_ANDAY,        &
                             XP_Z0EFFIP,XP_Z0EFFIM,XP_Z0EFFJP,XP_Z0EFFJM,                      &
                             XP_AOSIP,XP_AOSIM,XP_AOSJP,XP_AOSJM,                              &
                             XP_HO2IP,XP_HO2IM,XP_HO2JP,XP_HO2JM, XP_SSO_SLOPE,                &
                             XP_SNOWSWE, XP_SNOWRHO, XP_SNOWALB, XP_SNOWHEAT, XP_SNOWEMIS,     &
                             XP_LE, XP_ALBNIR, XP_ALBVIS, XP_ALBUV,                            &
                             XP_ALBNIR_VEG, XP_ALBUV_VEG, XP_ALBVIS_VEG,                       &
                             XP_ALBNIR_DRY, XP_ALBVIS_DRY, XP_ALBUV_DRY,                       &
                             XP_ALBNIR_WET, XP_ALBVIS_WET, XP_ALBUV_WET,                       &
                             XP_ALBNIR_SOIL, XP_ALBVIS_SOIL, XP_ALBUV_SOIL,                    &
                             XP_CLAY, XP_SAND, XP_LAT,                                         &
                             XP_BIOMASSTR2_LAST,XP_BIOMASSTR2,XP_BIOMASS_LAST,                 &
                             XP_RESPBSTR,XP_RESPBSTR2,XP_CE_NITRO,XP_CF_NITRO,XP_CNA_NITRO,    &
                             XP_BSL_INIT_NITRO,XP_BIOMASSTR_LAST,                              &
                             TP_SEED,TP_REAP,XP_IRRIG,XP_WATSUP,XP_LIRRIDAY,XP_THRESHOLD,      &
                             XP_LIRRIGATE, XP_MUF, XP_FSAT, XP_KSAT_ICE, XP_D_ICE,             &
                             XP_GPP, XP_RDK, XP_FFLOOD, XP_Z0FLOOD, XP_HFLOOD,                 &
                             XP_CPS, XP_LVTT, XP_LSTT
!
USE MODD_CSTS,       ONLY : XLVTT, XLSTT, XCPD
!
IMPLICIT NONE
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH
!
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
INTEGER JJ, JI
!
!------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PACK_ISBA_PATCH_N',0,ZHOOK_HANDLE)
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
ALLOCATE(XP_LE         (KSIZE)) 
ALLOCATE(XP_CPS        (KSIZE))
ALLOCATE(XP_LVTT       (KSIZE))
ALLOCATE(XP_LSTT       (KSIZE))
!
IF (TSNOW%SCHEME=='3-L') THEN
  ALLOCATE(XP_SNOWHEAT   (KSIZE, TSNOW%NLAYER))
  ALLOCATE(XP_SNOWEMIS   (KSIZE))
ELSE
  ALLOCATE(XP_SNOWHEAT   (0,0))
  ALLOCATE(XP_SNOWEMIS   (0))
END IF
!
IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
  ALLOCATE(XP_C1SAT        (KSIZE)) 
  ALLOCATE(XP_C2REF        (KSIZE)) 
  ALLOCATE(XP_C3           (KSIZE,2)) 
  ALLOCATE(XP_C4B          (KSIZE)) 
  ALLOCATE(XP_C4REF        (KSIZE)) 
  ALLOCATE(XP_ACOEF        (KSIZE)) 
  ALLOCATE(XP_PCOEF        (KSIZE))
  ALLOCATE(XP_CGSAT        (KSIZE)) 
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

IF (CSCOND=='PL98'.OR.CISBA=='DIF') THEN
  ALLOCATE(XP_HCAPSOIL   (KSIZE, NGROUND_LAYER))
ELSE
  ALLOCATE(XP_HCAPSOIL   (0,1))
END IF

IF (CSCOND=='PL98') THEN
  ALLOCATE(XP_CONDDRY    (KSIZE, NGROUND_LAYER))
  ALLOCATE(XP_CONDSLD    (KSIZE, NGROUND_LAYER))
ELSE
  ALLOCATE(XP_CONDDRY    (0,1))
  ALLOCATE(XP_CONDSLD    (0,1))
END IF

ALLOCATE(XP_CONDSAT    (KSIZE, NGROUND_LAYER))
ALLOCATE(XP_MPOTSAT    (KSIZE, NGROUND_LAYER))
IF (CISBA=='DIF') THEN
  ALLOCATE(XP_ROOTFRAC   (KSIZE, NGROUND_LAYER))
ELSE
  ALLOCATE(XP_ROOTFRAC   (0,1))
END IF
!
IF (CPHOTO=='NON') THEN
  ALLOCATE(XP_RSMIN      (KSIZE))
ELSE
  ALLOCATE(XP_RSMIN      (0))
END IF
!
IF (CPHOTO=='AGS' .OR. CPHOTO=='LAI' .OR. CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
  ALLOCATE(XP_BSLAI      (KSIZE))
  ALLOCATE(XP_LAIMIN     (KSIZE))
  ALLOCATE(XP_SEFOLD     (KSIZE))
  ALLOCATE(XP_H_TREE     (KSIZE))
  ALLOCATE(XP_ANF        (KSIZE))
  ALLOCATE(XP_PSTF       (KSIZE)) 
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
  ALLOCATE(XP_PST        (KSIZE)) 
  ALLOCATE(XP_ANDAY      (KSIZE)) 
  ALLOCATE(XP_ANFM       (KSIZE)) 
  ALLOCATE(XP_GC         (KSIZE))
  ALLOCATE(XP_LAT        (KSIZE))
  ALLOCATE(XP_GPP        (KSIZE)) 
  ALLOCATE(XP_RDK        (KSIZE))
ELSE
  ALLOCATE(XP_BSLAI      (0))
  ALLOCATE(XP_LAIMIN     (0))
  ALLOCATE(XP_SEFOLD     (0))
  ALLOCATE(XP_H_TREE     (0))
  ALLOCATE(XP_ANF        (0))
  ALLOCATE(XP_PSTF       (0)) 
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
  ALLOCATE(XP_PST        (0)) 
  ALLOCATE(XP_ANDAY      (0)) 
  ALLOCATE(XP_ANFM       (0)) 
  ALLOCATE(XP_GC         (0))
  ALLOCATE(XP_LAT        (0))
  ALLOCATE(XP_GPP        (0)) 
  ALLOCATE(XP_RDK        (0))
END IF
!
IF (CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
  ALLOCATE(LP_STRESS     (KSIZE))
  ALLOCATE(XP_F2I        (KSIZE))
  ALLOCATE(XP_AH         (KSIZE))
  ALLOCATE(XP_BH         (KSIZE))
  ALLOCATE(XP_DMAX       (KSIZE))
ELSE
  ALLOCATE(LP_STRESS     (0))
  ALLOCATE(XP_F2I        (0))
  ALLOCATE(XP_AH         (0))
  ALLOCATE(XP_BH         (0))
  ALLOCATE(XP_DMAX       (0))
END IF
!
IF(CPHOTO=='NIT') THEN
  ALLOCATE(XP_CE_NITRO       (KSIZE))
  ALLOCATE(XP_CF_NITRO       (KSIZE))
  ALLOCATE(XP_CNA_NITRO      (KSIZE))
  ALLOCATE(XP_BSL_INIT_NITRO (KSIZE))
  ALLOCATE(XP_RESPBSTR       (KSIZE))
  ALLOCATE(XP_RESPBSTR2      (KSIZE))
  ALLOCATE(XP_BIOMASSTR2_LAST(KSIZE))
  ALLOCATE(XP_BIOMASSTR2     (KSIZE))
  ALLOCATE(XP_BIOMASS_LAST   (KSIZE))
  ALLOCATE(XP_BIOMASSTR_LAST (KSIZE))
ELSE
  ALLOCATE(XP_CE_NITRO       (0))
  ALLOCATE(XP_CF_NITRO       (0))
  ALLOCATE(XP_CNA_NITRO      (0))
  ALLOCATE(XP_BSL_INIT_NITRO (0))
  ALLOCATE(XP_RESPBSTR       (0))
  ALLOCATE(XP_RESPBSTR2      (0))
  ALLOCATE(XP_BIOMASSTR2_LAST(0))
  ALLOCATE(XP_BIOMASSTR2     (0))
  ALLOCATE(XP_BIOMASS_LAST   (0))
  ALLOCATE(XP_BIOMASSTR_LAST (0))
END IF
!
IF (CPHOTO=='LAI' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
  ALLOCATE(TP_SEED           (KSIZE))
  ALLOCATE(TP_REAP           (KSIZE))
  ALLOCATE(XP_IRRIG          (KSIZE))
  ALLOCATE(XP_WATSUP         (KSIZE))
  IF (LAGRIP) THEN
     ALLOCATE(XP_LIRRIDAY       (KSIZE))
     ALLOCATE(XP_THRESHOLD      (KSIZE))
     ALLOCATE(XP_LIRRIGATE      (KSIZE))
  ELSE
     ALLOCATE(XP_LIRRIDAY       (0))
     ALLOCATE(XP_THRESHOLD      (0))
     ALLOCATE(XP_LIRRIGATE      (0))
  ENDIF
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
IF(CRUNOFF=='SGH ')THEN
  ALLOCATE(XP_FSAT(KSIZE))
ELSE
  ALLOCATE(XP_FSAT(0))
ENDIF
!
IF(CRAIN=='SGH')THEN
  ALLOCATE(XP_MUF(KSIZE))
ELSE
  ALLOCATE(XP_MUF(0))
ENDIF
!
ALLOCATE(XP_KSAT_ICE(KSIZE))
ALLOCATE(XP_D_ICE(KSIZE))
!
ALLOCATE(XP_FFLOOD(KSIZE))
ALLOCATE(XP_Z0FLOOD(KSIZE))
ALLOCATE(XP_HFLOOD(KSIZE))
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
!
  IF (TSNOW%SCHEME=='3-L') THEN
     XP_SNOWHEAT   (:, :) =    TSNOW%HEAT   (:, :, 1)
  END IF

  IF (CSCOND=='PL98'.OR.CISBA=='DIF') THEN
    XP_HCAPSOIL   (:, :) =    XHCAPSOIL    (:, :)
  END IF
  
  IF (CSCOND=='PL98') THEN
    XP_CONDDRY    (:, :) =    XCONDDRY     (:, :)
    XP_CONDSLD    (:, :) =    XCONDSLD     (:, :)
  END IF

  IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
    XP_C1SAT      (:)    =    XC1SAT        (:,1)
    XP_C2REF      (:)    =    XC2REF        (:,1)
    XP_C3         (:,:)  =    XC3           (:,:,1)
    XP_C4B        (:)    =    XC4B          (:)
    XP_C4REF      (:)    =    XC4REF        (:, 1)
    XP_ACOEF      (:)    =    XACOEF        (:)
    XP_PCOEF      (:)    =    XPCOEF        (:)
    XP_CGSAT      (:)    =    XCGSAT        (:) 
  END IF
!
  IF (CISBA=='DIF') THEN
    XP_ROOTFRAC   (:, :) =    XROOTFRAC   (:, :, 1)
  END IF
!
  IF (CPHOTO=='NON') THEN
    XP_RSMIN      (:)    =    XRSMIN      (:, 1)
  END IF
!
  IF (CPHOTO=='AGS' .OR. CPHOTO=='LAI' .OR. CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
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
    XP_PST        (:)    =    XPST        (:, 1) 
    XP_ANDAY      (:)    =    XANDAY      (:, 1) 
    XP_ANFM       (:)    =    XANFM       (:, 1) 
    XP_GC         (:)    =    XGC         (:, 1)
    XP_LAT        (:)    =    XLAT        (:)
    XP_GPP        (:)    =    XGPP        (:, 1) 
    XP_RDK        (:)    =    XRDK        (:, 1)
  END IF
  !
  IF (CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
    LP_STRESS     (:)    =    LSTRESS     (:, 1)
    XP_F2I        (:)    =    XF2I        (:, 1)
    XP_GC         (:)    =    XGC         (:, 1)
    XP_AH         (:)    =    XAH         (:, 1)
    XP_BH         (:)    =    XBH         (:, 1)
    XP_DMAX       (:)    =    XDMAX       (:, 1)
  END IF
  !
  IF(CPHOTO=='NIT') THEN
     XP_CE_NITRO       (:)  =    XCE_NITRO       (:,1)
     XP_CF_NITRO       (:)  =    XCF_NITRO       (:,1)
     XP_CNA_NITRO      (:)  =    XCNA_NITRO      (:,1)
     XP_BSL_INIT_NITRO (:)  =    XBSL_INIT_NITRO (:,1)
     XP_RESPBSTR       (:)  =    XRESPBSTR       (:,1)
     XP_RESPBSTR2      (:)  =    XRESPBSTR2      (:,1)
     XP_BIOMASSTR2_LAST(:)  =    XBIOMASSTR2_LAST(:,1)
     XP_BIOMASSTR2     (:)  =    XBIOMASSTR2     (:,1)
     XP_BIOMASS_LAST   (:)  =    XBIOMASS_LAST   (:,1)
     XP_BIOMASSTR_LAST (:)  =    XBIOMASSTR_LAST (:,1)
  END IF

  IF(CPHOTO=='LAI' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
    TP_SEED     (:) = TSEED     (:,1)
    TP_REAP     (:) = TREAP     (:,1)
    XP_IRRIG    (:) = XIRRIG    (:,1)
    XP_WATSUP   (:) = XWATSUP   (:,1)
    IF (LAGRIP) THEN
       XP_LIRRIDAY (:) = LIRRIDAY  (:,1)
       XP_THRESHOLD(:) = XTHRESHOLDSPT(:,1)
       XP_LIRRIGATE(:) = LIRRIGATE (:,1)
    END IF
  ENDIF

!
  IF(CRUNOFF=='SGH ')XP_FSAT(:)=XFSAT(:)
!
  IF(CRAIN=='SGH')XP_MUF(:)=XMUF(:)
!
  XP_KSAT_ICE(:)=XKSAT_ICE(:,1)
  XP_D_ICE   (:)=XD_ICE   (:,1)
!
  IF(LFLOOD)THEN
    XP_FFLOOD  (:)=XFFLOOD  (:)
    XP_Z0FLOOD (:)=XZ0_FLOOD(:,1)
    XP_HFLOOD  (:)=XHFLOOD  (:)
  ELSE
    XP_FFLOOD  (:)= 0.0
    XP_HFLOOD  (:)= 0.0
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
  ENDDO
  !
  DO JJ=1,KSIZE
    JI                      =    KMASK(JJ)
    XP_CLAY         (JJ,:)  =    XCLAY         (JI, :)
    XP_SAND         (JJ,:)  =    XSAND         (JI, :)
    XP_VEGTYPE_PATCH(JJ,:)  =    XVEGTYPE_PATCH(JI, :, KPATCH)
    XP_DG           (JJ,:)  =    XDG           (JI, :, KPATCH)  
    XP_WFC          (JJ,:)  =    XWFC          (JI, :)
    XP_WWILT        (JJ,:)  =    XWWILT        (JI, :)
    XP_WSAT         (JJ,:)  =    XWSAT         (JI, :)
    XP_BCOEF        (JJ,:)  =    XBCOEF        (JI, :)
    XP_TG           (JJ,:)  =    XTG           (JI, :, KPATCH)
    XP_WG           (JJ,:)  =    XWG           (JI, :, KPATCH)
    XP_WGI          (JJ,:)  =    XWGI          (JI, :, KPATCH)
    XP_SNOWSWE      (JJ,:)  =    TSNOW%WSNOW   (JI, :, KPATCH)
    XP_SNOWRHO      (JJ,:)  =    TSNOW%RHO     (JI, :, KPATCH)
    XP_CONDSAT      (JJ,:)  =    XCONDSAT      (JI, :, KPATCH)
    XP_MPOTSAT      (JJ, :) =    XMPOTSAT      (JI, :)    
  ENDDO  
  !
  IF (TSNOW%SCHEME=='3-L') THEN
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_SNOWHEAT   (JJ, :) =    TSNOW%HEAT   (JI, :, KPATCH)
    END DO
  END IF

  IF (CSCOND=='PL98'.OR.CISBA=='DIF') THEN
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_HCAPSOIL   (JJ, :) =    XHCAPSOIL    (JI, :)
    ENDDO
  END IF
  
  IF (CSCOND=='PL98') THEN
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_CONDDRY    (JJ, :) =    XCONDDRY     (JI, :)
      XP_CONDSLD    (JJ, :) =    XCONDSLD     (JI, :)
    ENDDO
  END IF

  IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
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
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_C3         (JJ,:)  =    XC3           (JI, :, KPATCH)
    ENDDO
  END IF
  !
  IF (CISBA=='DIF') THEN
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_ROOTFRAC   (JJ, :) =    XROOTFRAC   (JI, :, KPATCH)
    ENDDO
  END IF
  !
  IF (CPHOTO=='NON') THEN
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      XP_RSMIN      (JJ)    =    XRSMIN      (JI, KPATCH)
    END DO
  END IF
  !
  IF (CPHOTO=='AGS' .OR. CPHOTO=='LAI' .OR. CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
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
      XP_PST        (JJ)    =    XPST        (JI, KPATCH) 
      XP_ANDAY      (JJ)    =    XANDAY      (JI, KPATCH) 
      XP_ANFM       (JJ)    =    XANFM       (JI, KPATCH) 
      XP_GC         (JJ)    =    XGC         (JI, KPATCH)
      XP_LAT        (JJ)    =    XLAT        (JI)
      XP_GPP        (JJ)    =    XGPP        (JI, KPATCH) 
      XP_RDK        (JJ)    =    XRDK        (JI, KPATCH)
    END DO
  END IF
  !
  IF (CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
    DO JJ=1,KSIZE
      JI                    =    KMASK(JJ)
      LP_STRESS     (JJ)    =    LSTRESS     (JI, KPATCH)
      XP_F2I        (JJ)    =    XF2I        (JI, KPATCH)
      XP_GC         (JJ)    =    XGC         (JI, KPATCH)
      XP_AH         (JJ)    =    XAH         (JI, KPATCH)
      XP_BH         (JJ)    =    XBH         (JI, KPATCH)
      XP_DMAX       (JJ)    =    XDMAX       (JI, KPATCH)
    END DO
  END IF
  !
  IF(CPHOTO=='NIT') THEN
    DO JJ=1,KSIZE
      JI                      =    KMASK(JJ)
      XP_CE_NITRO       (JJ)  =    XCE_NITRO       (JI,KPATCH)
      XP_CF_NITRO       (JJ)  =    XCF_NITRO       (JI,KPATCH)
      XP_CNA_NITRO      (JJ)  =    XCNA_NITRO      (JI,KPATCH)
      XP_BSL_INIT_NITRO (JJ)  =    XBSL_INIT_NITRO (JI,KPATCH)
      XP_RESPBSTR       (JJ)  =    XRESPBSTR       (JI,KPATCH)
      XP_RESPBSTR2      (JJ)  =    XRESPBSTR2      (JI,KPATCH)
      XP_BIOMASSTR2_LAST(JJ)  =    XBIOMASSTR2_LAST(JI,KPATCH)
      XP_BIOMASSTR2     (JJ)  =    XBIOMASSTR2     (JI,KPATCH)
      XP_BIOMASS_LAST   (JJ)  =    XBIOMASS_LAST   (JI,KPATCH)
      XP_BIOMASSTR_LAST (JJ)  =    XBIOMASSTR_LAST (JI,KPATCH)
    END DO
  END IF
  !
  IF(CPHOTO=='LAI' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
    DO JJ=1,KSIZE
      JI               =    KMASK(JJ)
      TP_SEED     (JJ) = TSEED     (JI,KPATCH)
      TP_REAP     (JJ) = TREAP     (JI,KPATCH)
      XP_IRRIG    (JJ) = XIRRIG    (JI,KPATCH)
      XP_WATSUP   (JJ) = XWATSUP   (JI,KPATCH)
      IF (LAGRIP) THEN
         XP_LIRRIDAY (JJ) = LIRRIDAY  (JI,KPATCH)
         XP_THRESHOLD(JJ) = XTHRESHOLDSPT(JI,KPATCH)
         XP_LIRRIGATE(JJ) = LIRRIGATE (JI,KPATCH)
      END IF
    END DO
  ENDIF
!
  IF(CRUNOFF=='SGH ')THEN
    DO JJ=1,KSIZE
       JI          = KMASK(JJ)
       XP_FSAT(JJ) = XFSAT(JI)
    END DO
  ENDIF
!
  IF(CRAIN=='SGH')THEN
    DO JJ=1,KSIZE
       JI         = KMASK(JJ)
       XP_MUF(JJ) = XMUF(JI)
    END DO
  ENDIF
!
  DO JJ=1,KSIZE
     JI             = KMASK(JJ)
     XP_KSAT_ICE(JJ) = XKSAT_ICE(JI,KPATCH)
     XP_D_ICE   (JJ) = XD_ICE   (JI,KPATCH)
  END DO
!
  IF(LFLOOD)THEN
    DO JJ=1,KSIZE
       JI             = KMASK(JJ)
       XP_FFLOOD  (JJ)=XFFLOOD  (JI)
       XP_Z0FLOOD (JJ)=XZ0_FLOOD(JI,KPATCH)
       XP_HFLOOD  (JJ)=XHFLOOD  (JI)
    END DO
  ELSE
       XP_FFLOOD  (:) = 0.0
       XP_HFLOOD  (:) = 0.0
  ENDIF
!
!------------------------------------------------------------------------
END IF
!------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PACK_ISBA_PATCH_N',1,ZHOOK_HANDLE)
END SUBROUTINE PACK_ISBA_PATCH_n
