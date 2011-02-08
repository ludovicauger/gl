!############################
MODULE MODI_UNPACK_ISBA_PATCH_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!############################
!
INTERFACE
!
SUBROUTINE UNPACK_ISBA_PATCH_n(KMASK,KSIZE,KPATCH)
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
END SUBROUTINE UNPACK_ISBA_PATCH_n
!
END INTERFACE
!
END MODULE MODI_UNPACK_ISBA_PATCH_n
!
!##############################################
SUBROUTINE UNPACK_ISBA_PATCH_n(KMASK,KSIZE,KPATCH)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##############################################
!
!!****  *UNPACK_ISBA_PATCH_n* - unpacks ISBA prognostic variables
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
!!     A. Boone
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      B. Decharme    2008 Floodplains
!!------------------------------------------------------------------
!

!
USE MODD_PACK_ISBA, ONLY : XP_Z0_O_Z0H, XP_EMIS, XP_Z0,                                      &
                           XP_WRMAX_CF, XP_GAMMA, XP_ALBNIR, XP_ALBVIS, XP_ALBUV,            &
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
                           XP_LE, LP_STRESS, XP_F2I, XP_GC, XP_AH, XP_BH, XP_DMAX, XP_ANDAY, &
                           XP_Z0EFFIP,XP_Z0EFFIM,XP_Z0EFFJP,XP_Z0EFFJM,                      &
                           XP_AOSIP,XP_AOSIM,XP_AOSJP,XP_AOSJM,                              &
                           XP_HO2IP,XP_HO2IM,XP_HO2JP,XP_HO2JM,XP_SSO_SLOPE,                 &
                           XP_SNOWSWE, XP_SNOWRHO, XP_SNOWHEAT, XP_SNOWEMIS, XP_SNOWALB,     &
                           XP_ALBNIR_VEG, XP_ALBVIS_VEG, XP_ALBUV_VEG,                       &
                           XP_ALBNIR_DRY, XP_ALBVIS_DRY, XP_ALBUV_DRY,                       &
                           XP_ALBNIR_WET, XP_ALBVIS_WET, XP_ALBUV_WET,                       &
                           XP_ALBNIR_SOIL, XP_ALBVIS_SOIL, XP_ALBUV_SOIL,                    &
                           XP_CLAY, XP_SAND, XP_LAT,                                         &
                           XP_BIOMASSTR2_LAST,XP_BIOMASSTR2,XP_BIOMASS_LAST,                 &
                           XP_RESPBSTR,XP_RESPBSTR2,XP_CE_NITRO,XP_CF_NITRO,XP_CNA_NITRO,    &
                           XP_BSL_INIT_NITRO,XP_BIOMASSTR_LAST,                              &
                           TP_SEED,TP_REAP,XP_IRRIG,XP_WATSUP,XP_LIRRIDAY,XP_THRESHOLD,      &
                           XP_LIRRIGATE, XP_D_ICE,XP_KSAT_ICE,XP_MUF,XP_FSAT,                &
                           XP_GPP, XP_RDK, XP_FFLOOD, XP_Z0FLOOD, XP_HFLOOD,                 &
                           XP_CPS, XP_LVTT, XP_LSTT

USE MODD_AGRI,     ONLY :  LAGRIP
USE MODD_AGRI_n,   ONLY :  LIRRIDAY

USE MODD_ISBA_n,   ONLY : TSNOW, XWR, XTG, XWG, XWGI, XRESA, XLAI, XAN, XPST, XANFM,  &
                          XLE, XANDAY, CPHOTO, XALBNIR, XALBVIS, XALBUV,              &
                          XALBNIR_VEG, XALBVIS_VEG, XALBUV_VEG,                       &
                          XZ0EFFIP, XZ0EFFIM, XZ0EFFJP, XZ0EFFJM,                     &
                          XVEG, XZ0, XEMIS, XALBNIR_SOIL, XALBVIS_SOIL, XALBUV_SOIL,  &
                          NPATCH, XRESPBSTR, XRESPBSTR2, XBIOMASSTR2_LAST,            &
                          XBIOMASSTR2, XBIOMASS_LAST, XBIOMASSTR_LAST, XCE_NITRO,     &
                          XCF_NITRO, XCNA_NITRO, XBSL_INIT_NITRO, XGPP, XRDK, LFLOOD, &
                          XZ0_FLOOD, XPCPS, XPLVTT, XPLSTT


USE MODD_ISBA_GRID_n, ONLY : XLAT                          
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
IMPLICIT NONE
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH
!
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
INTEGER JJ, JI
!
!------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('UNPACK_ISBA_PATCH_N',0,ZHOOK_HANDLE)
IF (NPATCH==1) THEN
   TSNOW%WSNOW     (:, :, 1) = XP_SNOWSWE    (:, :)
   TSNOW%RHO       (:, :, 1) = XP_SNOWRHO    (:, :)
   TSNOW%ALB       (:, 1)    = XP_SNOWALB    (:)
   XWR             (:, 1)    = XP_WR         (:)
   XTG             (:, :, 1) = XP_TG         (:, :)
   XWG             (:, :, 1) = XP_WG         (:, :)
   XWGI            (:, :, 1) = XP_WGI        (:, :)
   XRESA           (:, 1)    = XP_RESA       (:) 
   XPCPS           (:, 1)    = XP_CPS        (:) 
   XPLVTT          (:, 1)    = XP_LVTT       (:) 
   XPLSTT          (:, 1)    = XP_LSTT       (:) 
   XALBNIR         (:, 1)    = XP_ALBNIR     (:) 
   XALBVIS         (:, 1)    = XP_ALBVIS     (:) 
   XALBUV          (:, 1)    = XP_ALBUV      (:) 
   XALBNIR_VEG     (:, 1)    = XP_ALBNIR_VEG (:) 
   XALBVIS_VEG     (:, 1)    = XP_ALBVIS_VEG (:) 
   XALBUV_VEG      (:, 1)    = XP_ALBUV_VEG  (:) 
   XALBNIR_SOIL    (:, 1)    = XP_ALBNIR_SOIL(:) 
   XALBVIS_SOIL    (:, 1)    = XP_ALBVIS_SOIL(:) 
   XALBUV_SOIL     (:, 1)    = XP_ALBUV_SOIL (:) 
   XEMIS           (:, 1)    = XP_EMIS       (:) 
   XLAI            (:, 1)    = XP_LAI        (:) 
   XVEG            (:, 1)    = XP_VEG        (:) 
   XZ0             (:, 1)    = XP_Z0         (:) 
   XZ0EFFIP        (:, 1)    = XP_Z0EFFIP    (:) 
   XZ0EFFIM        (:, 1)    = XP_Z0EFFIM    (:) 
   XZ0EFFJP        (:, 1)    = XP_Z0EFFJP    (:) 
   XZ0EFFJM        (:, 1)    = XP_Z0EFFJM    (:) 
   XLE             (:, 1)    = XP_LE         (:)
  !
  IF (CPHOTO=='AGS' .OR. CPHOTO=='LAI' .OR. CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
     XAN             (:, 1)    = XP_AN         (:)
     XPST            (:, 1)    = XP_PST        (:)
     XANDAY          (:, 1)    = XP_ANDAY      (:)
     XANFM           (:, 1)    = XP_ANFM       (:)
     XGPP            (:, 1)    = XP_GPP        (:)
     XRDK            (:, 1)    = XP_RDK        (:)
  END IF
  !
  IF(CPHOTO=='NIT') THEN
     XRESPBSTR       (:,1)  =    XP_RESPBSTR       (:)
     XRESPBSTR2      (:,1)  =    XP_RESPBSTR2      (:)
     XBSL_INIT_NITRO (:,1)  =    XP_BSL_INIT_NITRO (:)
     XBIOMASSTR2_LAST(:,1)  =    XP_BIOMASSTR2_LAST(:)
     XBIOMASSTR2     (:,1)  =    XP_BIOMASSTR2     (:)
     XBIOMASS_LAST   (:,1)  =    XP_BIOMASS_LAST   (:)
     XBIOMASSTR_LAST (:,1)  =    XP_BIOMASSTR_LAST (:)
  END IF
  !
  IF(LAGRIP .AND. (CPHOTO=='NIT' .OR. CPHOTO=='LAI' .OR. CPHOTO=='LST') ) THEN
    LIRRIDAY (:,1)  =    XP_LIRRIDAY (:)
  END IF
  !
  IF (TSNOW%SCHEME=='3-L') THEN
     TSNOW%HEAT      (:, :, 1) = XP_SNOWHEAT   (:, :)
     TSNOW%EMIS      (:, 1)    = XP_SNOWEMIS   (:)
  END IF
!
  IF(LFLOOD) XZ0_FLOOD(:,1) = XP_Z0FLOOD(:)
!
ELSE
!
! Only save values for patches which are in use:
!
  DO JJ=1,KSIZE
    JI                              = KMASK         (JJ)
    TSNOW%WSNOW     (JI, :, KPATCH) = XP_SNOWSWE    (JJ, :)
    TSNOW%RHO       (JI, :, KPATCH) = XP_SNOWRHO    (JJ, :)
    TSNOW%ALB       (JI, KPATCH)    = XP_SNOWALB    (JJ)
    XWR             (JI, KPATCH)    = XP_WR         (JJ)
    XTG             (JI, :, KPATCH) = XP_TG         (JJ, :)
    XWG             (JI, :, KPATCH) = XP_WG         (JJ, :)
    XWGI            (JI, :, KPATCH) = XP_WGI        (JJ, :)
    XRESA           (JI, KPATCH)    = XP_RESA       (JJ) 
    XPCPS           (JI, KPATCH)    = XP_CPS        (JJ) 
    XPLVTT          (JI, KPATCH)    = XP_LVTT       (JJ) 
    XPLSTT          (JI, KPATCH)    = XP_LSTT       (JJ) 
    XALBNIR         (JI, KPATCH)    = XP_ALBNIR     (JJ) 
    XALBVIS         (JI, KPATCH)    = XP_ALBVIS     (JJ) 
    XALBUV          (JI, KPATCH)    = XP_ALBUV      (JJ) 
    XALBNIR_VEG     (JI, KPATCH)    = XP_ALBNIR_VEG (JJ) 
    XALBVIS_VEG     (JI, KPATCH)    = XP_ALBVIS_VEG (JJ) 
    XALBUV_VEG      (JI, KPATCH)    = XP_ALBUV_VEG  (JJ) 
    XALBNIR_SOIL    (JI, KPATCH)    = XP_ALBNIR_SOIL(JJ) 
    XALBVIS_SOIL    (JI, KPATCH)    = XP_ALBVIS_SOIL(JJ) 
    XALBUV_SOIL     (JI, KPATCH)    = XP_ALBUV_SOIL (JJ) 
    XEMIS           (JI, KPATCH)    = XP_EMIS       (JJ) 
    XLAI            (JI, KPATCH)    = XP_LAI        (JJ) 
    XVEG            (JI, KPATCH)    = XP_VEG        (JJ) 
    XZ0             (JI, KPATCH)    = XP_Z0         (JJ) 
    XZ0EFFIP        (JI, KPATCH)    = XP_Z0EFFIP    (JJ) 
    XZ0EFFIM        (JI, KPATCH)    = XP_Z0EFFIM    (JJ) 
    XZ0EFFJP        (JI, KPATCH)    = XP_Z0EFFJP    (JJ) 
    XZ0EFFJM        (JI, KPATCH)    = XP_Z0EFFJM    (JJ) 
    XLE             (JI, KPATCH)    = XP_LE         (JJ)
  END DO
  !
  IF (CPHOTO=='AGS' .OR. CPHOTO=='LAI' .OR. CPHOTO=='AST' .OR. CPHOTO=='LST' .OR. CPHOTO=='NIT') THEN
    DO JJ=1,KSIZE
      JI                              = KMASK         (JJ)
      XAN             (JI, KPATCH)    = XP_AN         (JJ)
      XPST            (JI, KPATCH)    = XP_PST        (JJ)
      XANDAY          (JI, KPATCH)    = XP_ANDAY      (JJ)
      XANFM           (JI, KPATCH)    = XP_ANFM       (JJ)
      XGPP            (JI, KPATCH)    = XP_GPP        (JJ)
      XRDK            (JI, KPATCH)    = XP_RDK        (JJ)
    END DO
  END IF
  !
  IF (CPHOTO=='NIT') THEN
    DO JJ=1,KSIZE
      JI                              = KMASK             (JJ)
      XRESPBSTR       (JI, KPATCH)    = XP_RESPBSTR       (JJ)
      XRESPBSTR2      (JI, KPATCH)    = XP_RESPBSTR2      (JJ)
      XBSL_INIT_NITRO (JI, KPATCH)    = XP_BSL_INIT_NITRO (JJ)
      XBIOMASSTR2_LAST(JI, KPATCH)    = XP_BIOMASSTR2_LAST(JJ)
      XBIOMASSTR2     (JI, KPATCH)    = XP_BIOMASSTR2     (JJ)
      XBIOMASS_LAST   (JI, KPATCH)    = XP_BIOMASS_LAST   (JJ)
      XBIOMASSTR_LAST (JI, KPATCH)    = XP_BIOMASSTR_LAST (JJ)
    END DO
  END IF
  !
  IF(LAGRIP .AND. (CPHOTO=='NIT' .OR. CPHOTO=='LAI' .OR. CPHOTO=='LST') ) THEN
     DO JJ=1,KSIZE
       JI                    =  KMASK             (JJ)
       LIRRIDAY (JI,KPATCH)  =  XP_LIRRIDAY       (JJ)
     END DO
  END IF
  !
  IF (TSNOW%SCHEME=='3-L') THEN
    DO JJ=1,KSIZE
      JI                              = KMASK         (JJ)
      TSNOW%HEAT      (JI, :, KPATCH) = XP_SNOWHEAT   (JJ, :)
      TSNOW%EMIS      (JI, KPATCH)    = XP_SNOWEMIS   (JJ)
    END DO
  END IF
  !
  IF(LFLOOD)THEN
    DO JJ=1,KSIZE
      JI                    = KMASK     (JJ)
      XZ0_FLOOD(JI, KPATCH) = XP_Z0FLOOD(JJ)
    END DO
  END IF  
  !
END IF
!
!------------------------------------------------------------------
!
DEALLOCATE(XP_Z0_O_Z0H     )
DEALLOCATE(XP_ALBNIR       )
DEALLOCATE(XP_ALBVIS       )
DEALLOCATE(XP_ALBUV        )
DEALLOCATE(XP_ALBNIR_VEG   )
DEALLOCATE(XP_ALBVIS_VEG   )
DEALLOCATE(XP_ALBUV_VEG    )
DEALLOCATE(XP_ALBNIR_DRY   )
DEALLOCATE(XP_ALBVIS_DRY   )
DEALLOCATE(XP_ALBUV_DRY    )
DEALLOCATE(XP_ALBNIR_WET   )
DEALLOCATE(XP_ALBVIS_WET   )
DEALLOCATE(XP_ALBUV_WET    )
DEALLOCATE(XP_ALBNIR_SOIL  )
DEALLOCATE(XP_ALBVIS_SOIL  )
DEALLOCATE(XP_ALBUV_SOIL   )
DEALLOCATE(XP_EMIS         )
DEALLOCATE(XP_CLAY         ) 
DEALLOCATE(XP_SAND         ) 
DEALLOCATE(XP_Z0           ) 
DEALLOCATE(XP_WRMAX_CF     )
DEALLOCATE(XP_GAMMA        )
DEALLOCATE(XP_CV           )
DEALLOCATE(XP_RGL          )
DEALLOCATE(XP_VEGTYPE_PATCH)
DEALLOCATE(XP_DG           )
DEALLOCATE(XP_RUNOFFD      )
DEALLOCATE(XP_RUNOFFB      )
DEALLOCATE(XP_WDRAIN       )
DEALLOCATE(XP_TAUICE       )
DEALLOCATE(XP_Z0REL        )
DEALLOCATE(XP_AOSIP        )
DEALLOCATE(XP_AOSIM        )
DEALLOCATE(XP_AOSJP        )
DEALLOCATE(XP_AOSJM        )
DEALLOCATE(XP_HO2IP        )
DEALLOCATE(XP_HO2IM        )
DEALLOCATE(XP_HO2JP        )
DEALLOCATE(XP_HO2JM        )
DEALLOCATE(XP_Z0EFFIP      )
DEALLOCATE(XP_Z0EFFIM      )
DEALLOCATE(XP_Z0EFFJP      )
DEALLOCATE(XP_Z0EFFJM      )
DEALLOCATE(XP_SSO_SLOPE    )
DEALLOCATE(XP_GAMMAT       )
DEALLOCATE(XP_C1SAT        ) 
DEALLOCATE(XP_C2REF        ) 
DEALLOCATE(XP_C3           ) 
DEALLOCATE(XP_C4B          ) 
DEALLOCATE(XP_C4REF        ) 
DEALLOCATE(XP_ACOEF        ) 
DEALLOCATE(XP_PCOEF        )
DEALLOCATE(XP_WFC          )
DEALLOCATE(XP_WWILT        )
DEALLOCATE(XP_WSAT         )
DEALLOCATE(XP_BCOEF        )
DEALLOCATE(XP_WR           ) 
DEALLOCATE(XP_TG           )
DEALLOCATE(XP_WG           )
DEALLOCATE(XP_WGI          )
DEALLOCATE(XP_LAI          ) 
DEALLOCATE(XP_RESA         ) 
DEALLOCATE(XP_VEG          ) 
DEALLOCATE(XP_TDEEP        ) 
DEALLOCATE(XP_SNOWSWE      )
DEALLOCATE(XP_SNOWRHO      )
DEALLOCATE(XP_SNOWALB      ) 
DEALLOCATE(XP_SNOWEMIS     ) 
!
DEALLOCATE(XP_SNOWHEAT     )
!
DEALLOCATE(XP_ROOTFRAC     )
DEALLOCATE(XP_CONDSAT      )
DEALLOCATE(XP_MPOTSAT      )
DEALLOCATE(XP_CGSAT        ) 
DEALLOCATE(XP_HCAPSOIL     )
DEALLOCATE(XP_CONDDRY      )
DEALLOCATE(XP_CONDSLD      )
!
DEALLOCATE(XP_RSMIN        )
!
DEALLOCATE(XP_BSLAI        )
DEALLOCATE(XP_LAIMIN       )
DEALLOCATE(XP_SEFOLD       )
DEALLOCATE(XP_H_TREE       )
DEALLOCATE(XP_ANF          )
DEALLOCATE(XP_PSTF          )
DEALLOCATE(XP_ANMAX        )
DEALLOCATE(XP_FZERO        )
DEALLOCATE(XP_EPSO         )
DEALLOCATE(XP_GAMM         )
DEALLOCATE(XP_QDGAMM       )
DEALLOCATE(XP_GMES         )
DEALLOCATE(XP_QDGMES       )
DEALLOCATE(XP_T1GMES       )
DEALLOCATE(XP_T2GMES       )
DEALLOCATE(XP_RE25         )
DEALLOCATE(XP_AMAX         )
DEALLOCATE(XP_QDAMAX       )
DEALLOCATE(XP_T1AMAX       )
DEALLOCATE(XP_T2AMAX       )
DEALLOCATE(XP_AN           ) 
DEALLOCATE(XP_PST          ) 
DEALLOCATE(XP_ANDAY        ) 
DEALLOCATE(XP_ANFM         ) 
DEALLOCATE(XP_LE           ) 
DEALLOCATE(XP_CPS          )
DEALLOCATE(XP_LVTT         )
DEALLOCATE(XP_LSTT         )
DEALLOCATE(XP_LAT          )
DEALLOCATE(XP_GPP          ) 
DEALLOCATE(XP_RDK          )
!
DEALLOCATE(LP_STRESS       )
DEALLOCATE(XP_F2I          )
DEALLOCATE(XP_GC           )
DEALLOCATE(XP_AH           )
DEALLOCATE(XP_BH           )
DEALLOCATE(XP_DMAX         )
!
DEALLOCATE(XP_CE_NITRO     )
DEALLOCATE(XP_CF_NITRO     )
DEALLOCATE(XP_CNA_NITRO    )
DEALLOCATE(XP_RESPBSTR     )
DEALLOCATE(XP_RESPBSTR2    )
DEALLOCATE(XP_BSL_INIT_NITRO )
DEALLOCATE(XP_BIOMASSTR2_LAST)
DEALLOCATE(XP_BIOMASSTR2   )
DEALLOCATE(XP_BIOMASS_LAST )
DEALLOCATE(XP_BIOMASSTR_LAST )
!
DEALLOCATE(TP_SEED)
DEALLOCATE(TP_REAP)
DEALLOCATE(XP_IRRIG)
DEALLOCATE(XP_WATSUP)
DEALLOCATE(XP_THRESHOLD)
DEALLOCATE(XP_LIRRIDAY)
DEALLOCATE(XP_LIRRIGATE)
!
DEALLOCATE(XP_D_ICE)
DEALLOCATE(XP_KSAT_ICE)
DEALLOCATE(XP_MUF)
DEALLOCATE(XP_FSAT)
!
DEALLOCATE(XP_FFLOOD)
DEALLOCATE(XP_Z0FLOOD)
DEALLOCATE(XP_HFLOOD)
!
!------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('UNPACK_ISBA_PATCH_N',1,ZHOOK_HANDLE)
END SUBROUTINE UNPACK_ISBA_PATCH_n
