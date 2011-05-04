!############################
MODULE MODI_PACK_DIAG_PATCH_n
!############################
!
INTERFACE
!
SUBROUTINE PACK_DIAG_PATCH_n(KMASK,KSIZE,KNPATCH,KPATCH,KSW)
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH, KNPATCH, KSW
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
END SUBROUTINE PACK_DIAG_PATCH_n
!
END INTERFACE
!
END MODULE MODI_PACK_DIAG_PATCH_n
!
!##############################################
SUBROUTINE PACK_DIAG_PATCH_n(KMASK,KSIZE,KNPATCH,KPATCH,KSW)
!##############################################
!
!!****  *PACK_DIAG_PATCH_n* - packs ISBA diagnostics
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
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      Modified    10/2004 by P. Le Moigne: Halstead coefficient
!!      Modified    10/2005 by P. Le Moigne: Allocation (not EBA case)
!!      Modified       2008 by B. Decharme : Allocation for the floodplains
!!      Modified      04-09 by A.L. Gibelin : Add carbon diagnostics
!!
!!------------------------------------------------------------------
!
!
USE MODD_ISBA_n,            ONLY : TSNOW, CPHOTO, NGROUND_LAYER, LGLACIER
USE MODD_DIAG_ISBA_n,       ONLY : N2M
USE MODD_DIAG_MISC_ISBA_n,  ONLY : LSURF_MISC_BUDGET
!
USE MODD_PACK_DIAG_ISBA, ONLY : XP_RNSNOW, XP_HSNOW, XP_HPSNOW, XP_SMELTFLUX, &
                                 XP_GFLUXSNOW, XP_USTARSNOW,                   &
                                 XP_GRNDFLUX, XP_SRSFC, XP_RRSFC, XP_LESL,     &
                                 XP_CDSNOW, XP_CHSNOW, XP_SNOWTEMP,            &
                                 XP_SNOWLIQ, XP_SNOWDZ, XP_SNOWHMASS,          &
                                 XP_RN_ISBA, XP_H_ISBA, XP_LEG_ISBA,           &
                                 XP_LEGI_ISBA, XP_LEV_ISBA, XP_LETR_ISBA,      &
                                 XP_USTAR_ISBA, XP_LER_ISBA,                   &
                                 XP_LE_ISBA, XP_GFLUX_ISBA, XP_MELTADV,        &
                                 XP_LEI_ISBA, XP_IACAN,                        &
                                 XP_CH, XP_CD, XP_CDN, XP_RI, XP_HU, XP_HUG,   &
                                 XP_RN, XP_H, XP_LEI, XP_LEG,                  &
                                 XP_LEGI, XP_LEV,                              &
                                 XP_LES, XP_LER, XP_LETR, XP_EVAP, XP_GFLUX,   &
                                 XP_RESTORE, XP_DRAIN, XP_RUNOFF, XP_MELT,     &
                                 XP_SNOWFREE_ALB, XP_Z0_WITH_SNOW,             &
                                 XP_Z0H_WITH_SNOW, XP_Z0EFF,                   &
                                 XP_CG, XP_C1, XP_C2, XP_WGEQ, XP_CT, XP_RS,   &
                                 XP_T2M, XP_Q2M, XP_HU2M,                      &
                                 XP_ZON10M, XP_MER10M, XP_HV,                  &
                                 XP_SNOWFREE_ALB_VEG, XP_SNOWFREE_ALB_SOIL,    &
                                 XP_SWI, XP_TSWI, XP_QS, XP_CE,                &
                                 XP_TWSNOW, XP_TDSNOW,                         &
                                 XP_SWD, XP_SWU, XP_SWBD, XP_SWBU,             &
                                 XP_LWD, XP_LWU, XP_FMU, XP_FMV, XP_HORT,      &
                                 XP_DRIP, XP_ALBT, XP_IFLOOD, XP_PFLOOD,       &
                                 XP_LE_FLOOD, XP_LEI_FLOOD, XP_ICEFLUX,        &
                                 XP_RRVEG, XP_TS, XP_TSRAD,                    &
                                 XP_GPP, XP_RESP_AUTO, XP_RESP_ECO 
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
INTEGER, INTENT(IN)               :: KSIZE, KPATCH, KNPATCH, KSW
!
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
INTEGER JJ, JI
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!------------------------------------------------------------------------
!
! Packed surface module variables:
!
IF (LHOOK) CALL DR_HOOK('MODI_PACK_DIAG_PATCH_N:PACK_DIAG_PATCH_N',0,ZHOOK_HANDLE)
IF (TSNOW%SCHEME=='3-L' .OR. TSNOW%SCHEME=='CRO') THEN
  ALLOCATE(XP_RNSNOW    (KSIZE))
  ALLOCATE(XP_HSNOW     (KSIZE))
  ALLOCATE(XP_HPSNOW    (KSIZE))
  ALLOCATE(XP_SMELTFLUX (KSIZE))
  ALLOCATE(XP_GFLUXSNOW (KSIZE))
  ALLOCATE(XP_USTARSNOW (KSIZE))
  ALLOCATE(XP_GRNDFLUX  (KSIZE))
  ALLOCATE(XP_LESL      (KSIZE))
  ALLOCATE(XP_CDSNOW    (KSIZE))
  ALLOCATE(XP_CHSNOW    (KSIZE))
  ALLOCATE(XP_SNOWLIQ   (KSIZE,TSNOW%NLAYER))
  ALLOCATE(XP_SNOWDZ    (KSIZE,TSNOW%NLAYER))
  ALLOCATE(XP_SNOWHMASS (KSIZE))
  ALLOCATE(XP_RN_ISBA   (KSIZE))
  ALLOCATE(XP_H_ISBA    (KSIZE))
  ALLOCATE(XP_LEG_ISBA  (KSIZE))
  ALLOCATE(XP_LEGI_ISBA (KSIZE))
  ALLOCATE(XP_LEV_ISBA  (KSIZE))
  ALLOCATE(XP_LETR_ISBA (KSIZE))
  ALLOCATE(XP_USTAR_ISBA(KSIZE))
  ALLOCATE(XP_LER_ISBA  (KSIZE))
  ALLOCATE(XP_LE_ISBA   (KSIZE))
  ALLOCATE(XP_LEI_ISBA  (KSIZE))
  ALLOCATE(XP_GFLUX_ISBA(KSIZE))
ELSE
  ALLOCATE(XP_RNSNOW    (0))
  ALLOCATE(XP_HSNOW     (0))
  ALLOCATE(XP_HPSNOW    (0))
  ALLOCATE(XP_SMELTFLUX (0))
  ALLOCATE(XP_GFLUXSNOW (0))
  ALLOCATE(XP_USTARSNOW (0))
  ALLOCATE(XP_GRNDFLUX  (0))
  ALLOCATE(XP_LESL      (0))
  ALLOCATE(XP_CDSNOW    (0))
  ALLOCATE(XP_CHSNOW    (0))
  ALLOCATE(XP_SNOWLIQ   (0,0))
  ALLOCATE(XP_SNOWDZ    (0,0))
  ALLOCATE(XP_SNOWHMASS (0))
  ALLOCATE(XP_RN_ISBA   (0))
  ALLOCATE(XP_H_ISBA    (0))
  ALLOCATE(XP_LEG_ISBA  (0))
  ALLOCATE(XP_LEGI_ISBA (0))
  ALLOCATE(XP_LEV_ISBA  (0))
  ALLOCATE(XP_LETR_ISBA (0))
  ALLOCATE(XP_USTAR_ISBA(0))
  ALLOCATE(XP_LER_ISBA  (0))
  ALLOCATE(XP_LE_ISBA   (0))
  ALLOCATE(XP_LEI_ISBA  (0))
  ALLOCATE(XP_GFLUX_ISBA(0))
END IF
IF(TSNOW%SCHEME/='EBA') THEN
   ALLOCATE(XP_SNOWTEMP    (KSIZE,TSNOW%NLAYER))
ELSE
   ALLOCATE(XP_SNOWTEMP    (0,0))
ENDIF
ALLOCATE(XP_CH          (KSIZE))
ALLOCATE(XP_CE          (KSIZE))
ALLOCATE(XP_CD          (KSIZE))
ALLOCATE(XP_CDN         (KSIZE))
ALLOCATE(XP_RI          (KSIZE))
ALLOCATE(XP_HU          (KSIZE))
ALLOCATE(XP_HUG         (KSIZE))
ALLOCATE(XP_ALBT        (KSIZE))
ALLOCATE(XP_RN          (KSIZE))
ALLOCATE(XP_H           (KSIZE))
ALLOCATE(XP_LEI         (KSIZE))
ALLOCATE(XP_LEG         (KSIZE))
ALLOCATE(XP_LEGI        (KSIZE))
ALLOCATE(XP_LEV         (KSIZE))
ALLOCATE(XP_LES         (KSIZE))
ALLOCATE(XP_LER         (KSIZE))
ALLOCATE(XP_LETR        (KSIZE))
ALLOCATE(XP_GFLUX       (KSIZE))
ALLOCATE(XP_EVAP        (KSIZE))
ALLOCATE(XP_RESTORE     (KSIZE))
ALLOCATE(XP_DRAIN       (KSIZE))
ALLOCATE(XP_RUNOFF      (KSIZE))
ALLOCATE(XP_MELT        (KSIZE))
ALLOCATE(XP_MELTADV     (KSIZE))
ALLOCATE(XP_SRSFC       (KSIZE))
ALLOCATE(XP_RRSFC       (KSIZE))
ALLOCATE(XP_SNOWFREE_ALB(KSIZE))
!
ALLOCATE(XP_HORT      (KSIZE))
ALLOCATE(XP_DRIP      (KSIZE))
ALLOCATE(XP_RRVEG     (KSIZE))
!
ALLOCATE(XP_SWD         (KSIZE))
ALLOCATE(XP_SWU         (KSIZE))
ALLOCATE(XP_SWBD        (KSIZE,KSW))
ALLOCATE(XP_SWBU        (KSIZE,KSW))
ALLOCATE(XP_LWD         (KSIZE))
ALLOCATE(XP_LWU         (KSIZE))
ALLOCATE(XP_FMU         (KSIZE))
ALLOCATE(XP_FMV         (KSIZE))
!
IF(TSNOW%SCHEME=='EBA') THEN
  ALLOCATE(XP_SNOWFREE_ALB_VEG(KSIZE))
  ALLOCATE(XP_SNOWFREE_ALB_SOIL(KSIZE))
ELSE
  ALLOCATE(XP_SNOWFREE_ALB_VEG(0))
  ALLOCATE(XP_SNOWFREE_ALB_SOIL(0))
ENDIF
ALLOCATE(XP_Z0_WITH_SNOW (KSIZE))
ALLOCATE(XP_Z0H_WITH_SNOW(KSIZE))
ALLOCATE(XP_Z0EFF        (KSIZE))
IF (CPHOTO/='NON') THEN
  ALLOCATE(XP_IACAN (KSIZE,3))
ELSE
  ALLOCATE(XP_IACAN (0,0))
END IF
!
ALLOCATE(XP_CG          (KSIZE))
ALLOCATE(XP_C1          (KSIZE))
ALLOCATE(XP_C2          (KSIZE))
ALLOCATE(XP_WGEQ        (KSIZE))
ALLOCATE(XP_CT          (KSIZE))
ALLOCATE(XP_RS          (KSIZE))
ALLOCATE(XP_HV          (KSIZE))
ALLOCATE(XP_QS          (KSIZE))
!
!------------------------------------------------------------------------
ALLOCATE(XP_TS            (KSIZE))
ALLOCATE(XP_TSRAD         (KSIZE))
IF (N2M>=1) THEN
  ALLOCATE(XP_T2M         (KSIZE))
  ALLOCATE(XP_Q2M         (KSIZE))
  ALLOCATE(XP_HU2M        (KSIZE))
  ALLOCATE(XP_ZON10M      (KSIZE))
  ALLOCATE(XP_MER10M      (KSIZE))
ELSE
  ALLOCATE(XP_T2M         (0))
  ALLOCATE(XP_Q2M         (0))
  ALLOCATE(XP_HU2M        (0))
  ALLOCATE(XP_ZON10M      (0))
  ALLOCATE(XP_MER10M      (0))
END IF
!------------------------------------------------------------------------
ALLOCATE(XP_RESP_AUTO    (KSIZE))
ALLOCATE(XP_RESP_ECO     (KSIZE))
IF (LSURF_MISC_BUDGET) THEN
   ALLOCATE(XP_SWI          (KSIZE,NGROUND_LAYER))
   ALLOCATE(XP_TSWI         (KSIZE,NGROUND_LAYER))
   ALLOCATE(XP_TWSNOW       (KSIZE))
   ALLOCATE(XP_TDSNOW       (KSIZE))
   ALLOCATE(XP_GPP          (KSIZE))
ELSE
   ALLOCATE(XP_SWI          (0,0))
   ALLOCATE(XP_TSWI         (0,0))
   ALLOCATE(XP_TWSNOW       (0))
   ALLOCATE(XP_TDSNOW       (0))
   ALLOCATE(XP_GPP          (0))
ENDIF
!
!------------------------------------------------------------------------
ALLOCATE(XP_IFLOOD  (KSIZE))
ALLOCATE(XP_PFLOOD  (KSIZE))
ALLOCATE(XP_LE_FLOOD(KSIZE))
ALLOCATE(XP_LEI_FLOOD(KSIZE))
!------------------------------------------------------------------------
IF(LGLACIER)THEN
  ALLOCATE(XP_ICEFLUX(KSIZE))
ELSE
  ALLOCATE(XP_ICEFLUX(0))
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_PACK_DIAG_PATCH_N:PACK_DIAG_PATCH_N',1,ZHOOK_HANDLE)
!------------------------------------------------------------------------
!
END SUBROUTINE PACK_DIAG_PATCH_n
