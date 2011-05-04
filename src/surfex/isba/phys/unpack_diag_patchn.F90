!############################
MODULE MODI_UNPACK_DIAG_PATCH_n
!############################
!
INTERFACE
!
SUBROUTINE UNPACK_DIAG_PATCH_n(KMASK,KSIZE,KNPATCH,KPATCH,  &
                                PCPL_DRAIN,PCPL_RUNOFF,      &
                                PCPL_EFLOOD,PCPL_PFLOOD,     &
                                PCPL_IFLOOD,PCPL_ICEFLUX     ) 
!
INTEGER, INTENT(IN)                :: KSIZE, KPATCH, KNPATCH
INTEGER, DIMENSION(:), INTENT(IN)  :: KMASK
!
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_DRAIN
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_RUNOFF
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_EFLOOD
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_PFLOOD
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_IFLOOD
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_ICEFLUX
!
END SUBROUTINE UNPACK_DIAG_PATCH_n
!
END INTERFACE
!
END MODULE MODI_UNPACK_DIAG_PATCH_n
!
!##############################################
SUBROUTINE UNPACK_DIAG_PATCH_n(KMASK,KSIZE,KNPATCH,KPATCH,  &
                                PCPL_DRAIN,PCPL_RUNOFF,      &
                                PCPL_EFLOOD,PCPL_PFLOOD,     &
                                PCPL_IFLOOD,PCPL_ICEFLUX     ) 
!##############################################
!
!!****  *UNPACK_DIAG_PATCH_n* - unpacks ISBA diagnostics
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
!!      Modified    10/2005 by P. Le Moigne: Deallocation (EBA)
!!      Modified    05/2008 by B. Decharme : Flooding scheme
!!      Modified    01/2010 by B. Decharme : new diag
!!      Modified      04-09 by A.L. Gibelin : Add carbon diagnostics
!!      Modified      05-09 by A.L. Gibelin : Add carbon spinup
!!
!!------------------------------------------------------------------
!
USE MODD_PACK_ISBA,      ONLY : XP_LVTT, XP_LSTT
USE MODD_PACK_DIAG_ISBA, ONLY : XP_RNSNOW, XP_HSNOW, XP_HPSNOW, XP_SMELTFLUX, &
                                 XP_GFLUXSNOW, XP_USTARSNOW,                   &
                                 XP_GRNDFLUX, XP_SRSFC, XP_RRSFC, XP_LESL,     &
                                 XP_CDSNOW, XP_CHSNOW, XP_SNOWTEMP,            &
                                 XP_SNOWLIQ, XP_SNOWDZ, XP_SNOWHMASS,          &
                                 XP_RN_ISBA, XP_H_ISBA, XP_LEG_ISBA,           &
                                 XP_LEGI_ISBA, XP_LEV_ISBA, XP_LETR_ISBA,      &
                                 XP_USTAR_ISBA, XP_LER_ISBA,                   &
                                 XP_LE_ISBA, XP_GFLUX_ISBA, XP_MELTADV,        &
                                 XP_LEI_ISBA, XP_IACAN, XP_LEI,                &
                                 XP_CH, XP_CD, XP_CDN, XP_RI, XP_HU, XP_HUG,   &
                                 XP_RN, XP_H, XP_LEG, XP_LEGI, XP_LEV,         &
                                 XP_LES, XP_LER, XP_LETR, XP_EVAP, XP_GFLUX,   &
                                 XP_RESTORE, XP_DRAIN, XP_RUNOFF, XP_MELT,     &
                                 XP_SNOWFREE_ALB, XP_Z0_WITH_SNOW,             &
                                 XP_Z0H_WITH_SNOW, XP_Z0EFF,                   &
                                 XP_CG, XP_C1, XP_C2, XP_WGEQ, XP_CT, XP_RS,   &
                                 XP_T2M, XP_Q2M, XP_HU2M, XP_TS, XP_TSRAD,     &
                                 XP_ZON10M, XP_MER10M, XP_HV,                  &
                                 XP_SNOWFREE_ALB_VEG, XP_SNOWFREE_ALB_SOIL,    &
                                 XP_SWI, XP_TSWI, XP_QS, XP_CE,                &
                                 XP_TWSNOW, XP_TDSNOW,                         &
                                 XP_SWD, XP_SWU, XP_SWBD, XP_SWBU,             &
                                 XP_LWD, XP_LWU, XP_FMU, XP_FMV, XP_HORT,      &
                                 XP_DRIP, XP_ALBT, XP_IFLOOD, XP_PFLOOD,       &
                                 XP_LE_FLOOD, XP_LEI_FLOOD, XP_ICEFLUX,        &
                                 XP_RRVEG, XP_GPP, XP_RESP_AUTO, XP_RESP_ECO 
                                


USE MODD_DIAG_ISBA_n,    ONLY : N2M, LSURF_BUDGET, LCOEF, LSURF_VARS,         &
                                 XRN, XH, XLEI, XGFLUX, XRI, XCD, XCH, XCE,    &
                                 XT2M, XQ2M, XHU2M, XZON10M, XMER10M,          &
                                 XZ0_WITH_SNOW, XZ0H_WITH_SNOW, XZ0EFF, XQS,   &
                                 XSWD, XSWU, XSWBD, XSWBU, XLWD, XLWU,         &
                                 XFMU, XFMV, XTS, XTSRAD, XWIND10M 

USE MODD_ISBA_n,         ONLY : LTRIP, LFLOOD, TSNOW, LGLACIER
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
INTEGER, INTENT(IN)                :: KSIZE, KPATCH, KNPATCH
INTEGER, DIMENSION(:), INTENT(IN)  :: KMASK
!
!Coupling variable
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_DRAIN
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_RUNOFF
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_EFLOOD
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_PFLOOD
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_IFLOOD
REAL, DIMENSION(:,:),  INTENT(OUT) :: PCPL_ICEFLUX
!
INTEGER :: JJ, JI, JSW
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_UNPACK_DIAG_PATCH_N:UNPACK_DIAG_PATCH_N',0,ZHOOK_HANDLE)
IF (KNPATCH==1) THEN
  !
  XTS(:, KPATCH) = XP_TS(:)
  XTSRAD(:, KPATCH) = XP_TSRAD(:)
  IF (N2M>=1) THEN
    XT2M    (:, KPATCH)    = XP_T2M    (:)
    XQ2M    (:, KPATCH)    = XP_Q2M    (:)
    XHU2M   (:, KPATCH)    = XP_HU2M   (:)
    XZON10M (:, KPATCH)    = XP_ZON10M (:)
    XMER10M (:, KPATCH)    = XP_MER10M (:)
    XRI     (:, KPATCH)    = XP_RI     (:)
!    
    XWIND10M(:, KPATCH)    = SQRT(XP_ZON10M(:)**2+XP_MER10M(:)**2)
!    
  END IF
  !
  IF (LSURF_BUDGET) THEN
    XRN    (:, KPATCH)    = XP_RN         (:)
    XH     (:, KPATCH)    = XP_H          (:)
    XGFLUX (:, KPATCH)    = XP_GFLUX      (:)
    XLEI   (:, KPATCH)    = XP_LEI        (:)
    XSWD   (:, KPATCH)    = XP_SWD        (:)
    XSWU   (:, KPATCH)    = XP_SWU        (:)
    XLWD   (:, KPATCH)    = XP_LWD        (:)
    XLWU   (:, KPATCH)    = XP_LWU        (:)
    XFMU   (:, KPATCH)    = XP_FMU        (:)
    XFMV   (:, KPATCH)    = XP_FMV        (:)
    !
    DO JSW=1,SIZE(XSWBD,2)
      XSWBD   (:, JSW, KPATCH) = XP_SWBD  (:,JSW)
      XSWBU   (:, JSW, KPATCH) = XP_SWBU  (:,JSW)
    END DO
    !
  END IF
  !
  IF (LCOEF) THEN
    XCD            (:, KPATCH)    = XP_CD             (:)
    XCH            (:, KPATCH)    = XP_CH             (:)
    XCE            (:, KPATCH)    = XP_CE             (:)
    XZ0_WITH_SNOW  (:, KPATCH)    = XP_Z0_WITH_SNOW   (:)
    XZ0H_WITH_SNOW (:, KPATCH)    = XP_Z0H_WITH_SNOW  (:)
    XZ0EFF         (:, KPATCH)    = XP_Z0EFF          (:)
  END IF
  !
  IF (LSURF_VARS) THEN
    XQS            (:, KPATCH)    = XP_QS             (:)
  END IF
  !
  IF (LTRIP) THEN
    PCPL_DRAIN     (:, KPATCH)    = XP_DRAIN         (:)
    PCPL_RUNOFF    (:, KPATCH)    = XP_RUNOFF        (:)
  END IF
  !
  IF (LFLOOD) THEN
    PCPL_EFLOOD    (:, KPATCH)    = XP_LE_FLOOD(:) / XP_LVTT(:) + XP_LEI_FLOOD(:) / XP_LSTT(:)
    PCPL_PFLOOD    (:, KPATCH)    = XP_PFLOOD        (:)
    PCPL_IFLOOD    (:, KPATCH)    = XP_IFLOOD        (:)
  END IF    
  !
  IF(LGLACIER)THEN
    PCPL_ICEFLUX   (:, KPATCH)    = XP_ICEFLUX       (:)
  ENDIF
  !
  IF(TSNOW%SCHEME=='3-L' .OR. TSNOW%SCHEME=='CRO')THEN
    TSNOW%TEMP(:,:,KPATCH) = XP_SNOWTEMP(:,:)
    TSNOW%TS  (:,KPATCH)   = XP_SNOWTEMP(:,1)
  ENDIF
  !
ELSE
  !
  DO JJ=1,KSIZE
     JI                      = KMASK     (JJ)
     XTS    (JI, KPATCH)     = XP_TS    (JJ)  
     XTSRAD (JI, KPATCH)     = XP_TSRAD    (JJ)  
  END DO
  IF (N2M>=1) THEN
    DO JJ=1,KSIZE
      JI                      = KMASK     (JJ)
      XT2M    (JI, KPATCH)    = XP_T2M    (JJ)
      XQ2M    (JI, KPATCH)    = XP_Q2M    (JJ)
      XHU2M   (JI, KPATCH)    = XP_HU2M   (JJ)
      XZON10M (JI, KPATCH)    = XP_ZON10M (JJ)
      XMER10M (JI, KPATCH)    = XP_MER10M (JJ)
      XRI     (JI, KPATCH)    = XP_RI     (JJ)
      !     
      XWIND10M(JI, KPATCH)    = SQRT(XP_ZON10M(JJ)**2+XP_MER10M(JJ)**2)
      !      
    END DO
  END IF
  !
  IF (LSURF_BUDGET) THEN
    DO JJ=1,KSIZE
      JI                     = KMASK         (JJ)
      XRN    (JI, KPATCH)    = XP_RN         (JJ)
      XH     (JI, KPATCH)    = XP_H          (JJ)
      XGFLUX (JI, KPATCH)    = XP_GFLUX      (JJ)
      XLEI   (JI, KPATCH)    = XP_LEI        (JJ)
      XSWD   (JI, KPATCH)    = XP_SWD        (JJ)
      XSWU   (JI, KPATCH)    = XP_SWU        (JJ)
      XLWD   (JI, KPATCH)    = XP_LWD        (JJ)
      XLWU   (JI, KPATCH)    = XP_LWU        (JJ)
      XFMU   (JI, KPATCH)    = XP_FMU        (JJ)
      XFMV   (JI, KPATCH)    = XP_FMV        (JJ)
      !
      DO JSW=1,SIZE(XSWBD,2)
        XSWBD   (JI, JSW, KPATCH) = XP_SWBD  (JJ,JSW)
        XSWBU   (JI, JSW, KPATCH) = XP_SWBU  (JJ,JSW)
      END DO
      !
    END DO
  END IF
  !
  IF (LCOEF) THEN
    DO JJ=1,KSIZE
      JI                               = KMASK             (JJ)
      XCD              (JI, KPATCH)    = XP_CD             (JJ)
      XCH              (JI, KPATCH)    = XP_CH             (JJ)
      XCE              (JI, KPATCH)    = XP_CE             (JJ)
      XZ0_WITH_SNOW    (JI, KPATCH)    = XP_Z0_WITH_SNOW   (JJ)
      XZ0H_WITH_SNOW   (JI, KPATCH)    = XP_Z0H_WITH_SNOW  (JJ)
      XZ0EFF           (JI, KPATCH)    = XP_Z0EFF          (JJ)
    END DO
  END IF
  !
  IF (LSURF_VARS) THEN
    DO JJ=1,KSIZE
      JI                               = KMASK             (JJ)
      XQS              (JI, KPATCH)    = XP_QS             (JJ)
    END DO
  END IF
  !
  IF (LTRIP) THEN
    DO JJ=1,KSIZE
      JI                               = KMASK             (JJ)
      PCPL_DRAIN       (JI, KPATCH)    = XP_DRAIN          (JJ)
      PCPL_RUNOFF      (JI, KPATCH)    = XP_RUNOFF         (JJ)
    END DO
  END IF
  !
  IF (LFLOOD) THEN
    DO JJ=1,KSIZE
      JI                               = KMASK             (JJ)
      PCPL_EFLOOD      (JI, KPATCH)    = XP_LE_FLOOD(JJ) / XP_LVTT(JJ) + XP_LEI_FLOOD(JJ) / XP_LSTT(JJ)
      PCPL_PFLOOD      (JI, KPATCH)    = XP_PFLOOD         (JJ)
      PCPL_IFLOOD      (JI, KPATCH)    = XP_IFLOOD         (JJ)
    END DO
  END IF
  !
  IF(LGLACIER)THEN
    DO JJ=1,KSIZE
      JI                              = KMASK             (JJ)
      PCPL_ICEFLUX    (JI, KPATCH)    = XP_ICEFLUX        (JJ)
    END DO          
  ENDIF
  !
  IF(TSNOW%SCHEME=='3-L' .OR. TSNOW%SCHEME=='CRO')THEN
    DO JJ=1,KSIZE
      JI                              = KMASK             (JJ)
      TSNOW%TEMP(JI,:,KPATCH)            = XP_SNOWTEMP(JJ,:)
      TSNOW%TS    (JI,KPATCH)            = XP_SNOWTEMP(JJ,1)
    END DO          
  ENDIF
  !  
ENDIF
!
!------------------------------------------------------------------------
!
DEALLOCATE(XP_RNSNOW       )
DEALLOCATE(XP_HSNOW        )
DEALLOCATE(XP_HPSNOW       )
DEALLOCATE(XP_SMELTFLUX    )
DEALLOCATE(XP_GFLUXSNOW    )
DEALLOCATE(XP_USTARSNOW    )
DEALLOCATE(XP_GRNDFLUX     )
DEALLOCATE(XP_SRSFC        )
DEALLOCATE(XP_RRSFC        )
DEALLOCATE(XP_LESL         )
DEALLOCATE(XP_CDSNOW       )
DEALLOCATE(XP_CHSNOW       )
DEALLOCATE(XP_SNOWTEMP     )
DEALLOCATE(XP_SNOWLIQ      )
DEALLOCATE(XP_SNOWDZ       )
DEALLOCATE(XP_SNOWHMASS    )
DEALLOCATE(XP_RN_ISBA      )
DEALLOCATE(XP_H_ISBA       )
DEALLOCATE(XP_LEG_ISBA     )
DEALLOCATE(XP_LEGI_ISBA    )
DEALLOCATE(XP_LEV_ISBA     )
DEALLOCATE(XP_LETR_ISBA    )
DEALLOCATE(XP_USTAR_ISBA   )
DEALLOCATE(XP_LER_ISBA     )
DEALLOCATE(XP_LE_ISBA      )
DEALLOCATE(XP_LEI_ISBA     )
DEALLOCATE(XP_GFLUX_ISBA   )
DEALLOCATE(XP_MELTADV      )
DEALLOCATE(XP_CH           )
DEALLOCATE(XP_CE           )
DEALLOCATE(XP_CD           )
DEALLOCATE(XP_CDN          )
DEALLOCATE(XP_RI           )
DEALLOCATE(XP_HU           )
DEALLOCATE(XP_HUG          )
DEALLOCATE(XP_ALBT         )
DEALLOCATE(XP_RN           )
DEALLOCATE(XP_H            )
DEALLOCATE(XP_LEG          )
DEALLOCATE(XP_LEGI         )
DEALLOCATE(XP_LEV          )
DEALLOCATE(XP_LES          )
DEALLOCATE(XP_LER          )
DEALLOCATE(XP_LETR         )
DEALLOCATE(XP_EVAP         )
DEALLOCATE(XP_GFLUX        )
DEALLOCATE(XP_LEI          )
DEALLOCATE(XP_RESTORE      )
DEALLOCATE(XP_DRAIN        )
DEALLOCATE(XP_RUNOFF       )
DEALLOCATE(XP_HORT         )
DEALLOCATE(XP_DRIP         )
DEALLOCATE(XP_RRVEG        )
DEALLOCATE(XP_MELT         )
DEALLOCATE(XP_SNOWFREE_ALB )
DEALLOCATE(XP_SNOWFREE_ALB_VEG)
DEALLOCATE(XP_SNOWFREE_ALB_SOIL)
DEALLOCATE(XP_Z0_WITH_SNOW )
DEALLOCATE(XP_Z0H_WITH_SNOW)
DEALLOCATE(XP_Z0EFF        )
DEALLOCATE(XP_IACAN        )
DEALLOCATE(XP_CG           )
DEALLOCATE(XP_C1           )
DEALLOCATE(XP_C2           )
DEALLOCATE(XP_WGEQ         )
DEALLOCATE(XP_CT           )
DEALLOCATE(XP_RS           )
DEALLOCATE(XP_HV           )
!
DEALLOCATE(XP_TS           )
DEALLOCATE(XP_TSRAD        )
DEALLOCATE(XP_T2M          )
DEALLOCATE(XP_Q2M          )
DEALLOCATE(XP_HU2M         )
DEALLOCATE(XP_ZON10M       )
DEALLOCATE(XP_MER10M       )
!
DEALLOCATE(XP_SWI          )
DEALLOCATE(XP_TSWI         )
DEALLOCATE(XP_TWSNOW       )
DEALLOCATE(XP_TDSNOW       )
DEALLOCATE(XP_QS           )
DEALLOCATE(XP_SWD          )
DEALLOCATE(XP_SWU          )
DEALLOCATE(XP_SWBD         )
DEALLOCATE(XP_SWBU         )
DEALLOCATE(XP_LWD          )
DEALLOCATE(XP_LWU          )
DEALLOCATE(XP_FMU          )
DEALLOCATE(XP_FMV          )
!
DEALLOCATE(XP_GPP          )
DEALLOCATE(XP_RESP_AUTO    )
DEALLOCATE(XP_RESP_ECO     )
!
DEALLOCATE(XP_IFLOOD       )
DEALLOCATE(XP_PFLOOD       )
DEALLOCATE(XP_LE_FLOOD     )
DEALLOCATE(XP_LEI_FLOOD    )
DEALLOCATE(XP_ICEFLUX      )
IF (LHOOK) CALL DR_HOOK('MODI_UNPACK_DIAG_PATCH_N:UNPACK_DIAG_PATCH_N',1,ZHOOK_HANDLE)
!------------------------------------------------------------------------
!
END SUBROUTINE UNPACK_DIAG_PATCH_n
