!####################
MODULE MODI_DIAG_MISC_ISBA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!####################
!
INTERFACE
!
       SUBROUTINE DIAG_MISC_ISBA_n (PWG, PWGI, PWFC, PWWILT, PSEUIL,       &
                                    PWSNOW, PRSNOW, OAGRIP,                &
                                    KMASK,KSIZE,KPATCH,PGPP, PRDK, HPHOTO)
!
       REAL, DIMENSION(:), INTENT(IN)    :: PSEUIL
       REAL, DIMENSION(:), INTENT(IN)    :: PGPP          ! gross primary production
       REAL, DIMENSION(:), INTENT(IN)    :: PRDK          ! dark respiration
       LOGICAL, INTENT(IN)               :: OAGRIP
       INTEGER, INTENT(IN)               :: KSIZE, KPATCH
       INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
       REAL, DIMENSION(:,:),  INTENT(IN) :: PWG           ! soil water content profile (m3/m3)
       REAL, DIMENSION(:,:),  INTENT(IN) :: PWGI          ! soil solid water content profile (m3/m3)
       REAL, DIMENSION(:,:),  INTENT(IN) :: PWFC          ! field capacity profile (m3/m3)
       REAL, DIMENSION(:,:),  INTENT(IN) :: PWWILT        ! wilting point  profile (m3/m3)
       REAL, DIMENSION(:,:),  INTENT(IN) :: PWSNOW        ! snow reservoir (kg/m2)
       REAL, DIMENSION(:,:),  INTENT(IN) :: PRSNOW        ! snow density (kg/m3)
       CHARACTER(LEN=*), INTENT(IN)      :: HPHOTO        ! type of photosynthesis
       

!
       END SUBROUTINE DIAG_MISC_ISBA_n
!
END INTERFACE
!
END MODULE MODI_DIAG_MISC_ISBA_n
!     ###############################################################################
SUBROUTINE DIAG_MISC_ISBA_n(PWG, PWGI, PWFC, PWWILT, PSEUIL,       &
                            PWSNOW, PRSNOW, OAGRIP,                &
                            KMASK,KSIZE,KPATCH,PGPP, PRDK, HPHOTO)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################################################################
!
!!****  *DIAG_MISC-ISBA_n * - additional diagnostics for ISBA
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
!!     P. Le Moigne 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2004
!!      Modified    10/2004 by P. Le Moigne: Halstead coefficient
!!      B. Decharme   2008    Do not limit the SWI to 1
!!                            Add total SWI
!!------------------------------------------------------------------
!
!
!
USE MODD_PACK_DIAG_ISBA,      ONLY : XP_HV, XP_SWI, XP_PSNG, XP_PSNV, XP_PSN, &
                                     XP_ALBT, XP_TSWI, XP_FF, XP_FFG, XP_FFV, &
                                     XP_TWSNOW, XP_TDSNOW
USE MODD_DIAG_MISC_ISBA_n,    ONLY : LSURF_MISC_BUDGET,                       &
                                     XHV, XSWI, XPSNG, XPSNV, XPSN, XSEUIL,   &
                                     XGPPD, XRDKD, XALBT, XTSWI, XFF, XFFG,   &
                                     XFFV, XTWSNOW, XTDSNOW
USE MODD_TYPE_SNOW
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN)    :: PSEUIL
REAL, DIMENSION(:), INTENT(IN)    :: PGPP          ! gross primary production
REAL, DIMENSION(:), INTENT(IN)    :: PRDK          ! dark respiration
LOGICAL, INTENT(IN)               :: OAGRIP
INTEGER, INTENT(IN)               :: KSIZE, KPATCH   
!
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
REAL, DIMENSION(:,:),  INTENT(IN) :: PWG           ! soil water content profile (m3/m3)
REAL, DIMENSION(:,:),  INTENT(IN) :: PWGI          ! soil solid water content profile (m3/m3)
REAL, DIMENSION(:,:),  INTENT(IN) :: PWFC          ! field capacity profile (m3/m3)
REAL, DIMENSION(:,:),  INTENT(IN) :: PWWILT        ! wilting point  profile (m3/m3)
REAL, DIMENSION(:,:),  INTENT(IN) :: PWSNOW        ! snow reservoir (kg/m2)
REAL, DIMENSION(:,:),  INTENT(IN) :: PRSNOW        ! snow density (kg/m3)
CHARACTER(LEN=*), INTENT(IN)      :: HPHOTO        ! type of photosynthesis
!
INTEGER :: JJ, JI
!
!*      0.2    declarations of local variables
!
!
!-------------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DIAG_MISC_ISBA_N',0,ZHOOK_HANDLE)
IF (LSURF_MISC_BUDGET) THEN
  !
  XP_SWI (:,:) = (PWG (:,:)             - PWWILT(:,:)) / (PWFC(:,:) - PWWILT(:,:))
  XP_TSWI(:,:) = (PWG (:,:) + PWGI(:,:) - PWWILT(:,:)) / (PWFC(:,:) - PWWILT(:,:))
  !
  XP_TWSNOW=0.
  DO JJ = 1,SIZE(PWSNOW,2)
    XP_TWSNOW(:)=XP_TWSNOW(:)+PWSNOW(:,JJ)
  ENDDO
  XP_TDSNOW=0.
  DO JJ = 1,SIZE(PWSNOW,2)
    XP_TDSNOW(:)=XP_TDSNOW(:)+PWSNOW(:,JJ)/PRSNOW(:,JJ)
  ENDDO
  !
  DO JJ=1,KSIZE
     JI                     =  KMASK         (JJ)
     !
     XHV      (JI, KPATCH)  =  XP_HV         (JJ)
     XPSNG    (JI, KPATCH)  =  XP_PSNG       (JJ)
     XPSNV    (JI, KPATCH)  =  XP_PSNV       (JJ)
     XPSN     (JI, KPATCH)  =  XP_PSN        (JJ)
     XALBT    (JI, KPATCH)  =  XP_ALBT       (JJ)
     XFF      (JI, KPATCH)  =  XP_FF         (JJ)
     XFFG     (JI, KPATCH)  =  XP_FFG        (JJ)
     XFFV     (JI, KPATCH)  =  XP_FFV        (JJ)
     XTWSNOW  (JI, KPATCH)  =  XP_TWSNOW     (JJ)
     XTDSNOW  (JI, KPATCH)  =  XP_TDSNOW     (JJ)
     !
  END DO
!
  DO JJ=1,KSIZE
     JI                      =  KMASK         (JJ)
     !
     XSWI     (JI,:,KPATCH)  =  XP_SWI        (JJ,:)
     XTSWI    (JI,:,KPATCH)  =  XP_TSWI       (JJ,:)
     !
  END DO
!
  IF (HPHOTO/='NON') THEN
     !
     DO JJ=1,KSIZE
        JI                     =  KMASK         (JJ)
        !
        XGPPD    (JI, KPATCH)  =  PGPP       (JJ)
        XRDKD    (JI, KPATCH)  =  PRDK       (JJ)
        !
     END DO
     !
  ENDIF
!
END IF
!
IF (OAGRIP) THEN
  !
  DO JJ=1,KSIZE
     JI                     =  KMASK         (JJ)
     !
     XSEUIL   (JI, KPATCH)  =  PSEUIL (JJ)
     !
  END DO
!
END IF
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DIAG_MISC_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_MISC_ISBA_n
