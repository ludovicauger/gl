!####################
MODULE MODI_DIAG_MISC_ISBA_n
!####################
!
INTERFACE
!
       SUBROUTINE DIAG_MISC_ISBA_n (PWG, PWGI, PWFC, PWWILT, PSEUIL,       &
                                     PWSNOW, PRSNOW, OAGRIP,                &
                                     KMASK,KSIZE,KPATCH, HPHOTO, PRHOA,     &
                                     PPSN, PPSNG, PPSNV, PFF, PFFG, PFFV,   &
                                     HSNOW                                  ) 
!
       REAL, DIMENSION(:), INTENT(IN)    :: PSEUIL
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
       CHARACTER(LEN=*), INTENT(IN)      :: HSNOW         ! snow scheme
       REAL, DIMENSION(:), INTENT(IN)    :: PRHOA         ! air density for unit change        
!    
!      Snow/flood fraction at t
       REAL, DIMENSION(:), INTENT(IN)    :: PPSN
       REAL, DIMENSION(:), INTENT(IN)    :: PPSNG
       REAL, DIMENSION(:), INTENT(IN)    :: PPSNV
       REAL, DIMENSION(:), INTENT(IN)    :: PFF
       REAL, DIMENSION(:), INTENT(IN)    :: PFFG
       REAL, DIMENSION(:), INTENT(IN)    :: PFFV
!
       END SUBROUTINE DIAG_MISC_ISBA_n
!
END INTERFACE
!
END MODULE MODI_DIAG_MISC_ISBA_n
!     ###############################################################################
SUBROUTINE DIAG_MISC_ISBA_n(PWG, PWGI, PWFC, PWWILT, PSEUIL,       &
                             PWSNOW, PRSNOW, OAGRIP,                &
                             KMASK,KSIZE,KPATCH, HPHOTO, PRHOA,     &
                             PPSN, PPSNG, PPSNV, PFF, PFFG, PFFV,   &
                             HSNOW                                  ) 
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
!!      S. Lafont    03/2009 : change unit of carbon output in kg/m2/s
!!      A.L. Gibelin 04/2009 : Add respiration diagnostics
!!      A.L. Gibelin 05/2009 : Add carbon spinup
!!      A.L. Gibelin 07/2009 : Suppress RDK and transform GPP as a diagnostic
!!
!!------------------------------------------------------------------
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODD_PACK_DIAG_ISBA,      ONLY : XP_HV, XP_SWI, XP_ALBT, XP_TSWI, &
                                      XP_TWSNOW, XP_TDSNOW, XP_SNOWTEMP, &
                                      XP_GPP, XP_RESP_AUTO, XP_RESP_ECO, &
                                      XP_SNOWLIQ, XP_SNOWTEMP 
!                                     
USE MODD_DIAG_MISC_ISBA_n,    ONLY : LSURF_MISC_BUDGET,                       &
                                      LWOOD_SPIN, LSOILCARB_SPIN,              &
                                      XHV, XSWI, XDPSNG, XDPSNV, XDPSN, XSEUIL,&
                                      XGPP, XRESP_AUTO, XRESP_ECO,             &
                                      XALBT, XTSWI, XDFF, XDFFG,               &
                                      XDFFV, XTWSNOW, XTDSNOW, XTTSNOW,        &
                                      XSNOWLIQ, XSNOWTEMP 
USE MODD_TYPE_SNOW
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN)    :: PSEUIL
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
CHARACTER(LEN=*), INTENT(IN)      :: HSNOW         ! snow scheme
REAL, DIMENSION(:), INTENT(IN)    :: PRHOA         ! air density for unit change
!    
!Snow/flood fraction at t
REAL, DIMENSION(:), INTENT(IN)    :: PPSN
REAL, DIMENSION(:), INTENT(IN)    :: PPSNG
REAL, DIMENSION(:), INTENT(IN)    :: PPSNV
REAL, DIMENSION(:), INTENT(IN)    :: PFF
REAL, DIMENSION(:), INTENT(IN)    :: PFFG
REAL, DIMENSION(:), INTENT(IN)    :: PFFV
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:), ALLOCATABLE   :: ZSNOWTEMP
REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK
!
INTEGER :: JJ, JI, JK
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_DIAG_MISC_ISBA_N:DIAG_MISC_ISBA_N',0,ZHOOK_HANDLE)
IF (LSURF_MISC_BUDGET) THEN
  !
  ALLOCATE(ZSNOWTEMP(SIZE(PPSN))) 
  ALLOCATE(ZWORK(SIZE(PWSNOW,1),SIZE(PWSNOW,2))) 
  !
  DO JJ=1,SIZE(PWG,2)
    DO JI=1,SIZE(PWG,1)
      XP_SWI (JI,JJ) = (PWG (JI,JJ)               - PWWILT(JI,JJ)) / (PWFC(JI,JJ) - PWWILT(JI,JJ))
      XP_TSWI(JI,JJ) = (PWG (JI,JJ) + PWGI(JI,JJ) - PWWILT(JI,JJ)) / (PWFC(JI,JJ) - PWWILT(JI,JJ))
    ENDDO
  ENDDO
  !
  XP_TWSNOW=0.
  XP_TDSNOW=0.
  ZSNOWTEMP=0.
  !
  DO JJ = 1,SIZE(PWSNOW,2)
    DO JI = 1,SIZE(PWSNOW,1)
      XP_TWSNOW(JI)=XP_TWSNOW(JI)+PWSNOW(JI,JJ)
      ZWORK(JI,JJ)=PWSNOW(JI,JJ)/PRSNOW(JI,JJ)
      XP_TDSNOW(JI)=XP_TDSNOW(JI)+ZWORK(JI,JJ)
      ZSNOWTEMP(JI)=ZSNOWTEMP(JI)+XP_SNOWTEMP(JI,JJ)*ZWORK(JI,JJ)
    ENDDO
  ENDDO
  DEALLOCATE(ZWORK)
!
  WHERE(XP_TDSNOW(:)>0.0)
        ZSNOWTEMP(:)=ZSNOWTEMP(:)/XP_TDSNOW(:)
  ELSEWHERE
        ZSNOWTEMP(:)=XUNDEF
  ENDWHERE
  !
!cdir nodep
  DO JJ=1,KSIZE
     JI                     =  KMASK       (JJ)
     !
     XHV      (JI, KPATCH)  =  XP_HV       (JJ)
     XDPSNG   (JI, KPATCH)  =  PPSNG       (JJ)
     XDPSNV   (JI, KPATCH)  =  PPSNV       (JJ)
     XDPSN    (JI, KPATCH)  =  PPSN        (JJ)     
     XALBT    (JI, KPATCH)  =  XP_ALBT     (JJ)
     XDFF     (JI, KPATCH)  =  PFF         (JJ)
     XDFFG    (JI, KPATCH)  =  PFFG        (JJ)
     XDFFV    (JI, KPATCH)  =  PFFV        (JJ)     
     XTWSNOW  (JI, KPATCH)  =  XP_TWSNOW   (JJ)
     XTDSNOW  (JI, KPATCH)  =  XP_TDSNOW   (JJ)
     XTTSNOW  (JI, KPATCH)  =  ZSNOWTEMP   (JJ)
     !
  END DO
!
  DO JK=1,SIZE(XP_SWI,2)
!cdir nodep
    DO JJ=1,KSIZE
      JI                      =  KMASK         (JJ)
      !
      XSWI     (JI,JK,KPATCH)  =  XP_SWI        (JJ,JK)
      XTSWI    (JI,JK,KPATCH)  =  XP_TSWI       (JJ,JK)
      !
    END DO
  ENDDO
!
  IF (HSNOW=='3-L' .OR. HSNOW=='CRO') THEN
     !
    DO JK=1,SIZE(XP_SNOWLIQ,2)
!cdir nodep
      DO JJ=1,KSIZE
        JI                      =  KMASK         (JJ)
        !
        XSNOWLIQ (JI,JK,KPATCH)  =  XP_SNOWLIQ    (JJ,JK)
        XSNOWTEMP(JI,JK,KPATCH)  =  XP_SNOWTEMP   (JJ,JK)
        !
      END DO
    ENDDO
     !
  ENDIF
!
  IF (HPHOTO/='NON') THEN
     !
!cdir nodep
     DO JJ=1,KSIZE
        JI                     =  KMASK         (JJ)
        !
        ! Transform units from kgCO2/kgair m/s to kgCO2/m2/s
        ! 
        XGPP       (JI, KPATCH)  =  XP_GPP       (JJ) * PRHOA(JJ)
        XRESP_AUTO (JI, KPATCH)  =  XP_RESP_AUTO (JJ) * PRHOA(JJ)
        XRESP_ECO  (JI, KPATCH)  =  XP_RESP_ECO  (JJ) * PRHOA(JJ)        
        !
     END DO
     !
  ENDIF
!
  DEALLOCATE(ZSNOWTEMP)
!
END IF
!
IF (OAGRIP) THEN
  !
!cdir nodep
  DO JJ=1,KSIZE
     JI                     =  KMASK         (JJ)
     !
     XSEUIL   (JI, KPATCH)  =  PSEUIL (JJ)
     !
  END DO
!
END IF
IF (LHOOK) CALL DR_HOOK('MODI_DIAG_MISC_ISBA_N:DIAG_MISC_ISBA_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE DIAG_MISC_ISBA_n
