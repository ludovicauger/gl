!     #########################
      SUBROUTINE AVERAGE2_OROGRAPHY
!     #########################
!
!!**** *AVERAGE2_OROGRAPHY* computes the cover fractions
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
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
!!    V. Masson         Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    10/12/97
!!    C.Wastl        09/14
!!    A. Mary     04/2015    Ororad rewriting
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_PGDWORK,       ONLY : NSIZE, XSUMVAL, XSUMVAL2, LSSQO, XSSQO, NSSO, &
                               XFSSQO, NFSSQO
USE MODD_SURF_ATM_SSO_n, ONLY : XAVG_ZS, XSSO_STDEV, XSIL_ZS, &
                                LORORAD
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
USE MODD_CSTS ,ONLY : XPI
USE MODI_GET_LUOUT
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
INTEGER                  :: JL
REAL,    DIMENSION(NSSO) :: ZMAXX
REAL,    DIMENSION(NSSO) :: ZMAXY
LOGICAL, DIMENSION(NSSO) :: GSEGX
LOGICAL, DIMENSION(NSSO) :: GSEGY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER                  :: JFRAC, RSHEND, RSHL !loop index for orographic shadowing
INTEGER                  :: ILUOUT

IF (LHOOK) CALL DR_HOOK('AVERAGE2_OROGRAPHY',0,ZHOOK_HANDLE)

CALL GET_LUOUT('LFI   ',ILUOUT)
!
!----------------------------------------------------------------------------
!
!*    1.     Mean orography
!            --------------
!
WHERE (NSIZE(:)/=0)
  XAVG_ZS(:)=XSUMVAL(:)/NSIZE(:)
END WHERE
!
!-------------------------------------------------------------------------------
!
!*    2.     Standard deviation
!            ------------------
!
WHERE (NSIZE(:)/=0)
  XSSO_STDEV(:)=SQRT( MAX(0.,XSUMVAL2(:)/NSIZE(:) - XAVG_ZS(:)*XAVG_ZS(:)) )
END WHERE
!
!-------------------------------------------------------------------------------
!
!*    3.     Silhouette orography
!            --------------------
!
DO JL=1,SIZE(XSIL_ZS)
  IF (NSIZE(JL)==0) CYCLE
  ZMAXX(:) = MAXVAL(XSSQO(:,:,JL),DIM=2)
  GSEGX(:) = ANY   (LSSQO(:,:,JL),DIM=2)
  ZMAXY(:) = MAXVAL(XSSQO(:,:,JL),DIM=1)
  GSEGY(:) = ANY   (LSSQO(:,:,JL),DIM=1)
  XSIL_ZS(JL) =0.5*(  SUM(ZMAXX(:),MASK=GSEGX(:)) / COUNT(GSEGX(:)) &
                      + SUM(ZMAXY(:),MASK=GSEGY(:)) / COUNT(GSEGY(:)) )  
  
END DO

IF (LORORAD) THEN
!
!----------------------------------------------------------------------------
!
!*    4.     Orographic radiation parameters
!            -------------------------------
!
  WHERE(NFSSQO(:,:,:) /= 0)
    XFSSQO(:,:,:) = XFSSQO(:,:,:) / NFSSQO(:,:,:)
  END WHERE
ENDIF
!
IF (LHOOK) CALL DR_HOOK('AVERAGE2_OROGRAPHY',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE AVERAGE2_OROGRAPHY