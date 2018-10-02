SUBROUTINE AROGET_DESFM_N(HACTION,KLUDES)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *AROGET_DESFM_n* - routine to open .des file
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!      S.Malardel   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    09/2003
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
!
IMPLICIT NONE

CHARACTER(LEN=5), INTENT(IN)  :: HACTION ! 'READ ', 'WRITE'
INTEGER, INTENT(OUT) :: KLUDES ! logical unit of .des file

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('AROGET_DESFM_N',0,ZHOOK_HANDLE)
IF (HACTION=='READ ') THEN
   KLUDES=0
ELSE IF (HACTION=='WRITE') THEN
   KLUDES=20
END IF

IF (LHOOK) CALL DR_HOOK('AROGET_DESFM_N',1,ZHOOK_HANDLE)
END SUBROUTINE AROGET_DESFM_N
