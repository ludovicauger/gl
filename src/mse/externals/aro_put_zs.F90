!     ######spl
      SUBROUTINE ARO_PUT_ZS(HPROGRAM,KI,PZS)
      USE PARKIND1, ONLY : JPRB, JPIM
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################

!!****  *ARO_PUT_ZS_n* - interface routine to invoke put_zs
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
!!      Y. Seity   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     04/2008
!-------------------------------------------------------------------------------
!
USE MODD_SURFEX_ARO, ONLY : YSURFEX_ARO_CUR
USE MODI_PUT_ZS_N
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM
INTEGER(KIND=JPIM),  INTENT(IN)  :: KI      ! horizontal dim. of cover
REAL(KIND=JPRB), DIMENSION(KI), INTENT(IN)  :: PZS     ! orography
!
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ARO_PUT_ZS',0,ZHOOK_HANDLE)
CALL PUT_ZS_N(YSURFEX_ARO_CUR%FM%F,   YSURFEX_ARO_CUR%IM%I,   &
            & YSURFEX_ARO_CUR%SM%S,   YSURFEX_ARO_CUR%U,      &
            & YSURFEX_ARO_CUR%TM%TOP, YSURFEX_ARO_CUR%WM%W,   &
            & HPROGRAM,KI,PZS)


IF (LHOOK) CALL DR_HOOK('ARO_PUT_ZS',1,ZHOOK_HANDLE)
END SUBROUTINE ARO_PUT_ZS
