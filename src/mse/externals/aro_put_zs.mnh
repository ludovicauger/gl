!     ######spl
      SUBROUTINE ARO_PUT_ZS(HPROGRAM,KI,PZS)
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
!!	Y. Seity   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     04/2008
!-------------------------------------------------------------------------------
!      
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
INTEGER,             INTENT(IN)  :: KI      ! horizontal dim. of cover
REAL, DIMENSION(KI), INTENT(IN)  :: PZS     ! orography
!
!
!-------------------------------------------------------------------------------
!
CALL PUT_ZS_N(HPROGRAM,KI,PZS)


END SUBROUTINE ARO_PUT_ZS
