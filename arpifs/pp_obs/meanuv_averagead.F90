SUBROUTINE MEANUV_AVERAGEAD(KDLEN,KLEN,KDCOUNT,KLEV,PUV,PW,PXPP)

!**** *MEANUV_AVERAGEAD*   Adjoint of weighted mean calculation for U and V
!
!  N. Bormann     19/02/2001    ECMWF
!
!     PURPOSE
!     -------
!
!     Calculates the gradient of U & V profiles given the gradient of 
!     weighted means for U and V for a whole set of obs.
!
!**   INTERFACE
!     ---------
!     *CALL* *MEANUV_AVERAGEAD(KDLEN,KLEN,KDCOUNT,KLEV,PUV,PW,PXPP)*
!     WHERE KDLEN = First dimension: Max number of members in set
!           KLEN  = Actual number of members
!           KDCOUNT = Second dimension (Data per observations)
!           KLEV  = Number of levels data is given on
!           PUV   = U and V on given levels
!           PXPP  = Result of laywer averaging (output)
!
!     MEANUV_AVERAGEAD is called from HOPAD
!
!**   METHOD
!     ------
!     Weighted average over given levels.
!
!**   EXTERNALS
!     --------- 
!
!**   MODIFICATIONS
!     -------------
!     Niels Bormann   2001/02/19: Original
!----------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT none

! Arguments
INTEGER_M, INTENT(IN) :: KDLEN, KLEN       ! 1st dimension, number of obs
INTEGER_M, INTENT(IN) :: KLEV              ! Number of levels
INTEGER_M, INTENT(IN) :: KDCOUNT           ! Data per observations
REAL_B, DIMENSION(KDLEN,KLEV,2), INTENT(OUT) :: PUV  ! U and V on given levels
REAL_B, DIMENSION(KDLEN,KLEV), INTENT(IN)   :: PW    ! Weights for levels
REAL_B, DIMENSION(KDLEN,KDCOUNT,2), INTENT(IN) :: PXPP  ! Averaged values

! Local variables
INTEGER_M    :: ILEV
!=============================================================

IF(KDCOUNT.GT.1)&
   &CALL ABOR1('MEANUV_AVERAGEAD: MULTISPECTRAL WINDS NOT YET IMPLEMENTED')

DO ILEV = 1, KLEV
  PUV(1:KLEN,ILEV,1) = PW(1:KLEN,ILEV) * PXPP(1:KLEN,1,1)
  PUV(1:KLEN,ILEV,2) = PW(1:KLEN,ILEV) * PXPP(1:KLEN,1,2)
END DO

RETURN
END SUBROUTINE
