SUBROUTINE MEANUV_AVERAGE(KDLEN,KLEN,KDCOUNT,KLEV,PUV,PW,PXPP)

!**** *MEANUV_AVERAGE*   Calculate weighted mean for U and V
!
!  N. Bormann     19/02/2001    ECMWF
!
!     PURPOSE
!     -------
!
!     Calculates weighted mean for U and V for a whole set of
!     given U & V profiles and the weights to be used.
!
!**   INTERFACE
!     ---------
!     *CALL* *MEANUV_AVERAGE(KDLEN,KLEN,KDCOUNT,KLEV,PUV,PW,PXPP)*
!     WHERE KDLEN = First dimension: Max number of members in set
!           KLEN  = Actual number of members
!           KDCOUNT = Second dimension (Data per observations)
!           KLEV  = Number of levels data is given on
!           PUV   = U and V on given levels
!           PXPP  = Result of laywer averaging (output)
!
!     MEANUV_AVERAGE is called from HOP, HOPTL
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
REAL_B, DIMENSION(KDLEN,KLEV,2), INTENT(IN) :: PUV   ! U and V on given levels
REAL_B, DIMENSION(KDLEN,KLEV), INTENT(IN)   :: PW    ! Weights for levels
REAL_B, DIMENSION(KDLEN,KDCOUNT,2), INTENT(OUT)   :: PXPP  ! Averaged values

! Local variables

!=============================================================

IF(KDCOUNT.GT.1)&
   &CALL ABOR1('MEANUV_AVERAGE: MULTISPECTRAL WINDS NOT YET IMPLEMENTED')

PXPP(1:KLEN,1,1) = SUM(PW(1:KLEN,:) * PUV(1:KLEN,:,1), DIM=2)
PXPP(1:KLEN,1,2) = SUM(PW(1:KLEN,:) * PUV(1:KLEN,:,2), DIM=2)

RETURN
END SUBROUTINE

