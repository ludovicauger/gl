SUBROUTINE SUEHOW2(KDGLG,&
                  &KDGSA,KDGEN,KFRSTLOFF,&
                  &KBINL,KLEN,KLA,&
                  &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,&
                  &PDELY,&
                  &PWXX)

#ifdef DOC
!**** *SUEHOW2* - Compute the weights of nearest points.
!****
!****            No land/sea/ice mask is involved here.


!     Purpose.
!     -------
!       Computes the weights for 12 points interpolations or
!       bilinear interpolations for FULL-POS fields.
!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Points number 1 to 12 are used if 12 points interpolations.
!       Points number 1 to 4 are used if bilinear interpolations.
!       Unlike ARPEGE, all latitudes are contiguous.
!       Storage of weights.

!       For distributed memory SUEHOW2 is executed locally on each processor
!       (iproca,iprocb).
!       Abbreviation DM-global means 'variable global for all processors'.
!       Abbreviation DM-local means 'variable local for each processor
!        iproca and iprocb'.

!**   Interface.
!**   ---------
!**   CALL SUEHOW2(...)
!**
!        Explicit arguments :
!        --------------------

!     INPUT:
!      KDGLG     : Global numbering of actual latitudes in input arrays.
!                  (DM-global).
!      KDGSA     : Second lower dimension in input arrays.
!                  (DM-local).
!      KDGEN     : Second upper dimension in input arrays.
!                  (DM-local).
!      KFRSTLOFF : Difference 'DM-global numbering of rows' -
!                  'DM-local numbering of rows'
!                  KFRSTLOFF=0 if not distributed memory.
!                  (DM-local).
!      KBINL     : Options for choice of interpolations:
!                  = 0 ==> 12 points interpolation
!                  = 1 ==> bilinear interpolation
!                  (DM-global).
!      KLEN      : Length of output vector, to which data are interpolated.
!                  (DM-local).
!      KLA       : First south row vector.
!                  (DM-local).
!      PDLAT     : North-south linear weight.
!                  (DM-local).
!      PDLO      : Zonal linear weight for the row of the point numbered 5.
!                  (DM-local).
!      PDLO1     : Zonal linear weight for the row of the point numbered 1.
!                  (DM-local).
!      PDLO2     : Zonal linear weight for the row of the point numbered 3.
!                  (DM-local).
!      PDLO3     : Zonal linear weight for the row of the point numbered
!                  11.
!                  (DM-local).
!      PDELY     : ALADIN GRID DISTANCE IN Y DIRECTION
!                  (DM-global)

!     OUTPUT:
!      PWXX      : Weights array.
!                  (DM-local).

!        Implicit arguments :
!        --------------------
!        none

!     Method.
!     -------
!        See documentation about FULL-POS.

!     Externals.
!     ----------

!        No external.
!        Called by CPCLIMO and SUWFPBUF.

!     Reference.
!     ----------


!     Author.
!     -------
!     Author : C. FISCHER after the two routines:
!      - " SUHOW2 " by K. YESSAD (august 97)
!      - " SUEHOW " by G. RADNOTI (december 95)
!     Date   : OCTOBER 1997.

!     Modifications
!     -------------

!--------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY:
INTEGER_M,INTENT(IN) :: KDGSA,KDGEN,KFRSTLOFF,KBINL,KLEN
INTEGER_M,INTENT(IN) :: KDGLG
INTEGER_M,INTENT(IN) :: KLA(KLEN)
REAL_B,INTENT(IN) :: PDLAT(KLEN)
REAL_B,INTENT(IN) :: PDLO (KLEN)
REAL_B,INTENT(IN) :: PDLO1(KLEN)
REAL_B,INTENT(IN) :: PDLO2(KLEN)
REAL_B,INTENT(IN) :: PDLO3(KLEN)
REAL_B,INTENT(IN) :: PDELY
REAL_B,INTENT(OUT) :: PWXX(KLEN,1:12)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEN

!     LOCAL REAL SCALARS
REAL_B :: ZCXN, ZCXNN, ZCXS, ZCXSS, ZCY, ZDLO1, ZDLO2,&
          &ZDY, ZDY10, ZDY21, ZDY32, ZWXN, ZWXN0, ZWXN1, &
          &ZWXN2, ZWXN3, ZWXNN, ZWXS, ZWXS0, ZWXS1, &
          &ZWXS2, ZWXS3, ZWXSS, ZWY, ZWY0, ZWY1, ZWY2, &
          &ZWY3


!     ---------------------------------------------------------------------

!*       0. MISCELLANEOUS.
!           --------------


!     ---------------------------------------------------------------------

!*       1. WEIGHTS FOR BILINEAR INTERPOLATION.
!           -----------------------------------

IF (KBINL == 1) THEN

  DO JLEN = 1,KLEN

    ZWY=PDLAT(JLEN)/PDELY
    ZCY=_ONE_-PDLAT(JLEN)

    ZWXN=PDLO1(JLEN)
    ZCXN=_ONE_-PDLO1(JLEN)

    ZWXS=PDLO2(JLEN)
    ZCXS=_ONE_-PDLO2(JLEN)

    PWXX(JLEN,1) = ZCXN*ZCY
    PWXX(JLEN,2) = ZWXN*ZCY
    PWXX(JLEN,3) = ZCXS*ZWY
    PWXX(JLEN,4) = ZWXS*ZWY

  ENDDO

ENDIF

!     ---------------------------------------------------------------------

!*       2. WEIGHTS FOR 12 POINTS INTERPOLATION.
!           ------------------------------------

IF (KBINL == 0) THEN

!       Latitudes of points 5,1,3,11 are always contiguous.

  DO JLEN = 1,KLEN

    ZDY   = PDLAT(JLEN)
    ZDY10 = PDELY
    ZDY21 = PDELY
    ZDY32 = PDELY

!*        -- L - polynom in x- direction; northern parallel

    ZDLO1 = PDLO1(JLEN)
    ZWXN3 = ((_ONE_+ZDLO1)*(ZDLO1)*(ZDLO1-_ONE_))/6._JPRB
    ZWXN2 = - ((_ONE_+ZDLO1)*(ZDLO1)*(ZDLO1-_TWO_))/_TWO_
    ZWXN1 = ((_ONE_+ZDLO1)*(ZDLO1-_ONE_)*(ZDLO1-_TWO_))/_TWO_
    ZWXN0 = _ONE_-ZWXN1-ZWXN2-ZWXN3

!*        -- L - polynom in x- direction; southern parallel

    ZDLO2 = PDLO2(JLEN)
    ZWXS3 = ((_ONE_+ZDLO2)*(ZDLO2)*(ZDLO2-_ONE_))/6._JPRB
    ZWXS2 = - ((_ONE_+ZDLO2)*(ZDLO2)*(ZDLO2-_TWO_))/_TWO_
    ZWXS1 = ((_ONE_+ZDLO2)*(ZDLO2-_ONE_)*(ZDLO2-_TWO_))/_TWO_
    ZWXS0 = _ONE_-ZWXS1-ZWXS2-ZWXS3

!*        -- L - polynom in y- direction

    ZWY3 = ((ZDY+ZDY10)*(ZDY)*(ZDY-ZDY21))&
     &/((ZDY10+ZDY21+ZDY32)*(ZDY21+ZDY32)*(ZDY32))
    ZWY2 = ((ZDY+ZDY10)*(ZDY)*(ZDY-ZDY21-ZDY32))&
     &/((ZDY10+ZDY21)*(ZDY21)*(-ZDY32))
    ZWY1 = ((ZDY+ZDY10)*(ZDY-ZDY21)*(ZDY-ZDY21-ZDY32))&
     &/((ZDY10)*(-ZDY21)*(-ZDY21-ZDY32))
    ZWY0 = _ONE_-ZWY1-ZWY2-ZWY3

!*         -- linear parts for extreme rows

    ZWXNN=PDLO(JLEN)
    ZCXNN=_ONE_-PDLO(JLEN)

    ZWXSS=PDLO3(JLEN)
    ZCXSS=_ONE_-PDLO3(JLEN)

!*         -- Weights for 12 points interpolation.

    PWXX(JLEN,1)  = ZWXN1*ZWY1
    PWXX(JLEN,2)  = ZWXN2*ZWY1
    PWXX(JLEN,3)  = ZWXS1*ZWY2
    PWXX(JLEN,4)  = ZWXS2*ZWY2
    PWXX(JLEN,5)  = ZCXNN*ZWY0
    PWXX(JLEN,6)  = ZWXNN*ZWY0
    PWXX(JLEN,7)  = ZWXN0*ZWY1
    PWXX(JLEN,8)  = ZWXN3*ZWY1
    PWXX(JLEN,9)  = ZWXS0*ZWY2
    PWXX(JLEN,10) = ZWXS3*ZWY2
    PWXX(JLEN,11) = ZCXSS*ZWY3
    PWXX(JLEN,12) = ZWXSS*ZWY3

  ENDDO

ENDIF

!     ---------------------------------------------------------------------

RETURN
END SUBROUTINE SUEHOW2
