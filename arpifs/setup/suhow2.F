      SUBROUTINE SUHOW2(LDPOLMODEL,LDPOLFPOS,KDGLG,
     &                  KDGSA,KDGEN,KFRSTLOFF,PLATIN,
     &                  KBINL,KLEN,KLA,
     &                  PDLAT,PDLO,PDLO1,PDLO2,PDLO3,
     &                  PWXX)

#ifdef DOC
!**** *SUHOW2* - Compute the weights of nearest points.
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
!       If LDPOLMODEL is .true. and LDPOLFPOS is .false. latitudes 0 and
!         KDGLG+1 are not used for FULL-POS interpolations,
!         a latitude jump can occur if
!         latitude 0 or KDGLG+1 is between latitude of points 5 and 6 and
!         latitude of points 11 and 12. Case LDPOLFPOS=.TRUE. and
!         LDPOLMODEL=.FALSE. is not coded.
!       Storage of weights.

!       For distributed memory SUHOW2 is executed locally on each processor
!       (iproca,iprocb).
!       Abbreviation DM-global means 'variable global for all processors'.
!       Abbreviation DM-local means 'variable local for each processor
!        iproca and iprocb'.

!**   Interface.
!**   ---------
!**   CALL SUHOW2(...)
!**
!        Explicit arguments :
!        --------------------

!     INPUT:
!      LDPOLMODEL: Use of points at the poles in the model integration.
!                  (DM-global).
!      LDPOLFPOS : Use of points at the poles in FULL-POS interpolations.
!                  (DM-global).
!      KDGLG     : Global numbering of latitudes is between 1 and KDGLG,
!                  poles are latitudes 0 and KDGLG+1 if LDPOLMODEL=.TRUE..
!                  (DM-global).
!      KDGSA     : Lower DM-locally numbered latitude 'jgl' involved.
!                  (DM-local).
!      KDGEN     : Upper DM-locally numbered latitude 'jgl' involved.
!                  (DM-local).
!      KFRSTLOFF : Difference 'DM-global numbering of latitudes' -
!                  'DM-local numbering of latitudes'
!                  KFRSTLOFF=0 if not distributed memory.
!                  (DM-local).
!      PLATIN    : Gaussian/Lobatto latitudes.
!                  (DM-global, but only elements KDGSA+KFRSTLOFF to
!                  KDGEN+KFRSTLOFF are provided here).
!      KBINL     : Options for choice of interpolations:
!                  = 0 ==> 12 points interpolation
!                  = 1 ==> bilinear interpolation
!                  (DM-global).
!      KLEN      : Length of output vector, to which data are interpolated.
!                  (DM-local). 
!      KLA       : Latitude index of the point numbered 1
!                  (DM-local).
!      PDLAT     : Meridian linear weight.
!                  (DM-local).
!      PDLO      : Zonal linear weight for the latitude of the point numbered 5.
!                  (DM-local).
!      PDLO1     : Zonal linear weight for the latitude of the point numbered 1.
!                  (DM-local).
!      PDLO2     : Zonal linear weight for the latitude of the point numbered 3.
!                  (DM-local).
!      PDLO3     : Zonal linear weight for the latitude of the point numbered 
!                  11.
!                  (DM-local).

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
!     Author : K. YESSAD after routines SUHOW and LASCAW.
!     Date   : MARCH 1997.

!     Modifications
!     -------------
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.

!--------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KDGSA,KDGEN,KFRSTLOFF,KBINL,KLEN
      LOGICAL,INTENT(IN) :: LDPOLMODEL,LDPOLFPOS
      INTEGER,INTENT(IN) :: KDGLG
      REAL,INTENT(IN) :: PLATIN(KDGSA+KFRSTLOFF:KDGEN+KFRSTLOFF)
      INTEGER,INTENT(IN) :: KLA(KLEN)
      REAL,INTENT(IN) :: PDLAT(KLEN)
      REAL,INTENT(IN) :: PDLO (KLEN)
      REAL,INTENT(IN) :: PDLO1(KLEN)
      REAL,INTENT(IN) :: PDLO2(KLEN)
      REAL,INTENT(IN) :: PDLO3(KLEN)
      REAL,INTENT(OUT) :: PWXX(KLEN,1:12)

!     ---------------------------------------------------------------------

!*       0. MISCELLANEOUS.
!           --------------

      IF((.NOT.LDPOLMODEL).AND.LDPOLFPOS) THEN
        CALL ABOR1
     &   (' SUHOW2 : LDPOLMODEL=.F. and LDPOLFPOS=.T. not coded ')
      ENDIF

      LLCONTIG=.NOT.(LDPOLMODEL.AND.(.NOT.LDPOLFPOS))

!     ---------------------------------------------------------------------

!*       1. WEIGHTS FOR BILINEAR INTERPOLATION.
!           -----------------------------------

      IF (KBINL.EQ.1) THEN

        DO JLEN = 1,KLEN

          ZWY=PDLAT(JLEN)
          ZCY=1.-PDLAT(JLEN)

          ZWXN=PDLO1(JLEN)
          ZCXN=1.-PDLO1(JLEN)

          ZWXS=PDLO2(JLEN)
          ZCXS=1.-PDLO2(JLEN)

          PWXX(JLEN,1) = ZCXN*ZCY
          PWXX(JLEN,2) = ZWXN*ZCY
          PWXX(JLEN,3) = ZCXS*ZWY
          PWXX(JLEN,4) = ZWXS*ZWY

        ENDDO

      ENDIF

!     ---------------------------------------------------------------------

!*       2. WEIGHTS FOR 12 POINTS INTERPOLATION. 
!           ------------------------------------

      IF ((KBINL.EQ.0).AND.(.NOT.LLCONTIG)) THEN

!        Latitudes of points 5,1,3,11 are not always contiguous,
!        their DM-global number is never 0 or KDGLG+1.
!        PDLAT,KLA,PDLO,PDLO1,PDLO2,PDLO3 are already corrected.

        DO JLEN = 1,KLEN

!          * Latitude of point 1:
          ILA1G=KLA(JLEN)+KFRSTLOFF

!          * Latitude of point 3:
          ILA2G =ILA1G+1
!          * Add 1 to ILA2G if ILA2G=0 or ILA2G=KDGLG+1:
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G))
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G-(KDGLG+1)))

!          * Latitude of point 5:
          ILAG  =ILA1G-1
!          * Substract 1 to ILAG if ILAG=0:
          ILAG  =ILAG-MAX(0,1-ABS(ILAG))

!          * Latitude of point 11:
          ILA3G =ILA2G+1
!          * Add 1 to ILA3G if ILA3G=KDGLG+1:
          ILA3G =ILA3G+MAX(0,1-ABS(ILA3G-(KDGLG+1)))

          ZDLAT = PDLAT(JLEN)
          ZDY   = ZDLAT*(PLATIN(ILA2G)-PLATIN(ILA1G))
          ZDY10 = PLATIN(ILA1G)-PLATIN(ILAG)
          ZDY21 = PLATIN(ILA2G)-PLATIN(ILA1G)
          ZDY32 = PLATIN(ILA3G)-PLATIN(ILA2G)

!*         -- L - polynom in x- direction; northern parallel

          ZDLO1 = PDLO1(JLEN)
          ZWXN3 = ((1.+ZDLO1)*(ZDLO1)*(ZDLO1-1.))/6.
          ZWXN2 = - ((1.+ZDLO1)*(ZDLO1)*(ZDLO1-2.))/2.
          ZWXN1 = ((1.+ZDLO1)*(ZDLO1-1.)*(ZDLO1-2.))/2.
          ZWXN0 = 1.-ZWXN1-ZWXN2-ZWXN3

!*         -- L - polynom in x- direction; southern parallel

          ZDLO2 = PDLO2(JLEN)
          ZWXS3 = ((1.+ZDLO2)*(ZDLO2)*(ZDLO2-1.))/6.
          ZWXS2 = - ((1.+ZDLO2)*(ZDLO2)*(ZDLO2-2.))/2.
          ZWXS1 = ((1.+ZDLO2)*(ZDLO2-1.)*(ZDLO2-2.))/2.
          ZWXS0 = 1.-ZWXS1-ZWXS2-ZWXS3

!*         -- L - polynom in y- direction

          ZWY3 = ((ZDY+ZDY10)*(ZDY)*(ZDY-ZDY21))
     &     /((ZDY10+ZDY21+ZDY32)*(ZDY21+ZDY32)*(ZDY32))
          ZWY2 = ((ZDY+ZDY10)*(ZDY)*(ZDY-ZDY21-ZDY32))
     &     /((ZDY10+ZDY21)*(ZDY21)*(-ZDY32))
          ZWY1 = ((ZDY+ZDY10)*(ZDY-ZDY21)*(ZDY-ZDY21-ZDY32))
     &     /((ZDY10)*(-ZDY21)*(-ZDY21-ZDY32))
          ZWY0 = 1.-ZWY1-ZWY2-ZWY3

!*         -- linear parts for extreme rows

          ZWXNN=PDLO(JLEN)
          ZCXNN=1.-PDLO(JLEN)

          ZWXSS=PDLO3(JLEN)
          ZCXSS=1.-PDLO3(JLEN)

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

      IF ((KBINL.EQ.0).AND.LLCONTIG) THEN

!        Latitudes of points 5,1,3,11 are always contiguous.

        DO JLEN = 1,KLEN

          ILA1G=KLA(JLEN)+KFRSTLOFF
          ILAG =ILA1G-1
          ILA2G=ILA1G+1
          ILA3G=ILA1G+2

          ZDLAT = PDLAT(JLEN)
          ZDY   = ZDLAT*(PLATIN(ILA2G)-PLATIN(ILA1G))
          ZDY10 = PLATIN(ILA1G)-PLATIN(ILAG)
          ZDY21 = PLATIN(ILA2G)-PLATIN(ILA1G)
          ZDY32 = PLATIN(ILA3G)-PLATIN(ILA2G)

!*         -- L - polynom in x- direction; northern parallel

          ZDLO1 = PDLO1(JLEN)
          ZWXN3 = ((1.+ZDLO1)*(ZDLO1)*(ZDLO1-1.))/6.
          ZWXN2 = - ((1.+ZDLO1)*(ZDLO1)*(ZDLO1-2.))/2.
          ZWXN1 = ((1.+ZDLO1)*(ZDLO1-1.)*(ZDLO1-2.))/2.
          ZWXN0 = 1.-ZWXN1-ZWXN2-ZWXN3

!*         -- L - polynom in x- direction; southern parallel

          ZDLO2 = PDLO2(JLEN)
          ZWXS3 = ((1.+ZDLO2)*(ZDLO2)*(ZDLO2-1.))/6.
          ZWXS2 = - ((1.+ZDLO2)*(ZDLO2)*(ZDLO2-2.))/2.
          ZWXS1 = ((1.+ZDLO2)*(ZDLO2-1.)*(ZDLO2-2.))/2.
          ZWXS0 = 1.-ZWXS1-ZWXS2-ZWXS3

!*         -- L - polynom in y- direction

          ZWY3 = ((ZDY+ZDY10)*(ZDY)*(ZDY-ZDY21))
     &     /((ZDY10+ZDY21+ZDY32)*(ZDY21+ZDY32)*(ZDY32))
          ZWY2 = ((ZDY+ZDY10)*(ZDY)*(ZDY-ZDY21-ZDY32))
     &     /((ZDY10+ZDY21)*(ZDY21)*(-ZDY32))
          ZWY1 = ((ZDY+ZDY10)*(ZDY-ZDY21)*(ZDY-ZDY21-ZDY32))
     &     /((ZDY10)*(-ZDY21)*(-ZDY21-ZDY32))
          ZWY0 = 1.-ZWY1-ZWY2-ZWY3

!*         -- linear parts for extreme rows

          ZWXNN=PDLO(JLEN)
          ZCXNN=1.-PDLO(JLEN)

          ZWXSS=PDLO3(JLEN)
          ZCXSS=1.-PDLO3(JLEN)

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
      END SUBROUTINE SUHOW2


