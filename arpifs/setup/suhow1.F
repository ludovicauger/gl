      SUBROUTINE SUHOW1(LDPOLMODEL,LDPOLFPOS,KDGLG,
     &                  KDGSA,KDGEN,KFRSTLOFF,P4JP,PI,KLOEN,PLATIN,
     &                  KBINL,PLAT,PLON,KLEN,
     &                  KLA,KLON,KLONN,KLOS,KLOSS,
     &                  PDLAT,PDLO,PDLO1,PDLO2,PDLO3)

#ifdef DOC
!**** *SUHOW1* - Computes the coordinates of nearest points of an
!****            interpolation point for FULL-POS. 
!****


!     Purpose.
!     -------
!       Determines the interpolation grid for 12 points interpolations or
!       bilinear interpolations for FULL-POS fields.
!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Points number 1 to 12 are used if 12 points interpolations.
!       Points number 1 to 4 are used if bilinear interpolations.
!       - computation of the latitude and the longitude of the
!         points numbered 13, 7, 9, 15.
!       - computation of linear weights.
!       - if LDPOLMODEL is .true. and LDPOLFPOS is .false. latitudes 0 and
!         KDGLG+1 are not used for FULL-POS interpolations, 
!         a latitude jump can occur if
!         latitude 0 or KDGLG+1 is between latitude of points 5 and 6 and
!         latitude of points 11 and 12. Case LDPOLFPOS=.TRUE. and 
!         LDPOLMODEL=.FALSE. is not coded.
!       Storage of coordinates and weights.

!       For distributed memory SUHOW1 is executed locally on each processor
!       (iproca,iprocb).
!       Abbreviation DM-global means 'variable global for all processors'.
!       Abbreviation DM-local means 'variable local for each processor
!        iproca and iprocb'.

!**   Interface.
!**   ---------
!**   CALL SUHOW1(...)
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
!      P4JP      : Approximative inverse of the differences of latitudes.
!                  (DM-global).
!      PI        : Constant PI.                                 
!                  (DM-global)
!      KLOEN     : KLOEN(jglg): number of longitudes for the DM-globally 
!                  numbered latitude 'jglg'.
!                  (DM-global, but only elements KDGSA+KFRSTLOFF to 
!                  KDGEN+KFRSTLOFF are provided here).
!      PLATIN    : Gaussian/Lobatto latitudes.
!                  (DM-global, but only elements KDGSA+KFRSTLOFF to
!                  KDGEN+KFRSTLOFF are provided here).
!      KBINL     : Options for choice of interpolations:
!                  = 0 ==> 12 points interpolation
!                  = 1 ==> bilinear interpolation
!                  (DM-global).
!      PLAT      : Latitudes of output grid (in radians).
!                  (DM-local).
!      PLON      : Longitudes of output grid (in radians).
!                  (DM-local).
!      KLEN      : Length of output vector, to which data are interpolated.
!                  (DM-local).

!     OUTPUT:
!      KLA       : Latitude index of the point numbered 1
!                  (DM-local).
!      KLON      : Longitude index of the point numbered 7
!                  (DM-local).
!      KLONN     : Longitude index of the point numbered 13
!                  (DM-local).
!      KLOS      : Longitude index of the point numbered 9
!                  (DM-local).
!      KLOSS     : Longitude index of the point numbered 15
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
!          - cleaning for cy18: corrections or removal of false comments.

!--------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     INPUT:
      LOGICAL,INTENT(IN) :: LDPOLMODEL,LDPOLFPOS
      INTEGER,INTENT(IN) :: KDGLG,KDGSA,KDGEN,KFRSTLOFF
      REAL,INTENT(IN) :: P4JP,PI
      INTEGER,INTENT(IN) :: KLOEN(KDGSA+KFRSTLOFF:KDGEN+KFRSTLOFF)
      REAL,INTENT(IN) :: PLATIN(KDGSA+KFRSTLOFF:KDGEN+KFRSTLOFF)
      INTEGER,INTENT(IN) :: KBINL
      INTEGER,INTENT(IN) :: KLEN
      REAL,INTENT(IN) :: PLAT(KLEN)
      REAL,INTENT(IN) :: PLON(KLEN)

!     OUTPUT:
      INTEGER,INTENT(OUT) :: KLA(KLEN)
      INTEGER,INTENT(OUT) :: KLON(KLEN)
      INTEGER,INTENT(OUT) :: KLONN(KLEN)
      INTEGER,INTENT(OUT) :: KLOS(KLEN)
      INTEGER,INTENT(OUT) :: KLOSS(KLEN)
      REAL,INTENT(OUT) :: PDLAT(KLEN)
      REAL,INTENT(OUT) :: PDLO (KLEN)
      REAL,INTENT(OUT) :: PDLO1(KLEN)
      REAL,INTENT(OUT) :: PDLO2(KLEN)
      REAL,INTENT(OUT) :: PDLO3(KLEN)

!*    LOCAL:
      REAL ZLSDEPI(KDGSA:KDGEN)

!     ---------------------------------------------------------------------

!*       0. INITIAL SETTING.
!           ----------------

      IF((.NOT.LDPOLMODEL).AND.LDPOLFPOS) THEN
        CALL ABOR1
     &   (' SUHOW1 : LDPOLMODEL=.F. and LDPOLFPOS=.T. not coded ')
      ENDIF

      ZDEPI=2.*PI

!     Numbering of latitudes is DM-local in ZLSDEPI.
      DO JGL=KDGSA,KDGEN
        IGLGLO=JGL+KFRSTLOFF
        ZLSDEPI(JGL)=REAL(KLOEN(IGLGLO))/ZDEPI
      ENDDO

!     ---------------------------------------------------------------------

!*       1. COORDINATES.
!           ------------

      IF (LDPOLMODEL.AND.(.NOT.LDPOLFPOS)) THEN

!        Latitudes of points 5,1,3,11 are not always contiguous.
!        Values of ILA+KFRSTLOFF,ILA1+KFRSTLOFF,ILA2+KFRSTLOFF,
!         ILA3+KFRSTLOFF are never 0 or KDGLG+1.

        DO JLEN = 1,KLEN

          IZLAT =INT(P4JP*(0.5*PI-PLAT(JLEN))+0.75)-KFRSTLOFF
          IZLATG=IZLAT+KFRSTLOFF
          ILA   =IZLAT+NINT(SIGN(0.5,PLATIN(IZLATG)-PLAT(JLEN))-1.5)

!          * Latitude of point 1:
          ILA1G =ILA+1+KFRSTLOFF
!          * Substract 1 to ILA1G if ILA1G=0, no correction if ILA1G ne 0.
          ILA1G =ILA1G-MAX(0,1-ABS(ILA1G))
          ILA1  =ILA1G-KFRSTLOFF

!          * Latitude of point 3:
          ILA2G =ILA1G+1
!          * Add 1 to ILA2G if ILA2G=0 or ILA2G=KDGLG+1:
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G))
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G-(KDGLG+1)))
          ILA2  =ILA2G-KFRSTLOFF

          ZDY   =PLAT(JLEN)-PLATIN(ILA1G)
          ZDLAT =ZDY/(PLATIN(ILA2G)-PLATIN(ILA1G))
          KLA(JLEN)=ILA1
          PDLAT(JLEN)=ZDLAT

          ZLOO = MOD(PLON(JLEN),ZDEPI)

          ZLO1  =ZLOO*ZLSDEPI(ILA1)
          ILO1  =INT(ZLO1)
          ZDLO1 =ZLO1-REAL(ILO1)
          KLON(JLEN)=ILO1
          PDLO1(JLEN)=ZDLO1
          ZLO2  =ZLOO*ZLSDEPI(ILA2)
          ILO2  =INT(ZLO2)
          ZDLO2 =ZLO2-REAL(ILO2)
          KLOS(JLEN)=ILO2
          PDLO2(JLEN)=ZDLO2

          IF(KBINL.EQ.0) THEN

!             * Latitude of point 5:
            ILAG  =ILA1G-1
!             * Substract 1 to ILAG if ILAG=0:
            ILAG  =ILAG-MAX(0,1-ABS(ILAG)) 
            ILA   =ILAG-KFRSTLOFF

!             * Latitude of point 11:
            ILA3G =ILA2G+1
!             * Add 1 to ILA3G if ILA3G=KDGLG+1:
            ILA3G =ILA3G+MAX(0,1-ABS(ILA3G-(KDGLG+1)))
            ILA3  =ILA3G-KFRSTLOFF

            ZLO   =ZLOO*ZLSDEPI(ILA  )
            ILO   =INT(ZLO )
            ZDLO  =ZLO -REAL(ILO )
            KLONN(JLEN)=ILO
            PDLO(JLEN)=ZDLO
            ZLO3  =ZLOO*ZLSDEPI(ILA3)
            ILO3  =INT(ZLO3)
            ZDLO3 =ZLO3-REAL(ILO3)
            KLOSS(JLEN)=ILO3
            PDLO3(JLEN)=ZDLO3

          ENDIF

        ENDDO

      ELSE

!        Latitudes of points 5,1,3,11 are always contiguous.

        DO JLEN = 1,KLEN

          IZLAT =INT(P4JP*(0.5*PI-PLAT(JLEN))+0.75)-KFRSTLOFF
          IZLATG=IZLAT+KFRSTLOFF
          ILA   =IZLAT+NINT(SIGN(0.5,PLATIN(IZLATG)-PLAT(JLEN))-1.5)
          ILAG  =ILA+KFRSTLOFF
          ZDY   =PLAT(JLEN)-PLATIN(ILAG+1)
          ZDLAT =ZDY/(PLATIN(ILAG+2)-PLATIN(ILAG+1)) 
          KLA(JLEN)=ILA+1
          PDLAT(JLEN)=ZDLAT

          ZLOO = MOD(PLON(JLEN),ZDEPI) 

          ZLO1  =ZLOO*ZLSDEPI(ILA+1)
          ILO1  =INT(ZLO1)
          ZDLO1 =ZLO1-REAL(ILO1) 
          KLON(JLEN)=ILO1
          PDLO1(JLEN)=ZDLO1
          ZLO2  =ZLOO*ZLSDEPI(ILA+2)
          ILO2  =INT(ZLO2)
          ZDLO2 =ZLO2-REAL(ILO2)
          KLOS(JLEN)=ILO2
          PDLO2(JLEN)=ZDLO2

          IF(KBINL.EQ.0) THEN

            ZLO   =ZLOO*ZLSDEPI(ILA  )
            ILO   =INT(ZLO )
            ZDLO  =ZLO -REAL(ILO )
            KLONN(JLEN)=ILO 
            PDLO(JLEN)=ZDLO
            ZLO3  =ZLOO*ZLSDEPI(ILA+3)
            ILO3  =INT(ZLO3)
            ZDLO3 =ZLO3-REAL(ILO3)
            KLOSS(JLEN)=ILO3
            PDLO3(JLEN)=ZDLO3

          ENDIF

        ENDDO

      ENDIF

!     ---------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUHOW1


