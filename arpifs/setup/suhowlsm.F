      SUBROUTINE SUHOWLSM(LDPOLMODEL,LDPOLFPOS,KDGLG,
     &                    KDGSA,KDGEN,KFRSTLOFF,PLATIN,KAFPB,KPKTBUF,
     &                    PTMERGL,PTSIN,PLSMIN,PTSOUT,PLSMOUT,KLSIM,
     &                    KBINL,KLEN,KLA,KL0,
     &                    PDLAT,PDLO,PDLO1,PDLO2,PDLO3,
     &                    PWXX)

#ifdef DOC
!**** *SUHOWLSM* - Compute the weights of nearest points.
!****
!****            Possibility to use the land/sea/ice mask


!     Purpose.
!     -------
!       Determines the weights for 12 points interpolations or
!       bilinear interpolations for FULL-POS fields.
!       Same as SUHOW2 but possibility of using the land/sea/ice mask.
!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Points number 1 to 12 are used if 12 points interpolations.
!       Points number 1 to 4 are used if bilinear interpolations.
!       - computation of weights.
!       - if LDPOLMODEL is .true. and LDPOLFPOS is .false. latitudes 0 and
!         KDGLG+1 are not used for FULL-POS interpolations,
!         a latitude jump can occur if
!         latitude 0 or KDGLG+1 is between latitude of points 5 and 6 and
!         latitude of points 11 and 12. Case LDPOLFPOS=.TRUE. and
!         LDPOLMODEL=.FALSE. is not coded.
!       Storage of coordinates and weights.

!       For distributed memory SUHOWLSM is executed locally on each processor
!       (iproca,iprocb).
!       Abbreviation DM-global means 'variable global for all processors'.
!       Abbreviation DM-local means 'variable local for each processor
!        iproca and iprocb'.

!**   Interface.
!**   ---------
!**   CALL SUHOWLSM(...)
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
!      KAFPB     : horizontal dimension of a field in the buffer.
!                  (DM-local).
!      KPKTBUF   : number of packets in buffer
!                  (necessary equal to 1 if distributed memory).
!                  (DM-global).
!      PTMERGL   : Melting temperature of floating ice.
!                  (DM-global).
!      PTSIN     : Interpolation buffer containing surface temperature.
!                  (DM-local).
!      PLSMIN    : Interpolation buffer containing land/sea mask.
!                  (DM-local).
!      PTSOUT    : Interpolated surface temperature.
!                  (DM-local).
!      PLSMOUT   : Interpolated surface land/sea mask.
!                  (DM-local).
!      KLSIM     : Options of land/sea/ice mask:
!                  = 0 ==> no use of l/s/i mask
!                  = 1 ==> use of l/s mask
!                  = 2 ==> use of l/s/i mask
!                  (DM-global). 
!      KBINL     : Options for choice of interpolations:
!                  = 0 ==> 12 points interpolation
!                  = 1 ==> bilinear interpolation
!                  (DM-global).
!      KLEN      : Length of output vector, to which data are interpolated.
!                  (DM-local). 
!      KLA       : Latitude index of the point numbered 1
!                  (DM-local).
!      KL0       : index of the four western point (numbered 13, 7, 9, 15)
!                  of the 16 points interpolation grid.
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
!        Called by SUWFPBUF.

!     Reference.
!     ----------


!     Author.
!     -------
!     Author : K. YESSAD after routine SUHOW.
!     Date   : MARCH 1997

!     Modifications
!     -------------
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections or removal of false comments.

!--------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     DUMMY:
      LOGICAL,INTENT(IN) :: LDPOLMODEL,LDPOLFPOS
      INTEGER,INTENT(IN) :: KDGLG
      INTEGER,INTENT(IN) :: KDGSA,KDGEN,KFRSTLOFF
      REAL,INTENT(IN) :: PLATIN(KDGSA+KFRSTLOFF:KDGEN+KFRSTLOFF)
      INTEGER,INTENT(IN) :: KAFPB,KPKTBUF
      REAL,INTENT(IN) :: PTMERGL
      REAL,INTENT(IN) :: PTSIN(KAFPB*KPKTBUF)
      REAL,INTENT(IN) :: PLSMIN(KAFPB*KPKTBUF)
      REAL,INTENT(IN) :: PTSOUT(KLEN)
      REAL,INTENT(IN) :: PLSMOUT(KLEN)
      INTEGER,INTENT(IN) :: KLSIM,KBINL,KLEN
      INTEGER,INTENT(IN) :: KLA(KLEN)
      INTEGER,INTENT(IN) :: KL0(KLEN,0:3)
      REAL,INTENT(IN) :: PDLAT(KLEN)
      REAL,INTENT(IN) :: PDLO (KLEN)
      REAL,INTENT(IN) :: PDLO1(KLEN)
      REAL,INTENT(IN) :: PDLO2(KLEN)
      REAL,INTENT(IN) :: PDLO3(KLEN)
      REAL,INTENT(OUT) :: PWXX(KLEN,1:12)

!     ---------------------------------------------------------------------

!*       0. INITIAL SETTING.
!           ----------------

      IF((.NOT.LDPOLMODEL).AND.LDPOLFPOS) THEN
        CALL ABOR1
     &   (' SUHOWLSM : LDPOLMODEL=.F. and LDPOLFPOS=.T. not coded ')
      ENDIF

      LLCONTIG=.NOT.(LDPOLMODEL.AND.(.NOT.LDPOLFPOS))

      ZEPSIL=1.E-5

!     ---------------------------------------------------------------------

!*       1. WEIGHTS FOR BILINEAR INTERPOLATION.
!           -----------------------------------

      IF (KBINL.EQ.1) THEN

        DO JLEN = 1,KLEN

!          * Preliminary initialisation of ZWLSI1 to ZWLSI4, ZWLSI14, ZWLSI15,
!            ZWLSI17.

          ZWLSI1=1.
          ZWLSI2=1.
          ZWLSI3=1.
          ZWLSI4=1.

          ZWLSI14=0.
          ZWLSI15=0.
          ZWLSI17=0.

!          * Modification of ZWLSI1 to ZWLSI4, ZWLSI14, ZWLSI15,
!            ZWLSI17 according to value of the land/sea/ice mask.

          IF ( KLSIM .NE. 0 ) THEN

            IMKOUT=NINT(PLSMOUT(JLEN))
            IF(IMKOUT.EQ.0)THEN
              IMKOUT=1
              IF(PTSOUT(JLEN).LE.PTMERGL.AND.KLSIM.EQ.2) IMKOUT=2
            ELSE
              IMKOUT=3
            ENDIF

            IMKIN1=NINT(PLSMIN(KL0(JLEN,1)+1))
            IF(IMKIN1.EQ.0)THEN
              IMKIN1=1
              IF(PTSIN(KL0(JLEN,1)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN1=2
            ELSE
              IMKIN1=3
            ENDIF

            IMKIN2=NINT(PLSMIN(KL0(JLEN,1)+2))
            IF(IMKIN2.EQ.0)THEN
              IMKIN2=1
              IF(PTSIN(KL0(JLEN,1)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN2=2
            ELSE
              IMKIN2=3
            ENDIF

            IMKIN3=NINT(PLSMIN(KL0(JLEN,2)+1))
            IF(IMKIN3.EQ.0)THEN
              IMKIN3=1
              IF(PTSIN(KL0(JLEN,2)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN3=2
            ELSE
              IMKIN3=3
            ENDIF

            IMKIN4=NINT(PLSMIN(KL0(JLEN,2)+2))
            IF(IMKIN4.EQ.0)THEN
              IMKIN4=1
              IF(PTSIN(KL0(JLEN,2)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN4=2
            ELSE
              IMKIN4=3
            ENDIF

            IF(IMKIN1.NE.IMKOUT) ZWLSI1=0.
            IF(IMKIN2.NE.IMKOUT) ZWLSI2=0.
            IF(IMKIN3.NE.IMKOUT) ZWLSI3=0.
            IF(IMKIN4.NE.IMKOUT) ZWLSI4=0.

          ENDIF

          ZWLSI14=MIN(ZWLSI1+ZWLSI2,1.)
          ZWLSI15=MIN(ZWLSI3+ZWLSI4,1.)
          ZWLSI17=MIN(ZWLSI14+ZWLSI15,1.)

!          * Definite values for ZWLSI1 to ZWLSI4, ZWLSI14 and ZWLSI15.

          ZWLSI1=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI1)
          ZWLSI2=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI2)
          ZWLSI3=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI3)
          ZWLSI4=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI4)

          ZWLSI14=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI14)
          ZWLSI15=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI15)

!*         * Weights for bilinear interpolation.

          ZWY=ZWLSI15*(1.+ZWLSI14*(PDLAT(JLEN)-1.))
          ZCY=1.-ZWY

          ZWXN=ZWLSI2*(1.+ZWLSI1*(PDLO1(JLEN)-1.))
          ZCXN=1.-ZWXN

          ZWXS=ZWLSI4*(1.+ZWLSI3*(PDLO2(JLEN)-1.))
          ZCXS=1.-ZWXS

          PWXX(JLEN,1)  = ZCXN*ZCY
          PWXX(JLEN,2)  = ZWXN*ZCY
          PWXX(JLEN,3)  = ZCXS*ZWY
          PWXX(JLEN,4)  = ZWXS*ZWY

        ENDDO

      ENDIF

!     ---------------------------------------------------------------------

!*       2. WEIGHTS FOR 12 POINTS INTERPOLATION. 
!           ------------------------------------

      IF ((KBINL.EQ.0).AND.(.NOT.LLCONTIG)) THEN

!        Latitudes of points 5,1,3,11 are not always contiguous,
!        their DM-global number is never 0 or KDGLG+1.
!        PDLAT,KLA,PDLO,PDLO1,PDLO2,PDLO3,KL0 are already corrected.

        DO JLEN = 1,KLEN

!          * Preliminary initialisation of ZWLSI1 to ZWLSI17.

          ZWLSI1=1.
          ZWLSI2=1.
          ZWLSI3=1.
          ZWLSI4=1.
          ZWLSI5=1.
          ZWLSI6=1.
          ZWLSI7=1.
          ZWLSI8=1.
          ZWLSI9=1.
          ZWLSI10=1.
          ZWLSI11=1.
          ZWLSI12=1.

          ZWLSI13=0.
          ZWLSI14=0.
          ZWLSI15=0.
          ZWLSI16=0.
          ZWLSI17=0.

!          * Modification of ZWLSI1 to ZWLSI17
!            according to value of the land/sea/ice mask.

          IF ( KLSIM .NE. 0 ) THEN

            IMKOUT=NINT(PLSMOUT(JLEN))
            IF(IMKOUT.EQ.0)THEN
              IMKOUT=1
              IF(PTSOUT(JLEN).LE.PTMERGL.AND.KLSIM.EQ.2) IMKOUT=2
            ELSE
              IMKOUT=3
            ENDIF

            IMKIN1=NINT(PLSMIN(KL0(JLEN,1)+1))
            IF(IMKIN1.EQ.0)THEN
              IMKIN1=1
              IF(PTSIN(KL0(JLEN,1)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN1=2
            ELSE
              IMKIN1=3
            ENDIF

            IMKIN2=NINT(PLSMIN(KL0(JLEN,1)+2))
            IF(IMKIN2.EQ.0)THEN
              IMKIN2=1
              IF(PTSIN(KL0(JLEN,1)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN2=2
            ELSE
              IMKIN2=3
            ENDIF

            IMKIN3=NINT(PLSMIN(KL0(JLEN,2)+1))
            IF(IMKIN3.EQ.0)THEN
              IMKIN3=1
              IF(PTSIN(KL0(JLEN,2)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN3=2
            ELSE
              IMKIN3=3
            ENDIF

            IMKIN4=NINT(PLSMIN(KL0(JLEN,2)+2))
            IF(IMKIN4.EQ.0)THEN
              IMKIN4=1
              IF(PTSIN(KL0(JLEN,2)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN4=2
            ELSE
              IMKIN4=3
            ENDIF

            IMKIN5=NINT(PLSMIN(KL0(JLEN,0)+1))
            IF(IMKIN5.EQ.0)THEN
              IMKIN5=1
              IF(PTSIN(KL0(JLEN,0)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN5=2
            ELSE
              IMKIN5=3
            ENDIF

            IMKIN6=NINT(PLSMIN(KL0(JLEN,0)+2))
            IF(IMKIN6.EQ.0)THEN
              IMKIN6=1
              IF(PTSIN(KL0(JLEN,0)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN6=2
            ELSE
              IMKIN6=3
            ENDIF

            IMKIN7=NINT(PLSMIN(KL0(JLEN,1)))
            IF(IMKIN7.EQ.0)THEN
              IMKIN7=1
              IF(PTSIN(KL0(JLEN,1)).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN7=2
            ELSE
              IMKIN7=3
            ENDIF

            IMKIN8=NINT(PLSMIN(KL0(JLEN,1)+3))
            IF(IMKIN8.EQ.0)THEN
              IMKIN8=1
              IF(PTSIN(KL0(JLEN,1)+3).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN8=2
            ELSE
              IMKIN8=3
            ENDIF

            IMKIN9=NINT(PLSMIN(KL0(JLEN,2)))
            IF(IMKIN9.EQ.0)THEN
              IMKIN9=1
              IF(PTSIN(KL0(JLEN,2)).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN9=2
            ELSE
              IMKIN9=3
            ENDIF

            IMKIN10=NINT(PLSMIN(KL0(JLEN,2)+3))
            IF(IMKIN10.EQ.0)THEN
              IMKIN10=1
              IF(PTSIN(KL0(JLEN,2)+3).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN10=2
            ELSE
              IMKIN10=3
            ENDIF

            IMKIN11=NINT(PLSMIN(KL0(JLEN,3)+1))
            IF(IMKIN11.EQ.0)THEN
              IMKIN11=1
              IF(PTSIN(KL0(JLEN,3)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN11=2
            ELSE
              IMKIN11=3
            ENDIF

            IMKIN12=NINT(PLSMIN(KL0(JLEN,3)+2))
            IF(IMKIN12.EQ.0)THEN
              IMKIN12=1
              IF(PTSIN(KL0(JLEN,3)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN12=2
            ELSE
              IMKIN12=3
            ENDIF

            IF(IMKIN1.NE.IMKOUT) ZWLSI1=0.
            IF(IMKIN2.NE.IMKOUT) ZWLSI2=0.
            IF(IMKIN3.NE.IMKOUT) ZWLSI3=0.
            IF(IMKIN4.NE.IMKOUT) ZWLSI4=0.
            IF(IMKIN5.NE.IMKOUT) ZWLSI5=0.
            IF(IMKIN6.NE.IMKOUT) ZWLSI6=0.
            IF(IMKIN7.NE.IMKOUT) ZWLSI7=0.
            IF(IMKIN8.NE.IMKOUT) ZWLSI8=0.
            IF(IMKIN9.NE.IMKOUT) ZWLSI9=0.
            IF(IMKIN10.NE.IMKOUT) ZWLSI10=0.
            IF(IMKIN11.NE.IMKOUT) ZWLSI11=0.
            IF(IMKIN12.NE.IMKOUT) ZWLSI12=0.

          ENDIF

          ZWLSI13=MIN(ZWLSI5+ZWLSI6,1.)
          ZWLSI14=MIN(ZWLSI7+ZWLSI1+ZWLSI2+ZWLSI8,1.)
          ZWLSI15=MIN(ZWLSI9+ZWLSI3+ZWLSI4+ZWLSI10,1.)
          ZWLSI16=MIN(ZWLSI11+ZWLSI12,1.)
          ZWLSI17=MIN(ZWLSI13+ZWLSI14+ZWLSI15+ZWLSI16,1.)

!          * Definite values for ZWLSI1 to ZWLSI16.

          ZWLSI1=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI1)
          ZWLSI2=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI2)
          ZWLSI3=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI3)
          ZWLSI4=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI4)
          ZWLSI5=1.-INT(ZWLSI13+ZEPSIL)*(1.-ZWLSI5)
          ZWLSI6=1.-INT(ZWLSI13+ZEPSIL)*(1.-ZWLSI6)
          ZWLSI7=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI7)
          ZWLSI8=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI8)
          ZWLSI9=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI9)
          ZWLSI10=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI10)
          ZWLSI11=1.-INT(ZWLSI16+ZEPSIL)*(1.-ZWLSI11)
          ZWLSI12=1.-INT(ZWLSI16+ZEPSIL)*(1.-ZWLSI12)

          ZWLSI13=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI13)
          ZWLSI14=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI14)
          ZWLSI15=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI15)
          ZWLSI16=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI16)

!*         * Weights for 12 points interpolation.

!          ** Latitude of point 1:
          ILA1G=KLA(JLEN)+KFRSTLOFF

!          ** Latitude of point 3:
          ILA2G =ILA1G+1
!          ** Add 1 to ILA2G if ILA2G=0 or ILA2G=KDGLG+1:
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G))
          ILA2G =ILA2G+MAX(0,1-ABS(ILA2G-(KDGLG+1)))

!          ** Latitude of point 5:
          ILAG  =ILA1G-1
!          ** Substract 1 to ILAG if ILAG=0:
          ILAG  =ILAG-MAX(0,1-ABS(ILAG))

!          ** Latitude of point 11:
          ILA3G =ILA2G+1
!          ** Add 1 to ILA3G if ILA3G=KDGLG+1:
          ILA3G =ILA3G+MAX(0,1-ABS(ILA3G-(KDGLG+1)))

          ZDLAT = PDLAT(JLEN)
          ZDY   = ZDLAT*(PLATIN(ILA2G)-PLATIN(ILA1G))
          ZDY10 = PLATIN(ILA1G)-PLATIN(ILAG)
          ZDY21 = PLATIN(ILA2G)-PLATIN(ILA1G)
          ZDY32 = PLATIN(ILA3G)-PLATIN(ILA2G)

!*           -- L - polynom in x- direction; northern parallel

          ZDLO1 = PDLO1(JLEN)
          ZWXN3 = ZWLSI8*((1.+ZWLSI7*ZDLO1)*(1.+ZWLSI1*(ZDLO1-1.))
     &     *(1.+ZWLSI2*(ZDLO1-2.)))/((1.+2.*ZWLSI7)*(1.+ZWLSI1))
          ZWXN2 = ZWLSI2*((1.+ZWLSI7*ZDLO1)*(1.+ZWLSI1*(ZDLO1-1.))
     &     *(1.+ZWLSI8*(ZDLO1-3.)))/((1.+ZWLSI7)*(1.-2.*ZWLSI8))
          ZWXN1 = ZWLSI1*((1.+ZWLSI7*ZDLO1)*(1.+ZWLSI2*(ZDLO1-2.))
     &     *(1.+ZWLSI8*(ZDLO1-3.)))/((1.-2.*ZWLSI2)*(1.-3.*ZWLSI8))
          ZWXN0 = 1.-ZWXN1-ZWXN2-ZWXN3

!*           -- L - polynom in x- direction; southern parallel

          ZDLO2 = PDLO2(JLEN)
          ZWXS3 = ZWLSI10*((1.+ZWLSI9*ZDLO2)*(1.+ZWLSI3*(ZDLO2-1.))
     &     *(1.+ZWLSI4*(ZDLO2-2.)))/((1.+2.*ZWLSI9)*(1.+ZWLSI3))
          ZWXS2 = ZWLSI4*((1.+ZWLSI9*ZDLO2)*(1.+ZWLSI3*(ZDLO2-1.))
     &     *(1.+ZWLSI10*(ZDLO2-3.)))/((1.+ZWLSI9)*(1.-2.*ZWLSI10))
          ZWXS1 = ZWLSI3*((1.+ZWLSI9*ZDLO2)*(1.+ZWLSI4*(ZDLO2-2.))
     &     *(1.+ZWLSI10*(ZDLO2-3.)))/((1.-2.*ZWLSI4)*(1.-3.
     &     *ZWLSI10))
          ZWXS0 = 1.-ZWXS1-ZWXS2-ZWXS3

!*           -- L - polynom in y- direction

          ZWY3 = ZWLSI16*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI14*(ZDY
     &     -1.))*(1.+ZWLSI15*(ZDY-ZDY21-1.)))/((1.+ZWLSI13*(ZDY10
     &     +ZDY21+ZDY32-1.))*(1.+ZWLSI14*(ZDY21+ZDY32-1.))*(1.
     &     +ZWLSI15*(ZDY32-1.)))

          ZWY2 = ZWLSI15*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI14*(ZDY
     &     -1.))*(1.+ZWLSI16*(ZDY-ZDY21-ZDY32-1.)))/((1.+ZWLSI13
     &     *(ZDY10+ZDY21-1.))*(1.+ZWLSI14*(ZDY21-1.))*(1.+ZWLSI16
     &     *(-ZDY32-1.)))

          ZWY1 = ZWLSI14*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI15*(ZDY
     &     -ZDY21-1.))*(1.+ZWLSI16*(ZDY-ZDY21-ZDY32-1.)))/((1.
     &     +ZWLSI13*(ZDY10-1.))*(1.+ZWLSI15*(-ZDY21-1.))*(1.
     &     +ZWLSI16*(-ZDY21-ZDY32-1.)))

          ZWY0 = 1.-ZWY1-ZWY2-ZWY3

!*           -- linear parts for extreme rows

          ZDLO = PDLO(JLEN)
          ZWXNN=ZWLSI6*(1.+ZWLSI5*(ZDLO-1.))
          ZCXNN=1.-ZWXNN

          ZDLO3=PDLO3(JLEN)
          ZWXSS=ZWLSI12*(1.+ZWLSI11*(ZDLO3-1.))
          ZCXSS=1.-ZWXSS

!*           -- Weights for 12 points interpolation.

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

!          * Preliminary initialisation of ZWLSI1 to ZWLSI17.

          ZWLSI1=1.
          ZWLSI2=1.
          ZWLSI3=1.
          ZWLSI4=1.
          ZWLSI5=1.
          ZWLSI6=1.
          ZWLSI7=1.
          ZWLSI8=1.
          ZWLSI9=1.
          ZWLSI10=1.
          ZWLSI11=1.
          ZWLSI12=1.

          ZWLSI13=0.
          ZWLSI14=0.
          ZWLSI15=0.
          ZWLSI16=0.
          ZWLSI17=0.

!          * Modification of ZWLSI1 to ZWLSI17
!            according to value of the land/sea/ice mask.

          IF ( KLSIM .NE. 0 ) THEN

            IMKOUT=NINT(PLSMOUT(JLEN))
            IF(IMKOUT.EQ.0)THEN
              IMKOUT=1
              IF(PTSOUT(JLEN).LE.PTMERGL.AND.KLSIM.EQ.2) IMKOUT=2
            ELSE
              IMKOUT=3
            ENDIF

            IMKIN1=NINT(PLSMIN(KL0(JLEN,1)+1))
            IF(IMKIN1.EQ.0)THEN
              IMKIN1=1
              IF(PTSIN(KL0(JLEN,1)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN1=2
            ELSE
              IMKIN1=3
            ENDIF

            IMKIN2=NINT(PLSMIN(KL0(JLEN,1)+2))
            IF(IMKIN2.EQ.0)THEN
              IMKIN2=1
              IF(PTSIN(KL0(JLEN,1)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN2=2
            ELSE
              IMKIN2=3
            ENDIF

            IMKIN3=NINT(PLSMIN(KL0(JLEN,2)+1))
            IF(IMKIN3.EQ.0)THEN
              IMKIN3=1
              IF(PTSIN(KL0(JLEN,2)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN3=2
            ELSE
              IMKIN3=3
            ENDIF

            IMKIN4=NINT(PLSMIN(KL0(JLEN,2)+2))
            IF(IMKIN4.EQ.0)THEN
              IMKIN4=1
              IF(PTSIN(KL0(JLEN,2)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN4=2
            ELSE
              IMKIN4=3
            ENDIF

            IMKIN5=NINT(PLSMIN(KL0(JLEN,0)+1))
            IF(IMKIN5.EQ.0)THEN
              IMKIN5=1
              IF(PTSIN(KL0(JLEN,0)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN5=2
            ELSE
              IMKIN5=3
            ENDIF

            IMKIN6=NINT(PLSMIN(KL0(JLEN,0)+2))
            IF(IMKIN6.EQ.0)THEN
              IMKIN6=1
              IF(PTSIN(KL0(JLEN,0)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN6=2
            ELSE
              IMKIN6=3
            ENDIF

            IMKIN7=NINT(PLSMIN(KL0(JLEN,1)))
            IF(IMKIN7.EQ.0)THEN
              IMKIN7=1
              IF(PTSIN(KL0(JLEN,1)).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN7=2
            ELSE
              IMKIN7=3
            ENDIF

            IMKIN8=NINT(PLSMIN(KL0(JLEN,1)+3))
            IF(IMKIN8.EQ.0)THEN
              IMKIN8=1
              IF(PTSIN(KL0(JLEN,1)+3).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN8=2
            ELSE
              IMKIN8=3
            ENDIF

            IMKIN9=NINT(PLSMIN(KL0(JLEN,2)))
            IF(IMKIN9.EQ.0)THEN
              IMKIN9=1
              IF(PTSIN(KL0(JLEN,2)).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN9=2
            ELSE
              IMKIN9=3
            ENDIF

            IMKIN10=NINT(PLSMIN(KL0(JLEN,2)+3))
            IF(IMKIN10.EQ.0)THEN
              IMKIN10=1
              IF(PTSIN(KL0(JLEN,2)+3).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN10=2
            ELSE
              IMKIN10=3
            ENDIF

            IMKIN11=NINT(PLSMIN(KL0(JLEN,3)+1))
            IF(IMKIN11.EQ.0)THEN
              IMKIN11=1
              IF(PTSIN(KL0(JLEN,3)+1).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN11=2
            ELSE
              IMKIN11=3
            ENDIF

            IMKIN12=NINT(PLSMIN(KL0(JLEN,3)+2))
            IF(IMKIN12.EQ.0)THEN
              IMKIN12=1
              IF(PTSIN(KL0(JLEN,3)+2).LE.PTMERGL.AND.KLSIM.EQ.2)
     &         IMKIN12=2
            ELSE
              IMKIN12=3
            ENDIF

            IF(IMKIN1.NE.IMKOUT) ZWLSI1=0.
            IF(IMKIN2.NE.IMKOUT) ZWLSI2=0.
            IF(IMKIN3.NE.IMKOUT) ZWLSI3=0.
            IF(IMKIN4.NE.IMKOUT) ZWLSI4=0.
            IF(IMKIN5.NE.IMKOUT) ZWLSI5=0.
            IF(IMKIN6.NE.IMKOUT) ZWLSI6=0.
            IF(IMKIN7.NE.IMKOUT) ZWLSI7=0.
            IF(IMKIN8.NE.IMKOUT) ZWLSI8=0.
            IF(IMKIN9.NE.IMKOUT) ZWLSI9=0.
            IF(IMKIN10.NE.IMKOUT) ZWLSI10=0.
            IF(IMKIN11.NE.IMKOUT) ZWLSI11=0.
            IF(IMKIN12.NE.IMKOUT) ZWLSI12=0.

          ENDIF

          ZWLSI13=MIN(ZWLSI5+ZWLSI6,1.)
          ZWLSI14=MIN(ZWLSI7+ZWLSI1+ZWLSI2+ZWLSI8,1.)
          ZWLSI15=MIN(ZWLSI9+ZWLSI3+ZWLSI4+ZWLSI10,1.)
          ZWLSI16=MIN(ZWLSI11+ZWLSI12,1.)
          ZWLSI17=MIN(ZWLSI13+ZWLSI14+ZWLSI15+ZWLSI16,1.)

!          * Definite values for ZWLSI1 to ZWLSI16.

          ZWLSI1=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI1)
          ZWLSI2=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI2)
          ZWLSI3=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI3)
          ZWLSI4=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI4)
          ZWLSI5=1.-INT(ZWLSI13+ZEPSIL)*(1.-ZWLSI5)
          ZWLSI6=1.-INT(ZWLSI13+ZEPSIL)*(1.-ZWLSI6)
          ZWLSI7=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI7)
          ZWLSI8=1.-INT(ZWLSI14+ZEPSIL)*(1.-ZWLSI8)
          ZWLSI9=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI9)
          ZWLSI10=1.-INT(ZWLSI15+ZEPSIL)*(1.-ZWLSI10)
          ZWLSI11=1.-INT(ZWLSI16+ZEPSIL)*(1.-ZWLSI11)
          ZWLSI12=1.-INT(ZWLSI16+ZEPSIL)*(1.-ZWLSI12)

          ZWLSI13=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI13)
          ZWLSI14=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI14)
          ZWLSI15=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI15)
          ZWLSI16=1.-INT(ZWLSI17+ZEPSIL)*(1.-ZWLSI16)

!*         * Weights for 12 points interpolation.

          ILA1G=KLA(JLEN)+KFRSTLOFF
          ILAG =ILA1G-1
          ILA2G=ILA1G+1
          ILA3G=ILA1G+2

          ZDLAT = PDLAT(JLEN)
          ZDY   = ZDLAT*(PLATIN(ILA2G)-PLATIN(ILA1G))
          ZDY10 = PLATIN(ILA1G)-PLATIN(ILAG)
          ZDY21 = PLATIN(ILA2G)-PLATIN(ILA1G)
          ZDY32 = PLATIN(ILA3G)-PLATIN(ILA2G)

!*           -- L - polynom in x- direction; northern parallel

          ZDLO1 = PDLO1(JLEN)
          ZWXN3 = ZWLSI8*((1.+ZWLSI7*ZDLO1)*(1.+ZWLSI1*(ZDLO1-1.))
     &     *(1.+ZWLSI2*(ZDLO1-2.)))/((1.+2.*ZWLSI7)*(1.+ZWLSI1))
          ZWXN2 = ZWLSI2*((1.+ZWLSI7*ZDLO1)*(1.+ZWLSI1*(ZDLO1-1.))
     &     *(1.+ZWLSI8*(ZDLO1-3.)))/((1.+ZWLSI7)*(1.-2.*ZWLSI8))
          ZWXN1 = ZWLSI1*((1.+ZWLSI7*ZDLO1)*(1.+ZWLSI2*(ZDLO1-2.))
     &     *(1.+ZWLSI8*(ZDLO1-3.)))/((1.-2.*ZWLSI2)*(1.-3.*ZWLSI8))
          ZWXN0 = 1.-ZWXN1-ZWXN2-ZWXN3

!*           -- L - polynom in x- direction; southern parallel

          ZDLO2 = PDLO2(JLEN)
          ZWXS3 = ZWLSI10*((1.+ZWLSI9*ZDLO2)*(1.+ZWLSI3*(ZDLO2-1.))
     &     *(1.+ZWLSI4*(ZDLO2-2.)))/((1.+2.*ZWLSI9)*(1.+ZWLSI3))
          ZWXS2 = ZWLSI4*((1.+ZWLSI9*ZDLO2)*(1.+ZWLSI3*(ZDLO2-1.))
     &     *(1.+ZWLSI10*(ZDLO2-3.)))/((1.+ZWLSI9)*(1.-2.*ZWLSI10))
          ZWXS1 = ZWLSI3*((1.+ZWLSI9*ZDLO2)*(1.+ZWLSI4*(ZDLO2-2.))
     &     *(1.+ZWLSI10*(ZDLO2-3.)))/((1.-2.*ZWLSI4)*(1.-3.
     &     *ZWLSI10))
          ZWXS0 = 1.-ZWXS1-ZWXS2-ZWXS3

!*           -- L - polynom in y- direction

          ZWY3 = ZWLSI16*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI14*(ZDY
     &     -1.))*(1.+ZWLSI15*(ZDY-ZDY21-1.)))/((1.+ZWLSI13*(ZDY10
     &     +ZDY21+ZDY32-1.))*(1.+ZWLSI14*(ZDY21+ZDY32-1.))*(1.
     &     +ZWLSI15*(ZDY32-1.)))

          ZWY2 = ZWLSI15*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI14*(ZDY
     &     -1.))*(1.+ZWLSI16*(ZDY-ZDY21-ZDY32-1.)))/((1.+ZWLSI13
     &     *(ZDY10+ZDY21-1.))*(1.+ZWLSI14*(ZDY21-1.))*(1.+ZWLSI16
     &     *(-ZDY32-1.)))

          ZWY1 = ZWLSI14*((1.+ZWLSI13*(ZDY+ZDY10-1.))*(1.+ZWLSI15*(ZDY
     &     -ZDY21-1.))*(1.+ZWLSI16*(ZDY-ZDY21-ZDY32-1.)))/((1.
     &     +ZWLSI13*(ZDY10-1.))*(1.+ZWLSI15*(-ZDY21-1.))*(1.
     &     +ZWLSI16*(-ZDY21-ZDY32-1.)))

          ZWY0 = 1.-ZWY1-ZWY2-ZWY3

!*           -- linear parts for extreme rows

          ZDLO = PDLO(JLEN)
          ZWXNN=ZWLSI6*(1.+ZWLSI5*(ZDLO-1.))
          ZCXNN=1.-ZWXNN

          ZDLO3=PDLO3(JLEN)
          ZWXSS=ZWLSI12*(1.+ZWLSI11*(ZDLO3-1.))
          ZCXSS=1.-ZWXSS

!*           -- Weights for 12 points interpolation.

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
      END SUBROUTINE SUHOWLSM


