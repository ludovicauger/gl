SUBROUTINE SUHOWLSM(KDGSA,KDGEN,KFRSTLOFF,PLATIN,KAFPB,KPKTBUF,&
                    &PTMERGL,PTSIN,PLSMIN,PTSOUT,PLSMOUT,KLSIM,&
                    &KBINL,KLEN,KLA,KL0,&
                    &PDLAT,PDLO,PDLO1,PDLO2,PDLO3,&
                    &KICLAC,PWXX)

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
!      KICLAC    : Indicator for Lake/Islands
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
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         -> dummy arguments LDPOLMODEL,LDPOLFPOS become always .false. and
!            disappear, dummy argument KDGLG becomes useless and disappears.
!        Modified 2000-03-01 by J.Boutahar new treatment of the Lakes in Fullpos
!        R. El Khatib 01-06-14 LFPLAKE => NFPLAKE
!----------------------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMFPC   , ONLY : NFPLAKE
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE


!     DUMMY:
INTEGER_M,INTENT(IN) :: KDGSA,KDGEN,KFRSTLOFF
REAL_B,INTENT(IN) :: PLATIN(KDGSA+KFRSTLOFF:KDGEN+KFRSTLOFF)
INTEGER_M,INTENT(IN) :: KAFPB,KPKTBUF
REAL_B,INTENT(IN) :: PTMERGL
REAL_B,INTENT(IN) :: PTSIN(KAFPB*KPKTBUF)
REAL_B,INTENT(IN) :: PLSMIN(KAFPB*KPKTBUF)
INTEGER_M,INTENT(IN) :: KLSIM,KBINL,KLEN
REAL_B,INTENT(IN) :: PTSOUT(KLEN)
REAL_B,INTENT(IN) :: PLSMOUT(KLEN)
INTEGER_M,INTENT(IN) :: KLA(KLEN)
INTEGER_M,INTENT(IN) :: KL0(KLEN,0:3)
INTEGER_M,INTENT(OUT) :: KICLAC(KLEN)
REAL_B,INTENT(IN) :: PDLAT(KLEN)
REAL_B,INTENT(IN) :: PDLO (KLEN)
REAL_B,INTENT(IN) :: PDLO1(KLEN)
REAL_B,INTENT(IN) :: PDLO2(KLEN)
REAL_B,INTENT(IN) :: PDLO3(KLEN)
REAL_B,INTENT(OUT) :: PWXX(KLEN,1:12)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILA1G, ILA2G, ILA3G, ILAG, IMKIN1, IMKIN10,&
             &IMKIN11, IMKIN12, IMKIN2, IMKIN3, IMKIN4, &
             &IMKIN5, IMKIN6, IMKIN7, IMKIN8, IMKIN9, IMKOUT, &
             &JLEN

REAL_B :: ZSNGLL(2) ! wrk local counter of singular points ;
REAL_B :: ZSNGLG(2) ! wrk global counter of singular points
INTEGER_M :: ISNGLG(2) ! global counter of singular points

!     LOCAL REAL SCALARS
REAL_B :: ZCXN, ZCXNN, ZCXS, ZCXSS, ZCY, ZDLAT, ZDLO,&
          &ZDLO1, ZDLO2, ZDLO3, ZDY, ZDY10, ZDY21, ZDY32, &
          &ZEPSIL, ZWLSI1, ZWLSI10, ZWLSI11, ZWLSI12, &
          &ZWLSI13, ZWLSI14, ZWLSI15, ZWLSI16, ZWLSI17, &
          &ZWLSI2, ZWLSI3, ZWLSI4, ZWLSI5, ZWLSI6, ZWLSI7, &
          &ZWLSI8, ZWLSI9, ZWXN, ZWXN0, ZWXN1, ZWXN2, &
          &ZWXN3, ZWXNN, ZWXS, ZWXS0, ZWXS1, ZWXS2, &
          &ZWXS3, ZWXSS, ZWY, ZWY0, ZWY1, ZWY2, ZWY3


!     ---------------------------------------------------------------------

!*       0. INITIAL SETTING.
!           ----------------

ZEPSIL=1.E-5_JPRB
ZSNGLL(:)=_ZERO_

!     ---------------------------------------------------------------------

!*       1. WEIGHTS FOR BILINEAR INTERPOLATION.
!           -----------------------------------

IF (KBINL == 1) THEN

  DO JLEN = 1,KLEN

!          * Preliminary initialisation of ZWLSI1 to ZWLSI4, ZWLSI14, ZWLSI15,
!            ZWLSI17.

    ZWLSI1=1._JPRB
    ZWLSI2=1._JPRB
    ZWLSI3=1._JPRB
    ZWLSI4=1._JPRB

    ZWLSI14=0._JPRB
    ZWLSI15=0._JPRB
    ZWLSI17=0._JPRB

    IF (NFPLAKE /= 0) THEN
!     Land-sea nature of surrounding points and of the target point itself :
      IMKOUT=NINT(PLSMOUT(JLEN))
      IMKIN1=NINT(PLSMIN(KL0(JLEN,1)+1))
      IMKIN2=NINT(PLSMIN(KL0(JLEN,1)+2))
      IMKIN3=NINT(PLSMIN(KL0(JLEN,2)+1))
      IMKIN4=NINT(PLSMIN(KL0(JLEN,2)+2))
      IF (IMKIN1 /= IMKOUT.AND.IMKIN2 /= IMKOUT.AND.&
       &IMKIN3 /= IMKOUT.AND.IMKIN4 /= IMKOUT) THEN
!       surrounding points and target point are not the same kind
        IF (NINT(PLSMOUT(JLEN))==0)THEN
!         A lake has been created
          KICLAC(JLEN)=1
          ZSNGLL(1)=ZSNGLL(1)+_ONE_
        ELSEIF (NINT(PLSMOUT(JLEN))==1) THEN
!         An island has been created
          KICLAC(JLEN)=2
          ZSNGLL(2)=ZSNGLL(2)+_ONE_
        ENDIF
      ELSE
!       At least one of the surrounding points is the same kind as the target point
        KICLAC(JLEN)=0
      ENDIF
    ELSE
      KICLAC(JLEN)=0
    ENDIF

!          * Modification of ZWLSI1 to ZWLSI4, ZWLSI14, ZWLSI15,
!            ZWLSI17 according to value of the land/sea/ice mask.

    IF ( KLSIM  /=  0 ) THEN

      IMKOUT=NINT(PLSMOUT(JLEN))
      IF(IMKOUT == 0)THEN
        IMKOUT=1
        IF(PTSOUT(JLEN) <= PTMERGL.AND.KLSIM == 2) IMKOUT=2
      ELSE
        IMKOUT=3
      ENDIF

      IMKIN1=NINT(PLSMIN(KL0(JLEN,1)+1))
      IF(IMKIN1 == 0)THEN
        IMKIN1=1
        IF(PTSIN(KL0(JLEN,1)+1) <= PTMERGL.AND.KLSIM == 2)IMKIN1=2
      ELSE
        IMKIN1=3
      ENDIF

      IMKIN2=NINT(PLSMIN(KL0(JLEN,1)+2))
      IF(IMKIN2 == 0)THEN
        IMKIN2=1
        IF(PTSIN(KL0(JLEN,1)+2) <= PTMERGL.AND.KLSIM == 2)IMKIN2=2
      ELSE
        IMKIN2=3
      ENDIF

      IMKIN3=NINT(PLSMIN(KL0(JLEN,2)+1))
      IF(IMKIN3 == 0)THEN
        IMKIN3=1
        IF(PTSIN(KL0(JLEN,2)+1) <= PTMERGL.AND.KLSIM == 2)IMKIN3=2
      ELSE
        IMKIN3=3
      ENDIF

      IMKIN4=NINT(PLSMIN(KL0(JLEN,2)+2))
      IF(IMKIN4 == 0)THEN
        IMKIN4=1
        IF(PTSIN(KL0(JLEN,2)+2) <= PTMERGL.AND.KLSIM == 2)IMKIN4=2
      ELSE
        IMKIN4=3
      ENDIF

      IF(IMKIN1 /= IMKOUT) ZWLSI1=_ZERO_
      IF(IMKIN2 /= IMKOUT) ZWLSI2=_ZERO_
      IF(IMKIN3 /= IMKOUT) ZWLSI3=_ZERO_
      IF(IMKIN4 /= IMKOUT) ZWLSI4=_ZERO_
!

    ENDIF

    ZWLSI14=MIN(ZWLSI1+ZWLSI2,_ONE_)
    ZWLSI15=MIN(ZWLSI3+ZWLSI4,_ONE_)
    ZWLSI17=MIN(ZWLSI14+ZWLSI15,_ONE_)

!          * Definite values for ZWLSI1 to ZWLSI4, ZWLSI14 and ZWLSI15.

    ZWLSI1=_ONE_-INT(ZWLSI14+ZEPSIL)*(_ONE_-ZWLSI1)
    ZWLSI2=_ONE_-INT(ZWLSI14+ZEPSIL)*(_ONE_-ZWLSI2)
    ZWLSI3=_ONE_-INT(ZWLSI15+ZEPSIL)*(_ONE_-ZWLSI3)
    ZWLSI4=_ONE_-INT(ZWLSI15+ZEPSIL)*(_ONE_-ZWLSI4)

    ZWLSI14=_ONE_-INT(ZWLSI17+ZEPSIL)*(_ONE_-ZWLSI14)
    ZWLSI15=_ONE_-INT(ZWLSI17+ZEPSIL)*(_ONE_-ZWLSI15)

!*         * Weights for bilinear interpolation.

    ZWY=ZWLSI15*(_ONE_+ZWLSI14*(PDLAT(JLEN)-_ONE_))
    ZCY=_ONE_-ZWY

    ZWXN=ZWLSI2*(_ONE_+ZWLSI1*(PDLO1(JLEN)-_ONE_))
    ZCXN=_ONE_-ZWXN

    ZWXS=ZWLSI4*(_ONE_+ZWLSI3*(PDLO2(JLEN)-_ONE_))
    ZCXS=_ONE_-ZWXS

    PWXX(JLEN,1)  = ZCXN*ZCY
    PWXX(JLEN,2)  = ZWXN*ZCY
    PWXX(JLEN,3)  = ZCXS*ZWY
    PWXX(JLEN,4)  = ZWXS*ZWY

  ENDDO

ENDIF

!     ---------------------------------------------------------------------

!*       2. WEIGHTS FOR 12 POINTS INTERPOLATION. 
!           ------------------------------------

IF (KBINL == 0) THEN

  DO JLEN = 1,KLEN

!          * Preliminary initialisation of ZWLSI1 to ZWLSI17.

    ZWLSI1=1._JPRB
    ZWLSI2=1._JPRB
    ZWLSI3=1._JPRB
    ZWLSI4=1._JPRB
    ZWLSI5=1._JPRB
    ZWLSI6=1._JPRB
    ZWLSI7=1._JPRB
    ZWLSI8=1._JPRB
    ZWLSI9=1._JPRB
    ZWLSI10=1._JPRB
    ZWLSI11=1._JPRB
    ZWLSI12=1._JPRB

    ZWLSI13=0._JPRB
    ZWLSI14=0._JPRB
    ZWLSI15=0._JPRB
    ZWLSI16=0._JPRB
    ZWLSI17=0._JPRB

    IF (NFPLAKE /= 0) THEN
!     Land-sea nature of surrounding points and of the target point itself :
      IMKOUT=NINT(PLSMOUT(JLEN))
      IMKIN1=NINT(PLSMIN(KL0(JLEN,1)+1))
      IMKIN2=NINT(PLSMIN(KL0(JLEN,1)+2))
      IMKIN3=NINT(PLSMIN(KL0(JLEN,2)+1))
      IMKIN4=NINT(PLSMIN(KL0(JLEN,2)+2))
      IMKIN5=NINT(PLSMIN(KL0(JLEN,0)+1))
      IMKIN6=NINT(PLSMIN(KL0(JLEN,0)+2))
      IMKIN7=NINT(PLSMIN(KL0(JLEN,1)))
      IMKIN8=NINT(PLSMIN(KL0(JLEN,1)+3))
      IMKIN9=NINT(PLSMIN(KL0(JLEN,2)))
      IMKIN10=NINT(PLSMIN(KL0(JLEN,2)+3))
      IMKIN11=NINT(PLSMIN(KL0(JLEN,3)+1))
      IMKIN12=NINT(PLSMIN(KL0(JLEN,3)+2))
      IF (IMKIN1 /= IMKOUT.AND.IMKIN2 /= IMKOUT.AND.&
       &IMKIN3 /= IMKOUT.AND.IMKIN4 /= IMKOUT.AND.&
       &IMKIN5 /= IMKOUT.AND.IMKIN6 /= IMKOUT.AND.&
       &IMKIN7 /= IMKOUT.AND.IMKIN8 /= IMKOUT.AND.&
       &IMKIN9 /= IMKOUT.AND.IMKIN10 /= IMKOUT.AND.&
       &IMKIN11 /= IMKOUT.AND.IMKIN12 /= IMKOUT) THEN
!       surrounding points and target point are not the same kind
        IF (NINT(PLSMOUT(JLEN))==0)THEN
!         A lake has been created
          KICLAC(JLEN)=1
          ZSNGLL(1)=ZSNGLL(1)+_ONE_
        ELSEIF (NINT(PLSMOUT(JLEN))==1) THEN
!         An island has been created
          KICLAC(JLEN)=2
          ZSNGLL(2)=ZSNGLL(2)+_ONE_
        ENDIF
      ELSE
!       At least one of the surrounding points is the same kind as the target point
        KICLAC(JLEN)=0
      ENDIF
    ELSE
      KICLAC(JLEN)=0
    ENDIF

!          * Modification of ZWLSI1 to ZWLSI17
!            according to value of the land/sea/ice mask.

    IF ( KLSIM  /=  0 ) THEN

      IMKOUT=NINT(PLSMOUT(JLEN))
      IF(IMKOUT == 0)THEN
        IMKOUT=1
        IF(PTSOUT(JLEN) <= PTMERGL.AND.KLSIM == 2) IMKOUT=2
      ELSE
        IMKOUT=3
      ENDIF

      IMKIN1=NINT(PLSMIN(KL0(JLEN,1)+1))
      IF(IMKIN1 == 0)THEN
        IMKIN1=1
        IF(PTSIN(KL0(JLEN,1)+1) <= PTMERGL.AND.KLSIM == 2)IMKIN1=2
      ELSE
        IMKIN1=3
      ENDIF

      IMKIN2=NINT(PLSMIN(KL0(JLEN,1)+2))
      IF(IMKIN2 == 0)THEN
        IMKIN2=1
        IF(PTSIN(KL0(JLEN,1)+2) <= PTMERGL.AND.KLSIM == 2)IMKIN2=2
      ELSE
        IMKIN2=3
      ENDIF

      IMKIN3=NINT(PLSMIN(KL0(JLEN,2)+1))
      IF(IMKIN3 == 0)THEN
        IMKIN3=1
        IF(PTSIN(KL0(JLEN,2)+1) <= PTMERGL.AND.KLSIM == 2)IMKIN3=2
      ELSE
        IMKIN3=3
      ENDIF

      IMKIN4=NINT(PLSMIN(KL0(JLEN,2)+2))
      IF(IMKIN4 == 0)THEN
        IMKIN4=1
        IF(PTSIN(KL0(JLEN,2)+2) <= PTMERGL.AND.KLSIM == 2)IMKIN4=2
      ELSE
        IMKIN4=3
      ENDIF

      IMKIN5=NINT(PLSMIN(KL0(JLEN,0)+1))
      IF(IMKIN5 == 0)THEN
        IMKIN5=1
        IF(PTSIN(KL0(JLEN,0)+1) <= PTMERGL.AND.KLSIM == 2)IMKIN5=2
      ELSE
        IMKIN5=3
      ENDIF

      IMKIN6=NINT(PLSMIN(KL0(JLEN,0)+2))
      IF(IMKIN6 == 0)THEN
        IMKIN6=1
        IF(PTSIN(KL0(JLEN,0)+2) <= PTMERGL.AND.KLSIM == 2)IMKIN6=2
      ELSE
        IMKIN6=3
      ENDIF

      IMKIN7=NINT(PLSMIN(KL0(JLEN,1)))
      IF(IMKIN7 == 0)THEN
        IMKIN7=1
        IF(PTSIN(KL0(JLEN,1)) <= PTMERGL.AND.KLSIM == 2)IMKIN7=2
      ELSE
        IMKIN7=3
      ENDIF

      IMKIN8=NINT(PLSMIN(KL0(JLEN,1)+3))
      IF(IMKIN8 == 0)THEN
        IMKIN8=1
        IF(PTSIN(KL0(JLEN,1)+3) <= PTMERGL.AND.KLSIM == 2)IMKIN8=2
      ELSE
        IMKIN8=3
      ENDIF

      IMKIN9=NINT(PLSMIN(KL0(JLEN,2)))
      IF(IMKIN9 == 0)THEN
        IMKIN9=1
        IF(PTSIN(KL0(JLEN,2)) <= PTMERGL.AND.KLSIM == 2)IMKIN9=2
      ELSE
        IMKIN9=3
      ENDIF

      IMKIN10=NINT(PLSMIN(KL0(JLEN,2)+3))
      IF(IMKIN10 == 0)THEN
        IMKIN10=1
        IF(PTSIN(KL0(JLEN,2)+3) <= PTMERGL.AND.KLSIM == 2)IMKIN10=2
      ELSE
        IMKIN10=3
      ENDIF

      IMKIN11=NINT(PLSMIN(KL0(JLEN,3)+1))
      IF(IMKIN11 == 0)THEN
        IMKIN11=1
        IF(PTSIN(KL0(JLEN,3)+1) <= PTMERGL.AND.KLSIM == 2)IMKIN11=2
      ELSE
        IMKIN11=3
      ENDIF

      IMKIN12=NINT(PLSMIN(KL0(JLEN,3)+2))
      IF(IMKIN12 == 0)THEN
        IMKIN12=1
        IF(PTSIN(KL0(JLEN,3)+2) <= PTMERGL.AND.KLSIM == 2)IMKIN12=2
      ELSE
        IMKIN12=3
      ENDIF

      IF(IMKIN1 /= IMKOUT) ZWLSI1=_ZERO_
      IF(IMKIN2 /= IMKOUT) ZWLSI2=_ZERO_
      IF(IMKIN3 /= IMKOUT) ZWLSI3=_ZERO_
      IF(IMKIN4 /= IMKOUT) ZWLSI4=_ZERO_
      IF(IMKIN5 /= IMKOUT) ZWLSI5=_ZERO_
      IF(IMKIN6 /= IMKOUT) ZWLSI6=_ZERO_
      IF(IMKIN7 /= IMKOUT) ZWLSI7=_ZERO_
      IF(IMKIN8 /= IMKOUT) ZWLSI8=_ZERO_
      IF(IMKIN9 /= IMKOUT) ZWLSI9=_ZERO_
      IF(IMKIN10 /= IMKOUT) ZWLSI10=_ZERO_
      IF(IMKIN11 /= IMKOUT) ZWLSI11=_ZERO_
      IF(IMKIN12 /= IMKOUT) ZWLSI12=_ZERO_
!

    ENDIF

    ZWLSI13=MIN(ZWLSI5+ZWLSI6,_ONE_)
    ZWLSI14=MIN(ZWLSI7+ZWLSI1+ZWLSI2+ZWLSI8,_ONE_)
    ZWLSI15=MIN(ZWLSI9+ZWLSI3+ZWLSI4+ZWLSI10,_ONE_)
    ZWLSI16=MIN(ZWLSI11+ZWLSI12,_ONE_)
    ZWLSI17=MIN(ZWLSI13+ZWLSI14+ZWLSI15+ZWLSI16,_ONE_)

!          * Definite values for ZWLSI1 to ZWLSI16.

    ZWLSI1=_ONE_-INT(ZWLSI14+ZEPSIL)*(_ONE_-ZWLSI1)
    ZWLSI2=_ONE_-INT(ZWLSI14+ZEPSIL)*(_ONE_-ZWLSI2)
    ZWLSI3=_ONE_-INT(ZWLSI15+ZEPSIL)*(_ONE_-ZWLSI3)
    ZWLSI4=_ONE_-INT(ZWLSI15+ZEPSIL)*(_ONE_-ZWLSI4)
    ZWLSI5=_ONE_-INT(ZWLSI13+ZEPSIL)*(_ONE_-ZWLSI5)
    ZWLSI6=_ONE_-INT(ZWLSI13+ZEPSIL)*(_ONE_-ZWLSI6)
    ZWLSI7=_ONE_-INT(ZWLSI14+ZEPSIL)*(_ONE_-ZWLSI7)
    ZWLSI8=_ONE_-INT(ZWLSI14+ZEPSIL)*(_ONE_-ZWLSI8)
    ZWLSI9=_ONE_-INT(ZWLSI15+ZEPSIL)*(_ONE_-ZWLSI9)
    ZWLSI10=_ONE_-INT(ZWLSI15+ZEPSIL)*(_ONE_-ZWLSI10)
    ZWLSI11=_ONE_-INT(ZWLSI16+ZEPSIL)*(_ONE_-ZWLSI11)
    ZWLSI12=_ONE_-INT(ZWLSI16+ZEPSIL)*(_ONE_-ZWLSI12)

    ZWLSI13=_ONE_-INT(ZWLSI17+ZEPSIL)*(_ONE_-ZWLSI13)
    ZWLSI14=_ONE_-INT(ZWLSI17+ZEPSIL)*(_ONE_-ZWLSI14)
    ZWLSI15=_ONE_-INT(ZWLSI17+ZEPSIL)*(_ONE_-ZWLSI15)
    ZWLSI16=_ONE_-INT(ZWLSI17+ZEPSIL)*(_ONE_-ZWLSI16)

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
    ZWXN3 = ZWLSI8*((_ONE_+ZWLSI7*ZDLO1)*(_ONE_+ZWLSI1*(ZDLO1-_ONE_))&
     &*(_ONE_+ZWLSI2*(ZDLO1-_TWO_)))/((_ONE_+_TWO_*ZWLSI7)*(_ONE_+ZWLSI1))
    ZWXN2 = ZWLSI2*((_ONE_+ZWLSI7*ZDLO1)*(_ONE_+ZWLSI1*(ZDLO1-_ONE_))&
     &*(_ONE_+ZWLSI8*(ZDLO1-3._JPRB)))/((_ONE_+ZWLSI7)*(_ONE_-_TWO_*ZWLSI8))
    ZWXN1 = ZWLSI1*((_ONE_+ZWLSI7*ZDLO1)*(_ONE_+ZWLSI2*(ZDLO1-_TWO_))&
     &*(_ONE_+ZWLSI8*(ZDLO1-3._JPRB)))/((_ONE_-_TWO_*ZWLSI2)*(_ONE_-3._JPRB* &
      &ZWLSI8))
    ZWXN0 = _ONE_-ZWXN1-ZWXN2-ZWXN3

!*           -- L - polynom in x- direction; southern parallel

    ZDLO2 = PDLO2(JLEN)
    ZWXS3 = ZWLSI10*((_ONE_+ZWLSI9*ZDLO2)*(_ONE_+ZWLSI3*(ZDLO2-_ONE_))&
     &*(_ONE_+ZWLSI4*(ZDLO2-_TWO_)))/((_ONE_+_TWO_*ZWLSI9)*(_ONE_+ZWLSI3))
    ZWXS2 = ZWLSI4*((_ONE_+ZWLSI9*ZDLO2)*(_ONE_+ZWLSI3*(ZDLO2-_ONE_))&
     &*(_ONE_+ZWLSI10*(ZDLO2-3._JPRB)))/((_ONE_+ZWLSI9)*(_ONE_-_TWO_*ZWLSI10))
    ZWXS1 = ZWLSI3*((_ONE_+ZWLSI9*ZDLO2)*(_ONE_+ZWLSI4*(ZDLO2-_TWO_))&
     &*(_ONE_+ZWLSI10*(ZDLO2-3._JPRB)))/((_ONE_-_TWO_*ZWLSI4)*(_ONE_-3._JPRB &
     &*ZWLSI10))
    ZWXS0 = _ONE_-ZWXS1-ZWXS2-ZWXS3

!*           -- L - polynom in y- direction

    ZWY3 = ZWLSI16*((_ONE_+ZWLSI13*(ZDY+ZDY10-_ONE_))*(_ONE_+ZWLSI14*(ZDY &
     &-_ONE_))*(_ONE_+ZWLSI15*(ZDY-ZDY21-_ONE_)))/((_ONE_+ZWLSI13*(ZDY10 &
     &+ZDY21+ZDY32-_ONE_))*(_ONE_+ZWLSI14*(ZDY21+ZDY32-_ONE_))*(_ONE_ &
     &+ZWLSI15*(ZDY32-_ONE_)))

    ZWY2 = ZWLSI15*((_ONE_+ZWLSI13*(ZDY+ZDY10-_ONE_))*(_ONE_+ZWLSI14*(ZDY &
     &-_ONE_))*(_ONE_+ZWLSI16*(ZDY-ZDY21-ZDY32-_ONE_)))/((_ONE_+ZWLSI13 &
     &*(ZDY10+ZDY21-_ONE_))*(_ONE_+ZWLSI14*(ZDY21-_ONE_))*(_ONE_+ZWLSI16 &
     &*(-ZDY32-_ONE_)))

    ZWY1 = ZWLSI14*((_ONE_+ZWLSI13*(ZDY+ZDY10-_ONE_))*(_ONE_+ZWLSI15*(ZDY &
     &-ZDY21-_ONE_))*(_ONE_+ZWLSI16*(ZDY-ZDY21-ZDY32-_ONE_)))/((_ONE_ &
     &+ZWLSI13*(ZDY10-_ONE_))*(_ONE_+ZWLSI15*(-ZDY21-_ONE_))*(_ONE_ &
     &+ZWLSI16*(-ZDY21-ZDY32-_ONE_)))

    ZWY0 = _ONE_-ZWY1-ZWY2-ZWY3

!*           -- linear parts for extreme rows

    ZDLO = PDLO(JLEN)
    ZWXNN=ZWLSI6*(_ONE_+ZWLSI5*(ZDLO-_ONE_))
    ZCXNN=_ONE_-ZWXNN

    ZDLO3=PDLO3(JLEN)
    ZWXSS=ZWLSI12*(_ONE_+ZWLSI11*(ZDLO3-_ONE_))
    ZCXSS=_ONE_-ZWXSS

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

CALL GATHERSUM(ZSNGLL,ZSNGLG,2)
ISNGLG(1)=INT(ZSNGLG(1),KIND=JPIM)
ISNGLG(2)=INT(ZSNGLG(2),KIND=JPIM)
WRITE(UNIT=NULOUT,FMT='('' SINGULAR POINTS FOR HORIZONTAL INTERPOLATIONS : '',&
 &I4, '' ISOLATED LAKE(S) + '',I4,'' ISOLATED ISLAND(S)'')') ISNGLG

!     ---------------------------------------------------------------------

RETURN
END SUBROUTINE SUHOWLSM
