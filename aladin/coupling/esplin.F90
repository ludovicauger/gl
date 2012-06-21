SUBROUTINE ESPLIN(KDLUN,KDLON,KDGUN,KDGL,KDLUX,KDGUX,KSTART,&
  &KDLSM,KDGSA,KDGEN,KNUBI,PWORK,PALFA,LDBIX,LDBIY)


!   purpose  :
!   --------
!     Make spline extension.

!    *CALL* *ESPLIN(KDLUN,KDLON,KDGUN,KDGL,KDLUX,KDGUX,KSTART,KDLSM,
!    S  KDGSA,KDGEN,KNUBI,PWORK,PALFA,LDBIX,LDBIY)

!      externals :
!      ----------
!             None

!      explicit arguments :
!      ------------------
!     KDLUN : lower bound for the x (or longitude) dimension
!             of the gridpoint array
!     KDLON : upper bound for the x (or longitude) dimension
!             of the gridpoint array on C U I U E
!     KDGUN : lower bound for the y (or latitude) dimension
!             of the gridpoint array
!     KDGL : upper bound for the y (or latitude) dimension
!             of the gridpoint array on C U I U E
!     KDLUX : upper bound for the x (or longitude) dimension
!             of  C U I.
!     KDGUX : upper bound for the y (or latitude) dimension
!             of  C U I.
!     KSTART : first dimension in x direction of g-p array
!     KDLSM  : last dimension in x direction of g-p array
!     KDGSA  : first dimension in y of g-p array
!     KDGEN  :  last dimension in y of g-p array
!     KNUBI  : number of levels to biperiodicise
!     PWORK : gridpoint array on C U I U E.
!     PALFA : boundary condition of a spline:
!             = 0. ... natural spline
!             = 1. ... boundary condition computed differentially
!                      (additional option)
!     LDBIX : .TRUE. biperiodicisation in x  ( and vice versa )
!     LDBIY : .TRUE. biperiodicisation in y  ( and vice versa )

!      references :
!      ----------

!      author :
!      ------
!          Michal Batka and Radmila Bubnova ( B & B )
!      modification :
!      Checked 95-06-04 :  F90-LD
!      J.Vivoda 03-2002 2D model fix
!      -----------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGEN
INTEGER_M :: KDGL
INTEGER_M :: KDGSA
INTEGER_M :: KDGUN
INTEGER_M :: KDGUX
INTEGER_M :: KDLON
INTEGER_M :: KDLSM
INTEGER_M :: KDLUN
INTEGER_M :: KDLUX
INTEGER_M :: KNUBI
INTEGER_M :: KSTART

!     DUMMY LOGICAL SCALARS
LOGICAL LDBIX, LLBIX
LOGICAL LDBIY, LLBIY

!     DUMMY REAL SCALARS
REAL_B :: PALFA



!      arrays :
!     --------
REAL_B :: PWORK(KSTART:KDLSM,KNUBI,KDGSA:KDGEN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IENDX, IENDY, JFL, JLAT, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZB, ZC, ZD, ZEPSA, ZEPSB, ZJ, ZK, ZKP1,&
          &ZLAM, ZLAMB, ZM1, ZM2, ZMM, ZNY



!     local arrays :
!     ------------

!*         1. Spline   Extension.
!             -------------------

LLBIX=LDBIX
LLBIY=LDBIY

IF( KDLUN==1.AND.KDLUX==1 ) LLBIX=.FALSE.
IF( KDGUN==1.AND.KDGUX==1 ) LLBIY=.FALSE.

IENDX = KDGUX
IENDY = KDLON
IF(LLBIX.AND.(.NOT.LLBIY)) THEN
  IENDY = KDLUN - 1
ELSEIF((.NOT.LLBIX).AND.LLBIY) THEN
  IENDX = KDGUN - 1
  IENDY = KDLUX
ELSEIF((.NOT.LLBIX).AND.(.NOT.LLBIY)) THEN
  RETURN
ENDIF

DO JFL = 1, KNUBI

  ZK    = REAL(KDLON-KDLUX+1,JPRB)
  ZKP1  = ZK + _ONE_
  ZLAMB = ZK/ZKP1
  ZNY   = PALFA/ZKP1

  DO JLAT=KDGUN,IENDX

    ZEPSA = ((PWORK(KDLUN,JFL,JLAT)-PWORK(KDLUX,JFL,JLAT))/ZK -&
     &PWORK(KDLUX,JFL,JLAT)+PWORK(KDLUX-1,JFL,JLAT))*6._JPRB/ZKP1 -&
     &ZNY*(PWORK(KDLUX,JFL,JLAT)-_TWO_* PWORK(KDLUX-1,JFL,JLAT)+&
     &PWORK(KDLUX-2,JFL,JLAT))

    ZEPSB = (PWORK(KDLUN+1,JFL,JLAT)-PWORK(KDLUN,JFL,JLAT) -&
     &(PWORK(KDLUN,JFL,JLAT)-PWORK(KDLUX,JFL,JLAT))/ZK)*6._JPRB/ZKP1-&
     &ZNY*(PWORK(KDLUN+2,JFL,JLAT)-_TWO_* PWORK(KDLUN+1,JFL,JLAT)+&
     &PWORK(KDLUN,JFL,JLAT))

    ZMM = 4._JPRB - ZLAMB*ZLAMB
    ZM1 = (_TWO_*ZEPSA - ZLAMB*ZEPSB)/ZMM
    ZM2 = (_TWO_*ZEPSB - ZLAMB*ZEPSA)/ZMM
    ZA  = PWORK(KDLUX,JFL,JLAT)
    ZB  = (PWORK(KDLUN,JFL,JLAT)-PWORK(KDLUX,JFL,JLAT))/ZK-&
     &(_TWO_*ZM1 + ZM2) * ZK/6._JPRB
    ZC  = _HALF_ * ZM1
    ZD  = (ZM2 - ZM1)/(6._JPRB*ZK)

    DO JLON=KDLUX+1,KDLON

      ZJ  = REAL(JLON - KDLUX,JPRB)
      PWORK(JLON,JFL,JLAT) = ZA + ZJ * (ZB + ZJ * (ZC + ZD * ZJ))
    ENDDO
  ENDDO

  ZK   = REAL(KDGL - KDGUX + 1,JPRB)
  ZKP1 = ZK + 1
  ZLAM = ZK/ZKP1
  ZNY  = PALFA/ZKP1

  DO JLON=KDLUN,IENDY

    ZEPSA = ((PWORK(JLON,JFL,KDGUN)-PWORK(JLON,JFL,KDGUX))/ZK -&
     &PWORK(JLON,JFL,KDGUX)+PWORK(JLON,JFL,KDGUX-1))*6._JPRB/ZKP1-&
     &ZNY*(PWORK(JLON,JFL,KDGUX)-_TWO_*PWORK(JLON,JFL,KDGUX-1)+&
     &PWORK(JLON,JFL,KDGUX-2))

    ZEPSB = (PWORK(JLON,JFL,KDGUN+1)-PWORK(JLON,JFL,KDGUN) -&
     &(PWORK(JLON,JFL,KDGUN)-PWORK(JLON,JFL,KDGUX))/ZK)*6._JPRB/ZKP1-&
     &ZNY*(PWORK(JLON,JFL,KDGUN+2)-_TWO_*PWORK(JLON,JFL,KDGUN+1) +&
     &PWORK(JLON,JFL,KDGUN))

    ZMM = 4._JPRB - ZLAMB*ZLAMB
    ZM1 = (_TWO_*ZEPSA - ZLAMB*ZEPSB)/ ZMM
    ZM2 = (_TWO_*ZEPSB - ZLAMB*ZEPSA)/ ZMM
    ZA  = PWORK(JLON,JFL,KDGUX)
    ZB  = (PWORK(JLON,JFL,KDGUN)-PWORK(JLON,JFL,KDGUX))/ZK - (_TWO_*&
     &ZM1 &
     &+ ZM2) * ZK/6._JPRB
    ZC  = _HALF_ * ZM1
    ZD  = (ZM2 - ZM1)/(6._JPRB*ZK)

    DO JLAT=KDGUX+1,KDGL

      ZJ = REAL(JLAT - KDGUX,JPRB)

      PWORK(JLON,JFL,JLAT) = ZA +ZJ*(ZB +ZJ*(ZC + ZJ * ZD))
    ENDDO
  ENDDO

ENDDO

RETURN
END SUBROUTINE ESPLIN



