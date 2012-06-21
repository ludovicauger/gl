SUBROUTINE ESMOOTH(KDLUN,KDLON,KDGUN,KDGL,KDLUX,KDGUX,KSTART,&
  &KDLSM,KDGSA,KDGEN,KNUBI,PWORK,LDBIX,LDBIY)


!   purpose  :
!   --------
!     To smooth the fields over the extension zone.


!*    *CALL* *ESMOOTH(KDLUN,KDLON,KDGUN,KDGL,KDLUX,KDGUXKSTART,,KDLSM,
!    S  KDGSA,KDGEN,KNUBI,PWORK,LDBIX,LDBIY)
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
!     KDLSM  : dimension in x direction of g-p array
!     KDGSA  : first dimension index in y of g-p array
!     KDGEN  : last dimension index in y of g-p array
!     KSTART :  first dimension index in x of g-p array
!     KDLSM  :  last dimension index in x of g-p array
!     KNUBI  : number of levels to biperiodicise

!     PWORK : gridpoint array on C U I U E.

!     LDBIX  : .TRUE.: biperiodicise in x direction (and vice versa)
!     LDBIY  : .TRUE.: biperiodicise in y direction (and vice versa)

!      references :
!      ----------

!      author :
!      ------
!          Michal Batka and Radmila Bubnova ( B & B )
!      modification :
!      Checked 95-06-04 :  F90-LD
!      R. El Khatib 03-05-05 Optimizations
!      ----------------------------------------------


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
LOGICAL LDBIX
LOGICAL LDBIY



!      arrays :
!     --------
REAL_B :: PWORK(KSTART:KDLSM,KNUBI,KDGSA:KDGEN)


!     local arrays :
!     ------------

REAL_B :: ZPRAC(KDLUN-1:KDLON+1,KDGUN-1:KDGL+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENX1, IENX2, IENY1, IENY2, JFL, JLAT, JLL, JLON


!*         1. Calculation.
!             ------------

IEND = MAX(KDLON-KDLUX,KDGL-KDGUX)
IEND = (IEND+1)/2
IENX1= KDLON
IENX2= KDGL
IENY1= KDGL
IENY2= KDLON
IF(LDBIX.AND.(.NOT.LDBIY)) THEN
  IENX2 = KDGUX
  IENY1 = KDGUX
ELSEIF((.NOT.LDBIX).AND.LDBIY) THEN
  IENX1 = KDLUX
  IENY2 = KDLUX
ELSEIF((.NOT.LDBIX).AND.(.NOT.LDBIY)) THEN
  RETURN
ENDIF


DO JFL = 1, KNUBI

  DO JLL = 1, IEND

    DO JLON = KDLUX,KDLON
      DO JLAT = KDGUN,KDGL
        ZPRAC(JLON,JLAT) = PWORK(JLON,JFL,JLAT)
      ENDDO
    ENDDO

    DO JLON = KDLUX,KDLON
      ZPRAC(JLON,KDGUN-1) = PWORK(JLON,JFL,KDGL)
      ZPRAC(JLON,KDGL +1) = PWORK(JLON,JFL,KDGUN)
    ENDDO
    DO JLAT = KDGUN,KDGL
      ZPRAC(KDLON+1,JLAT) = PWORK(KDLUN,JFL,JLAT)
    ENDDO
    ZPRAC(KDLON+1,KDGUN-1) = PWORK(KDLUN,JFL,KDGL)
    ZPRAC(KDLON+1,KDGL +1) = PWORK(KDLUN,JFL,KDGUN)

    DO JLON = KDLUX + JLL,IENX1 - JLL + 1
      DO JLAT = KDGUN, IENX2
        PWORK(JLON,JFL,JLAT)=(4._JPRB*ZPRAC(JLON,JLAT)+_TWO_*(ZPRAC(JLON+&
         &1,JLAT)+&
         &ZPRAC(JLON-1,JLAT) + ZPRAC(JLON,JLAT+1) +&
         &ZPRAC(JLON,JLAT-1)) + ZPRAC(JLON+1,JLAT+1) +&
         &ZPRAC(JLON-1,JLAT+1) + ZPRAC(JLON+1,JLAT-1)+&
         &ZPRAC(JLON-1,JLAT-1))/16._JPRB
      ENDDO
    ENDDO

    DO JLAT = KDGUX,KDGL
      DO JLON = KDLUN,KDLON
        ZPRAC(JLON,JLAT) = PWORK(JLON,JFL,JLAT)
      ENDDO
    ENDDO

    DO JLAT = KDGUX,KDGL
      ZPRAC(KDLUN-1,JLAT) = PWORK(KDLON,JFL,JLAT)
      ZPRAC(KDLON+1,JLAT) = PWORK(KDLUN,JFL,JLAT)
    ENDDO
    DO JLON = KDLUN,KDLON
      ZPRAC(JLON,KDGL +1) = PWORK(JLON,JFL,KDGUN)
    ENDDO
    ZPRAC(KDLUN-1,KDGL +1) = PWORK(KDLON,JFL,KDGUN)
    ZPRAC(KDLON+1,KDGL +1) = PWORK(KDLUN,JFL,KDGUN)

    DO JLAT = KDGUX + JLL, IENY1 - JLL + 1
      DO JLON = KDLUN,IENY2
        PWORK(JLON,JFL,JLAT)=(4._JPRB*ZPRAC(JLON,JLAT)+_TWO_*(ZPRAC(JLON+&
         &1,JLAT)+&
         &ZPRAC(JLON-1,JLAT) + ZPRAC(JLON,JLAT+1) +&
         &ZPRAC(JLON,JLAT-1)) + ZPRAC(JLON+1,JLAT+1) +&
         &ZPRAC(JLON-1,JLAT+1) + ZPRAC(JLON+1,JLAT-1)+&
         &ZPRAC(JLON-1,JLAT-1))/16._JPRB
      ENDDO
    ENDDO

  ENDDO

ENDDO

RETURN
END SUBROUTINE ESMOOTH



