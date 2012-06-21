SUBROUTINE SURAND2

#ifdef DOC

!**** *SURAND2*  - Initialize stochastic physic parameters - part 2

!     Purpose.
!     --------
!           Compute random numbers

!**   Interface.
!     ----------
!        *CALL* *SURAND2

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMSTOPH

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R Buizza and L Isaksen - ECMWF - 

!     Modifications.
!     --------------
!        Original : 97-11-20
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMSTOPH , ONLY : ADLATSTOPH, ADLONSTOPH, RSTOPHU, RSTOPHV,&
      &RSTOPHT, RSTOPHQ
USE YOMGC    , ONLY : GELAM     , GELAT
USE YOMGEM   , ONLY : NGPTOT
!     ------------------------------------------------------------------


IMPLICIT NONE


REAL_B,ALLOCATABLE :: ZGLPTSU(:,:), ZGLPTSV(:,:), ZGLPTST(:,:),ZGLPTSQ(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILATBOX, ILONBOX, JROF

!     LOCAL REAL SCALARS
REAL_B :: Z, ZCONV, ZEPS, ZLAT, ZLON


ZCONV = 45._JPRB/ATAN(_ONE_)
ZEPS  = 1000._JPRB*TINY(Z)

!*    1.  Generate random numbers for stochastic physics
!     --------------------------------------------------

!     A random number r, 0<r<1, is generated for each box with
!     dimension ADLONSTOPH,ADLATSTOPH, and then used for all the
!     grid points inside that box.

!     1.1 A random number is generated for each box

ALLOCATE(ZGLPTSU(NINT(360._JPRB/ADLONSTOPH),NINT(180._JPRB/ADLATSTOPH)))
ALLOCATE(ZGLPTSV(NINT(360._JPRB/ADLONSTOPH),NINT(180._JPRB/ADLATSTOPH)))
ALLOCATE(ZGLPTST(NINT(360._JPRB/ADLONSTOPH),NINT(180._JPRB/ADLATSTOPH)))
ALLOCATE(ZGLPTSQ(NINT(360._JPRB/ADLONSTOPH),NINT(180._JPRB/ADLATSTOPH)))

CALL RANDOM_NUMBER1(ZGLPTSU(:,:),SIZE(ZGLPTSU))
CALL RANDOM_NUMBER1(ZGLPTSV(:,:),SIZE(ZGLPTSV))
CALL RANDOM_NUMBER1(ZGLPTST(:,:),SIZE(ZGLPTST))
CALL RANDOM_NUMBER1(ZGLPTSQ(:,:),SIZE(ZGLPTSQ))

!     1.2 A random number is defined for each grid point, so that
!         grid points inside the same box have the same random number

!$OMP PARALLEL DO PRIVATE(JROF,ZLON,ZLAT,ILATBOX,ILONBOX)
DO JROF=1,NGPTOT
  ZLON=GELAM(JROF)*ZCONV
  ZLAT=GELAT(JROF)*ZCONV

  ILATBOX=INT((90._JPRB-ZLAT)/(ADLATSTOPH+ZEPS))+1
  ILONBOX=INT(ZLON/(ADLONSTOPH+ZEPS))+1

  RSTOPHU(JROF)=ZGLPTSU(ILONBOX,ILATBOX)
  RSTOPHV(JROF)=ZGLPTSV(ILONBOX,ILATBOX)
  RSTOPHT(JROF)=ZGLPTST(ILONBOX,ILATBOX)
  RSTOPHQ(JROF)=ZGLPTSQ(ILONBOX,ILATBOX)
ENDDO
!$OMP END PARALLEL DO

DEALLOCATE(ZGLPTSU, ZGLPTSV, ZGLPTST, ZGLPTSQ)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SURAND2
