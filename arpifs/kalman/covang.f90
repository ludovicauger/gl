SUBROUTINE COVANG(K1,K2,K3,K4,PCOSA)

!**** *COVANG* - Computes cosine of central angle on the sphere

!     Purpose.
!     --------
!        Geometrical calculations on Gauss grid

!**   Interface.
!     ----------
!        *CALL* *COVANG(K1,K2,K3,K4:input,PCOSA:output)

!     Explicit arguments :
!     --------------------
!     integer (K1,K2),(K3,K4) indices of 2 points on the Gauss grid
!     real PCOSA : cosine of central angle in radians

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!        Conversion into latitudes & longitudes (la1,lo1,la2,lo2)
!        Trigonometric formula (scalar product in spherical coordinates)
!        2pcosa = cos(la2-la1)(cos(lo2-lo1)+1)
!             +cos(la2+la1)((cos(lo2-lo1)-1)

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 91-11-22  Francois Bouttier
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMGC    , ONLY : GELAM    ,GELAT
USE YOMGEM   , ONLY : NSTAGP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: K1
INTEGER_M :: K2
INTEGER_M :: K3
INTEGER_M :: K4

!     DUMMY REAL SCALARS
REAL_B :: PCOSA



!     LOCAL REAL SCALARS
REAL_B :: ZDLA, ZDLO, ZLA1, ZLA2, ZLO1, ZLO2, ZSLA

!     ------------------------------------------------------------------

!*    1. Computations.
!        -------------

ZLO1=GELAM(K1+NSTAGP(1))
ZLA1=GELAT( 1+NSTAGP(K2))
ZLO2=GELAM(K3+NSTAGP(1))
ZLA2=GELAT( 1+NSTAGP(K4))
ZSLA=ZLA1+ZLA2
ZDLA=ZLA1-ZLA2
ZDLO=ZLO1-ZLO2
PCOSA=_HALF_*(COS(ZDLA)*(COS(ZDLO)+1)+COS(ZSLA)*(COS(ZDLO)-1))
PCOSA=MIN(MAX(-_ONE_,PCOSA),_ONE_)

RETURN
END SUBROUTINE COVANG
