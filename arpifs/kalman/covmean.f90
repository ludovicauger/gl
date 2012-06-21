SUBROUTINE COVMEAN(PCHA,PMEAN)

!**** *COVMEAN*  - Approximate cheap mean of a field on the sphere

!     Purpose.
!     --------
!           internal use of the Kalman Filter (correlation diagnostics)

!**   Interface.
!     ----------
!        *CALL* *COVMEAN(PCHA:input,PMEAN:output)

!     Explicit arguments :
!     --------------------
!        PCHA(NDLON,NDGL) input gridpoint field
!        PMEAN output mean

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!     An integral over the sphere is achieved by summing the values of
!     physical field PTRA weighted by an approximate measure of the local
!     area spanned by each gridpoint: a rectangle whose NS extension
!     is 2pi/ndgl (gaussian grid is almost regular) and EW extension
!     is cos(gelat).2pi/ndlon (FFT collocation grid is regular).
!     This is true at order two, even close two the poles because there
!     the grid deformation is essentially trapezoidal, so that the area is
!     about the same. The result is normalized by the surface of the
!     sphere (integral of one) to get the mean.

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
!        Original : 91-11-18 Francois Bouttier
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDLON
USE YOMGC    , ONLY : GSQM2
USE YOMGEM   , ONLY : NSTAGP


IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: PMEAN


REAL_B :: PCHA(NDLON,NDGL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J1, J2

!     LOCAL REAL SCALARS
REAL_B :: ZDX, ZSUM, ZTOT


!*      1.Integration over the sphere
!         ---------------------------

ZSUM=_ZERO_
ZTOT=_ZERO_
DO J1=1,NDLON
  DO J2=1,NDGL
    ZDX=GSQM2(J1+NSTAGP(J2))
    ZTOT=ZTOT+ZDX
    ZSUM=ZSUM+ZDX*PCHA(J1,J2)
  ENDDO
ENDDO
PMEAN=ZSUM/ZTOT

RETURN
END SUBROUTINE COVMEAN
