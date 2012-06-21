MODULE PTRSPOR

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! -----------------------------------------------------------------------------

! Variables used in the minimization of orography in configuration 923.

! * Spectral variables:
! XRNM: spectral orography (to be found by a minimization).
! XSNM: gradient of the cost-function (the cost-function being to be minimized).
! XENM: spectral ``mean" orography (without envelope) if an orography with an
!       envelope is asked for.
! XPDE: spectral weight used in the spectral part of the cost-function
!       (currently used only if an orography with an envelope is computed).
! XDIA: sqrt( sum on (n,m) [XRNM(n,m)-XENM(n,m)]**2 )
! XDIAN: XDIAN(n) = sqrt( sum on m [XRNM(n,m)-XENM(n,m)]**2 ); for ALADIN only.
! XDIAM: XDIAM(m) = sqrt( sum on n [XRNM(n,m)-XENM(n,m)]**2 ); for ALADIN only.

REAL(KIND=JPRB),ALLOCATABLE:: XRNM(:)
REAL(KIND=JPRB),ALLOCATABLE:: XSNM(:)
REAL(KIND=JPRB),ALLOCATABLE:: XENM(:)
REAL(KIND=JPRB),ALLOCATABLE:: XPDE(:)
REAL(KIND=JPRB),ALLOCATABLE:: XDIA(:)
REAL(KIND=JPRB),ALLOCATABLE:: XDIAN(:)
REAL(KIND=JPRB),ALLOCATABLE:: XDIAM(:)

! * Grid-point variables:
! XREV: grid-point orography (interpolated from a file)
!       which is used as a first guess for the
!       minimization (this orography has an envelope
!       if an orography with an envelope is asked for).
! XPDS: weight given at each grid-point in the minimization.
! XEXT: is an index array (in grid-point space) telling if the point is in C+I;
!       in ARPEGE contains 1 everywhere;
!       in ALADIN contains 1 in C+I, 0 in the extension zone.

REAL(KIND=JPRB),ALLOCATABLE:: XREV(:)
REAL(KIND=JPRB),ALLOCATABLE:: XPDS(:)
REAL(KIND=JPRB),ALLOCATABLE:: XEXT(:,:)

! -----------------------------------------------------------------------------

END MODULE PTRSPOR
