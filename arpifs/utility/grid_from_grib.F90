SUBROUTINE GRID_FROM_GRIB(GRIB_HEAD,KLATS,KLONS,PLATS,KGP,KMAXLAT)

!    Purpose.
!    --------
!    Return a description of the grid from the header of a GRIB file.

!    Explicit arguments:
!    -------------------

!    Input:
!      GRIB_HEAD - GRIB header
!      KMAXLAT   - Max numer of latitude rows

!    Outputs:
!      KLATS     - number of latitude rows
!      KLONS     - number of longitudes for each row of the grid
!      PLATS     - latitude (radians) of each row of the grid
!      KGP       - number of points of the grid

!    Author.
!    -------
!      Y.Tremolet      Based on INQGRIB

!    Modifications.
!    --------------
!      Original: 18/01/01

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST, ONLY : rpi
USE YOMLUN, ONLY : nulerr
USE GRIB_HEADER_DEF

IMPLICIT NONE

TYPE(grib_header), INTENT(IN) :: grib_head
INTEGER_M, INTENT(IN) :: kmaxlat
INTEGER_M, INTENT(OUT) :: klats,kgp
INTEGER_M, INTENT(OUT) :: klons(kmaxlat)
REAL_B, INTENT(OUT) :: plats(kmaxlat)

INTEGER_M :: jlat
REAL_B :: zdlat, zdtor

!-----------------------------------------------------------------------

! Number of latitudes
! -------------------
IF ( (grib_head%nsec2gg(1)==0) .OR. (grib_head%nsec2gg(1)==4) ) THEN
  klats  = grib_head%nsec2gg(3)
  IF (klats > kmaxlat) THEN
    WRITE(nulerr,*)'ERROR IN GRID_FROM_GRIB: KMAXLAT TOO SMALL'
    CALL ABOR1 ('GRID_FROM_GRIB: kmaxlat TOO SMALL')
  ENDIF
ELSE
  WRITE(nulerr,*)'ERROR IN GRID_FROM_GRIB: GRID TYPE NOT RECOGNIZED'
  CALL ABOR1 ('GRID_FROM_GRIB: GRID TYPE NOT RECOGNIZED')
ENDIF

zdtor = rpi/180._JPRB * 0.001_JPRB

! Full grid
! ---------
IF (grib_head%nsec2gg(1) == 0) THEN
  DO jlat=1,klats
    klons(jlat)=grib_head%nsec2gg(2)
    plats(jlat)=zdtor*(grib_head%nsec2gg(4)-(jlat-1)*grib_head%nsec2gg(10))
  ENDDO

ENDIF

! Reduced grid
! ------------
IF (grib_head%nsec2gg(1) == 4) THEN
  zdlat = zdtor*REAL(grib_head%nsec2gg(7)-grib_head%nsec2gg(4),JPRB) &
        & /REAL(klats-1,JPRB)
  DO jlat=1,klats
    IF (grib_head%nsec2gg(17) == 0) THEN
      klons(jlat) = grib_head%nsec2gg(2)
    ELSE
      klons(jlat) = grib_head%nsec2gg(22+jlat)
    ENDIF
    plats(jlat) = zdtor*grib_head%nsec2gg(4) + (jlat-1)*zdlat
  ENDDO
ENDIF

! Number of points
! ----------------
kgp=0
DO jlat=1,klats
  kgp=kgp+klons(jlat)
ENDDO

!-----------------------------------------------------------------------

RETURN
END SUBROUTINE GRID_FROM_GRIB
