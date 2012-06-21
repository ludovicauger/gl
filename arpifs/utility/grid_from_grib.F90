SUBROUTINE GRID_FROM_GRIB(YD_GRIB_HEAD,KLATS,KLONS,PLATS,KGP,KMAXLAT)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST, ONLY : rpi
USE YOMLUN, ONLY : nulerr
USE GRIB_HEADER_DEF

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KMAXLAT 
TYPE(GRIB_HEADER) ,INTENT(IN)    :: YD_GRIB_HEAD 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLATS 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLONS(KMAXLAT) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLATS(KMAXLAT) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGP 
INTEGER(KIND=JPIM) :: jlat
REAL(KIND=JPRB) :: zdlat, zdtor
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!-----------------------------------------------------------------------

! Number of latitudes
! -------------------
IF (LHOOK) CALL DR_HOOK('GRID_FROM_GRIB',0,ZHOOK_HANDLE)
IF ( (YD_GRIB_HEAD%nsec2gg(1)==0) .OR. (YD_GRIB_HEAD%nsec2gg(1)==4) ) THEN
  klats  = YD_GRIB_HEAD%nsec2gg(3)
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
IF (YD_GRIB_HEAD%nsec2gg(1) == 0) THEN
  DO jlat=1,klats
    klons(jlat)=YD_GRIB_HEAD%nsec2gg(2)
    plats(jlat)=zdtor*(YD_GRIB_HEAD%nsec2gg(4)-(jlat-1)*YD_GRIB_HEAD%nsec2gg(10))
  ENDDO

ENDIF

! Reduced grid
! ------------
IF (YD_GRIB_HEAD%nsec2gg(1) == 4) THEN
  zdlat = zdtor*REAL(YD_GRIB_HEAD%nsec2gg(7)-YD_GRIB_HEAD%nsec2gg(4),JPRB) &
   & /REAL(klats-1,JPRB)  
  DO jlat=1,klats
    IF (YD_GRIB_HEAD%nsec2gg(17) == 0) THEN
      klons(jlat) = YD_GRIB_HEAD%nsec2gg(2)
    ELSE
      klons(jlat) = YD_GRIB_HEAD%nsec2gg(22+jlat)
    ENDIF
    plats(jlat) = zdtor*YD_GRIB_HEAD%nsec2gg(4) + (jlat-1)*zdlat
  ENDDO
ENDIF

! Number of points
! ----------------
kgp=0
DO jlat=1,klats
  kgp=kgp+klons(jlat)
ENDDO

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRID_FROM_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE GRID_FROM_GRIB
