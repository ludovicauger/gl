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
!        Y.Tremolet    27-Apr-2005 Fix latitudes
!        K.Yessad (Nov 2008): rename arp/SUGAW into arp/SUGAWA.
!-----------------------------------------------------------------------

USE PARKIND1, ONLY: JPIM, JPRB
USE PARKIND2, ONLY: JPRH
USE YOMHOOK , ONLY: LHOOK, DR_HOOK
USE GRIB_HEADER_MIX

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KMAXLAT 
TYPE(GRIB_HEADER) ,INTENT(IN)    :: YD_GRIB_HEAD 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLATS 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLONS(KMAXLAT) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLATS(KMAXLAT) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGP 

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: jlat
REAL(KIND=JPRB), ALLOCATABLE :: zpl(:),zwe(:)
REAL(KIND=JPRH), ALLOCATABLE :: zdd(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "sugawa.intfb.h"
#include "abor1.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRID_FROM_GRIB',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

! Number of latitudes
! -------------------

IF ( (YD_GRIB_HEAD%nsec2gg(1)==0) .OR. (YD_GRIB_HEAD%nsec2gg(1)==4) ) THEN
  klats  = YD_GRIB_HEAD%nsec2gg(3)
  IF (klats > kmaxlat) CALL ABOR1('GRID_FROM_GRIB: kmaxlat TOO SMALL')
ELSE
  CALL ABOR1('GRID_FROM_GRIB: GRID TYPE NOT RECOGNIZED')
ENDIF

! Full grid
! ---------
IF (YD_GRIB_HEAD%nsec2gg(1) == 0) THEN
  klons(:)=YD_GRIB_HEAD%nsec2gg(2)
ENDIF

! Reduced grid
! ------------
IF (YD_GRIB_HEAD%nsec2gg(1) == 4) THEN
  IF (YD_GRIB_HEAD%nsec2gg(17) == 0) THEN
    klons(:) = YD_GRIB_HEAD%nsec2gg(2)
  ELSE
    DO jlat=1,klats
      klons(jlat) = YD_GRIB_HEAD%nsec2gg(22+jlat)
    ENDDO
  ENDIF
ENDIF

! Number of points
! ----------------
kgp=0
DO jlat=1,klats
  kgp=kgp+klons(jlat)
ENDDO

! Compute latitudes
! -----------------
ALLOCATE(zpl(klats))
ALLOCATE(zdd(klats))
ALLOCATE(zwe(klats))

CALL SUGAWA(klats,zpl,zdd,zwe)
DO jlat=1,klats
  plats(jlat)=ASIN( REAL(zdd(jlat),JPRB) )
ENDDO

DEALLOCATE(zpl)
DEALLOCATE(zdd)
DEALLOCATE(zwe)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRID_FROM_GRIB',1,ZHOOK_HANDLE)
END SUBROUTINE GRID_FROM_GRIB
