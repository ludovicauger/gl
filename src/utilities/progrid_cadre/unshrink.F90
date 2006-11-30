SUBROUTINE UNSHRINK(PGIN,PGOUT)

! Subroutine to unshrink a "framed" 1D field array into a 2D field array.
! The "missing data" in the center of the fields are replaced by zeroes.
! The width of the frame is pre-defined as in input, 
! ie to keep 1 point over 3 in total

! R. El Khatib 03-09-01
!-------------------------------------------

IMPLICIT NONE

INTEGER, PARAMETER :: JPSHRINK=15016 ! size of a shrinked field
INTEGER, PARAMETER :: JPLAT=141      ! number of latitude
INTEGER, PARAMETER :: JPLON=321      ! number of longitude

REAL(KIND=8), INTENT(IN)  :: PGIN(JPSHRINK)     ! input shrinked field
REAL(KIND=8), INTENT(OUT) :: PGOUT(JPLON,JPLAT) ! oupt unshrinked field

INTEGER      :: ILON, ILAT, JLON, JLAT, I
REAL(KIND=8) :: Z, ZR

!-------------------------------------------

! Predefined frame dimensions :
ZR=(1._8-SQRT(2._8/3._8))/2._8
Z=REAL(JPLON,KIND=8)*ZR
ILON=NINT(Z)
Z=REAL(JPLAT,KIND=8)*ZR
ILAT=NINT(Z)

! Preinitialization of the whole output array to zero :
PGOUT(:,:)=0.

I=0

! Bottom part
DO JLAT=1,ILAT
  DO JLON=1,JPLON
    I=I+1    
    PGOUT(JLON,JLAT)=PGIN(I)
  ENDDO
ENDDO

! Lateral parts
DO JLAT=ILAT+1, JPLAT-ILAT
  DO JLON=1,ILON
    I=I+1    
    PGOUT(JLON,JLAT)=PGIN(I)
  ENDDO
  DO JLON=JPLON-ILON+1,JPLON
    I=I+1    
    PGOUT(JLON,JLAT)=PGIN(I)
  ENDDO
ENDDO

! Top part
DO JLAT= JPLAT-ILAT+1,JPLAT
  DO JLON=1,JPLON
    I=I+1    
    PGOUT(JLON,JLAT)=PGIN(I)
  ENDDO
ENDDO

IF (I /= JPSHRINK) STOP 'ERROR UNSHRINK'

END SUBROUTINE UNSHRINK
