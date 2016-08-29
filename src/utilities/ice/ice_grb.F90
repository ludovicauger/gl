PROGRAM ICE_GRB

use grib_api

IMPLICIT NONE

INTEGER, PARAMETER :: JP1=1506900,JP2=1000000
INTEGER :: IUNIT,IRET,IDAT,INOP,IGRIB,ICOUNT,IW,IDEB,IDEB2,ID1,ID2,JI
REAL(KIND=8),DIMENSION(:),ALLOCATABLE :: ZVAL,Z1,Z2
REAL(KIND=8),DIMENSION(JP1) :: ZLON,ZLAT
REAL(KIND=8) :: ZMISS=9999.
 

!  Get the position of all the stereopolar grid points
OPEN(UNIT=31,FILE='sea_ice.lonlat',FORM='UNFORMATTED')
READ(31) ZLON(:)
READ(31) ZLAT(:)
CLOSE(31)

!  Read the NH grib file
IUNIT=5
CALL grib_open_file(IUNIT,'stereohn.grb','R')

CALL grib_new_from_file(IUNIT,IGRIB,IRET)
 
CALL grib_get(IGRIB,'dataDate',IDAT)

CALL grib_get(IGRIB,'numberOfPoints',INOP)

IF (INOP /= 851200) CALL ABOR1 ('PB NB POINTS HEMISPHERE NORD !!!')

CALL grib_set(IGRIB,'missingValue',ZMISS)
 
ALLOCATE(ZVAL(INOP))
ALLOCATE(Z1(INOP))
ALLOCATE(Z2(INOP))
 
CALL grib_get_data(IGRIB,Z1,Z2,ZVAL)

CALL grib_release(IGRIB)
 
CALL grib_close_file(IUNIT)

Z1(1)=MINVAL(ZVAL)
Z1(2)=MAXVAL(ZVAL)
 
!  Open the output ascii file
OPEN(UNIT=32,FILE='ice_concent',FORM='FORMATTED')
ICOUNT=12
WRITE(32,FMT='(I8,2X,I2)') IDAT,ICOUNT

ICOUNT=0
IW=0
DO JI = 1,INOP
  IF (ZVAL(JI) == ZMISS) ICOUNT=ICOUNT+1
  IF (ZVAL(JI) < 0.0) CYCLE
  IF (ZVAL(JI) > 100.0) CYCLE
  IW=IW+1
  WRITE(32,FMT='(F10.5,2X,F9.5,2X,F8.4)') ZLON(JI),ZLAT(JI),ZVAL(JI)
ENDDO

DEALLOCATE(ZVAL)
DEALLOCATE(Z2)

WRITE(*,*)'      '
WRITE(*,*)'   Northern hemisphere data date : ',IDAT
WRITE(*,*)'       min = ',Z1(1),'   max = ',Z1(2)
WRITE(*,*)'     Number of Missing Values NH : ',ICOUNT
WRITE(*,*)'     Number of NH Usefull Data   : ',IW

DEALLOCATE(Z1)

IDEB=IW
IDEB2=INOP
IW=0
ICOUNT=0

!  Read the SH grib file
IUNIT=6
CALL grib_open_file(IUNIT,'stereohs.grb','R')

CALL grib_new_from_file(IUNIT,IGRIB,IRET)

CALL grib_get(IGRIB,'dataDate',IDAT)

CALL grib_get(IGRIB,'numberOfPoints',INOP)

IF (INOP /= 655700) CALL ABOR1 ('PB NB POINTS HEMISPHERE SUD !!!')

CALL grib_set(IGRIB,'missingValue',ZMISS)
 
ALLOCATE(ZVAL(INOP))
ALLOCATE(Z1(INOP))
ALLOCATE(Z2(INOP))
 
CALL grib_get_data(IGRIB,Z1,Z2,ZVAL)

CALL grib_release(IGRIB)
 
CALL grib_close_file(IUNIT)

Z1(1)=MINVAL(ZVAL)
Z1(2)=MAXVAL(ZVAL)
 
DO JI = 1,INOP
  IF (ZVAL(JI) == ZMISS) ICOUNT=ICOUNT+1
  IF (ZVAL(JI) < 0.0) CYCLE
  IF (ZVAL(JI) > 100.0) CYCLE
  IW=IW+1
  ID1=IDEB+IW
  ID2=IDEB2+JI
  WRITE(32,FMT='(F10.5,2X,F9.5,2X,F8.4)') ZLON(ID2),ZLAT(ID2),ZVAL(JI)
ENDDO

DEALLOCATE(ZVAL)
DEALLOCATE(Z2)
 
CLOSE(32)

WRITE(*,*)'      '
WRITE(*,*)'   Southern hemisphere data date : ',IDAT
WRITE(*,*)'       min = ',Z1(1),'   max = ',Z1(2)
WRITE(*,*)'     Number of Missing Values SH : ',ICOUNT
WRITE(*,*)'     Number of SH Usefull Data   : ',IW
WRITE(*,*)'         '
WRITE(*,*)'     Total number of Usefull Data : ',ID1
WRITE(*,*)'         '

DEALLOCATE(Z1)

IF (ID1>JP2) CALL ABOR1 (' PB taille JP2 des tableaux a ecrire !!!')

WRITE(*,*)' Data file ready '
WRITE(*,*)'         '
 
END PROGRAM ICE_GRB
