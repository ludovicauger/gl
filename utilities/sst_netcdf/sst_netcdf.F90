PROGRAM SST_NETCDF

use netcdf

CHARACTER(len=nf90_max_name) cfilnam
CHARACTER(len=nf90_max_name) vname
LOGICAL lloverw,llverbose
INTEGER iunit

INTEGER ILON,ILAT,ITIM,J1,J2,IYYYY,IMM,IDD,IDAT

REAL, ALLOCATABLE :: ZSST(:,:,:)
REAL*8, ALLOCATABLE :: ZSST2(:,:,:)
REAL ZMIN,ZMAX


lloverw=.FALSE.
llverbose=.TRUE.

cfilnam='OSTIA.nc'

vname='analysed_sst'

ILON=7200
ILAT=3600
ITIM=1

call ncop(cfilnam,lloverw,iunit)

call ncreadtime(iunit,IDAT,1,llverbose)
CALL CALDAT(IDAT,IYYYY,IMM,IDD)

ALLOCATE(ZSST(ILON,ILAT,ITIM))
call ncread3(iunit,vname,ZSST,ILON,ILAT,ITIM,llverbose)

call ncend(iunit)

ZMIN=MINVAL(ZSST)
ZMAX=MAXVAL(ZSST)

PRINT*,'  '
PRINT*,'  valeurs extremes du champ lu :  MIN=',ZMIN,'   max=',ZMAX
PRINT*,'  '

DO J2=1,ILAT
  DO J1=1,ILON
    IF (ZSST(J1,J2,1)<0.) ZSST(J1,J2,1)=15000.
  ENDDO
ENDDO

ALLOCATE(ZSST2(ILON,ILAT,ITIM))

DO J2=1,ILAT
  DO J1=1,ILAT
    ZSST2(J1+ILAT,ILAT-J2+1,1)=ZSST(J1,J2,1)
  ENDDO
  DO J1=ILAT+1,ILON
    ZSST2(J1-ILAT,ILAT-J2+1,1)=ZSST(J1,J2,1)
  ENDDO
ENDDO

OPEN(UNIT=12,FILE='sst.ostia',FORM='UNFORMATTED')
WRITE(12) IYYYY,IMM,IDD
WRITE(12) ZSST2
CLOSE(12)

ZMIN=MINVAL(ZSST2)
ZMAX=MAXVAL(ZSST2)

PRINT*,'  '
PRINT*,'  valeurs extremes du champ ecrit :  MIN=',ZMIN,'   max=',ZMAX
PRINT*,'  '

END
