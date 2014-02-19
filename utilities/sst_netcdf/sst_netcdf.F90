PROGRAM SST_NETCDF

  use netcdf

  CHARACTER(len=nf90_max_name) cfilnam
  CHARACTER(len=nf90_max_name) vname1,vname2
  LOGICAL lloverw,llverbose
  INTEGER iunit

  INTEGER ILON,ILAT,ITIM,J1,J2,IYYYY,IMM,IDD,IDAT

  REAL, ALLOCATABLE :: ZSST(:,:,:), ZERRSST(:,:,:)
  REAL*8, ALLOCATABLE :: ZSST2(:,:,:), ZERRSST2(:,:,:)
  REAL ZMIN,ZMAX

  lloverw=.FALSE.
  llverbose=.TRUE.

  cfilnam='OSTIA.nc'

  vname1='analysed_sst'
  vname2='analysis_error'

  ILON=7200
  ILAT=3600
  ITIM=1

  call ncop(cfilnam,lloverw,iunit)
  call ncreadtime(iunit,IDAT,1,llverbose)
  CALL CALDAT(IDAT,IYYYY,IMM,IDD)

  ALLOCATE(ZSST(ILON,ILAT,ITIM))
  ALLOCATE(ZERRSST(ILON,ILAT,ITIM))

  call ncread3(iunit,vname1,ZSST,ILON,ILAT,ITIM,llverbose)

  ZMIN=MINVAL(ZSST)
  ZMAX=MAXVAL(ZSST)
  PRINT*,'  valeurs extremes du champ lu SST :  MIN=',ZMIN,'   max=',ZMAX

  call ncread3(iunit,vname2,ZERRSST,ILON,ILAT,ITIM,llverbose)
  call ncend(iunit)

  ZMIN=MINVAL(ZERRSST)
  ZMAX=MAXVAL(ZERRSST)
  PRINT*,'  valeurs extremes du champ lu ERRSST:  MIN=',ZMIN,'   max=',ZMAX

  DO J2=1,ILAT
     DO J1=1,ILON
        IF (ZSST(J1,J2,1)<0.) THEN
           ZSST(J1,J2,1)=15000.
           ZERRSST(J1,J2,1)=15000.
        ENDIF
     ENDDO
  ENDDO

  ALLOCATE(ZSST2(ILON,ILAT,ITIM))
  ALLOCATE(ZERRSST2(ILON,ILAT,ITIM))

  DO J2=1,ILAT
     DO J1=1,ILAT
        ZSST2(J1+ILAT,ILAT-J2+1,1)=ZSST(J1,J2,1)
        ZERRSST2(J1+ILAT,ILAT-J2+1,1)=ZERRSST(J1,J2,1)
     ENDDO
     DO J1=ILAT+1,ILON
        ZSST2(J1-ILAT,ILAT-J2+1,1)=ZSST(J1,J2,1)
        ZERRSST2(J1-ILAT,ILAT-J2+1,1)=ZERRSST(J1,J2,1)
     ENDDO
  ENDDO

  OPEN(UNIT=12,FILE='sst.ostia',FORM='UNFORMATTED')
  WRITE(12) IYYYY,IMM,IDD
  WRITE(12) ZSST2
  WRITE(12) ZERRSST2
  CLOSE(12)

  ZMIN=MINVAL(ZSST2)
  ZMAX=MAXVAL(ZSST2)
  PRINT*,'  valeurs extremes du champ ecrit SST:  MIN=',ZMIN,'   max=',ZMAX
  ZMIN=MINVAL(ZERRSST2)
  ZMAX=MAXVAL(ZERRSST2)
  PRINT*,'  valeurs extremes du champ ecrit ERRSST:  MIN=',ZMIN,'   max=',ZMAX

END PROGRAM SST_NETCDF
