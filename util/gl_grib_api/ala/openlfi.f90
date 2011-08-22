SUBROUTINE openlfi(fid)

 !
 ! Open lfi file of type PGD.lfi, used in SURFEX
 ! Examine and extract useful geographical info
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE grib_api_list, ONLY : glist,lgribinfo,lgribprint
 USE fa_and_grib
 USE cadre, ONLY : lfi_version, set_lfi_xundef
 USE namelist_control, ONLY : lfidate,lfitime,lfill, &
                              printlev

 IMPLICIT NONE


 ! Input
 
 INTEGER(KIND=jpim), INTENT(INOUT)  :: fid


 ! Local
 
 INTEGER(KIND=jpim) :: iret,ilen,ipos,ii,jj,n,i,j,knrec
 INTEGER(KIND=jprb),ALLOCATABLE :: zz(:)
 INTEGER(KIND=jpim), POINTER :: klun

 CHARACTER(LEN=16 ) :: cname
 CHARACTER(LEN=120) :: com

 REAL(KIND=jprb),   ALLOCATABLE :: yy(:,:)
 REAL(KIND=jprb) :: wx,wy,wxi,wyi

 TYPE(trans  ) :: t
 TYPE(grib_api_key) :: k


 !---------------------------------------------------------------

 ! Init counter 

 n = 0

 ! Init types

 klun = glist(fid)%unit

 k%date = 20051219
 k%time = 0000
 k%endstep = 00

 !
 !      Open LFI file
 !

 IF ( printlev > 0 ) WRITE(6,'(2A)')'Open:', TRIM(glist(fid)%fname)

 CALL lfiouv(iret,klun,.true.,TRIM(glist(fid)%fname),'OLD',.true.,.false.,0,1,knrec)

 ! 
 ! Loop over each part and extract what is useful
 !

 HEADER_LOOP : DO

   CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.) !get next record name & length

   IF ( ilen > 0 ) THEN

      IF (ALLOCATED(zz)) DEALLOCATE(zz)
      ALLOCATE(zz(ilen))

      ! Read
      CALL lfilec(iret,klun,cname,zz,ilen)  

      ! Get comment
      IF (lgribinfo) THEN
         com = ' '
         ii=zz(2)
         DO jj=1,min(ii,len(com)) 
            com(jj:jj)=char(zz(jj+2)) 
         ENDDO 
         WRITE(6,'(2A)')'COMMENT:',TRIM(com)
      ENDIF

   ENDIF

   ! End of file
   IF (ilen == 0) EXIT

   ii = zz(2)+3

   SELECT CASE (TRIM(cname))

   CASE('COVER')
   ! Unknown

   CASE('DTCUR%TDATE')
         IF (lfidate == 0 ) THEN
          k%date = zz(ii  )*10000+ &
                   zz(ii+1)*100+   &
                   zz(ii+2)
         ELSE
          k%date = lfidate
         ENDIF
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',zz(ii:ii+2)
   CASE('DTCUR%TIME')
         IF (lfidate == 0) THEN
          !
          ! Only valid time is stored in lfi files
          ! not the forecast lenght
          ! Use namelist variables to set correct time
          !
          k%time = NINT(TRANSFER(zz(ii),1.0_jprb)/3600._jprb) * 100
          k%endstep = 0
         ELSE
          k%time = lfitime
          k%endstep = lfill
         ENDIF
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('VERSION')
         lfi_version = zz(ii)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',zz(ii)
         CALL set_lfi_xundef(lfi_version)
   CASE('IMAX')
         glist(fid)%geo%nlon = zz(ii)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',zz(ii)
   CASE('JMAX')
         glist(fid)%geo%nlat = zz(ii)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',zz(ii)
   CASE('LATORI','LATOR')
         glist(fid)%geo%south    = TRANSFER(zz(ii  ),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('LONORI','LONOR')
         glist(fid)%geo%west     = TRANSFER(zz(ii  ),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('LAT0')
         glist(fid)%geo%projlat  = TRANSFER(zz(ii  ),1.0_jprb)
         glist(fid)%geo%projlat2 = TRANSFER(zz(ii  ),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('LON0')
         glist(fid)%geo%projlon  = TRANSFER(zz(ii  ),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('XHAT')
         glist(fid)%geo%dlon     = TRANSFER(zz(ii+1),1.0_jprb) - &
                              TRANSFER(zz(ii  ),1.0_jprb) 
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('YHAT')
         glist(fid)%geo%dlat     = TRANSFER(zz(ii+1),1.0_jprb) - &
                              TRANSFER(zz(ii  ),1.0_jprb) 
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE DEFAULT
      ! Extract field
      IF ( ilen > 500 ) THEN
        n = n + 1
        CALL find_fa(cname,t)
!       glist(fid)%key(n) = grib_api_key(t%t2v,t%shortname,t%level,t%levtype,               &
!                              k%yy,k%mm,k%dd,k%hh,k%mn,k%endstep,         &
!                              0,0,0,0,0,16,                          &
!                              0._jprb,0._jprb,0._jprb,0._jprb,       &
!                              TRIM(cname),.TRUE.,.FALSE.)
        glist(fid)%nkey   = n

        IF (ALLOCATED(yy)) DEALLOCATE(yy)
        ALLOCATE(yy(glist(fid)%geo%nlon,glist(fid)%geo%nlat))

        ! LFI files are stored as
        !
        ! 9999
        ! 9XX9
        ! 9XX9
        ! 9999
        !
        ! where 9 is a dummy value and X a real(kind=jprb) value
        !

        ii=zz(2)+2+1+glist(fid)%geo%nlon+1+1
        jj=glist(fid)%geo%nlon*glist(fid)%geo%nlat
        DO j=1,glist(fid)%geo%nlat
          DO i=1,glist(fid)%geo%nlon
              yy(i,j)=TRANSFER(zz( (j-1)*(glist(fid)%geo%nlon+2) + i + ii ),1.0_jprb)
          ENDDO
        ENDDO

        glist(fid)%key(n)%fmax = MAXVAL(yy)
        glist(fid)%key(n)%fmin = MINVAL(yy)
        glist(fid)%key(n)%fmen =    SUM(yy)/FLOAT(jj)

         IF (lgribinfo) WRITE(6,*)'FIELD ',TRIM(cname)
      ELSE
         IF (lgribinfo) WRITE(6,*)'UNKNOWN HEADER ',TRIM(cname),' ',zz(ii)
      ENDIF
   END SELECT

 ENDDO HEADER_LOOP

 !
 ! Lambert projection is set default at the moment
 !

 glist(fid)%geo%gridtype = 'lambert'
 glist(fid)%geo%nlev     = 1


 !
 ! Adjust lower left corner
 !

 CALL reglambert2(glist(fid)%geo%west,glist(fid)%geo%south, &
     wx,wy,1,1,             &
     glist(fid)%geo%projlon,            &
     glist(fid)%geo%projlat,            &
     glist(fid)%geo%projlat2,    &
     1)

 wxi = wx + glist(fid)%geo%dlon
 wyi = wy + glist(fid)%geo%dlat
      
 CALL reglambert2(glist(fid)%geo%west,glist(fid)%geo%south,       &
     wxi,wyi,1,1,     &
     glist(fid)%geo%projlon,            &
     glist(fid)%geo%projlat,            &
     glist(fid)%geo%projlat2,    &
     -1)


 ! Find upper right corner

 CALL reglambert2(glist(fid)%geo%west,glist(fid)%geo%south, &
     wx,wy,1,1,             &
     glist(fid)%geo%projlon,            &
     glist(fid)%geo%projlat,            &
     glist(fid)%geo%projlat2,    &
     1)

 wxi = wx + (glist(fid)%geo%nlon -1) * glist(fid)%geo%dlon
 wyi = wy + (glist(fid)%geo%nlat -1) * glist(fid)%geo%dlat
      
 CALL reglambert2(glist(fid)%geo%east,glist(fid)%geo%north,       &
     wxi,wyi,1,1,     &
     glist(fid)%geo%projlon,            &
     glist(fid)%geo%projlat,            &
     glist(fid)%geo%projlat2,    &
     -1)


 ! Update date 
 DO  j = 1,glist(fid)%nkey
    glist(fid)%key(j)%date = k%date
    glist(fid)%key(j)%time = k%time
    glist(fid)%key(j)%endstep = k%endstep
 ENDDO

 !
 ! Print info if requested
 !

 IF (lgribprint) THEN
    call print_toc(fid)
    call print_geo(glist(fid)%geo)
 ENDIF

 DEALLOCATE(zz,yy)

 RETURN

 END SUBROUTINE openlfi
