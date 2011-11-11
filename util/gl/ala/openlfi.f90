SUBROUTINE openlfi(klun,infile,geo,key,knrec)

 !
 ! Open lfi file of type PGD.lfi, use glkind, only: jpim,jprb
 ! Open lfi file of type PGD.lfi, used in SURFEX
 ! Examine and extract useful geographical info
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE griblist
 USE fa_and_grib
 USE cadre, ONLY : lfi_version, set_lfi_xundef,xundef
 USE namelist_control, ONLY : lfihh,lfiyy,lfimm,lfidd,lfill, &
                              printlev

 IMPLICIT NONE


 ! Input
 
 INTEGER(KIND=jpim),          INTENT(IN )  :: klun
 CHARACTER(LEN=*), INTENT(IN )  :: infile
 TYPE(geometry),   INTENT(OUT)  :: geo
 TYPE(gribkey),    INTENT(OUT)  :: key
 INTEGER(KIND=jpim),          INTENT(OUT ) :: knrec


 ! Local
 
 INTEGER(KIND=jpim) :: iret,ilen,ipos,ii,jj,n,i,j
 CHARACTER(LEN=16 ) :: cname
 CHARACTER(LEN=120) :: com

 INTEGER(KIND=jprb),ALLOCATABLE :: zz(:)
 REAL(KIND=jprb),   ALLOCATABLE :: yy(:,:)

 REAL(KIND=jprb) :: wx,wy,wxi,wyi

 TYPE(trans  ) :: t
 TYPE(gribkey) :: k


 !---------------------------------------------------------------
 ! Init counter 

 n = 0

 ! Init types

 CALL allocate_gribhead

 k%yy = 2005
 k%mm = 12
 k%dd = 19
 k%hh = 00
 k%mn = 00
 k%ff = 00

 !
 !      Open LFI file
 !

 IF ( printlev > 0 ) WRITE(6,'(2A)')'Open:', TRIM(infile)

 CALL lfiouv(iret,klun,.true.,TRIM(infile),'OLD',.true.,.false.,0,1,knrec)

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
         IF (lfiyy == 1111) THEN
          k%yy = zz(ii  )
          k%mm = zz(ii+1)
          k%dd = zz(ii+2)
         ELSE
          k%yy = lfiyy
          k%mm = lfimm
          k%dd = lfidd
         ENDIF
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',zz(ii:ii+2)
   CASE('DTCUR%TIME')
         IF (lfiyy == 1111) THEN
          !
          ! Only valid time is stored in lfi files
          ! not the forecast lenght
          ! Use namelist variables to set correct time
          !
          k%hh = NINT(TRANSFER(zz(ii),1.0_jprb)/3600._jprb)
          k%ff = 0
         ELSE
          k%hh = lfihh
          k%ff = lfill
         ENDIF
         k%mn = 0
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('VERSION')
         lfi_version = zz(ii)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',zz(ii)
         CALL set_lfi_xundef(lfi_version)
   CASE('IMAX')
         glist%geo%nlon = zz(ii)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',zz(ii)
   CASE('JMAX')
         glist%geo%nlat = zz(ii)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',zz(ii)
   CASE('LATORI','LATOR')
         glist%geo%south    = TRANSFER(zz(ii  ),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('LONORI','LONOR')
         glist%geo%west     = TRANSFER(zz(ii  ),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('LAT0')
         glist%geo%projlat  = TRANSFER(zz(ii  ),1.0_jprb)
         glist%geo%projlat2 = TRANSFER(zz(ii  ),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('LON0')
         glist%geo%projlon  = TRANSFER(zz(ii  ),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('XHAT')
         glist%geo%dlon     = TRANSFER(zz(ii+1),1.0_jprb) - &
                              TRANSFER(zz(ii  ),1.0_jprb) 
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE('YHAT')
         glist%geo%dlat     = TRANSFER(zz(ii+1),1.0_jprb) - &
                              TRANSFER(zz(ii  ),1.0_jprb) 
         IF (lgribinfo) WRITE(6,*)TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
   CASE DEFAULT
      ! Extract field
      IF ( ilen > 500 ) THEN
        n = n + 1
        CALL find_fa(cname,t)
        glist%key(n) = gribkey(t%tab,t%par,t%lev,t%typ,               &
                               k%yy,k%mm,k%dd,k%hh,k%mn,k%ff,         &
                               0,0,0,0,0,16,                          &
                               0._jprb,0._jprb,0._jprb,0._jprb,       &
                               TRIM(cname),.TRUE.,.FALSE.)
        glist%nkey   = n

        IF (ALLOCATED(yy)) DEALLOCATE(yy)
        ALLOCATE(yy(glist%geo%nlon,glist%geo%nlat))

        ! LFI files are stored as
        !
        ! 9999
        ! 9XX9
        ! 9XX9
        ! 9999
        !
        ! where 9 is a dummy value and X a real(kind=jprb) value
        !

        ii=zz(2)+2+1+glist%geo%nlon+1+1
        jj=glist%geo%nlon*glist%geo%nlat
        DO j=1,glist%geo%nlat
          DO i=1,glist%geo%nlon
              yy(i,j)=TRANSFER(zz( (j-1)*(glist%geo%nlon+2) + i + ii ),1.0_jprb)
          ENDDO
        ENDDO

       CALL calc_fld_stat(glist%geo%nlon,    &
                          glist%geo%nlat,    &
                          yy,xundef,         &
                          glist%key(n)%fmin, &
                          glist%key(n)%fmen, &
                          glist%key(n)%fmax, &
                          glist%key(n)%fstd,.TRUE.)

         IF (lgribinfo) WRITE(6,*)'FIELD ',TRIM(cname)
      ELSE
         IF (lgribinfo) WRITE(6,*)'UNKNOWN HEADER ',TRIM(cname),' ',zz(ii)
      ENDIF
   END SELECT

 ENDDO HEADER_LOOP

 !
 ! Lambert projection is set default at the moment
 !

 glist%geo%projection = 3
 glist%geo%nlev       = 1


 !
 ! Adjust lower left corner
 !

 CALL reglambert2(glist%geo%west,glist%geo%south,	&
     wx,wy,1,1,					        &
     glist%geo%projlon,				        &
     glist%geo%projlat,				        &
     glist%geo%projlat2,				&
     1)

 wxi = wx + glist%geo%dlon
 wyi = wy + glist%geo%dlat
      
 CALL reglambert2(glist%geo%west,glist%geo%south,       &
     wxi,wyi,1,1,					&
     glist%geo%projlon,				        &
     glist%geo%projlat,				        &
     glist%geo%projlat2,				&
     -1)


 ! Find upper right corner

 CALL reglambert2(glist%geo%west,glist%geo%south,	&
     wx,wy,1,1,					        &
     glist%geo%projlon,				        &
     glist%geo%projlat,				        &
     glist%geo%projlat2,				&
     1)

 wxi = wx + (glist%geo%nlon -1) * glist%geo%dlon
 wyi = wy + (glist%geo%nlat -1) * glist%geo%dlat
      
 CALL reglambert2(glist%geo%east,glist%geo%north,       &
     wxi,wyi,1,1,					&
     glist%geo%projlon,				        &
     glist%geo%projlat,				        &
     glist%geo%projlat2,				&
     -1)


 ! Update date 
 DO  j = 1,glist%nkey
    glist%key(j)%yy = k%yy
    glist%key(j)%mm = k%mm
    glist%key(j)%dd = k%dd
    glist%key(j)%hh = k%hh
    glist%key(j)%ff = k%ff
 ENDDO

 key = glist%key(1)

 !
 ! Print info if requested
 !

 IF (lgribprint) THEN
    call print_allkeys(glist%key(1:n),n)
    call print_geo(glist%geo)
 ENDIF

 geo = glist%geo

 ! Clear memory
 IF ( ALLOCATED(zz) ) DEALLOCATE(zz)
 IF ( ALLOCATED(yy) ) DEALLOCATE(yy)

 RETURN

 END SUBROUTINE openlfi
!SUBROUTINE print_mnhkey(key)
! USE typez
!
  !IMPLICIT NONE
!
  !TYPE(gribkey), INTENT(IN) :: key
  !CHARACTER(LEN=100) :: txt = ' '
  !CHARACTER(LEN=3)   :: num = ' '
!
  !IF ( key%name(1:5) == 'COVER' ) THEN
  !
  !txt = 'trans_tab( i ) = trans('''           &
  !//TRIM(key%name)//''','' '','' '',1,001,'   &
  !//key%name(6:8)//',000,112,''Ecoclimap type '//key%name(6:8)//''')'
  !ELSE
  !txt = 'trans_tab( i ) = trans('''//TRIM(key%name)//''','' '','' '',1,001,000,000,112,''XXX'')'
  !ENDIF

  !WRITE(6,'(A)')TRIM(txt)
  !WRITE(6,'(A)')' i = i + 1'

  !RETURN
 !END SUBROUTINE print_mnhkey
