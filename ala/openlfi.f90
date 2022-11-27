SUBROUTINE openlfi(fid)

 !
 ! Open an lfi used in SURFEX
 ! Examine and extract useful geographical info
 !
 ! Ulf Andrae, SMHI, 2005,2013
 !

 USE glkind,           ONLY : jpim,jprb,jpib,jprd
 USE typez,            ONLY : grib_api_key,geometry,trans, init_geo
 USE lfi_header,       ONLY : setup_lfi_header
 USE grib_api_list,    ONLY : glist,lgribinfo,lgribprint,lmakemean, &
                              init_grib_api_key,print_grib_api_key
 USE fa_and_grib,      ONLY : find_fa
 USE cadre,            ONLY : lfi_version, set_lfi_xundef,xundef
 USE namelist_control, ONLY : outkey, &
                              printlev,nobits_default
 USE rotations,        ONLY : reglambert2
 USE grib_api, ONLY : grib_new_from_samples,grib_set,grib_release

 IMPLICIT NONE


 ! Input
 
 INTEGER(KIND=jpim), INTENT(INOUT)  :: fid

 ! Local
 
 INTEGER(KIND=jpim) :: iret,ilen,ipos,ii,jj,n,i,j,&
                       icc,knrec,gid
 INTEGER(KIND=jpib),ALLOCATABLE :: zz(:)
 INTEGER(KIND=jpim), POINTER :: klun

 CHARACTER(LEN=17 ) :: cname
 CHARACTER(LEN=120) :: com

 REAL(KIND=jprb),   ALLOCATABLE :: yy(:,:)

 REAL(KIND=jprb) :: wx,wy,wxi,wyi,rpk

 TYPE(trans       ) :: t
 TYPE(grib_api_key) :: k
 TYPE(geometry), POINTER :: geo

 LOGICAL :: store_lfi_header = .TRUE.

 !---------------------------------------------------------------
 ! Init counter 

 n   = 0
 icc = 0
 geo => glist(fid)%geo

 ! Init types

 IF ( store_lfi_header ) CALL setup_lfi_header
 CALL init_grib_api_key(k)
 CALL init_geo(geo)

 ! Clone a GRIB1 message from a suitable example
 CALL grib_new_from_samples(gid,'GRIB1')
 CALL grib_set(gid,'centre',geo%center)

 klun   => glist(fid)%unit
 k%date = 20051219
 k%time = 0
 k%endstep = 0

 !
 !      Open LFI file
 !

 IF ( printlev > 0 ) WRITE(6,'(2A)')'Open:', TRIM(glist(fid)%fname)

 CALL lfiouv(iret,klun,.true.,TRIM(glist(fid)%fname),'OLD',.true.,.false.,0,1,knrec)

 ! 
 ! Loop over each part and extract what is useful
 !

 HEADER_LOOP : DO

   ! Get next record name & length
   CALL lficas(iret,klun,cname,ilen,ipos,.FALSE.)

   IF ( ilen > 0 ) THEN

      IF (ALLOCATED(zz)) DEALLOCATE(zz)
      ALLOCATE(zz(ilen))

      ! Read
      CALL lfilec(iret,klun,cname,zz,ilen)  

      ! Get comment
      IF (lgribinfo .OR. store_lfi_header) THEN
         com = ' '
         ii=zz(2)
         DO jj=1,min(ii,len(com)) 
            com(jj:jj)=char(zz(jj+2)) 
         ENDDO 
      ENDIF

   ENDIF

   ! End of file
   IF (ilen == 0) EXIT

   ii = zz(2)+3

   IF (lgribinfo) WRITE(6,*)'CHECK:',TRIM(cname),' | ',TRIM(com)

   SELECT CASE (TRIM(cname))

   CASE('RPK')
     rpk = TRANSFER(zz(ii),1.0_jprd)
     IF ( rpk == 0.0_jprb ) THEN
        ! Mercator
        geo%gridtype = 'mercator'
     ELSEIF ( rpk > 0.0_jprb .AND. rpk < 1.0_jprb ) THEN
        ! Lambert
        geo%gridtype = 'lambert'
     ELSEIF ( rpk == 1.0_jprb ) THEN
        ! Polar stereographic
        geo%gridtype = 'polarstereographic'
     ELSE
        WRITE(6,*)'Cannot handle this projection',rpk
     ENDIF

     IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
     CALL store_conf(cname,com,ilen,ii,zz)
   CASE('DTCUR%TDATE')
         IF (outkey%date == -1) THEN
          k%date = zz(ii  )*10000+zz(ii+1)*100+zz(ii+2)
         ELSE
          k%time    = outkey%time
          k%endstep = outkey%endstep
         ENDIF
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',zz(ii:ii+2)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('DTCUR%TIME')
         IF (outkey%time == -1) THEN
          !
          ! Only valid time is stored in lfi files
          ! not the forecast length
          ! Use namelist variables to set correct time
          !
          k%time = ( FLOOR(TRANSFER(zz(ii),1.0_jprd))/36+ &
                     MOD(NINT(TRANSFER(zz(ii),1.0_jprd)),3600)/60) * 100
          k%endstep = 0
         ELSE
          k%time    = outkey%time
          k%endstep = outkey%endstep
         ENDIF
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('VERSION')
         lfi_version = zz(ii)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',zz(ii)
         CALL set_lfi_xundef(lfi_version)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('IMAX')
         geo%nlon = zz(ii)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',zz(ii)
         icc = icc + 1
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('JMAX')
         geo%nlat = zz(ii)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',zz(ii)
         icc = icc + 1
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('LATORI','LATOR')
         geo%south    = TRANSFER(zz(ii  ),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('LONORI','LONOR')
         geo%west     = TRANSFER(zz(ii  ),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('LAT0')
         geo%projlat  = TRANSFER(zz(ii  ),1.0_jprd)
         geo%projlat2 = TRANSFER(zz(ii  ),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('LON0')
         geo%projlon  = TRANSFER(zz(ii  ),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('XHAT')
         geo%dlon = TRANSFER(zz(ii+1),1.0_jprd) - &
                               TRANSFER(zz(ii  ),1.0_jprd) 
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii+1),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('YHAT')
         geo%dlat = TRANSFER(zz(ii+1),1.0_jprd) - &
                               TRANSFER(zz(ii  ),1.0_jprd) 
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii+1),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE DEFAULT
      IF ( (ilen-ii+1) ==           &
           ( geo%nlon*   &
             geo%nlat+   &
             geo%nlon*2+ &
            (geo%nlat+2)*2) .AND. icc == 2) THEN

        ! This is a field
        CALL store_conf(cname,com,ilen,0,zz)
        n = n + 1
        CALL find_fa(cname,t)
        glist(fid)%key(n) = grib_api_key(t%levtype,'#',TRIM(cname),    &
                               t%unit,t%txt,                           &
                               '#','#',                                &
                               t%pid,1,t%t2v,t%level,                  &
                               k%date,k%time,0,k%endstep,              &
                               0,0,0,-1,nobits_default,-1,t%tri,       &
                               -1,-1,0,-1,0,-1,                       &
                               0._jprb,0._jprb,0._jprb,0._jprb,        &
                               .TRUE.,.FALSE.)

        CALL is_this_a_vector_field(glist(fid)%key(n))

        ! Get the corresponding shortname
        ! CALL get_shortname(gid,glist(fid)%key(n))

        glist(fid)%nkey   = n

        IF ( lmakemean ) THEN
         IF (ALLOCATED(yy)) DEALLOCATE(yy)
         ALLOCATE(yy(geo%nlon,geo%nlat))

         ! LFI files are stored as
         !
         ! 9999
         ! 9XX9
         ! 9XX9
         ! 9999
         !
         ! where 9 is a dummy value and X a real value
         !

         ii=zz(2)+2+1+geo%nlon+1+1
         jj=geo%nlon*geo%nlat
         DO j=1,geo%nlat
          DO i=1,geo%nlon
              yy(i,j)=TRANSFER(zz( (j-1)*(geo%nlon+2) + i + ii ),1.0_jprd)
          ENDDO
         ENDDO

         CALL calc_fld_stat(geo%nlon,    &
                            geo%nlat,    &
                            yy,xundef,.TRUE.,       &
                            glist(fid)%key(n)%fmin, &
                            glist(fid)%key(n)%fmen, &
                            glist(fid)%key(n)%fmax, &
                            glist(fid)%key(n)%fstd, &
                            glist(fid)%key(n)%nmiss)

        ENDIF

         IF (lgribinfo) WRITE(6,*)'FIELD ',TRIM(cname)
      ELSE
         CALL store_conf(cname,com,ilen,ii,zz)
      ENDIF
   END SELECT

 ENDDO HEADER_LOOP


 !
 ! Lambert projection is the only one implemented at the moment
 !

 geo%gridtype = 'lambert'
 geo%nlev     = 0
 !ALLOCATE(glist(fid)%ahalf(1),glist(fid)%bhalf(1))
 !glist(fid)%ahalf = 0.0_jprb
 !glist(fid)%bhalf = 1.0_jprb

 IF ( geo%gridtype == 'lambert' ) THEN

 !
 ! Adjust lower left corner
 !

 CALL reglambert2(geo%west,geo%south, &
     wx,wy,                           &
     geo%projlon,                     &
     geo%projlat,                     &
     geo%projlat2,                    &
     1)

 wxi = wx + geo%dlon
 wyi = wy + geo%dlat
      
 CALL reglambert2(geo%west,geo%south, &
     wxi,wyi,                         &
     geo%projlon,                     &
     geo%projlat,                     &
     geo%projlat2,                    &
     -1)


 ! Find upper right corner

 CALL reglambert2(geo%west,geo%south, &
     wx,wy,                           &
     geo%projlon,                     &
     geo%projlat,                     &
     geo%projlat2,                    &
     1)

 wxi = wx + (geo%nlon -1) * geo%dlon
 wyi = wy + (geo%nlat -1) * geo%dlat
      
 CALL reglambert2(geo%east,geo%north, &
     wxi,wyi,                         &
     geo%projlon,                     &
     geo%projlat,                     &
     geo%projlat2,                    &
     -1)

 ELSE
   WRITE(6,*)'Cannot handle this projection',geo%gridtype
   CALL abort
 ENDIF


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

   DO  j = 1,glist(fid)%nkey
     cname = glist(fid)%key(j)%faname // '>'
     CALL print_grib_api_key(cname,glist(fid)%key(j))
   ENDDO

   CALL print_geo(geo)

 ENDIF


 CALL grib_release(gid)

 ! Clear memory
 IF ( ALLOCATED(zz) ) DEALLOCATE(zz)
 IF ( ALLOCATED(yy) ) DEALLOCATE(yy)
 NULLIFY(klun)
 NULLIFY(geo)

 RETURN

 END SUBROUTINE openlfi
