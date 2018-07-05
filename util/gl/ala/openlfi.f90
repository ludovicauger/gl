SUBROUTINE openlfi(klun,infile)

 !
 ! Open lfi file used in SURFEX
 ! Examine and extract useful geographical info
 !
 ! Ulf Andrae, SMHI, 2005
 !

 USE glkind, ONLY: jpim,jprb,jprd
 USE typez
 USE lfi_header
 USE griblist
 USE fa_and_grib
 USE cadre, ONLY : lfi_version, set_lfi_xundef,xundef
 USE namelist_control, ONLY : outkey,lpgdfile, &
                              printlev,nobits_default,maxkey

 IMPLICIT NONE


 ! Input
 
 INTEGER(KIND=jpim), INTENT(IN )  :: klun
 CHARACTER(LEN=*),   INTENT(IN )  :: infile
 !TYPE(geometry),    INTENT(OUT)  :: geo
 !TYPE(gribkey),     INTENT(OUT)  :: key


 ! Local
 
 INTEGER(KIND=jpim) :: iret,ilen,ipos,ii,jj,n,i,j,&
                       icc
 INTEGER(KIND=jpim) :: knrec
 CHARACTER(LEN=16 ) :: cname
 CHARACTER(LEN=120) :: com

 INTEGER(KIND=jpib),ALLOCATABLE :: zz(:)
 REAL(KIND=jprb),   ALLOCATABLE :: yy(:,:)

 REAL(KIND=jprb) :: wx,wy,wxi,wyi,rpk

 TYPE(trans  ) :: t
 TYPE(gribkey) :: k

 LOGICAL :: store_lfi_header = .TRUE.

 !---------------------------------------------------------------
 ! Init counter 

 n   = 0
 icc = 0

 ! Init types

 IF ( store_lfi_header ) CALL setup_lfi_header
 CALL allocate_gribhead(glist,maxkey)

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

   CASE('DIM_NATURE')
     ! This is PGD file so we do not rotate any winds
     lpgdfile = .TRUE.
     CALL store_conf(cname,com,ilen,ii,zz)
   CASE('RPK')
     rpk = TRANSFER(zz(ii),1.0_jprd)
     IF ( rpk == 0.0_jprb ) THEN
        ! Mercator
        glist%geo%projection = 1
     ELSEIF ( rpk > 0.0_jprb .AND. rpk < 1.0_jprb ) THEN
        ! Lambert
        glist%geo%projection = 3
     ELSEIF ( rpk == 1.0_jprb ) THEN
        ! Polar stereographic
        glist%geo%projection = 5
     ELSE
        WRITE(6,*)'Cannot handle this projection',rpk
     ENDIF
     IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
     CALL store_conf(cname,com,ilen,ii,zz)
   CASE('DTCUR%TDATE')
         IF (outkey%yy == -1) THEN
          k%yy = zz(ii  )
          k%mm = zz(ii+1)
          k%dd = zz(ii+2)
         ELSE
          k%yy = outkey%yy
          k%mm = outkey%mm
          k%dd = outkey%dd
         ENDIF
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',zz(ii:ii+2)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('DTCUR%TIME')
         IF (outkey%yy == -1) THEN
          !
          ! Only valid time is stored in lfi files
          ! not the forecast length
          ! Use namelist variables to set correct time
          !
          k%hh = FLOOR(TRANSFER(zz(ii),1.0_jprd))/3600
          k%mn = MOD(NINT(TRANSFER(zz(ii),1.0_jprd)),3600)/60
          k%ff = 0
         ELSE
          k%hh = outkey%hh
          k%mn = outkey%mn
          k%ff = outkey%ff
         ENDIF
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('VERSION')
         lfi_version = zz(ii)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',zz(ii)
         CALL set_lfi_xundef(lfi_version)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('IMAX')
         glist%geo%nlon = zz(ii)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',zz(ii)
         icc = icc + 1
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('JMAX')
         glist%geo%nlat = zz(ii)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',zz(ii)
         icc = icc + 1
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('LATORI','LATOR')
         glist%geo%south    = TRANSFER(zz(ii  ),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('LONORI','LONOR')
         glist%geo%west     = TRANSFER(zz(ii  ),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('LAT0')
         glist%geo%projlat  = TRANSFER(zz(ii  ),1.0_jprd)
         glist%geo%projlat2 = TRANSFER(zz(ii  ),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('LON0')
         glist%geo%projlon  = TRANSFER(zz(ii  ),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('XHAT')
         glist%geo%dlon     = TRANSFER(zz(ii+1),1.0_jprb) - &
                              TRANSFER(zz(ii  ),1.0_jprb) 
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprb)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii+1),1.0_jprb)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE('YHAT')
         glist%geo%dlat     = TRANSFER(zz(ii+1),1.0_jprd) - &
                              TRANSFER(zz(ii  ),1.0_jprd) 
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii),1.0_jprd)
         IF (lgribinfo) WRITE(6,*)'  ',TRIM(cname),' ',TRANSFER(zz(ii+1),1.0_jprd)
         CALL store_conf(cname,com,ilen,ii,zz)
   CASE DEFAULT
      IF ( (ilen-ii+1) ==                   &
           ( glist%geo%nlon*glist%geo%nlat+ &
             glist%geo%nlon*2+              &
            (glist%geo%nlat+2)*2) .AND. icc == 2) THEN

        ! This is a field
        CALL store_conf(cname,com,ilen,0,zz)
        n = n + 1
        CALL find_fa(cname,t)
        glist%key(n) = gribkey(t%tab,t%par,t%lev,t%typ,               &
                               k%yy,k%mm,k%dd,k%hh,k%mn,k%ff,         &
                               0,0,0,0,0,nobits_default,t%tri,        &
                               0._jprb,0._jprb,0._jprb,0._jprb,       &
                               TRIM(cname),.TRUE.,.FALSE.)
        glist%nkey   = n

        IF ( lmakemean ) THEN
        IF (ALLOCATED(yy)) DEALLOCATE(yy)
        ALLOCATE(yy(glist%geo%nlon,glist%geo%nlat))

        ! LFI files are stored as
        !
        ! 9999
        ! 9XX9
        ! 9XX9
        ! 9999
        !
        ! where 9 is a dummy value and X a real value
        !

        !WRITE(6,*)zz(2)+2
        ii=zz(2)+2+1+glist%geo%nlon+1+1
        jj=glist%geo%nlon*glist%geo%nlat
        DO j=1,glist%geo%nlat
          DO i=1,glist%geo%nlon
              yy(i,j)=TRANSFER(zz( (j-1)*(glist%geo%nlon+2) + i + ii ),1.0_jprd)
          !   WRITE(6,*) (j-1)*(glist%geo%nlon+2) + i + ii,yy(i,j),i,j
          ENDDO
        ENDDO

        CALL calc_fld_stat(glist%geo%nlon,    &
                           glist%geo%nlat,    &
                           yy,xundef,         &
                           glist%key(n)%fmin, &
                           glist%key(n)%fmen, &
                           glist%key(n)%fmax, &
                           glist%key(n)%fstd,.TRUE.)

        ENDIF

        IF (lgribinfo) WRITE(6,*)'  FIELD ',TRIM(cname)
      ELSE
         CALL store_conf(cname,com,ilen,ii,zz)
      ENDIF
   END SELECT

 ENDDO HEADER_LOOP


 !
 ! Lambert projection is the only one implemented at the moment
 !

 glist%geo%projection = 3
 glist%geo%nlev       = 0
 ALLOCATE(glist%ahalf(1),glist%bhalf(1))
 glist%ahalf = 0.0_jprb
 glist%bhalf = 1.0_jprb

 IF ( glist%geo%projection == 3 ) THEN

 !
 ! Adjust lower left corner
 !

 CALL reglambert2(glist%geo%west,glist%geo%south,       &
     wx,wy,1,1,                                         &
     glist%geo%projlon,                                 &
     glist%geo%projlat,                                 &
     glist%geo%projlat2,                                &
     1)

 wxi = wx + glist%geo%dlon
 wyi = wy + glist%geo%dlat
      
 CALL reglambert2(glist%geo%west,glist%geo%south,       &
     wxi,wyi,1,1,                                       &
     glist%geo%projlon,                                 &
     glist%geo%projlat,                                 &
     glist%geo%projlat2,                                &
     -1)


 ! Find upper right corner

 CALL reglambert2(glist%geo%west,glist%geo%south,       &
     wx,wy,1,1,                                         &
     glist%geo%projlon,                                 &
     glist%geo%projlat,                                 &
     glist%geo%projlat2,                                &
     1)

 wxi = wx + (glist%geo%nlon -1) * glist%geo%dlon
 wyi = wy + (glist%geo%nlat -1) * glist%geo%dlat
      
 CALL reglambert2(glist%geo%east,glist%geo%north,       &
     wxi,wyi,1,1,                                       &
     glist%geo%projlon,                                 &
     glist%geo%projlat,                                 &
     glist%geo%projlat2,                                &
     -1)

 ELSE
   WRITE(6,*)'Cannot handle this projection',glist%geo%projection
   CALL abort
 ENDIF


 ! Update date 
 DO  j = 1,glist%nkey
    glist%key(j)%yy = k%yy
    glist%key(j)%mm = k%mm
    glist%key(j)%dd = k%dd
    glist%key(j)%hh = k%hh
    glist%key(j)%ff = k%ff
 ENDDO

 !
 ! Print info if requested
 !

 IF (lgribprint) THEN
    call print_allkeys(glist%key(1:n),n)
    call print_geo(glist%geo)
 ENDIF

 ! Clear memory
 IF ( ALLOCATED(zz) ) DEALLOCATE(zz)
 IF ( ALLOCATED(yy) ) DEALLOCATE(yy)

 RETURN

 END SUBROUTINE openlfi
