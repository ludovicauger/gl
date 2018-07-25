SUBROUTINE output_2_fa(outkey,nreadkey,outfile,allfld)
 
 !
 ! Output to FA file
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !


 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : gribkey
 USE namelist_control, ONLY : outgeo,readkey,printlev,mars_oro_param,&
                              output_format,rmisval,letkf,outgeofile
 USE spectral,         ONLY : setup_spectral,gps,do_spectral,nspec,&
      &espareord,sp_oro,spg,clear_spectral
 USE griblist,         ONLY : print_gribkey,glist,lmakemean
 USE fa_and_grib
 USE lfi_header

 IMPLICIT NONE

 ! Input

 ! Input
 TYPE(gribkey),               INTENT(INOUT) :: outkey
 INTEGER(KIND=jpim),          INTENT(INOUT) :: nreadkey
 CHARACTER(LEN=*),            INTENT(INOUT) :: outfile
 REAL(KIND=jprb),             INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: j,iret,ounit,ilen,ilenc,i,k,l
 INTEGER(KIND=jpim) :: IREP,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL,INGRIG

 REAL(KIND=jprb),  ALLOCATABLE :: spfld(:),spout(:),gpout(:,:)

 LOGICAL :: lmusc = .FALSE.

 ! This kind should be the same as in the lfi libraries
 CHARACTER(LEN=40) :: prefix = ' '
 CHARACTER(LEN=15) :: cdum

 TYPE(trans)   :: t
 TYPE(gribkey) :: key

 REAL(KIND=8), ALLOCATABLE :: iwork(:)

 INTEGER :: nr_pts_active

 TYPE(gribkey) :: dummykey
 INTEGER(KIND=jpim) :: dummyrec
 INTEGER(KIND=jpim) :: outgeounit=21

 ! ----------------------------------------------------------------

 IF (printlev > 0 ) THEN
    WRITE(6,*)
    WRITE(6,*)' Start output '
    WRITE(6,*)
 ENDIF 

 IF ( TRIM(output_format) == 'MUSC_FORCING_FA' ) THEN
   outgeo%nlon   = 1
   outgeo%nlat   = 4
   outgeo%nlon_e = 0
   outgeo%nlat_e = 0
   outgeo%nlon_i = 0
   outgeo%nlat_i = 0
   outgeo%truncx = 0
   outgeo%truncy = 1
   lmusc = .TRUE.
   CALL clear_spectral
 ELSE 
   lmusc = .FALSE.
 ENDIF

 IF ( TRIM(output_format) == 'FA' .AND. letkf ) THEN
   outgeo%nlon_e = 11
   outgeo%nlat_e = 11
   outgeo%nlon_i = 8
   outgeo%nlat_i = 8
   call openfa(outgeounit,trim(outgeofile),outgeo,dummykey,dummyrec)
 ENDIF

 IF ( outgeo%truncx == 0 .AND. outgeo%truncy == 0 .AND. .NOT. lmusc ) THEN
   outgeo%truncx = FLOOR((outgeo%nlon - 2 ) / 2._jprb )
   outgeo%truncy = FLOOR((outgeo%nlat - 2 ) / 2._jprb )
 ENDIF

 IF ( ANY( readkey%nnn == 1 ) ) THEN

    !
    ! Biperiodice the field and do spectral transform
    !

    IF (do_spectral) CALL setup_spectral(outgeo)

    ALLOCATE(spfld(nspec))
    spfld = 0._jprb

    ! If we have any spectral fields 
    ! the flag for spectral fields in FA fields should be set
    outgeo%cie = 1

 ENDIF

 !        
 ! Create a FA gridpoint/spectral file
 !


 ! Make header
 ounit = 20

 ! Find out which date to use
 !

 IF ( outkey%yy /=-1 ) THEN
    ! Copy date and time information from the namelist
    key = outkey
 ELSE
    ! Find the first appropriate non ASIMOF field
    j = 1
    DO WHILE ( glist%key(j)%ppp == 254 ) 
      j = j + 1
    ENDDO
    key = glist%key(j)
 ENDIF

 CALL makefa(ounit,outfile,nreadkey,outgeo,key)

 IF ( lmusc ) THEN
      INGRIG = 0
      CALL FAVEUR(IREP,ounit,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
      CALL FAGOTE(IREP,ounit,INGRIG,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
 ENDIF

 ALLOCATE(spout(nspec))
 ALLOCATE(gpout(outgeo%nlon,outgeo%nlat))

 DO j=1,nreadkey

    IF ( .NOT. readkey(j)%lwrite ) CYCLE

    IF ( readkey(j)%ttt == 109 .AND. readkey(j)%lll > outgeo%nlev ) THEN
       CALL print_gribkey('Skip:',readkey(j))
       CYCLE
    ENDIF

    IF ( readkey(j)%ppp == 254 .AND. readkey(j)%lll == 65535 ) CYCLE

    IF (readkey(j)%name /= '#' ) THEN
       CALL find_fa(readkey(j)%name,t)
    ELSE
       CALL find_grb(readkey(j),t,1)
          IF ( t%par == -1 ) THEN
          CALL print_gribkey('No translation found for:',readkey(j))
          CALL abort
       ENDIF 
    ENDIF
    prefix = t%full_name//'< '

    IF ( lmakemean ) THEN
      CALL calc_fld_stat(outgeo%nlon,outgeo%nlat, &
           allfld(:,:,j),rmisval, &
           readkey(j)%fmin,readkey(j)%fmen,readkey(j)%fmax,readkey(j)%fstd,.TRUE.)
      CALL print_gribkey(prefix,readkey(j))
    ENDIF

    prefix = t%full_name//'< '
    SELECT CASE (readkey(j)%nnn) 
    CASE(0) 

       ! This is a gridpoint field

       !
       ! Surface pressure is saved as ln(ps)
       !

       ! Store logarithm of pressure
       IF ( TRIM(readkey(j)%name) == 'SURFPRESSION' .OR. readkey(j)%ppp == 001 )  &
          allfld(:,:,j) = LOG(allfld(:,:,j))

       IF ( lmusc ) THEN
          gpout(1,1:outgeo%nlat) = allfld(1,1,j)
          CALL faienc(iret,ounit,trim(t%cpar),t%flev,trim(t%ctyp),    &
                      gpout,.FALSE.)
       ELSE
          CALL faienc(iret,ounit,trim(t%cpar),t%flev,trim(t%ctyp),    &
                      allfld(:,:,j),.FALSE.)
       ENDIF

    CASE(1)

       !
       ! This is a spectral field
       !

       IF ( .NOT. lmusc ) THEN
          IF ( printlev > 1 ) CALL print_gribkey('Biper:',readkey(j))
          CALL ETIBIHIE(outgeo%nlon,outgeo%nlat, &
               1,outgeo%nlon-outgeo%nlon_e,      &
               outgeo%nlat-outgeo%nlat_e,1,      &
               outgeo%nlon,allfld(:,:,j),        &
               .TRUE.,.TRUE.,0)
       ENDIF

       ! Store logarithm of pressure
       IF ( TRIM(readkey(j)%name) == 'SURFPRESSION') allfld(:,:,j) = LOG(allfld(:,:,j))

       IF ( lmusc ) THEN
          gpout(1,1:outgeo%nlat) = allfld(1,1,j)
          CALL gps(spfld,nspec,gpout,outgeo%nlon,outgeo%nlat)
       ELSE
          CALL gps(spfld,nspec,allfld(:,:,j),outgeo%nlon,outgeo%nlat)
       ENDIF
       IF (printlev > 1 ) CALL print_gribkey('Transform:',readkey(j))

       CALL espareord(1,nspec,spout,spfld,.FALSE.)     

       IF (( readkey(j)%ppp == 006 .OR. readkey(j)%ppp == mars_oro_param(1) ) &
            &   .AND. ALLOCATED(sp_oro)) THEN
          WRITE(6,*)'Write spectral oro from climate file'
          CALL faienc(iret,ounit,'SPECSURF',0,'GEOPOTENTIEL',sp_oro,.TRUE.)
          DEALLOCATE(sp_oro) 
       ELSE
          CALL faienc(iret,ounit,trim(t%cpar),t%flev,trim(t%ctyp),spout,.TRUE.)
       ENDIF

    CASE DEFAULT

       WRITE(6,*)'Can not handle readkey%nnn = ', readkey(j)%nnn 
       CALL abort

    END SELECT

    IF (printlev > 1 ) CALL print_gribkey(prefix,readkey(j))

 ENDDO

 DEALLOCATE(spout)

 IF(ALLOCATED(spfld)) DEALLOCATE(spfld)

 IF ( lfih%nc > 0 ) THEN

  !
  ! Write surfex information if available
  !

  IF ( lmusc ) THEN

   !
   ! Modify the number of points information
   !
   CALL get_lfih_ind('DIM_FULL',i)
   lfih%conf(i)%val=outgeo%nlon*outgeo%nlat
   CALL get_lfih_ind('IMAX',i)
   lfih%conf(i)%val=outgeo%nlon
   CALL get_lfih_ind('JMAX',i)
   lfih%conf(i)%val=outgeo%nlat

   DO j=1,ntiles
    cdum = 'DIM_'//TRIM(tiles(j))
    CALL get_lfih_ind(cdum,i)
    IF ( i > 0 ) THEN
     cdum = 'FRAC_'//TRIM(tiles(j))
     lfih%conf(i)%val = &
     nr_pts_active(cdum,1,1,nreadkey,allfld,-1.0_jprb) * outgeo%nlat
    ENDIF
   ENDDO

  ENDIF

  DO i=1,lfih%nc

   ! 
   ! Write the non data fields
   ! 

   IF ( lfih%conf(i)%com == 'X1') CYCLE

   ilen  = SIZE(lfih%conf(i)%val)
   IF ( ilen == 0 ) CYCLE
   prefix ='SFX.'//TRIM(lfih%conf(i)%txt)
   CALL lfiecr(iret,ounit,TRIM(prefix),lfih%conf(i)%val,ilen)

  ENDDO

  IF( ALLOCATED(idim1) ) &
  DEALLOCATE(idim1,idim2,ibuf_name,ibuf_type)
  ibuf_size=lfih%nc

  ALLOCATE(idim1(ibuf_size), &
           idim2(ibuf_size), &
           ibuf_name(32*ibuf_size), &
           ibuf_type(2*ibuf_size))

  ! Set the type and first dimension
  l=1
  idim1 = -1 
  DO j = 1,lfih%nc
   DO k = 1,2
     ibuf_type(l)=ICHAR(lfih%conf(j)%com(k:k))
     l=l+1
   ENDDO
   SELECT CASE(lfih%conf(j)%com)
    CASE('L1')
     idim1(j) = SIZE(lfih%conf(j)%val)
    CASE('X1')
     idim1(j) = outgeo%nlon*outgeo%nlat
    CASE('X2')
     idim1(j) = outgeo%nlon*outgeo%nlat
   END SELECT
  ENDDO

  ! Set the second dimension properly
  idim2 = 0
  DO j=1,nreadkey
    IF ( .NOT. readkey(j)%lwrite ) CYCLE
    CALL get_lfih_ind(readkey(j)%name(5:),i)
    IF ( i > 0 ) THEN
      IF ( lfih%conf(i)%com == 'X2' ) &
      idim2(i) = idim2(i) + 1
    ENDIF 
  ENDDO
  WHERE( idim2 == 0 ) idim2 = -1

  ! Set the names
  l=1
  DO j = 1,lfih%nc
   DO k = 1,32
     ibuf_name(l)=ICHAR(lfih%conf(j)%txt(k:k))
     l=l+1
   ENDDO
  ENDDO

  CALL lfiecr(iret,ounit,'SFX._FBUF_SIZE',ibuf_size,1)
  CALL lfiecr(iret,ounit,'SFX._FBUF_DIM1',idim1,SIZE(idim1))
  CALL lfiecr(iret,ounit,'SFX._FBUF_DIM2',idim2,SIZE(idim2))
  CALL lfiecr(iret,ounit,'SFX._FBUF_NAME',ibuf_name,SIZE(ibuf_name))
  CALL lfiecr(iret,ounit,'SFX._FBUF_TYPE',ibuf_type,SIZE(ibuf_type))

  CALL clear_lfi_header

 ENDIF

 ! Close fa file
 CALL lfifer(iret,ounit,'keep')

 RETURN

END SUBROUTINE output_2_fa
