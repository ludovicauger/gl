SUBROUTINE output_2_fa(outkey,nreadkey,outfile,allfld)
 
 !
 ! Output to FA file
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !


 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : gribkey
 USE namelist_control, ONLY : outgeo,readkey,printlev,mars_oro_param
 USE spectral,         ONLY : setup_spectral,gps,do_spectral,nspec,&
      &espareord,sp_oro,spg,LNOEXTZ, NGPTOT
 USE griblist,         ONLY : print_gribkey,glist
 USE fa_and_grib

 IMPLICIT NONE

 ! Input

 ! Input
 TYPE(gribkey),               INTENT(INOUT) :: outkey
 INTEGER(KIND=jpim),          INTENT(INOUT) :: nreadkey
 CHARACTER(LEN=*),            INTENT(INOUT) :: outfile
 REAL(KIND=jprb),             INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: j,iret,ounit

 REAL(KIND=jprb),  ALLOCATABLE :: spfld(:),spout(:),gpout(:,:)

 ! This kind should be the same as in the lfi libraries
 CHARACTER(LEN=40) :: prefix = ' '

 TYPE(trans)   :: t
 TYPE(gribkey) :: key

 ! ----------------------------------------------------------------

 IF (printlev > 0 ) THEN
    WRITE(6,*)
    WRITE(6,*)' Start output '
    WRITE(6,*)
 ENDIF 

 IF ( outgeo%truncx == 0 .OR. outgeo%truncy == 0 ) THEN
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
    SELECT CASE (readkey(j)%nnn) 
    CASE(0) 

       ! This is a gridpoint field

       !
       ! Surface pressure is saved as ln(ps)
       !

       WRITE(6,*)'FIELD:',TRIM(readkey(j)%name)
       ! Store logarithm of pressure
!      IF ( TRIM(readkey(j)%name) == 'SURFPRESSION' .AND. MINVAL(allfld(:,:,j)) > 0._jprb) THEN
       IF ( TRIM(readkey(j)%name) == 'SURFPRESSION') THEN
       WRITE(6,*)'LOG PS!!!!'
       allfld(:,:,j) = LOG(allfld(:,:,j))
       ENDIF

       CALL faienc(iret,ounit,trim(t%cpar),t%flev,trim(t%ctyp),    &
                   allfld(:,:,j),.FALSE.)

    CASE(1)

       !
       ! This is a spectral field
       !

       CALL ETIBIHIE(outgeo%nlon,outgeo%nlat, &
            1,outgeo%nlon-outgeo%nlon_e,      &
            outgeo%nlat-outgeo%nlat_e,1,      &
            outgeo%nlon,allfld(:,:,j),        &
            .TRUE.,.TRUE.,0)

       ! Store logarithm of pressure
       !IF ( TRIM(readkey(j)%name) == 'SURFPRESSION' .AND. MINVAL(allfld(:,:,j)) > 0._jprb) THEN
       IF ( TRIM(readkey(j)%name) == 'SURFPRESSION') THEN
       WRITE(6,*)'LOG PS!!!!'
       allfld(:,:,j) = LOG(allfld(:,:,j))
       ENDIF

       IF (printlev > 1 ) CALL print_gribkey('Biper:',readkey(j))
       CALL gps(spfld,nspec,allfld(:,:,j),outgeo%nlon,outgeo%nlat)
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

 ! Close fa file
 CALL lfifer(iret,ounit,'keep')

 RETURN

END SUBROUTINE output_2_fa
