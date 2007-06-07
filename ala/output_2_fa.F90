SUBROUTINE output_2_fa(inkey,nreadkey,outfile,allfld)
 
 !
 ! Output to FA file
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !


 ! Modules

 USE parkind1,         ONLY : jprb
 USE types,            ONLY : gribkey
 USE namelist_control, ONLY : outgeo,readkey,printlev
 USE spectral,         ONLY : setup_spectral,gps,do_spectral,nspec,espareord,sp_oro,spg
 USE griblist,         ONLY : print_gribkey
 USE fa_and_grib

 IMPLICIT NONE

 ! Input

 ! Input
 TYPE (gribkey),   INTENT(INOUT) :: inkey
 INTEGER,          INTENT(INOUT) :: nreadkey
 CHARACTER(LEN=*), INTENT(INOUT) :: outfile
 REAL,             INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER :: j,lev,iret,ounit

 REAL,             ALLOCATABLE :: spfld(:,:),spout(:)
 REAL(KIND=jprb),  ALLOCATABLE :: spout_b(:),gpout_b(:,:)

 ! This kind should be the same as in the lfi libraries
 CHARACTER(LEN=40) :: prefix = ' '

 TYPE(trans) :: t

 ! ----------------------------------------------------------------

 IF (printlev > 0 ) THEN
    WRITE(6,*)
    WRITE(6,*)' Start output '
    WRITE(6,*)
 ENDIF 

 IF ( ANY( readkey%nnn == 1 ) ) THEN

    !
    ! Biperiodice the field and do spectral transform
    !

    IF (do_spectral) CALL setup_spectral(outgeo)

    ALLOCATE(spfld(nspec,nreadkey))
    spfld = 0.

    DO j=1,nreadkey

       ! nnn == 1 is spectral
       ! nnn == 0 is gridpoint
       IF ( readkey(j)%nnn == 0    ) CYCLE

       !
       ! ALADIN expects the logarithm of pressure
       !
       IF ( readkey(j)%ppp == 001 ) allfld(:,:,j) = LOG(allfld(:,:,j))

       CALL biper(allfld(:,:,j),outgeo%nlon,outgeo%nlat,outgeo%nlon_e,outgeo%nlat_e)
       IF (printlev > 1 ) CALL print_gribkey('Biper:',readkey(j))
       CALL gps(spfld(:,j),nspec,allfld(:,:,j),outgeo%nlon,outgeo%nlat)
       IF (printlev > 1 ) CALL print_gribkey('Transform:',readkey(j))

    ENDDO

    ! If we have any spectral fields 
    ! the flag for spectral fields in FA fields should be set
    IF (ANY(readkey%nnn == 1 )) outgeo%cie = 1

 ENDIF

 !        
 ! Create a FA gridpoint file
 !


 ! Make header
 ounit = 20
 CALL makefa(ounit,outfile,nreadkey)

 ALLOCATE(spout(nspec))
 ALLOCATE(spout_b(nspec))
 ALLOCATE(gpout_b(outgeo%nlon,outgeo%nlat))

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
    ENDIF

    prefix = t%full_name//'< '
    SELECT CASE (readkey(j)%nnn) 
    CASE(0) 

       ! This is a gridpoint field

       !
       ! Surface pressure is saved as ln(ps)
       !
       IF ( readkey(j)%ppp == 001 .OR. 		&
            readkey(j)%ppp == 152) allfld(:,:,j) = LOG(allfld(:,:,j))
       gpout_b = allfld(:,:,j)
       CALL faienc(iret,ounit,trim(t%cpar),t%flev,trim(t%ctyp),gpout_b,.FALSE.)

    CASE(1)

       !
       ! This is a spectral field
       !

       CALL espareord(1,nspec,spout,spfld(:,j),.FALSE.)     
       spout_b = spout

       IF (( readkey(j)%ppp == 006 .OR. readkey(j)%ppp == 129) 	&
               .AND. ALLOCATED(sp_oro)) THEN
          WRITE(6,*)'Write spectral oro from climate file'
          CALL faienc(iret,ounit,'SPECSURF',0,'GEOPOTENTIEL',sp_oro,.TRUE.)
          DEALLOCATE(sp_oro) 
       ELSE
          CALL faienc(iret,ounit,trim(t%cpar),t%flev,trim(t%ctyp),spout_b,.TRUE.)
       ENDIF

    CASE DEFAULT

       WRITE(6,*)'Can not handle readkey%nnn = ', readkey(j)%nnn 
       CALL abort

    END SELECT

    IF (printlev > 1 ) CALL print_gribkey(prefix,readkey(j))

 ENDDO

 DEALLOCATE(spout)
 DEALLOCATE(spout_b)
 DEALLOCATE(gpout_b)

 ! Close fa file
 CALL lfifer(iret,ounit,'keep')

 RETURN

END SUBROUTINE output_2_fa
