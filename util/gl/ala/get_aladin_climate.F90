SUBROUTINE get_aladin_climate(nclimkey,climkey,nlon,nlat,	&
                              climfld,climoro,climfil,		&
                              read_surface_fields )

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE cadre
 USE griblist
 USE konstants, ONLY : refpres
 USE spectral,  ONLY : sp_oro,nspec,do_spectral,setup_spectral,&
   & espareord,spg,truncx,LNOEXTZ,NGPTOT
 USE fa_and_grib
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE

 INTEGER(KIND=jpim),          INTENT(INOUT) :: nclimkey,nlon,nlat
 TYPE(gribkey),    INTENT(INOUT) :: climkey(nclimkey)
 REAL(KIND=jprb),             INTENT(INOUT) :: climfld(nlon,nlat,nclimkey)
 REAL(KIND=jprb),             INTENT(OUT  ) :: climoro(nlon,nlat)
 CHARACTER(LEN=*), INTENT(IN   ) :: climfil
 LOGICAL         , INTENT(OUT  ) :: read_surface_fields

 INTEGER(KIND=jpim), PARAMETER :: klun = 23

 INTEGER(KIND=jpim) :: knrec,iret,ibari,ibari2,i
 INTEGER(KIND=jpim) :: kngrib,knbits,kstron,puila

 TYPE(geometry) :: climgeo
 TYPE(gribkey)  :: key
 TYPE(trans)    :: t

 REAL(KIND=jprb) :: fld(nlon,nlat)

 LOGICAL :: lexist,lspectral

 ! ---------------------------------------------------------------------------

 !
 ! Read target climate file orography
 ! This is used in the vertical interpolation
 ! and also written to the output file
 !

 use_saved_cadre = .TRUE.
 CALL openfa(klun,climfil,climgeo,key,knrec)

 IF (climgeo%nlon /= nlon .OR.           &
     climgeo%nlat /= nlat ) THEN
    WRITE(6,*)'Dimensions from climate file does not'
    WRITE(6,*)'match output file, ABORT!'
    WRITE(6,*)'Climate:',climgeo%nlon,climgeo%nlat
    WRITE(6,*)'Output :', nlon, nlat
    WRITE(6,*)'match output file, ABORT!'
    CALL ABORT
 ENDIF

 CALL faitou(iret,klun,.true.,climfil,'OLD',.true.,.true.,0,ibari,ibari2,'CLIMATE')
 CALL lfinim(iret,klun,0)         ! lower print level
 CALL lfimst(iret,klun,0)         ! do not print stats

 !
 ! Read spectral orography to be written later.
 ! This is done to make sure we get no truncation
 ! of the orography
 ! 

 IF (do_spectral) CALL setup_spectral(climgeo)
 IF(.NOT.LNOEXTZ) THEN
   IF (ALLOCATED(sp_oro)) DEALLOCATE(sp_oro)
   ALLOCATE(sp_oro(nspec))
   WRITE(6,*)'Read spectral orography from get_climate_aladin'
   CALL facile(iret,klun,'SPECSURF'    ,0,'GEOPOTEN',sp_oro,.TRUE.)
 ENDIF

 !
 ! Gridpoint orography 
 !
   
  WRITE(6,*)'Read gridpoint orography'
  CALL facile(iret,klun,'SURF'    ,0,'GEOPOTENTIEL',fld,.FALSE.)
  IF (iret /= 0) CALL abort
  climoro = fld

 !
 ! Read the rest of the fields defined in setup_aladin.f90
 !

 read_surface_fields = .FALSE.

 DO i=1,nclimkey

    CALL find_grb(climkey(i),t,1)
    IF ( t%par == -1 ) THEN
       CALL print_gribkey('No translation found for:',climkey(i))
       CALL abort
    ENDIF 

    CALL fanion(iret,klun,t%cpar,t%flev,t%ctyp,      &
             lexist,lspectral,                  &
             kngrib,knbits,kstron,puila)

    IF ( lexist) THEN 
       IF (printlev > 0 ) CALL print_gribkey('Climate:',climkey(i))
       CALL facile(iret,klun,t%cpar,t%flev,t%ctyp,fld,.FALSE.)
       climfld(:,:,i) = fld
    ELSE
       read_surface_fields = .TRUE.
    ENDIF

 ENDDO

 CALL lfifer(iret,klun,' ')


RETURN

END SUBROUTINE get_aladin_climate
