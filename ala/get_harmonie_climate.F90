SUBROUTINE get_harmonie_climate( &
 nclimkey,nreadkey,maxkey,       &
 readkey,                        &
 nlon,nlat,                      &
 nlon_e,nlat_e,                  &
 climfld,climoro,climfil,        &
 read_surface_fields,            &
 printlev)

 !
 ! Read HARMONIE climate file
 !
 ! Ulf Andrae, SMHI
 !
 
 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,trans
 USE glspectral,       ONLY : sp_oro,nspec,do_spectral,setup_spectral,&
                              espareord,spg
 USE namelist_control, ONLY : use_saved_cadre

 IMPLICIT NONE

 
 INTEGER(KIND=jpim), INTENT(INOUT) :: nclimkey,nreadkey,nlon,nlat, &
                                      nlon_e,nlat_e
 INTEGER(KIND=jpim), INTENT(IN   ) :: printlev,maxkey
 TYPE(grib_api_key), INTENT(INOUT) :: readkey(maxkey)
 REAL(KIND=jprb),    INTENT(INOUT) :: climfld(nlon,nlat,nreadkey)
 REAL(KIND=jprb),    INTENT(OUT  ) :: climoro(nlon,nlat)
 CHARACTER(LEN=*),   INTENT(IN   ) :: climfil
 LOGICAL         ,   INTENT(OUT  ) :: read_surface_fields

 INTEGER(KIND=jpim), PARAMETER :: klun = 23

 INTEGER(KIND=jpim) :: knrec,iret,ibari,ibari2,i,hnrec
 INTEGER(KIND=jpim) :: kngrib,knbits,kstron,puila

 TYPE(geometry)     :: climgeo
 TYPE(grib_api_key) :: key
 TYPE(trans)        :: t

 REAL(KIND=jprb) :: fld(nlon+nlon_e,nlat+nlat_e)

 LOGICAL :: lexist,lspectral

 ! ---------------------------------------------------------------------------

 !
 ! Read target climate file orography
 ! This is used in the vertical interpolation
 ! and also written to the output file
 !

 use_saved_cadre = .TRUE.
 CALL glopenfa(klun,climfil,climgeo,key,knrec,hnrec)

 IF (climgeo%nlon /= nlon+nlon_e .OR.           &
     climgeo%nlat /= nlat+nlat_e ) THEN
    WRITE(6,*)'Dimensions from climate file does not'
    WRITE(6,*)'match output file, ABORT!'
    WRITE(6,*)'Climate:',climgeo%nlon,climgeo%nlat
    WRITE(6,*)'Output :', nlon, nlat
    WRITE(6,*)'match output file, ABORT!'
    CALL ABORT
 ENDIF

 CALL faitou(iret,klun,.true.,climfil,'OLD',.true.,.true.,0,ibari,ibari2,'CLIMATE')
 CALL lfinim(iret,klun,0)         ! lower print level
 CALL lfimst(iret,klun,.false.)   ! do not print stats

 !
 ! Read spectral orography to be written later.
 ! This is done to make sure we get no truncation
 ! of the orography
 ! 

 IF (do_spectral) CALL setup_spectral(climgeo)
 IF (ALLOCATED(sp_oro)) DEALLOCATE(sp_oro)
 ALLOCATE(sp_oro(nspec))
 WRITE(6,*)'Read spectral orography in get_harmonie_climate'
 CALL facile(iret,klun,'SPECSURF'    ,0,'GEOPOTEN',sp_oro,.TRUE.)

 !
 ! Gridpoint orography 
 !
   
  WRITE(6,*)'Read gridpoint orography'
  CALL facile(iret,klun,'SURF'    ,0,'GEOPOTENTIEL',fld,.FALSE.)
  climoro = fld(1:nlon,1:nlat)
  IF (iret /= 0) CALL abort

 !
 ! Read the rest of the fields defined in setup_aladin.f90
 !

 read_surface_fields = .FALSE.

 DO i=1,nclimkey

   CALL split_faname(readkey(i)%faname,t)
    
   CALL fanion(iret,klun,              &
               t%cpar,t%flev,t%ctyp,   &
               lexist,lspectral,       &
               kngrib,knbits,kstron,puila)

    IF ( lexist ) THEN 
       IF (printlev > 0 ) WRITE(6,*)'Read:',TRIM(readkey(i)%faname)
       CALL facile(iret,klun,              &
                   t%cpar,t%flev,t%ctyp,   &
                   fld,.FALSE.)
       climfld(:,:,i) = fld(1:nlon,1:nlat)
    ELSE
       read_surface_fields = .TRUE.
    ENDIF

 ENDDO

 ! Close the FA file
 CALL lfifer(iret,klun,' ')

RETURN

END SUBROUTINE get_harmonie_climate
