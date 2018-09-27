SUBROUTINE gread(gid,nlon,nlat,inkey,fld)

 !
 ! Read requested gribfield from a grib file using grib_api
 !
 ! A field is selected if the check in grb/check_key.f90 returns a match
 ! If shortname='unknown' pid ( parameterId ) is used instead
 !
 ! The routine returns inkey%pos < 0 if the requested field is not found 
 !
 ! Ulf Andrae, SMHI, 2011
 ! 

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : grib_api_key
 USE konstants,        ONLY : eps
 USE grib_api_list,    ONLY : glist,lmakemean, print_grib_api_key
 USE namelist_control, ONLY : printlev,rmisval
 USE grib_api, ONLY : grib_end_of_index,grib_get,grib_new_from_index, &
                      grib_release

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: gid               ! File index
 INTEGER(KIND=jpim), INTENT(IN   ) :: nlon,nlat         ! Expected dimension of field
 TYPE(grib_api_key), INTENT(INOUT) :: inkey             ! Field id key
 REAL(KIND=jprb),    INTENT(OUT  ) :: fld(nlon*nlat)    ! Output field

 ! Local
 INTEGER(KIND=jpim) :: i,j,iret,idx,igrib,ibitmap,pid

 REAL(KIND=jprb)    :: tmp(nlon*nlat),gmisval

 !-------------------------------------

 idx = glist(gid)%idx

 !
 ! Check if this field is available in the gribfile
 !

 CALL check_key(inkey,glist(gid)%key,glist(gid)%nkey)

 IF ( inkey%pos > 0 )  THEN

    !
    ! Find field in index database and read it
    !
    CALL select_grib_field(gid,inkey%pos)
    CALL grib_new_from_index(idx,igrib,iret)

    IF ( inkey%shortname == 'unknown' ) THEN
     !
     ! For GRIB1 data ( like HIRLAM ) without shortname 
     ! we have to search for the the right pid since we 
     ! do not include it in the index.
     !

     PID_LOOP : DO WHILE (iret /= grib_end_of_index ) 


      IF ( glist(gid)%key(inkey%pos)%gv == 1 ) THEN
         CALL grib_get(igrib,'indicatorOfParameter',pid)
         IF ( pid == inkey%pid ) EXIT
      ENDIF

      CALL grib_release(igrib)
      CALL grib_new_from_index(idx,igrib,iret)
      
     ENDDO PID_LOOP

    ENDIF

    IF ( iret == grib_end_of_index ) THEN
       CALL print_grib_api_key('No such field found in file',inkey)
       CALL abort
    ENDIF

    CALL grib_get(igrib,'values',fld)
    CALL grib_get(igrib,'bitmapPresent',ibitmap)

    ! Check for a bitmap
    IF ( ibitmap == 1 ) THEN
       CALL grib_get(igrib,'missingValue',gmisval)
       WHERE( ABS(fld-gmisval)<eps ) fld = rmisval
    ENDIF

    CALL grib_release(igrib)
     
    !
    ! Swap the field if necessary to match the internal convention where
    ! (   1,   1) is SW corner
    ! (nlon,nlat) is NE corner
    !


    IF ( glist(gid)%geo%scani_pos == 0 ) THEN

       tmp = fld 

       DO j=1,nlat
          DO i=1,nlon
             fld(i+nlon*(j-1)) = tmp(nlon*(j-1)+(nlon+1-i)) 
          ENDDO
       ENDDO
    ENDIF

    IF ( glist(gid)%geo%scanj_pos == 0 ) THEN

       tmp = fld 

       DO j=1,nlat
          DO i=1,nlon
             fld(i+nlon*(nlat-j)) =tmp(i+nlon*(j-1))
          ENDDO
       ENDDO
    ENDIF

    !
    ! Give some statistics if requested
    !
   
    IF (lmakemean ) THEN
       glist(gid)%key(inkey%pos)%fmax = MAXVAL(fld)
       glist(gid)%key(inkey%pos)%fmin = MINVAL(fld)
       glist(gid)%key(inkey%pos)%fmen = SUM(fld)/FLOAT(nlon*nlat)
       glist(gid)%key(inkey%pos)%fstd =       &
        SQRT (SUM(fld*fld)/FLOAT(nlon*nlat) - &
             (SUM(fld)/FLOAT(nlon*nlat))**2 )
    ENDIF

    IF (printlev > 0 ) CALL print_grib_api_key('Read: ',glist(gid)%key(inkey%pos))

 ELSE
    inkey%desc = ''
    inkey%unit = ''
    CALL print_grib_api_key('Not found: ',inkey)
    inkey%pos = -1 
 ENDIF

 RETURN

END SUBROUTINE gread
