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
 USE grib_api, ONLY : grib_get,grib_new_from_index, &
                      grib_release,grib_set,grib_success

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: gid               ! File index
 INTEGER(KIND=jpim), INTENT(IN   ) :: nlon,nlat         ! Expected dimension of field
 TYPE(grib_api_key), INTENT(INOUT) :: inkey             ! Field id key
 REAL(KIND=jprb),    INTENT(OUT  ) :: fld(nlon*nlat)    ! Output field

 ! Local
 INTEGER(KIND=jpim) :: i,j,iret,idx,igrib,ibitmap, &
                       tri,pdtn,endstep,uotr,t2v

 REAL(KIND=jprb)    :: tmp(nlon*nlat),gmisval
 CHARACTER(LEN=10)  :: stepUnits
 LOGICAL :: found,fieldread 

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

    ! Flag when a field has been read
    fieldread = .FALSE.
    i = 0
    LOOP : DO WHILE (iret == grib_success ) 

      found = .FALSE.

      IF ( glist(gid)%key(inkey%pos)%gv == 1 ) THEN
         CALL grib_get(igrib,'timeRangeIndicator',tri)
         found =  ( tri == inkey%tri .OR. inkey%tri == -1 ) 
         CALL grib_get(igrib,'table2Version',t2v)
         found = (( t2v == inkey%t2v .OR. inkey%t2v == -1 ) &
                  .AND. found )
      ELSE
         CALL grib_get(igrib,'productDefinitionTemplateNumber',pdtn)
         found = ( pdtn == inkey%pdtn .OR. inkey%pdtn == -1  )
      ENDIF

      IF ( found ) THEN
       CALL grib_get(igrib,'indicatorOfUnitOfTimeRange'    ,uotr     )
       SELECT CASE(uotr)
         CASE ( 0)
          stepUnits='m'
         CASE ( 1)
          stepUnits='h'
         CASE (13,14)
          stepUnits='15m'
          IF ( inkey%gv == 2 .AND. uotr == 13) &
          stepUnits='s'
         CASE DEFAULT
          WRITE(6,*)'Unknown unitOfTimeRange:',uotr
          CALL abort
       END SELECT
       CALL grib_set(igrib,'stepUnits',stepunits)
       CALL grib_get(igrib,'endStep',endstep)
       IF ( endstep == inkey%endstep .OR. inkey%endstep == -1 ) i = i + 1
      ENDIF

      IF ( i == 1 .AND. found .AND. .NOT. fieldread) THEN
       CALL grib_get(igrib,'values',fld)
       CALL grib_get(igrib,'bitmapPresent',ibitmap)

       IF (printlev > 0 ) CALL print_grib_api_key('Read: ',glist(gid)%key(inkey%pos))

       ! Check for a bitmap
       IF ( ibitmap == 1 ) THEN
          CALL grib_get(igrib,'missingValue',gmisval)
          WHERE( ABS(fld-gmisval)<eps ) fld = rmisval
       ENDIF
       fieldread = .TRUE.
      ELSEIF( i > 1 ) THEN
       WRITE(6,*)'Second identical field found'
       CALL print_grib_api_key('Duplicate: ',glist(gid)%key(inkey%pos))
       CALL abort
      ENDIF

      CALL grib_release(igrib)
      CALL grib_new_from_index(idx,igrib,iret)
      
    ENDDO LOOP

    IF ( iret /= grib_success .AND. i == 0 ) THEN
       CALL print_grib_api_key('No such field found in file',inkey)
       CALL abort
    ENDIF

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
