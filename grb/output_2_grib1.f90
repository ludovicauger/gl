SUBROUTINE output_2_grib1(inkey,     &
                          nreadkey,  &
                          outfile,   &
                          allfld)
 
 !
 ! Output to GRIB1
 !
 ! Ulf Andrae, 2012-2018, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : print_grib_api_key
#ifdef ALADIN
 USE cadre,            ONLY : issurfex
#endif
 USE namelist_control, ONLY : readkey,outgeo,printlev,stepUnits,&
                              rmisval,outkey,uvrelativetogrid, &
                              default_t2v
 USE grib_api, ONLY : grib_close_file,grib_get,grib_new_from_samples, &
                      grib_open_file,grib_release,grib_set,grib_write
 USE konstants,        ONLY : preferLC,preferLCW

 IMPLICIT NONE

 REAL(KIND=jprb), PARAMETER :: gmisval = -9999._JPRB

 ! Input
 TYPE (grib_api_key),  INTENT(INOUT) :: inkey
 INTEGER(KIND=jpim),   INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*),     INTENT(INOUT) :: outfile
 REAL(KIND=jprb),      INTENT(IN   ) :: allfld(outgeo%nlon*outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: j,iret,oid,gid,t2v,uotr,startstep,endstep
 REAL(KIND=jprb)    :: tmp(outgeo%nlon*outgeo%nlat)
 CHARACTER(LEN=10) :: st
 LOGICAL :: call_prep = .TRUE.,lprint_info

 LOGICAL, SAVE :: linfo = .TRUE.
#ifndef ALADIN
 LOGICAL :: issurfex = .FALSE.
#endif
 !

 ! ----------------------------------------------------------------

 ! Init
 call_prep = .TRUE.

 !        
 ! Create a new gribfile
 !

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF

 CALL grib_open_file(oid,outfile,'w',iret)
 IF (iret /= 0 ) THEN
    WRITE(6,*)'Could not open ',TRIM(outfile),iret
    CALL abort
 ENDIF

 IF (printlev > 0 ) WRITE(6,'(2A)')'Writing to:',TRIM(outfile)

 !
 ! Loop over all fields and write the selected ones
 !

 DO j=1,nreadkey

    IF ( (readkey(j)%shortname == '#' .AND.      &
          readkey(j)%pid       <= 0 ) .OR.       &
          readkey(j)%gv        >  1   .OR.       &
         .NOT. readkey(j)%lwrite        ) CYCLE

    inkey%faname    = readkey(j)%faname
    inkey%shortname = readkey(j)%shortname
    inkey%pid       = readkey(j)%pid
    inkey%tri       = readkey(j)%tri
    inkey%levtype   = readkey(j)%levtype
    inkey%level     = readkey(j)%level
    inkey%nbit      = readkey(j)%nbit
    inkey%desc      = readkey(j)%desc
    inkey%unit      = readkey(j)%unit
    inkey%startstep = readkey(j)%startstep
    inkey%endstep   = readkey(j)%endstep
    inkey%t2v       = readkey(j)%t2v

  ! Override with namelist settings
  IF ( outkey%date    /= -1  ) inkey%date      = outkey%date
  IF ( outkey%time    /= -1  ) inkey%time      = outkey%time
  IF ( outkey%endstep /= -1  ) inkey%endstep   = outkey%endstep
  IF ( outkey%member  /= -1  ) inkey%member    = outkey%member
  IF ( outkey%nmember /= -1  ) inkey%nmember   = outkey%nmember
  IF ( stepUnits      /= '#' ) inkey%stepUnits = stepUnits

    IF ( call_prep ) THEN

      !
      ! Set all constant variables for this file
      !

      CALL grib_new_from_samples(gid,'GRIB1')
      CALL prep_grib1(gid,inkey,outgeo)
      call_prep = .FALSE.

    ENDIF

    IF ( linfo ) write(*,*)'Setting "preferLocalConcepts" to ',preferLCW
    CALL grib_set(gid,'preferLocalConcepts' ,preferLCW,iret)
    IF(iret /= 0 .AND. linfo ) THEN
      write(*,*)'failed to set "preferLocalConcepts" to ',preferLCW
      linfo = .FALSE.
    ENDIF

    IF ( inkey%t2v == -1 ) inkey%t2v = default_t2v

    CALL grib_set(gid,'table2Version'  ,inkey%t2v)

    IF ( inkey%shortname /= 'unknown' .AND. &
         inkey%shortname /= '#'       .AND. &
         .NOT.issurfex    ) THEN
     CALL grib_set(gid,'shortName'  ,inkey%shortname)
     CALL grib_get(gid,'table2Version'  ,t2v)
     IF ( t2v /= inkey%t2v ) THEN
      CALL print_grib_api_key('PROBLEM: ',inkey)
      WRITE(6,*)'table2version changed by grib_api (from/to):',inkey%t2v,t2v
      CALL abort
     ENDIF
     IF ( inkey%pid == -1 ) &
     CALL grib_get(gid,'indicatorOfParameter',inkey%pid)
    ELSE
     CALL grib_set(gid,'indicatorOfParameter',inkey%pid)
    ENDIF

    CALL grib_set(gid,'typeOfLevel'         ,inkey%levtype  )
    CALL grib_set(gid,'level'               ,inkey%level    )

    IF ( readkey(j)%uvrelativetogrid /= -1 ) &
    CALL grib_set(gid,'uvRelativeToGrid',uvrelativetogrid)

    ! Time information
    CALL grib_set(gid,'dataDate'            ,inkey%date     )
    CALL grib_set(gid,'dataTime'            ,inkey%time/100 )

    IF ( inkey%tri == -1 ) THEN
      SELECT CASE(inkey%pdtn)
       CASE(0,1)
        inkey%tri=0
       CASE(8,11)
        inkey%tri=4
       CASE DEFAULT
        CALL abort
      END SELECT

      SELECT CASE(inkey%shortname)
       CASE('tmin','tmax','ugst','vgst')
         inkey%tri = 2
       CASE DEFAULT
      END SELECT
    ENDIF

    CALL grib_set(gid,'timeRangeIndicator'  ,inkey%tri      )
    SELECT CASE(TRIM(stepUnits))
      CASE ('m')
        uotr = 0
      CASE ('h')
        uotr = 1
      CASE ('15m')
        uotr = 13
      CASE DEFAULT
        WRITE(6,*)'Unknown stepUnits:',TRIM(stepUnits)
        CALL abort
    END SELECT

    CALL grib_set(gid,'unitOfTimeRange'     ,uotr           )

    IF (stepunits == 'h' .AND. readkey(j)%stepunits == 's' ) THEN
      inkey%startstep = inkey%startstep / 3600
      inkey%endstep = inkey%endstep / 3600
    ENDIF
    IF( inkey%tri == 4 .or. inkey%tri == 2 ) THEN
      CALL grib_set(gid,'P1'     ,inkey%startstep)
      CALL grib_set(gid,'P2'     ,inkey%endstep)
    ELSE
      CALL grib_set(gid,'P2'     ,inkey%startstep)
      CALL grib_set(gid,'P1'     ,inkey%endstep)
    ENDIF
    CALL grib_set(gid,'bitsPerValue'        ,inkey%nbit     )

    ! Set bitmap on/off
    tmp(:) = allfld(:,j)
    IF ( outgeo%scani_pos /= 1 .OR. outgeo%scanj_pos /= 1 ) &
    CALL swap_out_field(outgeo%scani_pos,outgeo%scanj_pos,  &
                        outgeo%nlon,outgeo%nlat,tmp)
    IF (ANY(ABS(allfld(:,j)-rmisval)<1.e-6_jprb)) THEN
     WHERE (ABS(allfld(:,j)-rmisval)<1.e-6_jprb) & 
     tmp(:) = gmisval
     CALL grib_set(gid,'missingValue',gmisval)
     CALL grib_set(gid,'bitmapPresent',1)
    ELSE
     CALL grib_set(gid,'bitmapPresent',0)
    ENDIF

    ! Set the data
    CALL grib_set(gid,'values',tmp)

    ! Update description
    CALL grib_get(gid,'units',inkey%unit)
    CALL grib_get(gid,'name',inkey%desc)
    CALL grib_get(gid,'stepType',st)

    lprint_info = .FALSE.
    IF ( TRIM(inkey%levtype) == 'hybrid' .AND. inkey%level /= 1 ) lprint_info = .FALSE.
    IF ( TRIM(inkey%levtype) == 'isobaricInhPa' .AND. inkey%level /= 500 ) lprint_info = .FALSE.
    IF ( TRIM(inkey%desc) == '#' ) CALL grib_get(gid,'name' ,inkey%desc)
    IF ( TRIM(inkey%unit) == '#' ) CALL grib_get(gid,'units',inkey%unit)
    IF ( lprint_info ) &
    WRITE(6,'(3(A1,1X,A24,1X),2(A1,1X,I6,1X),7(A,1X))') &
     '|', inkey%faname,'|',inkey%shortname,'|',inkey%levtype, &
     '|', inkey%pid,'|',inkey%level, &
     '|',st,'|',inkey%unit,'|',inkey%desc,'|'

    CALL print_grib_api_key('WRITE: ',inkey)
    CALL grib_write(gid,oid)

 ENDDO

 !
 ! Close and cleanup
 !
 CALL grib_close_file(oid)
 CALL grib_release(gid)

 IF (printlev > 0 ) WRITE(6,'(2A)')'Completed writing to:',TRIM(outfile)

 RETURN

END SUBROUTINE output_2_grib1
