SUBROUTINE output_2_grib2(inkey,     &
                          nreadkey,  &
                          outfile,   &
                          allfld)
 
 !
 ! Output to GRIB2
 !
 ! Ulf Andrae, 2013, SMHI
 ! This is so far only a copy of the GRIB1 routine...
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api
 USE namelist_control, ONLY : readkey,outgeo,printlev,  &
                              rmisval,imisval

 IMPLICIT NONE

 ! Input
 TYPE (grib_api_key),  INTENT(INOUT) :: inkey
 INTEGER(KIND=jpim),   INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*),     INTENT(INOUT) :: outfile
 REAL(KIND=jprb),      INTENT(IN   ) :: allfld(outgeo%nlon*outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: j,iret,iid,oid,in_gribid

 CHARACTER(LEN=200) :: infile
 LOGICAL :: lbitmap
 
 
 ! ----------------------------------------------------------------

 lbitmap = .FALSE.

 !        
 ! Create a new gribfile
 !

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF

 
 ! Clone a GRIB1 message from a suitable example
 CALL getenv('GRIB_SAMPLES_PATH', infile)
 infile=TRIM(infile)//'/regular_ll_sfc_grib2.tmpl'
 CALL grib_open_file(iid,infile,'r')
 CALL grib_new_from_file(iid,in_gribid)
 CALL grib_close_file(iid)

 ! Set all constant variables for this file
 CALL prep_grib2(in_gribid,inkey,outgeo,lbitmap,imisval,rmisval)


 CALL grib_open_file(oid,outfile,'w',iret)
 IF (iret /= 0 ) THEN
    WRITE(6,*)'Could not open ',TRIM(outfile),iret
    CALL abort
 ENDIF

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

 !
 ! Check if we have any missing data
 !

 DO j=1,nreadkey
    IF ( ANY(ABS(allfld(:,j)-rmisval)<1.e-6_jprb)) THEN
       lbitmap = .TRUE.
       WRITE(6,*)'Bitmap is on and missing data set to',rmisval
       EXIT
    ENDIF
 ENDDO

 !
 ! Set overall stuff
 !

 DO j=1,nreadkey

    IF ( (readkey(j)%shortname == '#' .AND.      &
          readkey(j)%pid       <= 0 ) .OR.       &
         .NOT. readkey(j)%lwrite        ) CYCLE

    inkey%faname    = readkey(j)%faname
    !inkey%t2v       = readkey(j)%t2v
    inkey%t2v       = 2
    inkey%shortname = readkey(j)%shortname
    inkey%pid       = readkey(j)%pid
    inkey%tri       = readkey(j)%tri
    inkey%levtype   = readkey(j)%levtype
    inkey%level     = readkey(j)%level
    inkey%nbit      = readkey(j)%nbit

    IF ( inkey%shortname /= 'unknown' .AND. &
         inkey%shortname /= '#'       ) CALL grib_set(in_gribid,'shortName'  ,inkey%shortname)
    !IF ( inkey%pid       /= -1 )        CALL grib_set(in_gribid,'indicatorOfParameter',inkey%pid)

    CALL grib_set(in_gribid,'typeOfLevel'         ,inkey%levtype  )
    CALL grib_set(in_gribid,'level'               ,inkey%level    )

    CALL grib_set(in_gribid,'dataDate'            ,inkey%date     )
    CALL grib_set(in_gribid,'dataTime'            ,inkey%time     )
    CALL grib_set(in_gribid,'startStep'           ,inkey%startstep)
    CALL grib_set(in_gribid,'endStep'             ,inkey%endstep  )
    CALL grib_set(in_gribid,'bitsPerValue'        ,inkey%nbit     )
    CALL grib_set(in_gribid,'timeRangeIndicator'  ,inkey%tri      )

    ! Set the data
    CALL grib_set(in_gribid,'values',allfld(:,j))

    CALL print_grib_api_key('PRINT: ',inkey)
    CALL grib_write(in_gribid,oid)

 ENDDO

 CALL grib_close_file(oid)

 RETURN

END SUBROUTINE output_2_grib2
