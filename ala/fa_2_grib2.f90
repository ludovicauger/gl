SUBROUTINE fa_2_grib2(inkey,     &
                      nreadkey,  &
                      outfile,   &
                      allfld)
 
 !
 ! Translate FA directly to GRIB2
 !
 ! Ulf Andrae, 2023, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,trans
 USE namelist_control, ONLY : imisval,rmisval,stepunits,typeofgp, &
                              outkey,outgeo,readkey,printlev, &
                              packingtype,uvrelativetogrid, &
                              lmakemean_output,operator,main_prog
 USE grib_api_list,    ONLY : lmakemean, print_grib_api_key
 USE grib_api,         ONLY : kindofsize_t, grib_close_file,grib_copy_message, &
                      grib_get_message_size,grib_get, grib_new_from_message, &
                      grib_new_from_samples, grib_write,grib_open_file, &
                      grib_release,grib_set
 USE konstants,        ONLY : preferLC,preferLCW
 USE fa_and_grib,      ONLY : find_fa



 IMPLICIT NONE

 REAL(KIND=jprb), PARAMETER :: gmisval = -9999._JPRB

 ! Input
 TYPE (grib_api_key),  INTENT(INOUT) :: inkey
 INTEGER(KIND=jpim),   INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*),     INTENT(INOUT) :: outfile
 REAL(KIND=jprb),      INTENT(IN   ) :: allfld(outgeo%nlon*outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: j,iret,oid,in_gribid, &
                       tri2pdtn(0:4),tri2pdtnm(0:4), &
                       out_gribid, &
                       d,pc,pn,tosp,uotr,nd

 INTEGER(KIND=kindofsize_t) :: byte_size

 REAL(KIND=jprb)    :: tmp(outgeo%nlon*outgeo%nlat)

 CHARACTER(LEN=1), ALLOCATABLE :: message(:)
 CHARACTER(LEN=10) :: st
 LOGICAL :: lprint_info,do_level
 
 LOGICAL, SAVE :: linfo = .TRUE.
 TYPE (trans) :: t
 ! ----------------------------------------------------------------

 ! Mapping of GRIB1 timeRangeIndicator to
 ! the GRIB2 equivalence. We might have to abandon
 ! this at some point 

 tri2pdtn(0) = 0
 tri2pdtn(2) = 8
 tri2pdtn(4) = 8

 tri2pdtnm(0) = 1
 tri2pdtnm(2) = 11
 tri2pdtnm(4) = 11


 !
 ! Create a new gribfile
 !

 IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
    WRITE(6,*)'No fields found, no output file written'
    RETURN 
 ENDIF
 
 ! Clone a GRIB2 message from a suitable example
 CALL grib_new_from_samples(in_gribid,'GRIB2')

 ! Set all constant variables for this file
 CALL prep_grib2(in_gribid,inkey,outgeo)
 CALL grib_set(in_gribid,'grib2LocalSectionPresent',1)

 CALL grib_open_file(oid,outfile,'w',iret)
 IF (iret /= 0 ) THEN
    WRITE(6,*)'Could not open ',TRIM(outfile),iret
    CALL abort
 ENDIF

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

 !
 ! Set overall stuff
 !

 CALL grib_get_message_size(in_gribid, byte_size)
 ALLOCATE(message(byte_size))

 DO j=1,nreadkey

  ! Skip fields without any translations silently
  IF (readkey(j)%faname == '#' .OR.       &
      .NOT. readkey(j)%lwrite ) CYCLE

  CALL grib_copy_message(in_gribid,message)
  CALL grib_new_from_message(out_gribid, message)

  inkey%faname    = readkey(j)%faname
  inkey%tri       = readkey(j)%tri
  inkey%pdtn      = readkey(j)%pdtn
  inkey%levtype   = readkey(j)%levtype
  inkey%level     = readkey(j)%level
  inkey%nbit      = readkey(j)%nbit
  inkey%member    = readkey(j)%member
  inkey%nmember   = readkey(j)%nmember
  inkey%tmember   = readkey(j)%tmember
  inkey%desc      = readkey(j)%desc
  inkey%unit      = readkey(j)%unit
  inkey%startstep = readkey(j)%startstep
  inkey%endstep   = readkey(j)%endstep

  ! Override with namelist settings
  IF ( outkey%date    /= -1  ) inkey%date      = outkey%date
  IF ( outkey%time    /= -1  ) inkey%time      = outkey%time
  IF ( outkey%endstep /= -1  ) inkey%endstep   = outkey%endstep
  IF ( outkey%member  /= -1  ) inkey%member    = outkey%member
 ! outkey%nmember is not default
  IF ( outkey%nmember  >  0  ) inkey%nmember   = outkey%nmember
  IF ( outkey%tmember /= -1  ) inkey%tmember   = outkey%tmember
  IF ( stepunits      /= '#' ) inkey%stepunits = stepunits

  !!IF ( linfo ) write(*,*)'Setting "preferLocalConcepts" to ',preferLCW
  CALL grib_set(out_gribid,'preferLocalConcepts' ,preferLCW,iret)
  IF(iret /= 0 .AND. linfo ) THEN
    write(*,*)'failed to set "preferLocalConcepts" to ',preferLCW
    linfo = .FALSE.
  ENDIF

  !
  ! Set basic templates 
  !
  IF ( inkey%member /= -1 .OR. inkey%nmember > 0 ) THEN

    ! Ensemble forecast

    IF ( inkey%member > 0 ) THEN
     CALL grib_set(out_gribid,'typeOfProcessedData',4)
    ELSE
     CALL grib_set(out_gribid,'typeOfProcessedData',3)
    ENDIF
    IF ( inkey%pdtn == -1 ) inkey%pdtn=tri2pdtnm(inkey%tri)
    ! Overwrite pdtn if we have an accumulation
    IF ( inkey%nacc > 0 ) THEN
     CALL grib_set(out_gribid,'productDefinitionTemplateNumber',11)
     CALL grib_set(out_gribid,'numberOfMissingInStatisticalProcess',inkey%miss)
     CALL grib_set(out_gribid,'numberOfTimeRange',inkey%nacc)
    ELSE
     CALL grib_set(out_gribid,'productDefinitionTemplateNumber',inkey%pdtn)
    ENDIF
    CALL grib_set(out_gribid,'perturbationNumber', inkey%member    )
    CALL grib_set(out_gribid,'numberOfForecastsInEnsemble', inkey%nmember    )
    IF ( inkey%tmember /= -1 ) THEN
      CALL grib_set(out_gribid,'typeOfEnsembleForecast', inkey%tmember    )
    ENDIF

  ELSE

    ! Deterministic forecast or analysis

    CALL grib_set(out_gribid,'typeOfProcessedData',2)
    IF ( inkey%pdtn == -1 ) inkey%pdtn=tri2pdtn(inkey%tri)
    ! Overwrite pdtn if we have an accumulation
    IF ( inkey%nacc > 0 ) THEN
     CALL grib_set(out_gribid,'productDefinitionTemplateNumber',8)
     CALL grib_set(out_gribid,'numberOfMissingInStatisticalProcess',inkey%miss)
     CALL grib_set(out_gribid,'numberOfTimeRange',inkey%nacc)
    ELSE
     CALL grib_set(out_gribid,'productDefinitionTemplateNumber',inkey%pdtn)
    ENDIF

  ENDIF

  IF ( main_prog == 'xtool' ) THEN
   SELECT CASE(operator)
    CASE('AVE')
     CALL grib_set(out_gribid,'typeOfStatisticalProcessing',0)
    CASE DEFAULT
     IF ( inkey%tri == 4 ) &
     CALL grib_set(out_gribid,'typeOfStatisticalProcessing',1)
   END SELECT
  ELSE
   IF ( inkey%tri == 4 ) &
   CALL grib_set(out_gribid,'typeOfStatisticalProcessing',1)
  ENDIF

  CALL grib_set(out_gribid,'typeOfGeneratingProcess',typeofgp)

  CALL find_fa(inkey%faname,t)
  do_level = ( ANY((/'S','V','T','P','H'/) == TRIM(t%cpar)) )

  IF (do_level) THEN
    CALL grib_set(out_gribid,'faLevelName',t%cpar,iret)
    IF ( iret /= 0 ) THEN
      WRITE(6,*)'WARNING: Cannot translate faname:', &
      inkey%faname,iret
      CALL abort
    ENDIF
    CALL grib_set(out_gribid,'faFieldName',t%ctyp,iret)
    CALL grib_set(out_gribid,'level'      ,inkey%level)
  ELSE
    CALL grib_set(out_gribid,'faFieldName',inkey%faname,iret)
  ENDIF
  CALL grib_set(out_gribid,'CLNOMA',inkey%faname)

  IF ( iret /= 0 ) THEN
   WRITE(6,*)'WARNING: Cannot translate faname:', &
   inkey%faname,iret
   CALL abort
  ENDIF

  !

  IF ( inkey%uvrelativetogrid /= -1 ) &
  CALL grib_set(out_gribid,'uvRelativeToGrid'    ,uvrelativetogrid)


  ! Time information
  CALL grib_set(out_gribid,'dataDate'            ,inkey%date     )
  CALL grib_set(out_gribid,'dataTime'            ,inkey%time/100 )
  CALL grib_set(out_gribid,'stepUnits'           ,inkey%stepunits)
  SELECT CASE(TRIM(inkey%stepUnits))
   CASE ('s')
     uotr = 13
   CASE ('m')
     uotr = 0
   CASE ('15m')
     uotr = 14
   CASE ('h')
     uotr = 1
   CASE DEFAULT
     WRITE(6,*)'Unknown stepUnits:',TRIM(inkey%stepunits)
     CALL abort
  END SELECT
  CALL grib_set(out_gribid,'indicatorOfUnitOfTimeRange',uotr     )
  CALL grib_set(out_gribid,'startStep'           ,inkey%startstep)
  CALL grib_set(out_gribid,'endStep'             ,inkey%endstep  )

  ! Set bitmap on/off
  tmp(:) = allfld(:,j)
  IF ( outgeo%scani_pos /= 1 .OR. outgeo%scanj_pos /= 1 )   &
     CALL swap_out_field(outgeo%scani_pos,outgeo%scanj_pos, &
                         outgeo%nlon,outgeo%nlat,tmp)

  IF (ANY(ABS(allfld(:,j)-rmisval)<1.e-6_jprb)) THEN
   WHERE (ABS(allfld(:,j)-rmisval)<1.e-6_jprb) & 
   tmp(:) = gmisval
   CALL grib_set(out_gribid,'missingValue',gmisval)
   CALL grib_set(out_gribid,'bitmapPresent',1)
  ELSE
   CALL grib_set(out_gribid,'bitmapPresent',0)
  ENDIF

  ! Set the precision, data and packing
  CALL grib_set(out_gribid,'bitsPerValue',inkey%nbit     )
  CALL grib_set(out_gribid,'values',tmp(:))
  CALL grib_set(out_gribid,'packingType',packingtype)

  ! Retrieve some diagnostics for cross checking
  CALL grib_get(out_gribid,'discipline',d)
  CALL grib_get(out_gribid,'parameterCategory',pc)
  CALL grib_get(out_gribid,'parameterNumber',pn)
  CALL grib_get(out_gribid,'shortName',inkey%shortname)
  CALL grib_get(out_gribid,'level',inkey%level)
  CALL grib_get(out_gribid,'typeOfLevel',inkey%levtype)
  CALL grib_get(out_gribid,'typeOfStatisticalProcessing',tosp,iret)
  IF ( iret /= 0 ) tosp = -1
  CALL grib_get(out_gribid,'stepType',st)

  ! Set default dataType
  CALL grib_set(out_gribid,'dataType','fc')

  IF ( lmakemean .OR. lmakemean_output )  THEN
      CALL calc_fld_stat(outgeo%nlon*outgeo%nlat,1, &
           allfld(:,j),rmisval,.TRUE., &
           inkey%fmin,inkey%fmen,inkey%fmax,inkey%fstd,inkey%nmiss)
  ENDIF
  CALL print_grib_api_key('WRITE: ',inkey)
  IF ( lmakemean_output ) &
  WRITE(6,'(1X,A5,A15,I10,1X,A25,I4,4en18.7e3,1X,I10)')'COMP: ', &
    TRIM(inkey%shortname),inkey%level,TRIM(inkey%levtype),inkey%pdtn, &
    inkey%fmin,inkey%fmen,inkey%fmax,inkey%fstd,inkey%nmiss
  lprint_info = .FALSE.
  IF ( TRIM(inkey%levtype) == 'hybrid' .AND. inkey%level /= 1 ) lprint_info = .FALSE.
  IF ( TRIM(inkey%levtype) == 'isobaricInhPa' .AND. inkey%level /= 500 ) lprint_info = .FALSE.
  IF ( TRIM(inkey%desc) == '#' ) CALL grib_get(out_gribid,'name' ,inkey%desc)
  IF ( TRIM(inkey%unit) == '#' ) CALL grib_get(out_gribid,'units',inkey%unit)
  IF ( lprint_info ) &
  WRITE(6,'(3(A1,1X,A24,1X),5(A1,1X,I6,1X),7(A,1X))') &
   '|', inkey%faname,'|',inkey%shortname,'|',inkey%levtype, &
   '|', inkey%pid,'|',d,'|',pc,'|',pn,'|',inkey%level, &
   '|',st,'|',inkey%unit,'|',inkey%desc,'|'

CALL grib_set(out_gribid,'grib2LocalSectionPresent',0)

  ! Write and release
  CALL grib_write(out_gribid,oid)
  CALL grib_release(out_gribid)

 ENDDO
 DEALLOCATE(message)

 CALL grib_release(in_gribid)
 CALL grib_close_file(oid)

 RETURN

END SUBROUTINE fa_2_grib2
