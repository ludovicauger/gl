SUBROUTINE general_output(oid,okey,ofld,otype)
 
 !
 ! Output to GRIB
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api
#ifdef ALADIN
 USE cadre,            ONLY : issurfex
#endif
 USE namelist_control, ONLY : imisval,rmisval,stepUnits,typeofgp
 USE output_control
 USE grib_api_list,    ONLY : lmakemean

 IMPLICIT NONE

 REAL(KIND=jprb), PARAMETER :: gmisval = -9999._JPRB

 ! Input
 INTEGER(KIND=jpim),  INTENT(INOUT) :: oid
 TYPE (grib_api_key), INTENT(INOUT) :: okey
 REAL(KIND=jprb),     INTENT(IN   ) :: ofld(glist(oid)%geo%nlon*glist(oid)%geo%nlat)
 CHARACTER(LEN=*),    INTENT(IN   ) :: otype


 INTEGER, SAVE :: gid
 INTEGER(KIND=kindofsize_t) :: byte_size
 INTEGER(KIND=jpim) :: out_gribid, &
                       tri2pdtn(0:4),tri2pdtnm(0:4),iret,pid
 REAL(KIND=jprb)    :: tmp(glist(oid)%geo%nlon*glist(oid)%geo%nlat)
 TYPE(grib_api_key) :: key
 CHARACTER(LEN=1), ALLOCATABLE :: message(:)
 CHARACTER(LEN=35) :: levtype

 INTEGER(KIND=jpim) :: d,pc,pn,tosp

 LOGICAL :: lprint_info

#ifndef ALADIN
 LOGICAL :: issurfex = .FALSE.
#endif 

 ! ----------------------------------------------------------------
 key = okey

 OUTPUT : SELECT CASE(TRIM(otype))

  CASE('GRIB','GRIB1')

   IF (((okey%shortname /= '#'        .AND. &
         okey%shortname /= 'unknown') .OR.  &
         okey%pid        > 0 ) .AND. &
         okey%lwrite                 ) THEN

    IF ( call_prep ) THEN

      !
      ! Set all constant variables for this file
      !

      key%t2v       = okey%t2v

      CALL grib_new_from_samples(gid,'GRIB1')
      CALL prep_grib1(gid,key,glist(oid)%geo)
      call_prep = .FALSE.

    ENDIF

    IF ( key%shortname /= 'unknown' .AND. &
         key%shortname /= '#'       .AND. &
         .NOT.issurfex    ) THEN
     CALL grib_set(gid,'shortName'  ,key%shortname)
    ELSE
     CALL grib_set(gid,'indicatorOfParameter',key%pid)
    ENDIF

    CALL grib_set(gid,'typeOfLevel'         ,key%levtype  )
    CALL grib_set(gid,'level'               ,key%level    )

    CALL grib_set(gid,'timeRangeIndicator'  ,key%tri      )
    CALL grib_set(gid,'stepUnits'           ,stepUnits    )
    CALL grib_set(gid,'startStep'           ,key%startstep)
    CALL grib_set(gid,'endStep'             ,key%endstep  )
    CALL grib_set(gid,'bitsPerValue'        ,key%nbit     )

    ! Set bitmap on/off
    tmp(:) = ofld(:)
    IF (ANY(ABS(ofld(:)-rmisval)<1.e-6_jprb)) THEN
     WHERE (ABS(ofld(:)-rmisval)<1.e-6_jprb) & 
     tmp(:) = gmisval
     CALL grib_set(gid,'missingValue',gmisval)
     CALL grib_set(gid,'bitmapPresent',1)
    ELSE
     CALL grib_set(gid,'bitmapPresent',0)
    ENDIF

    ! Set the data
    CALL grib_set(gid,'values',tmp)

    ! Update description
    CALL grib_get(gid,'units',key%unit)
    CALL grib_get(gid,'name',key%desc)

    CALL print_grib_api_key('WRITE: ',key)
    CALL grib_write(gid,glist(oid)%unit)

   ENDIF

  CASE('GRIB2')

   tri2pdtn(0) = 0
   tri2pdtn(2) = 8
   tri2pdtn(4) = 8

   tri2pdtnm(0) = 1
   tri2pdtnm(2) = 11
   tri2pdtnm(4) = 11

   IF ( (okey%shortname /= '#'        .AND. &
         okey%shortname /= 'unknown') .AND.  &
         okey%lwrite                 ) THEN

    IF ( call_prep ) THEN
     CALL grib_new_from_samples(gid,'GRIB2')
     CALL prep_grib2(gid,key,glist(oid)%geo)
    ENDIF

    CALL grib_get_message_size(gid, byte_size)
    ALLOCATE(message(byte_size))
    CALL grib_copy_message(gid,message)
    CALL grib_new_from_message(out_gribid, message)

    !
    ! Set basic templates 
    !
    IF ( key%member /= -1 .OR. key%nmember > 0 ) THEN

     ! Ensemble forecast

     IF ( key%member > 0 ) THEN
      CALL grib_set(out_gribid,'typeOfProcessedData',4)
     ELSE
      CALL grib_set(out_gribid,'typeOfProcessedData',3)
     ENDIF
     CALL grib_set(out_gribid,'productDefinitionTemplateNumber', &
                   tri2pdtnm(key%tri))
     CALL grib_set(out_gribid,'perturbationNumber', key%member    )
     CALL grib_set(out_gribid,'numberOfForecastsInEnsemble', key%nmember    )
    ELSE

     ! Deterministic forecast or analysis

     CALL grib_set(out_gribid,'typeOfProcessedData',2)
     CALL grib_set(out_gribid,'productDefinitionTemplateNumber', &
                   tri2pdtn(key%tri))
    ENDIF

    CALL grib_set(out_gribid,'typeOfGeneratingProcess',typeofgp)

    ! Set shortname
    IF ( key%shortname /= 'unknown' .AND. &
         key%shortname /= '#'       ) THEN
     CALL grib_set(out_gribid,'shortName'  ,key%shortname)
    ELSE
     WRITE(6,*)'WARNING: Cannot translate',key%pid
     CALL abort
    ENDIF

    ! Level type information
    CALL grib_set(out_gribid,'typeOfLevel'         ,key%levtype  )
    CALL grib_set(out_gribid,'level'               ,key%level    )

    ! Time information
    CALL grib_set(out_gribid,'dataDate'            ,key%date     )
    CALL grib_set(out_gribid,'dataTime'            ,key%time     )
    CALL grib_set(out_gribid,'startStep'           ,key%startstep)
    CALL grib_set(out_gribid,'endStep'             ,key%endstep  )

    ! Precision
    CALL grib_set(out_gribid,'bitsPerValue'        ,key%nbit     )

    ! Set the data
    CALL grib_set(out_gribid,'values',ofld)

    CALL grib_get(out_gribid,'discipline',d)
    CALL grib_get(out_gribid,'parameterCategory',pc)
    CALL grib_get(out_gribid,'parameterNumber',pn)
    CALL grib_get(out_gribid,'typeOfStatisticalProcessing',tosp,iret)
    IF ( iret /= 0 ) tosp = -1 

    IF ( lmakemean )  THEN
      CALL calc_fld_stat(glist(oid)%geo%nlon*glist(oid)%geo%nlat,1, &
           ofld,rmisval,.TRUE., &
           key%fmin,key%fmen,key%fmax,key%fstd,key%nmiss)
    ENDIF
    CALL print_grib_api_key('WRITE: ',key)
    lprint_info = .TRUE.
    IF ( TRIM(key%levtype) == 'hybrid' .AND. key%level /= 1 ) lprint_info = .FALSE.
    IF ( TRIM(key%levtype) == 'isobaricInhPa' .AND. key%level /= 500 ) lprint_info = .FALSE.
    IF ( TRIM(key%desc) == '#' ) CALL grib_get(out_gribid,'name' ,key%desc)
    IF ( TRIM(key%unit) == '#' ) CALL grib_get(out_gribid,'units',key%unit)
    IF ( lprint_info ) &
    WRITE(6,'(3(A1,1X,A20,1X),7(A1,1X,I6,1X),5(A,1X))') &
     '|', key%faname,'|',key%shortname,'|',key%levtype, &
     '|', key%pid,'|',key%tri,'|',d,'|',pc,'|',pn,'|',tosp,'|', key%level, &
     '|',key%unit,'|',key%desc,'|'

    CALL grib_write(out_gribid,glist(oid)%unit)
    CALL grib_release(out_gribid)
    DEALLOCATE(message)

   ENDIF

  CASE DEFAULT

   WRITE(6,*)'This option is not implemented',TRIM(otype)
   CALL abort

 END SELECT OUTPUT

 RETURN

END SUBROUTINE general_output
