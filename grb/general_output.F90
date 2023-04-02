SUBROUTINE general_output(gunit,okey,ogeo,ofld,otype)
 
 !
 ! Output to GRIB
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,nctrans
#ifdef ALADIN
 USE cadre,            ONLY : issurfex
#endif
 USE namelist_control, ONLY : imisval,rmisval,stepunits,typeofgp, &
                              outkey,packingtype,lmassage,        &
                              uvrelativetogrid,lmakemean_output,  &
                              default_t2v
 USE output_control,   ONLY : call_prep
 USE grib_api_list,    ONLY : lmakemean, print_grib_api_key,fake_write
 USE grib_api,         ONLY : kindofsize_t, grib_copy_message, &
                              grib_get, grib_get_message_size, &
                              grib_new_from_message, &
                              grib_new_from_samples,grib_set, &
                              grib_release,grib_write
 USE fa_and_grib, ONLY : find_nc
 USE konstants,        ONLY : preferLC,preferLCW

 IMPLICIT NONE

 REAL(KIND=jprb), PARAMETER :: gmisval = -9999._JPRB

 ! Input
 INTEGER(KIND=jpim),  INTENT(INOUT) :: gunit
 TYPE (grib_api_key), INTENT(INOUT) :: okey
 TYPE (geometry),     INTENT(INOUT) :: ogeo
 REAL(KIND=jprb),     INTENT(IN   ) :: ofld(ogeo%nlon*ogeo%nlat)
 CHARACTER(LEN=*),    INTENT(IN   ) :: otype


 INTEGER, SAVE :: gid

 INTEGER(KIND=jpim) :: iret,out_gribid, &
                       tri2pdtn(0:4),tri2pdtnm(0:4), &
                       pdt2tri(0:11), &
                       d,pc,pn,tosp,uotr,t2v, &
                       startstep,endstep

 INTEGER(KIND=kindofsize_t) :: byte_size

 REAL(KIND=jprb) :: tmp(ogeo%nlon*ogeo%nlat)
 TYPE(grib_api_key) :: inkey
 TYPE(nctrans) :: nct

 CHARACTER(LEN=1), ALLOCATABLE :: message(:)
 CHARACTER(LEN=10) :: st

 LOGICAL, SAVE :: linfo = .TRUE.

#ifndef ALADIN
 LOGICAL :: issurfex = .FALSE.
#endif 

 ! ----------------------------------------------------------------
 inkey = okey

 IF ( lmassage ) CALL massage1d(okey,ofld)

 ! Override with namelist settings
 IF ( outkey%date    /= -1  ) inkey%date      = outkey%date
 IF ( outkey%time    /= -1  ) inkey%time      = outkey%time
 IF ( outkey%endstep /= -1  ) inkey%endstep   = outkey%endstep
 IF ( outkey%member  /= -1  ) inkey%member    = outkey%member
 ! outkey%nmember is not default
 IF ( outkey%nmember  >  0  ) inkey%nmember   = outkey%nmember
 IF ( outkey%tmember /= -1  ) inkey%tmember   = outkey%tmember
 IF ( stepunits      /= '#' ) inkey%stepunits = stepunits

 IF ( ogeo%scani_pos /= 1 .OR. ogeo%scanj_pos /= 1 ) &
    CALL swap_out_field(ogeo%scani_pos,ogeo%scanj_pos,   &
                        ogeo%nlon,ogeo%nlat,ofld)

 OUTPUT : SELECT CASE(TRIM(otype))

  CASE('GRIB','GRIB1')

   ! This breaks parameters without GRIB1 definition
   ! skip for now. /UA
   ! inkey%gv = 1

   IF (((inkey%shortname /= '#'         .AND. &
         inkey%shortname /= 'unknown')  .OR.  &
         inkey%pid        > 0         ) .AND. &
         inkey%gv        == 1           .AND. &
         inkey%lwrite                  ) THEN

    IF ( call_prep ) THEN

      !
      ! Set all constant variables for this file
      !

      IF ( outkey%t2v /= -1 ) inkey%t2v = outkey%t2v

      CALL grib_new_from_samples(gid,'GRIB1')
      CALL prep_grib1(gid,inkey,ogeo)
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

    IF ( inkey%uvrelativetogrid /= -1 ) &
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
    SELECT CASE(TRIM(inkey%stepunits))
      CASE ('m')
        uotr = 0
      CASE ('h')
        uotr = 1
      CASE ('15m')
        uotr = 13
      CASE DEFAULT
        WRITE(6,*)'Unknown stepUnits:',TRIM(inkey%stepunits)
        CALL flush(6)
        CALL abort
    END SELECT

    CALL grib_set(gid,'unitOfTimeRange'     ,uotr           )

    ! if stepUnits=minuts, P1 cannot be used to store step info (8 bits only) 
    IF (TRIM(inkey%stepunits) == 'm') THEN
      CALL grib_set(gid,'stepUnits'      ,inkey%stepunits)
      CALL grib_set(gid,'startStep'      ,inkey%startstep)
      CALL grib_set(gid,'endStep'        ,inkey%endstep  )
    ELSE
      IF (stepunits == 'h' .AND. okey%stepunits == 's' ) THEN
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
    ENDIF

    IF ( .NOT. fake_write ) THEN
      CALL grib_set(gid,'bitsPerValue'        ,inkey%nbit     )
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
    ENDIF

    ! Update description
    IF ( .NOT. issurfex ) THEN
      CALL grib_get(gid,'shortName',inkey%shortname)
      CALL grib_get(gid,'units',inkey%unit)
      CALL grib_get(gid,'name',inkey%desc)
    ENDIF 

    IF ( fake_write ) THEN
      CALL grib_get(gid,'stepType',st)
      CALL find_nc(inkey,nct)
      WRITE(6,'(4(A2,1X,A24,1X),2(A2,1X,I6,1X),7(A,1X))') &
       '||', inkey%faname,'||', nct%ncname, &
       '||',inkey%shortname,'||',inkey%levtype, &
       '||', inkey%pid,'||',inkey%level, &
       '||',st,'||',inkey%unit,'||',inkey%desc,'||'
    ELSE
      CALL print_grib_api_key('WRITE: ',inkey)
      CALL grib_write(gid,gunit)
    ENDIF


   ENDIF

  CASE('GRIB2')

   inkey%gv = 2

   tri2pdtn(0) = 0
   tri2pdtn(2) = 8
   tri2pdtn(4) = 8

   tri2pdtnm(0) = 1
   tri2pdtnm(2) = 11
   tri2pdtnm(4) = 11

   IF ( (inkey%shortname /= '#'        .AND. &
         inkey%shortname /= 'unknown') .AND.  &
         inkey%lwrite                 ) THEN

    IF ( call_prep ) THEN
     CALL grib_new_from_samples(gid,'GRIB2')
     CALL prep_grib2(gid,inkey,ogeo)
    ENDIF

    CALL grib_get_message_size(gid, byte_size)
    ALLOCATE(message(byte_size))
    CALL grib_copy_message(gid,message)
    CALL grib_new_from_message(out_gribid, message)

    !IF ( linfo ) write(*,*)'Setting "preferLocalConcepts" to ',preferLCW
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
     CALL grib_set(out_gribid,'productDefinitionTemplateNumber',inkey%pdtn)
     CALL grib_set(out_gribid,'perturbationNumber', inkey%member    )
     CALL grib_set(out_gribid,'numberOfForecastsInEnsemble', inkey%nmember    )
     IF ( inkey%tmember /= -1 ) THEN
       CALL grib_set(out_gribid,'typeOfEnsembleForecast', inkey%tmember    )
     ENDIF
    ELSE

     ! Deterministic forecast or analysis

     CALL grib_set(out_gribid,'typeOfProcessedData',2)
     IF ( inkey%pdtn == -1 ) inkey%pdtn=tri2pdtn(inkey%tri)
     CALL grib_set(out_gribid,'productDefinitionTemplateNumber',inkey%pdtn)
    ENDIF

    IF ( inkey%tri == 4 ) &
    CALL grib_set(out_gribid,'typeOfStatisticalProcessing',1)

    CALL grib_set(out_gribid,'typeOfGeneratingProcess',typeofgp)

    ! Set shortname
    IF ( inkey%shortname /= 'unknown' .AND. &
         inkey%shortname /= '#'       ) THEN
     CALL grib_set(out_gribid,'shortName',inkey%shortname,iret)
    ELSE
     iret=1
    ENDIF

    IF ( iret /= 0 ) THEN
      IF ( fake_write ) THEN
      CALL find_nc(inkey,nct)
      WRITE(6,'(4(A2,1X,A24,1X),5(A2,1X,I6,1X),7(A,1X))') &
       '||', inkey%faname,'||', nct%ncname, &
       '||',inkey%shortname,'||',inkey%levtype, &
       '||', inkey%pid,'||', -1 ,'||',-1,'||',-1,'||', inkey%level, &
       '||','-','||',inkey%unit,'||',inkey%desc,'||'
      ELSE
       WRITE(6,*)'WARNING: Cannot translate (faname,pid,shortname,pdtn):', &
       inkey%faname,inkey%pid,inkey%shortname,inkey%pdtn
      ENDIF

      CALL grib_release(out_gribid)
      DEALLOCATE(message)
      RETURN
    ENDIF

    ! Level information
    CALL find_grib2_tol(inkey%faname,inkey%shortname,inkey%levtype)

    CALL grib_set(out_gribid,'typeOfLevel'         ,inkey%levtype  )
    CALL grib_set(out_gribid,'level'               ,inkey%level    )

    IF ( inkey%uvrelativetogrid /= -1 ) &
    CALL grib_set(out_gribid,'uvRelativeToGrid',uvrelativetogrid)

    ! Time information
    CALL grib_set(out_gribid,'dataDate'            ,inkey%date     )
    CALL grib_set(out_gribid,'dataTime'            ,inkey%time/100 )
    CALL grib_set(out_gribid,'stepUnits'           ,inkey%stepunits)

    SELECT CASE(TRIM(inkey%stepunits))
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
    IF ( inkey%stepType /= '#' ) THEN
       CALL grib_set(out_gribid,'stepType'            ,inkey%steptype)
    ENDIF

    IF ( .NOT. fake_write ) THEN

      ! Set bitmap on/off
      tmp(:) = ofld(:)
      IF (ANY(ABS(ofld(:)-rmisval)<1.e-6_jprb)) THEN
       WHERE (ABS(ofld(:)-rmisval)<1.e-6_jprb) & 
       tmp(:) = gmisval
       CALL grib_set(out_gribid,'missingValue',gmisval)
       CALL grib_set(out_gribid,'bitmapPresent',1)
      ELSE
       CALL grib_set(out_gribid,'bitmapPresent',0)
      ENDIF

      ! Set the precision, data and packing
      CALL grib_set(out_gribid,'bitsPerValue'        ,inkey%nbit     )
      CALL grib_set(out_gribid,'values',tmp)
      CALL grib_set(out_gribid,'packingType',packingtype)

    ENDIF

    ! Retrieve some diagnostics for cross checking
    CALL grib_get(out_gribid,'discipline',d)
    CALL grib_get(out_gribid,'parameterCategory',pc)
    CALL grib_get(out_gribid,'parameterNumber',pn)
    CALL grib_get(out_gribid,'typeOfStatisticalProcessing',tosp,iret)
    IF ( iret /= 0 ) tosp = -1
    CALL grib_get(out_gribid,'stepType',st)

    IF ( fake_write ) THEN
      IF ( TRIM(inkey%desc) == '#' ) CALL grib_get(out_gribid,'name' ,inkey%desc)
      IF ( TRIM(inkey%unit) == '#' ) CALL grib_get(out_gribid,'units',inkey%unit)
      CALL find_nc(inkey,nct)
      WRITE(6,'(4(A2,1X,A24,1X),5(A2,1X,I6,1X),7(A,1X))') &
       '||', inkey%faname,'||', nct%ncname, &
       '||',inkey%shortname,'||',inkey%levtype, &
       '||', inkey%pid,'||',d,'||',pc,'||',pn,'||', inkey%level, &
       '||',st,'||',inkey%unit,'||',inkey%desc,'||'
    ELSE
      IF ( lmakemean .OR. lmakemean_output ) &
      CALL calc_fld_stat(ogeo%nlon*ogeo%nlat,1, &
           ofld,rmisval,.TRUE., &
           inkey%fmin,inkey%fmen,inkey%fmax,inkey%fstd,inkey%nmiss)
      IF ( lmakemean_output ) &
      WRITE(6,'(1X,A5,A15,I10,1X,A25,I4,4en18.7e3,1X,I10)')'COMP: ', &
        TRIM(inkey%shortname),inkey%level,TRIM(inkey%levtype),inkey%pdtn, &
        inkey%fmin,inkey%fmen,inkey%fmax,inkey%fstd,inkey%nmiss
      CALL print_grib_api_key('WRITE: ',inkey)
      CALL grib_write(out_gribid,gunit)
    ENDIF

    CALL grib_release(out_gribid)
    DEALLOCATE(message)

   ENDIF

  CASE DEFAULT

   WRITE(6,*)'This option is not implemented',TRIM(otype)
   CALL abort

 END SELECT OUTPUT

 RETURN

END SUBROUTINE general_output
