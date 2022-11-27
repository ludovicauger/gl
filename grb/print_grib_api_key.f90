SUBROUTINE print_grib_api_key(prefix,key,lheader)

 !
 ! Print a grib_api_key
 !
 ! Ulf Andrae, SMHI, 2010
 !

 USE typez,            ONLY : geometry,grib_api_key
 USE mars,             ONLY : do_ini_mars, check_type,ini_mars
 USE grib_api_list,    ONLY : lmakemean
 USE namelist_control, ONLY : lignore_shortname,input_format, &
                              lmakemean_output

 IMPLICIT NONE

 ! Input
 CHARACTER(LEN=*),   INTENT(IN) :: prefix
 TYPE(grib_api_key), INTENT(IN) :: key
 LOGICAL, OPTIONAL,  INTENT(IN) :: lheader

 ! Local
 CHARACTER(LEN=200) :: tmp = ' '
 CHARACTER(LEN=300) :: wrk = ' ',header = ''
 INTEGER :: gv,sh,eh,sm,em,ss,es,level

 LOGICAL, SAVE :: write_header = .TRUE.

 !----------------------------------------------------

 IF ( PRESENT(lheader) ) THEN
  write_header = lheader 
 ENDIF

 header = ' Table of content '

 IF ( key%levtype == 'potentialVorticity' .AND. key%gv == 2 ) THEN
   level = key%level / 1000000
 ELSE
   level = key%level
 ENDIF

 ! Write the basic information
 IF ( key%gv == 1 .AND. key%t2v == 0 .AND. key%faname /= '#' ) THEN
    WRITE(wrk,'(A16,18X,I8,A1,A8)') &
    key%faname,          &
    key%date,      '@',  &
    timestring(key%time)
 ELSEIF ( key%gv == 1 ) THEN
    IF ( lignore_shortname ) THEN
     WRITE(wrk,'(I3.3,A1,I3.3,1X,I5.5,1X,A20,I8,A1,A8)') &
     key%t2v,       ':',  &
     key%pid,             &
     level,               &
     key%levtype,         &
     key%date,      '@',  &
     timestring(key%time)
    ELSE
     WRITE(wrk,'(I1,1X,I3.3,1X,A10,A1,I3.3,1X,I5.5,1X,A20,I8,A1,A8)') &
     key%gv,              &
     key%t2v,             &
     key%shortname,  ':', &
     key%pid,             &
     level,               &
     key%levtype,         &
     key%date,      '@',  &
     timestring(key%time)
    ENDIF
 ELSE
    gv = key%gv 
    IF (gv < 0 ) gv = 0
    WRITE(wrk,'(I1,5X,A10,A1,4X,I5.5,1X,A22,I8,A1,A8)') &
    gv,                  &
    key%shortname,  ':', &
    level,               &
    key%levtype,         &
    key%date,      '@',  &
    timestring(key%time)
 ENDIF

 ! Add prefix
 IF ( TRIM(prefix) /= '' ) THEN
   wrk = ' '//TRIM(prefix)//' '//TRIM(wrk)
 ENDIF

 ! Add forecast start interval
 sm=0
 em=0
 ss=0
 es=0
 SELECT CASE(TRIM(key%stepUnits))
       CASE ('s')
           sh=INT(key%startstep/3600)
           eh=INT(key%endstep/3600)
           sm=INT(MOD(key%startstep,3600)/60)
           em=INT(MOD(key%endstep,3600)/60)
           ss=MOD(key%startstep,60)
           es=MOD(key%endstep,60)
       CASE ('m')
           sh=INT(key%startstep/60)
           eh=INT(key%endstep/60)
           sm=MOD(key%startstep,60)
           em=MOD(key%endstep,60)
       CASE ('15m')
           sh=INT(key%startstep*15/60)
           eh=INT(key%endstep*15/60)
           sm=MOD(key%startstep*15,60)
           em=MOD(key%endstep*15,60)
       CASE ('h','#')
           sh=key%startstep
           eh=key%endstep
       CASE DEFAULT
           WRITE(6,*)'Unknown stepUnits:',TRIM(key%stepUnits)
           CALL abort
    END SELECT

 IF ( key%startstep /= key%endstep ) THEN
    tmp = ''
    WRITE(tmp,'(2(1A,I3.3,1A,2(I2.2,1A)))') '+',sh,'h',sm,'m',ss,'s','-',eh,'h',em,'m',es,'s'
    wrk = TRIM(wrk)//TRIM(tmp)
 ELSE
    tmp = ''
    WRITE(tmp,'(1(1A,I3.3,1A,2(I2.2,1A)))') '+',eh,'h',em,'m',es,'s'
    wrk = TRIM(wrk)//TRIM(tmp)
 ENDIF

 ! Ensemble information
 IF ( key%member /=-1 .AND. key%nmember > 0 ) THEN
    tmp = ''
    WRITE(tmp,'(1X,2(1A,I2.2),1A)')'(',key%member,'/',key%nmember,')'
    IF ( key%tmember /=-1 .AND. key%tmember /=255 ) THEN
       WRITE(tmp,'(1X,3(1A,I2.2),1A)')'(',key%member,'/',key%nmember,'/',key%tmember,')'
    ENDIF
    wrk = TRIM(wrk)//TRIM(tmp)
 ENDIF

 ! Add description and unit
 wrk = TRIM(wrk)//' '//TRIM(key%desc)//' ('//TRIM(key%unit)//')'

 ! Spectral information if this looks like an FA file.....
 IF ( key%nnn /= -1 ) THEN
    IF ( key%nnn == 0 ) THEN
      tmp = 'GP'
    ELSEIF ( key%nnn == 1 ) THEN
      tmp = 'SP'
    ELSE
      WRITE(6,*)'Stupid programmer',key%nnn
      CALL abort
    ENDIF
    wrk = TRIM(wrk)//' '//TRIM(tmp)
 ENDIF

 IF ( key%marstype /= -1 ) THEN
    IF ( do_ini_mars ) CALL ini_mars 
    CALL check_type(tmp,key%marstype)
    wrk = TRIM(wrk)//' '//TRIM(tmp)
 ENDIF 

 ! Add min/mean/max information
 IF ( lmakemean .OR. lmakemean_output ) THEN
    tmp = ''
    WRITE(tmp,'(4en14.3e3,I8)')key%fmin,key%fmen,key%fmax,key%fstd,&
                               key%nmiss
    wrk = TRIM(wrk)//' '//TRIM(tmp)
    header = TRIM(header)//' with min,mean,max,std,nmiss at the end'
 ENDIF

 IF ( write_header ) THEN
   WRITE(6,'(A)')TRIM(header)
   write_header = .FALSE.
 ENDIF
 WRITE(6,'(A)')TRIM(wrk)

 RETURN

 CONTAINS

 CHARACTER (LEN=8) FUNCTION timestring(arg)

  IMPLICIT NONE

  INTEGER :: arg
  CHARACTER(LEN=8) :: txt

  WRITE(txt,'(2(I2.2,A1),I2.2)') &
   arg/10000,':',MOD(arg,10000)/100,':',MOD(arg,100)

  timestring = txt

END FUNCTION timestring

END SUBROUTINE print_grib_api_key
