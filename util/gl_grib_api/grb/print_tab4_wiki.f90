SUBROUTINE print_tab4wiki

  USE glkind,           ONLY : jpim
  USE typez,            ONLY : grib_api_key,geometry,init_geo
  USE fa_and_grib,      ONLY : numtrans,set_trans_tab,trans_tab, init_trans
  USE grib_api, ONLY : grib_new_from_samples,grib_set,grib_release

  IMPLICIT NONE

  INTEGER(KIND=jpim) :: i,gid,iunit

  CHARACTER(LEN=2 ) :: cwrk
  CHARACTER(LEN=30) :: fname

  LOGICAL :: stat_file_found

  TYPE(grib_api_key) :: key
  TYPE(geometry) :: geo

  IF (set_trans_tab) CALL init_trans

  ! Clone a GRIB1 message from a suitable example
  CALL grib_new_from_samples(gid,'GRIB1')
  CALL init_geo(geo)
  CALL grib_set(gid,'centre',geo%center)

  DO i=2,numtrans

    IF ( trans_tab(i)%t2v /= 253 ) CYCLE 

    key%t2v = trans_tab(i)%t2v
    key%pid = trans_tab(i)%pid
    key%tri = trans_tab(i)%tri
    key%level = trans_tab(i)%level
    key%levtype = trans_tab(i)%levtype

    CALL get_shortname(gid,key)

    cwrk=''
    SELECT CASE(key%levtype)
     CASE('heightAboveGround')
      WRITE(cwrk,'(A1,I1.1)')'_',key%tri
      iunit = 50+key%tri
     CASE('heightAboveSea')
      iunit =  60 
     CASE('hybrid')
      iunit =  61 
     CASE('depthBelowLandLayer')
      iunit =  62 
     CASE('isobaricInhPa')
      iunit =  63 
     CASE('potentialVorticity')
      iunit =  64 
     CASE('meanSea')
      iunit =  65 
     CASE('isothermal')
      iunit =  66 
     CASE('isothermZero')
      iunit =  67 
     CASE('nominalTop')
      iunit =  68 
     CASE('tropopause')
      iunit =  69 
     CASE('entireAtmosphere')
      iunit =  70 
     CASE('maxWind')
      iunit =  71 
     CASE('adiabaticCondensation')
      iunit =  72 
     CASE('theta')
      iunit =  73 
     CASE DEFAULT
      WRITE(6,*)'Cannot handle levtype:',TRIM(key%levtype)
      CYCLE
    END SELECT
    fname = TRIM(key%levtype)//TRIM(cwrk)
    INQUIRE(FILE=fname,EXIST=stat_file_found)
    IF ( .NOT. stat_file_found ) THEN
      OPEN(UNIT=iunit,FILE=fname)
    ENDIF

    WRITE(iunit,'(2A,3(A,I5),9A)')          &
        '|| ',TRIM(trans_tab(i)%full_name),  &
        ' || ',trans_tab(i)%pid,        &
        ' || ',trans_tab(i)%level,      &
        ' || ',trans_tab(i)%tri,        &
        ' || ',TRIM(trans_tab(i)%levtype),    &
        ' || ',TRIM(key%shortname),           &
        ' || ',TRIM(trans_tab(i)%unit), &
        ' || ',TRIM(trans_tab(i)%txt),  &
        ' || '

  ENDDO

  CALL grib_release(gid)

  RETURN
END SUBROUTINE print_tab4wiki

