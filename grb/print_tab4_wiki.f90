SUBROUTINE print_tab4wiki(config)

  USE glkind,      ONLY : jpim,jprb
  USE typez,       ONLY : grib_api_key,geometry,init_geo
  USE fa_and_grib, ONLY : numtrans,set_trans_tab,trans_tab, &
                          init_trans
  USE grib_api,    ONLY : grib_new_from_samples,grib_set, &
                          grib_release,grib_get
  USE grib_api_list, ONLY : fake_write,init_grib_api_key
  USE namelist_control, ONLY : lignore_shortname
#ifdef ALADIN
  USE cadre, ONLY : issurfex
#endif

  IMPLICIT NONE

  INTEGER(KIND=jpim), PARAMETER :: iunit = 50
  INTEGER(KIND=jpim), PARAMETER :: ngp = 50

  CHARACTER(LEN=*), INTENT(IN) :: config

  INTEGER(KIND=jpim) :: i,gid

  REAL(KIND=jprb) :: fld(ngp*ngp)

  TYPE(grib_api_key) :: key
  TYPE(geometry) :: geo

#ifndef ALADIN
  LOGICAL :: issurfex=.FALSE.
#endif

!------------------------------------------------------------------------

  IF (set_trans_tab) CALL init_trans

  fake_write=.TRUE.
  ! Setup a fake domain
  CALL init_geo(geo)
  CALL init_grib_api_key(key)

  geo%nlon = ngp
  geo%nlat = ngp
  geo%nlev = 1
  geo%gridtype = 'lambert'

  key%date = 20190614
  key%time = 0
  key%endstep = 0
  key%startstep = 0

  fld = 0._jprb

  ! Clone a GRIB1 message from a suitable example
  CALL grib_new_from_samples(gid,'GRIB1')
  CALL grib_set(gid,'centre',geo%center)

  ! Print header (see general_output)
  SELECT CASE(TRIM(config))

    CASE('ATMOSPHERE')
     ! GRIB2 format
     WRITE(6,'(4(A1,1X,A24,1X),5(A1,1X,A6,1X),7(A,1X))') &
       '|','FA name','|','NC name', &
       '|','shortName','|','levType', &
       '|','iOfPAr','|','discip','|','parCat','|','parNum','|','level', &
       '|','stepType','|','units','|','description','|'
     WRITE(6,'(4(A1,1X,A24,1X),5(A1,1X,A6,1X),7(A,1X))') &
       '|',':---','|',':---', &
       '|',':---','|',':---', &
       '|','---:','|','---:','|','---:','|','---:','|','---:', &
       '|',':---','|',':---','|',':---','|'
    CASE('SURFEX')
     ! GRIB1 format
     WRITE(6,'(4(A1,1X,A24,1X),2(A1,1X,A6,1X),7(A,1X))') &
      '|','FA name','|','NC name', &
      '|','shortName','|','levType', &
      '|','iOfPar','|','level', &
      '|','stepType','|','units','|','description','|'
     WRITE(6,'(4(A1,1X,A24,1X),2(A1,1X,A6,1X),7(A,1X))') &
      '|',':---','|',':---', &
      '|',':---','|',':---', &
      '|','---:','|','---:', &
      '|',':---','|',':---','|',':---','|'

    CASE DEFAULT
     CALL ABORT

  END SELECT

  DO i=2,numtrans

   key%faname  = trans_tab(i)%full_name
   key%t2v     = trans_tab(i)%t2v
   key%pid     = trans_tab(i)%pid
   key%tri     = trans_tab(i)%tri
   key%level   = trans_tab(i)%level
   key%levtype = trans_tab(i)%levtype
   key%desc    = trans_tab(i)%txt
   key%unit    = trans_tab(i)%unit

   SELECT CASE(TRIM(config))

    CASE('ATMOSPHERE')
     ! Treat the atmospheric part
     IF ( trans_tab(i)%t2v /= 253 ) CYCLE 
     CALL get_shortname(gid,key)
     CALL general_output(iunit,key,geo,fld,'GRIB2')

    CASE('SURFEX')
     ! Treat the surfex part
     lignore_shortname = .TRUE.
     issurfex = .TRUE.
     IF ( trans_tab(i)%t2v /= 001 ) CYCLE 
     key%shortname = '#'
     CALL general_output(iunit,key,geo,fld,'GRIB1')

    CASE DEFAULT
     CALL ABORT

   END SELECT

  ENDDO

  CALL grib_release(gid)

  RETURN
END SUBROUTINE print_tab4wiki

