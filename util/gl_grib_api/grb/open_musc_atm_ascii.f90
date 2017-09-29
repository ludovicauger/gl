SUBROUTINE open_musc_atm_ascii (fid,fname)

 USE glkind, ONLY: jpim,jprb
 USE typez, ONLY : grib_api_head, geometry,init_geo
 USE grib_api
 USE grib_api_list
 USE fa_and_grib, ONLY : fill_grib_info
 USE namelist_control, ONLY : imisval,rmisval,nobits_default, &
                              maxkey,time_unit
               
 !
 ! Open file and fill table of content
 ! 
 ! Ulf Andrae, SMHI, 2014
 !

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),INTENT(INOUT) :: fid
 CHARACTER(LEN=*),  INTENT(IN   ) :: fname

 ! Local
 INTEGER(KIND=jpim) :: i,ierr,ival
 
 CHARACTER(LEN=16) :: cid

 INTEGER :: n,gid

 TYPE(grib_api_head), POINTER :: gh => NULL()
 TYPE(geometry) :: geo

 ! -----------------------------------------------------------------
 
 ! Clone a GRIB1 message from a suitable example
 ! For setting diagnostic information
 CALL grib_new_from_samples(gid,'GRIB1')
 CALL init_geo(geo)
 CALL grib_set(gid,'centre',geo%center)

 ! Allocate space for grib header information
 CALL allocate_grib_api_head(fid)
 gh => glist(fid)
 gh%unit = fid + 20

 ! Open file
 gh%fname = fname
 OPEN(UNIT=gh%unit,FILE=gh%fname,IOSTAT=ierr)
 WRITE(6,'(2A)')'Open:', TRIM(fname)

 ! Init counters
 gh%geo%nlev = 0
 gh%nkey = 0
 n = 0

 DECODE : DO

   READ(gh%unit,'(1X,A16)',IOSTAT=ierr)cid

   IF ( ierr /= 0 ) EXIT DECODE

   SELECT CASE(TRIM(cid))

   CASE('DATE')
     READ(gh%unit,*)ival
     gh%key(:)%date = ival
   CASE('TIME')
     READ(gh%unit,*)ival
     gh%key(:)%time = ival
   CASE('ENDSTEP')
     READ(gh%unit,*)ival
     gh%key(:)%endstep = ival
     gh%key(:)%startstep = 0

   CASE('GRIDTYPE')
     READ(gh%unit,*)gh%geo%gridtype
   CASE('LON')
     READ(gh%unit,*)gh%geo%west
     gh%geo%lonc     = gh%geo%west
     gh%geo%east     = gh%geo%west
     gh%geo%projlon  = gh%geo%west
   CASE('LAT')
     READ(gh%unit,*)gh%geo%south
     gh%geo%latc     = gh%geo%south
     gh%geo%north    = gh%geo%south
     gh%geo%projlat  = gh%geo%south
     gh%geo%projlat2 = gh%geo%south
   CASE('DLAT')
     READ(gh%unit,*)gh%geo%dlat
   CASE('DLON')
     READ(gh%unit,*)gh%geo%dlon
   CASE('NLAT')
     READ(gh%unit,*)gh%geo%nlat
   CASE('NLON')
     READ(gh%unit,*)gh%geo%nlon
   CASE('NLEV')
     READ(gh%unit,*)gh%geo%nlev
   CASE('AHALF')
     ALLOCATE(gh%ahalf(gh%geo%nlev + 1 ))
     DO i=1,gh%geo%nlev+1
       READ(gh%unit,*)gh%ahalf(i)
     ENDDO
   CASE('BHALF')
     ALLOCATE(gh%bhalf(gh%geo%nlev + 1 ))
     DO i=1,gh%geo%nlev+1
       READ(gh%unit,*)gh%bhalf(i)
     ENDDO
   CASE DEFAULT
     n = n + 1

     IF ( n > maxkey ) CALL abort

     gh%key(n)%faname = TRIM(cid)
     CALL fill_grib_info(gid,gh%key(n))
     READ(gh%unit,*)gh%key(n)%fmen,gh%key(n)%nnn

   END SELECT
 
 ENDDO DECODE

 gh%nkey = n

 ! Clear memory
 NULLIFY(gh)
 CALL grib_release(gid)
 RETURN

END SUBROUTINE open_musc_atm_ascii
