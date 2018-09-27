SUBROUTINE find_plev(gid)

 ! 
 ! Determine if an input GRIB file contains pressure level data.
 ! If that is the case we count the number of levels and use it
 ! for interpolation later on
 !
 ! Ulf Andrae, SMHI, 2015
 !

 USE glkind,           ONLY : jpim
 USE grib_api_list,    ONLY : glist
 USE namelist_control, ONLY : plev,nplev

 IMPLICIT NONE

 INTEGER(jpim), INTENT(IN) :: gid

 ! Local
 INTEGER(jpim) :: i,j,lev(1:1000)

!---------------------------------------
 
 lev = 0_jpim
 DO i=1,glist(gid)%nkey
  IF ( glist(gid)%key(i)%levtype   == 'isobaricInhPa' .AND. &
       glist(gid)%key(i)%shortname == 't' ) &
   lev(glist(gid)%key(i)%level) = 1_jpim
 ENDDO

 nplev = SUM(lev)

 j = 0
 DO i=1,1000
  IF ( lev(i) /= 0 ) THEN
   j = j + 1
   plev(j) = i
  ENDIF 
 ENDDO

 IF ( nplev > 0 ) THEN
  WRITE(6,*)'Number of input pressure levels:',nplev
  WRITE(6,*)'Input pressure levels:',plev(1:nplev)
 ENDIF

END SUBROUTINE find_plev
