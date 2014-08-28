INTEGER FUNCTION nr_pts_active(cfld,nx,ny,allfld,nreadkey,refval)

 !
 ! Check the different tiles by checking existance and value of a given parameter
 ! May not be bomb proof but otherwise we need to setup full surfex environment
 !
 ! Ulf Andrae, SMHI, 2011
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : grib_api_key
 USE namelist_control, ONLY : readkey
 USE grib_api_list,    ONLY : soft_check_key_name

 IMPLICIT NONE

 CHARACTER(LEN=*) :: cfld
 INTEGER(KIND=jpim) :: nx,ny,nreadkey
 REAL(KIND=jprb) :: allfld(nx,ny,nreadkey),refval
 
 TYPE(grib_api_key) :: key

 INTEGER :: i

 nr_pts_active = -1

 CALL get_lfih_ind(cfld,i)
 IF ( i /= -1 )  THEN
   key%faname = cfld
   CALL soft_check_key_name(key,readkey,nreadkey) 
   IF ( key%pos /= -1 ) THEN
     nr_pts_active=COUNT(ABS(allfld(:,:,key%pos)-refval)> 1.e-4_jprb) 
   ENDIF
 ENDIF

 END FUNCTION nr_pts_active
