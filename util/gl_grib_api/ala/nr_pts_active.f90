INTEGER FUNCTION nr_pts_active(cfld,nx,ny,nreadkey,allfld,refval)

 !
 ! Check the different tiles by checking existance and value of a given parameter
 ! May not be bomb proof but otherwise we need to setup full surfex environment
 !
 ! Ulf Andrae, SMHI, 2011-2017
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : grib_api_key
 USE namelist_control, ONLY : readkey
 USE grib_api_list,    ONLY : soft_check_key_name

 IMPLICIT NONE

 ! Input

 CHARACTER(LEN=*),   INTENT(IN   ) :: cfld
 INTEGER(KIND=jpim), INTENT(IN   ) :: nx,ny
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(nx,ny,nreadkey),refval

 ! Local
 
 TYPE(grib_api_key) :: key

 INTEGER :: i

 !--------------------------------------------------------------

 nr_pts_active = -1

 CALL get_lfih_ind(cfld,i)
 IF ( i /= -1 )  THEN
   key%faname = TRIM(cfld)
   CALL soft_check_key_name(key,readkey,nreadkey) 
   IF ( key%pos == -1 ) THEN
     key%faname = 'SFX.'//TRIM(cfld)
     CALL soft_check_key_name(key,readkey,nreadkey) 
   ENDIF
   IF ( key%pos /= -1 ) THEN
     IF ( refval < 0.0_jprb ) THEN
       nr_pts_active=COUNT(allfld(:,:,key%pos)> 0.0_jprb) 
     ELSE
       nr_pts_active=COUNT(ABS(allfld(:,:,key%pos)-refval)> 1.e-4_jprb) 
     ENDIF
   ELSE
     WRITE(6,*)'Not found faname:',TRIM(key%faname)
     CALL ABORT
   ENDIF
 ELSE
   WRITE(6,*)'Not found cfld:',TRIM(cfld)
   CALL ABORT
 ENDIF

END FUNCTION nr_pts_active
