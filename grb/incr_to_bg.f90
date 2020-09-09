SUBROUTINE incr_to_bg(nreadkey,npppkey,outgeo,allfld)
 
 !
 ! Store allfld in memory for later usage
 !
 ! Ulf Andrae, 2014-2017 SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry, grib_api_head,grib_api_key
 USE grib_api_list,    ONLY : glist,memid,clear_grib_api_head, &
                              soft_check_key_name
 USE namelist_control, ONLY : readkey,output_type,maxfl,maxkey, &
                              printlev,lwrite_pponly

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN) :: nreadkey,npppkey
 TYPE(geometry),     INTENT(IN) :: outgeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local
 INTEGER(KIND=jpim) :: i,j,k,nwrites,nwritee,nwritet
 REAL(KIND=jprb) :: tmp(outgeo%nlon,outgeo%nlat)
 LOGICAL :: append
 CHARACTER(LEN=20) :: txt

 TYPE(grib_api_head), POINTER :: mem => NULL()
 TYPE(grib_api_key) :: key

 INTEGER, SAVE :: nrun = 0
 ! ----------------------------------------------------------------

 IF ( nrun > 0 ) THEN
  mem => glist(memid)

  DO i=1,mem%nkey

   key=mem%key(i)
   CALL soft_check_key_name(key,readkey,nreadkey,.TRUE.)
 
   SELECT CASE(nrun)
    CASE(1)
     allfld(:,:,key%pos) = allfld (:,:,key%pos) - mem%fld(:,:,i)
    CASE(2)
     allfld(:,:,key%pos) = allfld (:,:,key%pos) + mem%fld(:,:,i)
   END SELECT

  ENDDO

 ENDIF

 nrun= nrun + 1 

 RETURN

END SUBROUTINE incr_to_bg
