MODULE output_control

 !
 ! 
 !

 USE glkind,        ONLY : jpim,jprb
 USE typez,         ONLY : grib_api_head,geometry
 USE grib_api_list, ONLY : clear_grib_api_head,glist

 IMPLICIT NONE

 SAVE

 LOGICAL :: do_setup_output = .TRUE.

 !--------------------------------------------------

 CONTAINS

 !--------------------------------------------------
 !--------------------------------------------------
 !--------------------------------------------------

 SUBROUTINE clear_output

  do_setup_output = .TRUE.

 END SUBROUTINE clear_output

 !--------------------------------------------------
 !--------------------------------------------------
 !--------------------------------------------------

 SUBROUTINE setup_output(ofile,ifile,otype,oid, &
                         ogeo)

  USE grib_api 

  IMPLICIT NONE

  CHARACTER(LEN=*),   INTENT(INOUT) :: ofile
  CHARACTER(LEN=*),   INTENT(IN   ) :: ifile,otype
  INTEGER(KIND=jpim), INTENT(INOUT) :: oid
  TYPE(geometry),     INTENT(IN   ) :: ogeo


  INTEGER(KIND=jpim) :: iret,gid

  !--------------------------------------------------------------

  oid = -1
  CALL allocate_grib_api_head(oid)

  SELECT CASE(TRIM(otype))

   CASE('GRIB')

    !        
    ! Create a new gribfile
    !

    IF (LEN(TRIM(ofile)) == 0 ) ofile = TRIM(ifile)//'.grib'

    glist(oid)%geo = ogeo
    CALL grib_open_file(gid,ofile,'w',iret)
    glist(oid)%unit = gid

    IF (iret /= 0 ) THEN
      WRITE(6,*)'Could not open ',TRIM(ofile),iret
      CALL abort
    ELSE
      WRITE(6,*)'New grib file ',TRIM(ofile),' created'
    ENDIF

   CASE DEFAULT

    WRITE(6,*)'This option is not implemented',TRIM(otype)
    CALL abort

  END SELECT

 END SUBROUTINE setup_output

 !--------------------------------------------------
 !--------------------------------------------------
 !--------------------------------------------------

END MODULE output_control
