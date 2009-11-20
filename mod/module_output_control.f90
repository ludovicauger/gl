MODULE output_control

 !
 ! 
 !

 USE glkind, ONLY: jpim,jprb
 USE types,       ONLY : gribhead,geometry
 USE griblist,    ONLY : clear_gribhead,glist

 IMPLICIT NONE

 SAVE

 TYPE (gribhead) :: ohead
 SAVE ohead

 LOGICAL :: do_setup_output = .TRUE.

 !--------------------------------------------------

 CONTAINS

 !--------------------------------------------------
 !--------------------------------------------------
 !--------------------------------------------------

 SUBROUTINE clear_output

  do_setup_output = .TRUE.

  CALL clear_gribhead(ohead)

 END SUBROUTINE clear_output

 !--------------------------------------------------
 !--------------------------------------------------
 !--------------------------------------------------

 SUBROUTINE setup_output(geo,nlev,ahalf,bhalf,     &
                         ofile,ifile,otype,ounit)

  IMPLICIT NONE

  TYPE(geometry),   INTENT(IN   ) :: geo
  INTEGER(KIND=jpim),          INTENT(IN   ) :: nlev
  REAL(KIND=jprb),             INTENT(IN   ) :: ahalf(nlev+1),bhalf(nlev+1)
  CHARACTER(LEN=*), INTENT(INOUT) :: ofile
  CHARACTER(LEN=*), INTENT(IN   ) :: ifile,otype
  INTEGER(KIND=jpim),          INTENT(INOUT) :: ounit


  INTEGER(KIND=jpim) :: iret

  !--------------------------------------------------------------

  ohead%geo = geo

  IF ( geo%nlev > 1 ) THEN

     ALLOCATE(ohead%ahalf(geo%nlev+1),ohead%bhalf(geo%nlev+1))

     ohead%ahalf = ahalf
     ohead%bhalf = bhalf

  ENDIF 

  SELECT CASE(TRIM(otype))

   CASE('GRIB')

    !        
    ! Create a new gribfile
    !

    IF (LEN(TRIM(ofile)) == 0 ) ofile = TRIM(ifile)//'.grib'

    CALL pbopen(ounit,ofile,'W',iret)

    IF (iret /= 0 ) THEN
      WRITE(6,*)'Could not open ',TRIM(ofile),iret
      CALL abort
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
