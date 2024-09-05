SUBROUTINE gropen(handle,gribfile)

 USE glkind,           ONLY : jpim,jprb
 USE grib_api_list,    ONLY : glist,lgribprint
 USE namelist_control, ONLY : qgropen
 USE grib_api, ONLY : grib_clone,grib_new_from_index, &
                      grib_open_file,grib_release
 !
 ! Open gribfile using grib_api and fill table of content
 ! 
 ! Ulf Andrae, SMHI, 2011
 !

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(INOUT) :: handle
 CHARACTER(LEN=*),   INTENT(IN ) :: gribfile

 ! Local
 INTEGER(KIND=jpim) :: i,igr,lunit
 
 ! -----------------------------------------------------------------

 ! Open gribfile
 CALL grib_open_file(lunit,TRIM(gribfile),"r")

 ! Allocate header
 IF ( handle <= 0 ) CALL allocate_grib_api_head(handle)
 i = handle
 glist(i)%fname = TRIM(gribfile)
 glist(i)%unit  = lunit
 IF (lgribprint ) WRITE(6,'(2A)')'Open:', TRIM(glist(i)%fname)

 !
 ! First get the vertical levels, the reason to do this first is 
 ! that it's the easiest way to handle ASIMOF files
 ! where the A/B is stored in the ASIMOF header
 !

 CALL fill_vlev(i)

 IF ( qgropen ) RETURN

 !
 ! Fill the TOC, geographical info and staggering
 !

 CALL fill_toc(i)
 CALL fill_geo(i)
 CALL get_stagger(i)

 !
 ! Create a clone of the first grib message
 !

 IF ( glist(i)%o_ind /= 0 ) THEN
   CALL select_grib_field(i,glist(i)%o_ind)
   CALL grib_new_from_index(glist(i)%idx,igr)
   CALL grib_clone(igr,glist(i)%gh)
   CALL grib_release(igr)
 ELSE
   WRITE(6,*)'No reference field found, stupid programmer'
   CALL abort
 ENDIF

 !
 ! Print some summary
 !

 IF ( lgribprint ) THEN

     CALL print_toc(i)

     IF ( glist(i)%geo%nlev > 1 ) THEN
        IF ( glist(i)%ahalf(glist(i)%geo%nlev) > 1._jprb ) THEN
           CALL print_vlev(glist(i)%geo%nlev,glist(i)%afull,glist(i)%bfull)
        ELSE 
           CALL print_vlev(glist(i)%geo%nlev+1,glist(i)%ahalf,glist(i)%bhalf)
        ENDIF
     ENDIF

     CALL print_geo(glist(i)%geo)

 ENDIF

 RETURN

END SUBROUTINE gropen
