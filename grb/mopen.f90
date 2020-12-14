SUBROUTINE mopen(fid)

 USE glkind,           ONLY : jpim
 USE grib_api_list,    ONLY : glist,memid
 USE namelist_control, ONLY : fstart
               
 !
 ! Fill the gribhead parameters with the mem header
 ! 
 ! Ulf Andrae, SMHI, 2012
 !

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(INOUT) :: fid

 ! Local
 INTEGER(KIND=jpim) :: i

 ! -----------------------------------------------------------------
 ! Allocate space for grib header information
 CALL allocate_grib_api_head(fid)

 glist(fid)%geo  = glist(memid)%geo
 glist(fid)%nkey = glist(memid)%nkey

 DO i=1,glist(memid)%nkey
    glist(fid)%key(i) = glist(memid)%key(i)
    IF ( fstart(glist(fid)%key(i)%pid) /= -1 .AND. &
         glist(fid)%key(i)%tri == 2 ) &
    glist(fid)%key(i)%startstep = &
    fstart(glist(fid)%key(i)%pid)
 ENDDO

 IF ( ASSOCIATED(glist(memid)%ahalf) ) THEN
   ALLOCATE(glist(fid)%ahalf(glist(fid)%geo%nlev+1), &
            glist(fid)%bhalf(glist(fid)%geo%nlev+1))
   glist(fid)%ahalf = glist(memid)%ahalf
   glist(fid)%bhalf = glist(memid)%bhalf
 ENDIF

 IF ( ASSOCIATED(glist(memid)%afull) ) THEN
   ALLOCATE(glist(fid)%afull(glist(fid)%geo%nlev), &
            glist(fid)%bfull(glist(fid)%geo%nlev))
   glist(fid)%afull = glist(memid)%afull
   glist(fid)%bfull = glist(memid)%bfull
 ENDIF

 RETURN 

END SUBROUTINE mopen
