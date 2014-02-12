SUBROUTINE mopen

 USE glkind,   ONLY: jpim,jprb
 USE griblist, ONLY : mem,glist,allocate_gribhead, &
                      print_gribkey
               
 !
 ! Fill the gribhead parameters with the mem header
 ! 
 ! Ulf Andrae, SMHI, 2012
 !

 IMPLICIT NONE

 ! Local
 INTEGER(KIND=jpim) :: i
 ! -----------------------------------------------------------------

 ! Allocate space for grib header information
 CALL allocate_gribhead(glist,mem%nkey)

 glist%geo  = mem%geo
 glist%nkey = mem%nkey

 DO i=1,mem%nkey
    glist%key(i) = mem%key(i)
 ENDDO

 IF ( ASSOCIATED(mem%ahalf) ) THEN
   ALLOCATE(glist%ahalf(mem%geo%nlev+1), &
            glist%bhalf(mem%geo%nlev+1))
   glist%ahalf = mem%ahalf
   glist%bhalf = mem%bhalf
 ENDIF

 IF ( ASSOCIATED(mem%afull) ) THEN
   ALLOCATE(glist%afull(mem%geo%nlev), &
            glist%bfull(mem%geo%nlev))
   glist%afull = mem%afull
   glist%bfull = mem%bfull
 ENDIF

 RETURN 

END SUBROUTINE mopen
