SUBROUTINE get_stagger(gid)

 ! Set staggering according to geographical
 ! information from the U/V fields
 !

 USE glkind, ONLY : jpim,jprb,jprd
 USE grib_api_list

 IMPLICIT NONE

 INTEGER(KIND=jpim), INTENT(IN) :: gid
 REAL(KIND=jprb) :: zeps

 IF (jprb == jprd) then
    zeps = 1.e-6_jprb
 ELSE
    zeps = 1.e-4_jprb
 ENDIF

 IF (glist(gid)%geo_u%do_geo .AND. &
     glist(gid)%geo_v%do_geo       ) THEN

   ! U/V field position not determined
   ! Set to A-grid

   glist(gid)%geo%arakawa = 'A'

 ELSE

   IF ( ABS(glist(gid)%geo%west  - glist(gid)%geo_u%west  ) > zeps .AND. &
        ABS(glist(gid)%geo%south - glist(gid)%geo_v%south ) > zeps ) THEN

     glist(gid)%geo%arakawa = 'C'

   ELSEIF ( ABS(glist(gid)%geo%west  - glist(gid)%geo_u%west  ) < zeps .AND.  &
            ABS(glist(gid)%geo%south - glist(gid)%geo_v%south ) < zeps ) THEN

     glist(gid)%geo%arakawa = 'A'
 
   ELSE 
     WRITE(6,*)'This case is not coded in get_stagger:'
     write(6,*)'west, U-west: ',glist(gid)%geo%west,glist(gid)%geo_u%west
     write(6,*)'south,V-south:',glist(gid)%geo%south,glist(gid)%geo_v%south
     CALL abort
   ENDIF

 ENDIF

 RETURN

END SUBROUTINE get_stagger
