SUBROUTINE rotate_surfex_winds(nkey,npkey,geo,key,fld)

 !
 ! SURFEX winds are written in greographical components
 ! and not in model projection components as in HIRLAM
 ! or ALADIN. So we rotate them back to target projection 
 ! components.
 !

 USE glkind, ONLY : jpim,jprb
 USE typez, ONLY : geometry,gribkey
 USE griblist, ONLY : print_gribkey
 USE rotations, ONLY : rotate_winds,clear_rotation
 USE namelist_control, ONLY : maxkey,printlev

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: nkey,npkey
 TYPE(geometry),     INTENT(IN   ) :: geo
 TYPE(gribkey),      INTENT(IN   ) :: key(maxkey)
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: fld(geo%nlon,geo%nlat,nkey+npkey)

 ! Local
 
 INTEGER(KIND=jpim) :: j,jj
 TYPE(geometry)     :: surfexgeo
 REAL(KIND=jprb)    :: uout(geo%nlon,geo%nlat),    &
                       vout(geo%nlon,geo%nlat)
 
 REAL(KIND=jprb), POINTER :: uin(:,:),vin(:,:)
 !--------------------------------------------------------------

 ! Set surfex projection ( for winds )
 surfexgeo%projection = 0

 !
 ! Loop over all fields
 !

 J_LOOP : DO j=1,nkey

    IF ( key(j)%name(1:6 ) == "ZON10M" .OR. &
         key(j)%name(5:10) == "ZON10M" ) THEN

         DO jj=1,nkey

            IF ( (key(jj)%name(1:6 ) == "MER10M"   .OR.   &
                  key(jj)%name(5:10) == "MER10M" ) .AND.  &
                  key(jj)%ttt == key(j)%ttt        .AND.  &
                  key(jj)%lll == key(j)%lll ) THEN

                 uin => fld(:,:, j)
                 vin => fld(:,:,jj)

                 CALL rotate_winds(surfexgeo,geo,     &
                      uin ,vin,                       &
                      uout,vout)

                 IF ( printlev > 1 ) THEN
                    WRITE(6,*)'SURFEX ROTATION'
                    WRITE(6,*)' u:',key( j)%name
                    WRITE(6,*)' v:',key(jj)%name
                 ENDIF
                 
                 fld(:,:,j ) = uout
                 fld(:,:,jj) = vout

                 CYCLE J_LOOP

            ENDIF

         ENDDO

         CALL print_gribkey('Missing v:',key(j))
         CALL abort

    ENDIF

 ENDDO J_LOOP

 !
 ! Clear the rotation module
 !
 
 CALL clear_rotation

 NULLIFY(uin,vin)

 RETURN

END SUBROUTINE rotate_surfex_winds
