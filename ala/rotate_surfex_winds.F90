SUBROUTINE rotate_surfex_winds(nkey,geo,key,fld)

 !
 ! SURFEX winds are written in greographical components
 ! and not in model projection components as in HIRLAM
 ! or ALADIN. So we rotate them back to target projection 
 ! components.
 !

 USE glkind, ONLY: jpim,jprb
 USE types
 USE griblist
 USE rotations

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN)           :: nkey
 TYPE(geometry), INTENT(IN)    :: geo
 TYPE(gribkey),  INTENT(IN)    :: key(nkey)
 REAL(KIND=jprb),           INTENT(INOUT) :: fld(geo%nlon,geo%nlat,nkey)

 ! Local
 
 INTEGER(KIND=jpim)                       :: j,jj
 TYPE(geometry)                :: surfexgeo
 REAL(KIND=jprb)                          :: uout(geo%nlon,geo%nlat),	&
                                  vout(geo%nlon,geo%nlat)
 
 !--------------------------------------------------------------

 surfexgeo%projection = 0

 !
 ! Loop over all fields
 !
 J_LOOP : DO j=1,nkey

    IF ( key(j)%name(1:6) == "ZON10M" ) THEN

         DO jj=1,nkey

            IF ( key(jj)%name(1:6) == "MER10M"      .AND.  &
                 key(jj)%ttt == key(j)%ttt .AND.  &
                 key(jj)%lll == key(j)%lll       ) THEN

                 CALL rotate_winds(surfexgeo,geo,     &
                      fld(:,:,j),fld(:,:,jj),   &
                      uout,vout)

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

 RETURN

END SUBROUTINE rotate_surfex_winds
