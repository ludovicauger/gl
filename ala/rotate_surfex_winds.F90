SUBROUTINE rotate_surfex_winds(nkey,npkey,maxkey,geo,key,fld)

 !
 ! SURFEX winds are written in greographical components
 ! and not in model projection components as in HIRLAM
 ! or ALADIN. So we rotate them back to target projection 
 ! components.
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api_list,    ONLY : print_grib_api_key
 USE rotations,        ONLY : rotate_winds,clear_rotation
 USE namelist_control, ONLY : printlev

 IMPLICIT NONE

 ! Parameter
 CHARACTER(LEN=6), parameter :: cpat(2)=(/'ZON10M','MER10M'/)

 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: nkey,npkey,maxkey
 TYPE(geometry),     INTENT(IN   ) :: geo
 TYPE(grib_api_key),      INTENT(IN   ) :: key(maxkey)
 REAL(KIND=jprb), TARGET, INTENT(INOUT) :: fld(geo%nlon,geo%nlat,nkey+npkey)

 ! Local
 
 INTEGER(KIND=jpim) :: j,jj,ind
 TYPE(geometry)     :: surfexgeo
 REAL(KIND=jprb)    :: uout(geo%nlon,geo%nlat),    &
                       vout(geo%nlon,geo%nlat)
 
 REAL(KIND=jprb), POINTER :: uin(:,:),vin(:,:)

 CHARACTER(LEN=16) :: cmatch
 !--------------------------------------------------------------

 ! Set surfex projection ( for winds )
 surfexgeo%gridtype = 'regular_ll'

 !
 ! Loop over all fields
 !

 J_LOOP : DO j=1,nkey

   IF ( key(j)%faname(1:6 ) == cpat(1) .OR. &
        key(j)%faname(5:10) == cpat(1) ) THEN

      cmatch = TRIM(key(j)%faname)
      ind = INDEX(cmatch,cpat(1))
      cmatch = TRIM(cmatch(1:ind-1))//cpat(2)//TRIM(cmatch(ind+6:))

      DO jj=1,nkey
        IF (TRIM(key(jj)%faname) == TRIM(cmatch) ) THEN

          uin => fld(:,:, j)
          vin => fld(:,:,jj)

          CALL rotate_winds(surfexgeo,geo,     &
               uin ,vin,                       &
               uout,vout)

          IF ( printlev > 1 ) THEN
            WRITE(6,*)'SURFEX ROTATION'
            WRITE(6,*)' u:',key( j)%faname
            WRITE(6,*)' v:',key(jj)%faname
          ENDIF
                 
          fld(:,:,j ) = uout
          fld(:,:,jj) = vout

          CYCLE J_LOOP

        ENDIF

      ENDDO

      CALL print_grib_api_key('Missing v:',key(j))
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
