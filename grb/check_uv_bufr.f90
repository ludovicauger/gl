SUBROUTINE check_uv_buffer(ounit,output_format,   &
                           ingeo,outgeo,          &
                           inkey,fld)

 !
 ! Store u/v components for later rotation
 ! 
 ! Ulf Andrae, SMHI 2008
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE uv_buffer,        ONLY : do_setup_uv_buffer,nuvkey,uvkey,uvfld
 USE rotations,        ONLY : rotate_winds
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 INTEGER(KIND=jpim),          INTENT(INOUT) :: ounit
 CHARACTER(LEN=*), INTENT(IN   ) :: output_format
 TYPE(geometry),   INTENT(IN   ) :: ingeo,outgeo
 TYPE(grib_api_key),    INTENT(INOUT) :: inkey
 REAL(KIND=jprb),             INTENT(INOUT) :: fld(outgeo%nlon,outgeo%nlat)

 INTEGER(KIND=jpim) :: i
 CHARACTER(LEN=2) :: find_par

 LOGICAL found_pair

 REAL(KIND=jprb), ALLOCATABLE :: u(:,:),v(:,:)

 !-----------------------------------------------

 IF ( do_setup_uv_buffer ) THEN
   WRITE(6,*)'Call setup_uv_buffer once before check_uv_buffer'
   CALL abort
 ENDIF

 SELECT CASE(inkey%shortname) 
 CASE('u')
  find_par = 'v'
 CASE('v')
  find_par = 'u'
 END SELECT

 found_pair = .FALSE.

 !
 ! Search for corresponding u/v component
 !

 DO i=1,nuvkey
  IF ( find_par  == uvkey(i)%shortname .AND.    &
       inkey%level == uvkey(i)%level .AND.    &
       inkey%levtype == uvkey(i)%levtype ) THEN
       found_pair = .TRUE.
       EXIT
  ENDIF
 ENDDO

 IF ( found_pair ) THEN

   !
   ! We found our buddy, do the rotation, make sure 
   ! missing values are preserved and write the 
   ! buffered field
   !

   ALLOCATE(u(outgeo%nlon,outgeo%nlat))
   ALLOCATE(v(outgeo%nlon,outgeo%nlat))

   uvkey(i)%lwrite = .TRUE.
   inkey%lwrite    = .TRUE.
   
   IF ( inkey%shortname == 'u' ) THEN

      CALL rotate_winds(ingeo,outgeo,     &
           fld,uvfld(:,:,i),u,v)

      WHERE( ABS(fld - rmisval)>1.0e-6_jprb ) 
          fld = u
      ELSEWHERE
            v = uvfld(:,:,i)
      END WHERE

      CALL general_output(ounit,uvkey(i), &
           outgeo,v,output_format)

   ELSE

      CALL rotate_winds(ingeo,outgeo,     &
           uvfld(:,:,i),fld,u,v)

      WHERE( ABS(fld - rmisval)>1.0e-6_jprb ) 
          fld = v
      ELSEWHERE
            u = uvfld(:,:,i)
      END WHERE

      CALL general_output(ounit,uvkey(i), &
           outgeo,u,output_format)

   ENDIF

   DEALLOCATE(u,v)
   
 ELSE

   !
   ! No friends found, store this compontent for future use
   !

  nuvkey = nuvkey + 1
  uvkey(nuvkey)        = inkey
  uvkey(nuvkey)%lwrite = .FALSE.
  inkey%lwrite         = .FALSE.
  uvfld(:,:,nuvkey)    = fld

 ENDIF
 
 RETURN

END SUBROUTINE check_uv_buffer
