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
 USE namelist_control, ONLY : rmisval,uvrelativetogrid

 IMPLICIT NONE

 INTEGER(KIND=jpim), PARAMETER :: pid_map(2) = (/34,33/) 
 INTEGER(KIND=jpim), PARAMETER :: fa_map(2) = (/2,1/) 
 CHARACTER(LEN=1),   PARAMETER :: shortname_map(2) = (/'v','u'/)
 

 INTEGER(KIND=jpim),          INTENT(INOUT) :: ounit
 CHARACTER(LEN=*), INTENT(IN   ) :: output_format
 TYPE(geometry),   INTENT(IN   ) :: ingeo,outgeo
 TYPE(grib_api_key),    INTENT(INOUT) :: inkey
 REAL(KIND=jprb),             INTENT(INOUT) :: fld(outgeo%nlon,outgeo%nlat)

 INTEGER(KIND=jpim) :: i,ind
 CHARACTER(LEN=16) :: buddy

 LOGICAL found_pair

 REAL(KIND=jprb), ALLOCATABLE :: u(:,:),v(:,:)

 TYPE(geometry) :: in_rotgeo,out_rotgeo

 !-----------------------------------------------

 IF ( do_setup_uv_buffer ) THEN
   WRITE(6,*)'Call setup_uv_buffer once before check_uv_buffer'
   CALL abort
 ENDIF

 found_pair = .FALSE.

 IF ( inkey%faname /= '#' ) THEN

  CALL check_vector_buddy(inkey%faname,buddy,ind)
  DO i=1,nuvkey
   IF ( buddy          == uvkey(i)%faname    .AND. &
        inkey%level    == uvkey(i)%level     .AND. &
        inkey%levtype  == uvkey(i)%levtype ) THEN
        found_pair = .TRUE.
        EXIT
   ENDIF
  ENDDO

 ELSEIF ( inkey%shortname /= '#' ) THEN

  SELECT CASE(inkey%shortname) 
   CASE('u')
    ind=1
   CASE('v')
    ind=2
  END SELECT
  DO i=1,nuvkey
   IF ( shortname_map(ind) == uvkey(i)%shortname .AND. &
        inkey%level    == uvkey(i)%level     .AND. &
        inkey%levtype  == uvkey(i)%levtype ) THEN
        found_pair = .TRUE.
        EXIT
   ENDIF
  ENDDO

 ELSE

  SELECT CASE(inkey%pid) 
   CASE(33)
    ind =1
   CASE(34)
    ind =2
  END SELECT
  DO i=1,nuvkey
   IF ( pid_map(ind)  == uvkey(i)%pid   .AND.    &
        inkey%level   == uvkey(i)%level .AND.    &
        inkey%levtype == uvkey(i)%levtype ) THEN
        found_pair = .TRUE.
        EXIT
   ENDIF
  ENDDO

 ENDIF

 !
 ! Search for corresponding u/v component
 !

 IF ( found_pair ) THEN

   !
   ! We found our buddy, do the rotation, make sure 
   ! missing values are preserved and write the 
   ! buffered field
   !
   out_rotgeo = outgeo
   IF ( uvrelativetogrid == 0 ) &
   out_rotgeo%gridtype = '-'//TRIM(out_rotgeo%gridtype)
   in_rotgeo = ingeo
   IF ( inkey%uvrelativetogrid == 0 ) &
   in_rotgeo%gridtype = '-'//TRIM(in_rotgeo%gridtype)

   ALLOCATE(u(outgeo%nlon,outgeo%nlat))
   ALLOCATE(v(outgeo%nlon,outgeo%nlat))

   uvkey(i)%lwrite = .TRUE.
   inkey%lwrite    = .TRUE.
   
   IF ( ind == 1 ) THEN

      CALL rotate_winds(in_rotgeo,out_rotgeo, &
           fld,uvfld(:,:,i),u,v)

      WHERE( ABS(fld - rmisval)>1.0e-6_jprb ) 
          fld = u
      ELSEWHERE
            v = uvfld(:,:,i)
      END WHERE

      CALL general_output(ounit,uvkey(i), &
           outgeo,v,output_format)

   ELSE

      CALL rotate_winds(in_rotgeo,out_rotgeo, &
           uvfld(:,:,i),fld,u,v)

      WHERE( ABS(fld - rmisval)>1.0e-6_jprb ) 
          fld = v
      ELSEWHERE
            u = uvfld(:,:,i)
      END WHERE

      CALL general_output(ounit,uvkey(i), &
           outgeo,u,output_format)

   ENDIF

   IF ( i == nuvkey ) nuvkey = nuvkey - 1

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
