SUBROUTINE wind_rot_wrapper(nreadkey,npppkey,ingeo,allfld)

 !
 ! Loop through all vind fields and rotate when pairs are found
 !
 ! Ulf Andrae, SMHI, 2020
 !

 USE glkind, ONLY : jpim,jprb
 USE typez, ONLY : geometry
 USE namelist_control, ONLY : readkey,outgeo,uvrelativetogrid,          &
                              gplat,gplon,linterp_field,rmisval,        &
                              printlev
 USE rotations, ONLY : rotate_winds,rotate_a_field,rp_lat,rp_lon,       &
                       clear_rotation,do_prepare_rotation
 USE grib_api_list, ONLY : print_grib_api_key

 IMPLICIT NONE

 INTEGER(KIND=jpim), PARAMETER :: pid_map(2) = (/34,33/)
 CHARACTER(LEN=1),   PARAMETER :: shortname_map(2) = (/'v','u'/)

 ! Arguments
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey,npppkey
 TYPE(geometry),     INTENT(IN   ) :: ingeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey)

 ! Local

 INTEGER(KIND=jpim) :: i,j,u_ind,v_ind,ind,ncnt,pid
 INTEGER(KIND=jpim), ALLOCATABLE :: ind_cnt(:)
 REAL(KIND=jprb) :: uout(outgeo%nlon,outgeo%nlat),    &
                    vout(outgeo%nlon,outgeo%nlat)

 LOGICAL :: found_pair
 CHARACTER(LEN=16) :: buddy

 TYPE(geometry) :: out_rotgeo,in_rotgeo

 !----------------------------------------------------------------------------------------------

 out_rotgeo = outgeo
 IF ( uvrelativetogrid == 0 ) out_rotgeo%gridtype = '-'//TRIM(out_rotgeo%gridtype)
 
 !
 ! Special care if we are dealing with geopoint output
 !

 IF (.NOT. linterp_field .AND. do_prepare_rotation) THEN
   rotate_a_field = .FALSE.
   ALLOCATE(rp_lat(outgeo%nlon),rp_lon(outgeo%nlon))
   rp_lat = gplat(1:outgeo%nlon)
   rp_lon = gplon(1:outgeo%nlon)
 ENDIF

 !
 ! Loop over all fields
 !

 i = 0
 DO j=1,nreadkey
   IF ( readkey(j)%uvrelativetogrid /= -1 ) i=i+1
 ENDDO
 ALLOCATE(ind_cnt(i))
 ind_cnt=-1 
 ncnt= 0

 J_LOOP : DO j=1,nreadkey

   IF ( readkey(j)%uvrelativetogrid == -1 ) CYCLE J_LOOP
   IF ( ANY(ind_cnt(1:ncnt) == j ) ) CYCLE J_LOOP 

   found_pair = .FALSE.

   IF ( readkey(j)%faname /= '#' ) THEN

     CALL check_vector_buddy(readkey(j)%faname,buddy,ind)
     DO i=j+1,nreadkey
       IF ( buddy              == readkey(i)%faname    .AND. &
            readkey(j)%level   == readkey(i)%level     .AND. &
            readkey(j)%levtype == readkey(i)%levtype ) THEN
            found_pair = .TRUE.
            EXIT
       ENDIF
     ENDDO
     
   ELSEIF ( readkey(j)%shortname /= '#' ) THEN
     
     CALL check_vector_buddy_sn(readkey(j)%shortname,buddy,ind)
     DO i=j+1,nreadkey
       IF ( buddy              == readkey(i)%shortname .AND. &
            readkey(j)%level   == readkey(i)%level     .AND. &
            readkey(j)%levtype == readkey(i)%levtype ) THEN
            found_pair = .TRUE.
            EXIT
       ENDIF
     ENDDO
     
   ELSEIF ( readkey(j)%pid > 0 ) THEN
     
     CALL check_vector_buddy_pid(readkey(j)%pid,pid,ind)
     DO i=j+1,nreadkey
       IF ( pid                == readkey(i)%pid   .AND.    &
            readkey(j)%level   == readkey(i)%level .AND.    &
            readkey(j)%levtype == readkey(i)%levtype ) THEN
            found_pair = .TRUE.
            EXIT
        ENDIF
      ENDDO

   ELSE

      WRITE(6,*)'Could not recognize this field'
      CALL print_grib_api_key('Key:',readkey(j))
      CALL abort

   ENDIF

   IF ( found_pair ) THEN

     IF ( ind == 1 ) THEN
       u_ind=j
       v_ind=i
     ELSE
       u_ind=i
       v_ind=j
     ENDIF

     ncnt=ncnt+1
     ind_cnt(ncnt)=j
     ncnt=ncnt+1
     ind_cnt(ncnt)=i


     in_rotgeo = ingeo
     IF ( readkey(j)%uvrelativetogrid == 0 ) &
     in_rotgeo%gridtype = '-'//TRIM(in_rotgeo%gridtype)

     CALL rotate_winds(in_rotgeo,out_rotgeo,    &
               allfld(:,:,u_ind),allfld(:,:,v_ind),  &
               uout,vout)

     WHERE( ABS(allfld(:,:,u_ind)-rmisval)>1.e-6_jprb )
       allfld(:,:,u_ind) = uout
       allfld(:,:,v_ind) = vout
     END WHERE

     IF (printlev > 0 ) WRITE(6,*)
     IF (printlev > 0 ) CALL print_grib_api_key('Rotate:',readkey(u_ind))
     IF (printlev > 0 ) CALL print_grib_api_key('Rotate:',readkey(v_ind))

   ELSE

     WRITE(6,*)'Missing pair vector for rotation'
     CALL abort

   ENDIF

 ENDDO J_LOOP

 DEALLOCATE(ind_cnt)
 IF(ALLOCATED(rp_lat)) DEALLOCATE(rp_lat,rp_lon)

 RETURN

END SUBROUTINE wind_rot_wrapper
