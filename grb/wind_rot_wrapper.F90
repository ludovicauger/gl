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

 ! Arguments
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey,npppkey
 TYPE(geometry),     INTENT(IN   ) :: ingeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey+npppkey)

 ! Local

 INTEGER(KIND=jpim) :: i,j,jj,uv_rot_cnt,u_ind,v_ind
 INTEGER(KIND=jpim), ALLOCATABLE :: uv_rot_lll(:)
 CHARACTER(LEN=35), ALLOCATABLE  :: uv_rot_ttt(:)
 REAL(KIND=jprb), ALLOCATABLE :: uout(:,:),vout(:,:)

 TYPE(geometry) :: out_rotgeo,in_rotgeo



!----------------------------------------------------------------------------------------------

    !
    ! Make sure the rotation book keeping 
    ! can store all possible input levels
    !

    i = 0
    DO j=1,nreadkey
       IF ( readkey(j)%shortname == 'u' .OR. readkey(j)%pid == 33 ) i=i+1
    ENDDO

    ALLOCATE(uout(outgeo%nlon,outgeo%nlat),    &
             vout(outgeo%nlon,outgeo%nlat),    &
             uv_rot_lll(i),uv_rot_ttt(i))

    uv_rot_lll = -1
    uv_rot_ttt = '#'
    uv_rot_cnt = 0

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

    J_LOOP : DO j=1,nreadkey

       IF ( ( readkey(j)%shortname /= 'u'.AND. readkey(j)%pid /= 33 ) .AND. &
            ( readkey(j)%shortname /= 'v'.AND. readkey(j)%pid /= 34 ) ) CYCLE J_LOOP

       u_ind = 0
       v_ind = 0

       DO jj=1,i

          ! Nothing found, go ahead and rotate
          IF ( uv_rot_lll(jj) == -1 ) EXIT

          ! This is already done, go for next pair
          IF ( uv_rot_lll(jj) == readkey(j)%level .AND. &
               uv_rot_ttt(jj) == readkey(j)%levtype       ) CYCLE J_LOOP

       ENDDO

       IF ( printlev > 1 ) CALL print_grib_api_key('Checking',readkey(j))

       IF ( readkey(j)%shortname == 'u' .OR. &
            readkey(j)%pid       == 33 ) THEN
            u_ind = j
            DO jj=1,nreadkey
              IF ( (readkey(jj)%shortname == 'v'                  .OR.  &
                    readkey(jj)%pid       == 34                 ) .AND. &
                    readkey(jj)%levtype   == readkey(j)%levtype   .AND. &
                    readkey(jj)%level     == readkey(j)%level        ) THEN

                    v_ind = jj
                    uv_rot_cnt = uv_rot_cnt + 1
                    uv_rot_lll(uv_rot_cnt) = readkey(jj)%level
                    uv_rot_ttt(uv_rot_cnt) = readkey(jj)%levtype
                    EXIT 

               ENDIF
            ENDDO
       ENDIF

       IF ( u_ind == 0 ) THEN
          IF ( readkey(j)%shortname == 'v' .OR. &
               readkey(j)%pid       == 34 ) THEN
            v_ind = j
            DO jj=1,nreadkey
              IF ( (readkey(jj)%shortname == 'u'                  .OR.  &
                    readkey(jj)%pid       == 33                 ) .AND. &
                    readkey(jj)%levtype   == readkey(j)%levtype   .AND. &
                    readkey(jj)%level     == readkey(j)%level        ) THEN
                    u_ind = jj
                    uv_rot_cnt = uv_rot_cnt + 1
                    uv_rot_lll(uv_rot_cnt) = readkey(jj)%level
                    uv_rot_ttt(uv_rot_cnt) = readkey(jj)%levtype
                    EXIT

               ENDIF
            ENDDO
          ENDIF
       ENDIF

       IF ( u_ind /= 0 .AND. v_ind /= 0 ) THEN

          in_rotgeo = ingeo
          IF ( readkey(u_ind)%uvrelativetogrid == 0 ) &
          in_rotgeo%gridtype = '-'//TRIM(in_rotgeo%gridtype)

          CALL rotate_winds(in_rotgeo,out_rotgeo,    &
               allfld(:,:,u_ind),allfld(:,:,v_ind),  &
               uout,vout)

          WHERE( ABS(allfld(:,:,u_ind)-rmisval)>1.e-6_jprb )
             allfld(:,:,u_ind) = uout
             allfld(:,:,v_ind) = vout
          END WHERE

          IF (printlev > 1 ) WRITE(6,*)
          IF (printlev > 1 ) CALL print_grib_api_key('Rotate:',readkey( j))
          IF (printlev > 1 ) CALL print_grib_api_key('Rotate:',readkey(jj))

       ELSEIF ( u_ind == 0 .AND. v_ind == 0 ) THEN

          CYCLE J_LOOP

       ELSE

            WRITE(6,*)'Missing U or V for rotation',u_ind,v_ind
            CALL abort

       ENDIF

    ENDDO J_LOOP

    DEALLOCATE(uout,vout,uv_rot_lll,uv_rot_ttt)
    IF(ALLOCATED(rp_lat)) DEALLOCATE(rp_lat,rp_lon)

 RETURN


END SUBROUTINE wind_rot_wrapper
