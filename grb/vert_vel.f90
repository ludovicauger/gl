SUBROUTINE vert_vel(fid,nreadkey,readkey,geo,allfld,w)

 ! Based on prep_pressure and postp_pressure_level
 ! 
 ! Calculates vertical velocities based on vertical
 ! divergence. Original for the HTI scheme
 ! Called from hti.f90

 USE glkind,           ONLY: jpim,jprb
 USE typez,            ONLY: grib_api_key,geometry
 USE konstants,        ONLY: zz,zt,gravit
 USE grib_api_list,    ONLY: glist,soft_check_key,init_grib_api_key,print_grib_api_key
 USE namelist_control, ONLY: misval,printlev,outgeo

 IMPLICIT NONE
 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: fid,nreadkey
 TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
 TYPE(geometry),     INTENT(IN   ) :: geo
 REAL(KIND=jprb),TARGET,INTENT(INOUT  ) :: allfld(geo%nlon,geo%nlat,nreadkey), w(geo%nlev,geo%nlon,geo%nlat)

 ! Local variables
 INTEGER(KIND=jpim) :: i,j,ii,npar,     &
            parpos(nreadkey),           &
            vd_ind,u_ind,      &
            v_ind,gp_ind,               &
            nreadkey_orig

 INTEGER(KIND=jpim), ALLOCATABLE :: zindex(:,:,:)

 REAL(KIND=jprb), ALLOCATABLE ::    &
    w1(:,:),             &
    w2(:,:),             &
  dzdx(:,:),             &
  dzdy(:,:)

 TYPE(grib_api_key) :: key

   CALL init_grib_api_key(key)


   key%shortname = 'z'
   key%level     = 0
   key%levtype   = 'heightAboveGround'
   key%tri       = 0
   CALL soft_check_key(key,readkey,nreadkey) !maybe we need to use nreadkey and not nreadkey_orig
   gp_ind=-1
   IF (key%pos /= -1 ) THEN
     gp_ind=key%pos
     write(*,*)'z found'
   ELSE
     write(*,*)'calling missing'
     CALL print_grib_api_key('Missing:',key)
   ENDIF


   ! Check if all fields are found
   IF ( gp_ind /= -1 ) THEN

     ALLOCATE(dzdx(geo%nlon,geo%nlat))
     ALLOCATE(dzdy(geo%nlon,geo%nlat))
     ALLOCATE(w1(geo%nlon,geo%nlat))
     ALLOCATE(w2(geo%nlon,geo%nlat))

     dzdx = 0.0_jprb
     dzdy = 0.0_jprb

     DO i=2,geo%nlon-1
       DO j=2,geo%nlat-1
         dzdx(i,j) = 0.5_jprb*(allfld(i+1,j,gp_ind)-allfld(i-1,j,gp_ind))/(gravit*geo%dlon)
         dzdy(i,j) = 0.5_jprb*(allfld(i,j+1,gp_ind)-allfld(i,j-1,gp_ind))/(gravit*geo%dlat)
       ENDDO
     ENDDO
   ENDIF


  key%levtype = 'hybrid'
  DO i=geo%nlev,1,-1
   key%level = i
      IF (( i == geo%nlev ) .AND. ( printlev > 1 )) WRITE(*,*) 'Calculating w from vertical divergence'

      ! U
      u_ind=-1
      key%shortname = 'u'
      CALL soft_check_key(key,readkey,nreadkey_orig)
      IF (key%pos /= -1 ) THEN
        u_ind=key%pos
      ENDIF

      ! V
      v_ind=-1
      key%shortname = 'v'
      CALL soft_check_key(key,readkey,nreadkey_orig)
      IF (key%pos /= -1 ) THEN
        v_ind=key%pos
      ENDIF

      ! Vertical divergence
      vd_ind=-1
      key%shortname = 'vdiv'
      CALL soft_check_key(key,readkey,nreadkey_orig)
      IF (key%pos /= -1 ) THEN
        vd_ind=key%pos
      ENDIF

      ! Check if all fields are found
      IF (( u_ind /= -1 ) .AND. (v_ind /= -1) .AND. (vd_ind /= -1) .AND. (gp_ind /= -1) ) THEN

        ! convert "vertical divergence" ( -G(dw) ) to w
        IF ( i == geo%nlev ) THEN
          ! compute "surface" vertical velocity, w = u*dzdx + v*dzdy
          w1=allfld(:,:,u_ind)*dzdx(:,:) + allfld(:,:,v_ind)*dzdy(:,:)
        ENDIF
        w2=w1+allfld(:,:,vd_ind)/gravit

        w(i,:,:)=0.5_JPRB*(w1+w2)

        IF ( printlev > 2 ) THEN
          WRITE(*,*) 'w1 Level ',i,minval(w1(:,:)),maxval(w1(:,:)),sum(w1(:,:))/size(w1(:,:))
          WRITE(*,*) 'w2 Level ',i,minval(w2(:,:)),maxval(w2(:,:)),sum(w2(:,:))/size(w2(:,:))
        ENDIF
        IF ( printlev > 1 ) WRITE(*,*) '   Level ',i,minval(w(:,:,i)),maxval(w(:,:,i)),sum(w(:,:,i))/size(w(:,:,i))

        w1=w2

        IF ( i == 1 ) THEN
          DEALLOCATE(dzdx)
          DEALLOCATE(dzdy)
          DEALLOCATE(w1)
          DEALLOCATE(w2)
        ENDIF
      ELSE
        w(i,:,:)=misval
      ENDIF
  ENDDO

 RETURN

END SUBROUTINE vert_vel
