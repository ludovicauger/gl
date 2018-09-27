MODULE rotations

 !
 ! Module for rotation of winds between
 !  0 Lat/lon projection
 !  1 Mercator
 !  3 Lambert projection
 !  5 Polar stereographic projection
 ! 10 Rotated lat/lon projection
 ! 11 Rotated tilted Mercator
 !
 ! Ulf Andrae, SMHI, 2005
 !

 ! Load modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry
 USE konstants,        ONLY : radi
 USE namelist_control, ONLY : rmisval

 IMPLICIT NONE

 SAVE

 REAL(KIND=jprb), ALLOCATABLE ::                   & 

    lat(:,:),lon(:,:),                  & ! Geographical position for output grid
    irat(:,:),iron(:,:),                & ! Projection position for input grid
    orat(:,:),oron(:,:),                & ! Projection position for output grid

    in_pa_s(:,:),in_pb_s(:,:),          & ! Coefficients for 
    in_pc_s(:,:),in_pd_s(:,:),          & ! input rotated lat/lon

    out_pa_s(:,:),out_pb_s(:,:),        & ! Coefficients for 
    out_pc_s(:,:),out_pd_s(:,:),        & ! output rotated lat/lon

    in_alpha(:,:),                      & ! Lambert projection input
   out_alpha(:,:),                      & ! Lambert projection output

    rp_lat(:),rp_lon(:)                   ! Geo points for rotation


   LOGICAL :: do_prepare_rotation = .TRUE.,     &
              rotate_a_field      = .TRUE.

   ! Mercator
   REAL(KIND=jprb) :: wx,wy,latc,projlon

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

 CONTAINS

 SUBROUTINE clear_rotation

 IF( ALLOCATED(lat)) DEALLOCATE(lat)
 IF( ALLOCATED(lon)) DEALLOCATE(lon)
 IF( ALLOCATED(orat)) DEALLOCATE(orat)
 IF( ALLOCATED(oron)) DEALLOCATE(oron)
 IF( ALLOCATED(irat)) DEALLOCATE(irat)
 IF( ALLOCATED(iron)) DEALLOCATE(iron)

 IF( ALLOCATED(in_pa_s)) DEALLOCATE(in_pa_s)
 IF( ALLOCATED(in_pb_s)) DEALLOCATE(in_pb_s)
 IF( ALLOCATED(in_pc_s)) DEALLOCATE(in_pc_s)
 IF( ALLOCATED(in_pd_s)) DEALLOCATE(in_pd_s)

 IF( ALLOCATED(out_pa_s)) DEALLOCATE(out_pa_s)
 IF( ALLOCATED(out_pb_s)) DEALLOCATE(out_pb_s)
 IF( ALLOCATED(out_pc_s)) DEALLOCATE(out_pc_s)
 IF( ALLOCATED(out_pd_s)) DEALLOCATE(out_pd_s)

 IF( ALLOCATED(in_alpha)) DEALLOCATE(in_alpha)
 IF( ALLOCATED(out_alpha)) DEALLOCATE(out_alpha)

 IF( ALLOCATED(rp_lat)) DEALLOCATE(rp_lat)
 IF( ALLOCATED(rp_lon)) DEALLOCATE(rp_lon)

 do_prepare_rotation = .TRUE.
 rotate_a_field      = .TRUE.

 RETURN
 END SUBROUTINE clear_rotation
 

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

 SUBROUTINE prepare_rotation(ingeo,outgeo)

 IMPLICIT NONE

 ! Input

 TYPE(geometry), INTENT(IN   ) :: ingeo,outgeo

 ! Local

 INTEGER(KIND=jpim) :: i,j
 REAL(KIND=jprb)    :: x0,y0,n,phi,             &
                       tang,sind,cosd,          &
                       rtmlat,rtmlon

 REAL(KIND=jprb), ALLOCATABLE ::    &
           diff(:,:),wrk(:,:)

 ! for rtmercator
 REAL(KIND=jprb) :: c_lat0,s_lat0,           &
                    c_beta,s_beta,           &
                    c_alpha,s_alpha

 REAL(KIND=jprb), ALLOCATABLE ::  &
            lon2(:,:),lat2(:,:),  &
            lamb(:,:),thet(:,:)

 ! ------------------------------------------------------

 ! Functions
 tang(phi)=tan(radi*(45._jprb+phi/2._jprb))
 sind(phi)=sin(radi*phi)
 cosd(phi)=cos(radi*phi)

 IF (ALLOCATED(lat)) DEALLOCATE(lat)
 IF (ALLOCATED(lon)) DEALLOCATE(lon)

 ALLOCATE(lat(outgeo%nlon,outgeo%nlat), &
          lon(outgeo%nlon,outgeo%nlat), &
         oron(outgeo%nlon,outgeo%nlat), &
         orat(outgeo%nlon,outgeo%nlat), &
         iron(outgeo%nlon,outgeo%nlat), &
         irat(outgeo%nlon,outgeo%nlat), &
         diff(outgeo%nlon,outgeo%nlat), &
          wrk(outgeo%nlon,outgeo%nlat))


 IF (rotate_a_field) THEN

 ! -------------------
 ! Find outgeo lat lon
 ! -------------------

 SELECT CASE (outgeo%gridtype)

 CASE('regular_ll')

    !
    ! Lat lon projection
    !

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          lon(i,j) = outgeo%west  + (i-1)*outgeo%dlon
          lat(i,j) = outgeo%south + (j-1)*outgeo%dlat
       ENDDO
    ENDDO

 CASE('-lambert','lambert')

    !
    ! Lambert projection
    ! Find lat lon
    !

    CALL reglambert2(outgeo%west,outgeo%south,      &
         x0,y0,1,1,                                 &
         outgeo%projlon,outgeo%projlat,             & 
         outgeo%projlat2,1)

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          oron(i,j) = x0 + (i-1)*outgeo%dlon
          orat(i,j) = y0 + (j-1)*outgeo%dlat
       ENDDO
    ENDDO
    
    CALL reglambert2(lon,lat,oron,orat,      &
         outgeo%nlon,outgeo%nlat,            &
         outgeo%projlon,outgeo%projlat,      &
         outgeo%projlat2,-1)

 CASE('-polar_stereographic','polar_stereographic')

    !
    ! Polar stereographic
    !

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          orat(i,j) = j
          oron(i,j) = i
       ENDDO
    ENDDO

    CALL regpol(.TRUE.,lon,lat,oron,orat,                &
               outgeo%nlon,outgeo%nlat,                  &
               outgeo%dlon,outgeo%south,outgeo%west,     &
               outgeo%projlat,outgeo%projlon)

 CASE('-rotated_ll','rotated_ll')

    !      
    ! Rotated Lat lon
    !      

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          oron(i,j) = outgeo%west  + (i-1)*outgeo%dlon
          orat(i,j) = outgeo%south + (j-1)*outgeo%dlat
       ENDDO
    ENDDO

    CALL regrot(lon,lat,oron,orat,        &
                outgeo%nlon,outgeo%nlat,  &
                outgeo%nlon,outgeo%nlat,  &
                outgeo%polon,outgeo%polat,-1)

 CASE('-rotated_mercator','-mercator','rotated_mercator','mercator')

    !
    ! (Rotated Tilted) Mercator
    !

    IF ( outgeo%gridtype == 'rotated_mercator' .OR. &
         outgeo%gridtype == '-rotated_mercator' ) THEN
      rtmlat = outgeo%latc
      rtmlon = outgeo%projlon
    ELSE
      rtmlat = 0.0_jprb
      rtmlon = 0.0_jprb
    ENDIF

    CALL rtmercator(outgeo%west,outgeo%south,    &
                    x0,y0,1,1,                   &
                    outgeo%lonc,                 &
                    rtmlat,rtmlon,               &
                    1)

    DO j = 1, outgeo%nlat
       DO i = 1, outgeo%nlon
          oron(i,j) = x0 + (i-1)*outgeo%dlon
          orat(i,j) = y0 + (j-1)*outgeo%dlat
       ENDDO
    ENDDO

    CALL rtmercator(lon,lat,oron,orat,           &
                    outgeo%nlon,outgeo%nlat,     &
                    outgeo%lonc,                 &
                    rtmlat,rtmlon,               &
                    -1)
    
 END SELECT

 ELSE

    IF (.NOT.ALLOCATED(rp_lat)) THEN
       WRITE(6,*)'rp_lat,rp_lon not allocated'
       CALL abort
    ENDIF

    lat(:,1) = rp_lat
    lon(:,1) = rp_lon

 ENDIF


 !
 ! Prepare rotation from ingeo to lat/lon winds
 !
 
 SELECT CASE (ingeo%gridtype)

 CASE('lambert')

    !
    ! Lambert projection
    ! Calculate cone factor
    !

    IF (ALLOCATED(in_alpha)) DEALLOCATE(in_alpha)
    ALLOCATE(in_alpha(outgeo%nlon,outgeo%nlat))

    IF( ABS(ingeo%projlat-ingeo%projlat2) < 1.e-6_jprb )THEN
       n = sind(ingeo%projlat)
    ELSE
       n = LOG(cosd(ingeo%projlat )/cosd(ingeo%projlat2))/              &
          (LOG(tang(ingeo%projlat2)/tang(ingeo%projlat )))
    ENDIF

    !
    ! Find rotation angle
    !

    diff = ( lon - ingeo%projlon ) 
    
    WHERE ( diff >  180._jprb ) diff = diff - 360._jprb
    WHERE ( diff < -180._jprb ) diff = diff + 360._jprb

    in_alpha = diff * n * radi * SIGN(1.0_jprb,ingeo%projlat)

 CASE('polar_stereographic')

    !
    ! Polar stereographic projection
    !

    IF (ALLOCATED(in_alpha)) DEALLOCATE(in_alpha)
    ALLOCATE(in_alpha(outgeo%nlon,outgeo%nlat))

    !
    ! Find rotation angle
    !

    diff = ( lon - ingeo%projlon ) 
    
    WHERE ( diff >  180._jprb ) diff = diff - 360._jprb
    WHERE ( diff < -180._jprb ) diff = diff + 360._jprb

    in_alpha = diff * radi * SIGN(1.0_jprb,ingeo%projlat)

 CASE('rotated_ll')

    !      
    ! Rotated Lat lon
    !      

    IF (ALLOCATED(in_pa_s)) DEALLOCATE(in_pa_s)
    IF (ALLOCATED(in_pb_s)) DEALLOCATE(in_pb_s)
    IF (ALLOCATED(in_pc_s)) DEALLOCATE(in_pc_s)
    IF (ALLOCATED(in_pd_s)) DEALLOCATE(in_pd_s)

    ALLOCATE(in_pa_s(outgeo%nlon,outgeo%nlat))
    ALLOCATE(in_pb_s(outgeo%nlon,outgeo%nlat))
    ALLOCATE(in_pc_s(outgeo%nlon,outgeo%nlat))
    ALLOCATE(in_pd_s(outgeo%nlon,outgeo%nlat))

    ! Find rotated lat/lon
    CALL regrot(lon,lat,iron,irat,        &
                outgeo%nlon,outgeo%nlat,  &
                outgeo%nlon,outgeo%nlat,  &
                ingeo%polon,ingeo%polat,1)
    
    ! Calculate coef
    CALL turnwi(wrk,wrk,wrk,wrk,                &
                in_pa_s,in_pb_s,                &
                in_pc_s,in_pd_s,                &
                lon,lat,iron,irat,              &
                outgeo%nlon,outgeo%nlat,        &
                outgeo%nlon,outgeo%nlat,        &
                ingeo%polon,ingeo%polat,-2)

 CASE('rotated_mercator','mercator')

    !
    ! (Rotated Tilted) Mercator projection
    !

    IF ( outgeo%gridtype == 'rotated_mercator' ) THEN
      rtmlat = outgeo%latc
      rtmlon = outgeo%projlon
    ELSE
      rtmlat = 0.0_jprb
      rtmlon = 0.0_jprb
    ENDIF

    IF (ALLOCATED(in_alpha)) DEALLOCATE(in_alpha)
    ALLOCATE(in_alpha(outgeo%nlon,outgeo%nlat))

    ALLOCATE(lon2(outgeo%nlon,outgeo%nlat),      &
             lat2(outgeo%nlon,outgeo%nlat),      &
             lamb(outgeo%nlon,outgeo%nlat),      &
             thet(outgeo%nlon,outgeo%nlat))

    c_lat0 = cosd(rtmlat)
    s_lat0 = sind(rtmlat)
    c_beta = cosd(rtmlon)
    s_beta = sind(rtmlon)

    diff = ( lon - ingeo%lonc )

    WHERE ( diff > 180._jprb  ) diff = diff - 360._jprb
    WHERE ( diff < -180._jprb ) diff = diff + 360._jprb

    ! We need theta" in each point to obtain alpha

    CALL rtmercator(lon,lat,lon2,lat2,             &
                    outgeo%nlon,outgeo%nlat,       &
                    ingeo%lonc,                    &
                    rtmlat,rtmlon,                 &
                    1)

    CALL rtmercator(lamb,thet,lon2,lat2,           &
                    outgeo%nlon,outgeo%nlat,       &
                    0.0_jprb,0.0_jprb,0.0_jprb,    &
                    -1)

    DO j = 1, outgeo%nlat
       DO i = 1, outgeo%nlon
          c_alpha = (c_beta*(c_lat0*cosd(lat(i,j)) +   &
                    s_lat0*sind(lat(i,j))*cosd(diff(i,j)) ) -  &
                    s_beta*sind(lat(i,j))*sind(diff(i,j)) ) / cosd(thet(i,j))
          s_alpha = - (c_beta*s_lat0*sind(diff(i,j)) +  &
                    s_beta*cosd(diff(i,j)) ) / cosd(thet(i,j))

          c_alpha = MAX(c_alpha,-1.0_jprb)
          c_alpha = MIN(c_alpha,1.0_jprb)
          in_alpha(i,j) = sign(1.0_jprb,s_alpha)*acos(c_alpha)
       ENDDO
    ENDDO

 END SELECT

 !
 ! Prepare ration from lat/lon to outgeo winds
 !
 
 SELECT CASE (outgeo%gridtype)

 CASE('-lambert','-rotated_ll', &
      '-rotated_mercator','-mercator', &
      '-polar_stereographic', &
      'regular_ll')

 CASE('lambert')

    !
    ! Lambert projection
    ! Calculate cone factor
    !

    IF (ALLOCATED(out_alpha)) DEALLOCATE(out_alpha)
    ALLOCATE(out_alpha(outgeo%nlon,outgeo%nlat))

    IF(ABS(outgeo%projlat-outgeo%projlat2) < 1.e-6_jprb)THEN
       n=sind(outgeo%projlat)
    ELSE
       n= LOG(cosd(outgeo%projlat )/cosd(outgeo%projlat2))/              &
         (LOG(tang(outgeo%projlat2)/tang(outgeo%projlat )))
    ENDIF

    !
    ! Find rotation angle
    !

    diff = ( outgeo%projlon - lon ) 

    WHERE ( diff >  180._jprb ) diff = diff - 360._jprb
    WHERE ( diff < -180._jprb ) diff = diff + 360._jprb

    out_alpha = diff * n * radi * SIGN(1.0_jprb,outgeo%projlat)

 CASE('polar_stereographic')

    !
    ! Polar Stereographic
    ! As Lambert but without cone factor(?)
    !

    IF (ALLOCATED(out_alpha)) DEALLOCATE(out_alpha)
    ALLOCATE(out_alpha(outgeo%nlon,outgeo%nlat))

    diff = ( outgeo%projlon - lon )

    WHERE ( diff >  180._jprb ) diff = diff - 360._jprb
    WHERE ( diff < -180._jprb ) diff = diff + 360._jprb

    out_alpha = diff * radi * SIGN(1.0_jprb,outgeo%projlat)

 CASE('rotated_ll')

    !      
    ! Rotated Lat lon
    !      

    ALLOCATE(out_pa_s(outgeo%nlon,outgeo%nlat))
    ALLOCATE(out_pb_s(outgeo%nlon,outgeo%nlat))
    ALLOCATE(out_pc_s(outgeo%nlon,outgeo%nlat))
    ALLOCATE(out_pd_s(outgeo%nlon,outgeo%nlat))

    !
    ! Find output rotated coordinates
    !

    !
    ! Prepare output rotated coef.
    !
    
    CALL turnwi(wrk,wrk,wrk,wrk,                &
                out_pa_s,out_pb_s,              &
                out_pc_s,out_pd_s,              &
                lon,lat,oron,orat,              &
                outgeo%nlon,outgeo%nlat,        &
                outgeo%nlon,outgeo%nlat,        &
                outgeo%polon,outgeo%polat,2)
 
 CASE('rotated_mercator','mercator')

    IF ( outgeo%gridtype == 'rotated_mercator' ) THEN
      rtmlat = outgeo%latc
      rtmlon = outgeo%projlon
    ELSE
      rtmlat = 0.0_jprb
      rtmlon = 0.0_jprb
    ENDIF

    ALLOCATE(out_alpha(outgeo%nlon,outgeo%nlat))
    IF ( .NOT. ALLOCATED(lon2) )                 &
    ALLOCATE(lon2(outgeo%nlon,outgeo%nlat),      &
             lat2(outgeo%nlon,outgeo%nlat))

    c_lat0 = cosd(rtmlat)
    s_lat0 = sind(rtmlat)
    c_beta = cosd(rtmlon)
    s_beta = sind(rtmlon)

    diff = ( lon - outgeo%lonc )

    WHERE ( diff >  180._jprb ) diff = diff - 360._jprb
    WHERE ( diff < -180._jprb ) diff = diff + 360._jprb

    ! We need the theta" in each point with respect to outgeo

    CALL rtmercator(lon,lat,oron,orat,        &
                    outgeo%nlon,outgeo%nlat,  &
                    outgeo%lonc,              &
                    rtmlat,rtmlon,            &
                    1)
 
    CALL rtmercator(lon2,lat2,oron,orat,      &
                    outgeo%nlon,outgeo%nlat,  &
                    0.0_jprb,                 &
                    0.0_jprb,0.0_jprb,        &
                    -1)

    DO j = 1, outgeo%nlat
       DO i = 1, outgeo%nlon
          c_alpha = (c_beta*(c_lat0*cosd(lat(i,j)) +   &
                    s_lat0*sind(lat(i,j))*cosd(diff(i,j)) ) -  &
                    s_beta*sind(lat(i,j))*sind(diff(i,j)) ) / cosd(lat2(i,j))
          s_alpha = - (c_beta*s_lat0*sind(diff(i,j)) +  &
                    s_beta*cosd(diff(i,j)) ) / cosd(lat2(i,j))

          c_alpha = MAX(c_alpha,-1.0_jprb)
          c_alpha = MIN(c_alpha,1.0_jprb)
          out_alpha(i,j) = - sign(1.0_jprb,s_alpha)*acos(c_alpha)
       ENDDO
    ENDDO

 CASE DEFAULT

    WRITE(6,*)'Can not handle projection in prepare_rotation ', outgeo%gridtype
    CALL abort

 END SELECT

 !
 ! Clear memory
 !

 IF ( ALLOCATED(lon2) ) DEALLOCATE(lon2,lat2)
 IF ( ALLOCATED(lamb) ) DEALLOCATE(lamb,thet)
 DEALLOCATE(lat,lon,diff,wrk)

 WRITE(6,*)'Rotation prepared from ',TRIM( ingeo%gridtype),  &
                              ' to ',TRIM(outgeo%gridtype)

 do_prepare_rotation = .FALSE.

 RETURN

 END SUBROUTINE prepare_rotation

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

 SUBROUTINE rotate_winds(ingeo,outgeo,uin,vin,uout,vout)


 IMPLICIT NONE

 ! Input

 TYPE(geometry), INTENT(IN   ) :: ingeo,outgeo
 REAL(KIND=jprb),INTENT(INOUT) :: uin(outgeo%nlon,outgeo%nlat),     &
                                  vin(outgeo%nlon,outgeo%nlat),     &
                                 uout(outgeo%nlon,outgeo%nlat),     &
                                 vout(outgeo%nlon,outgeo%nlat)

 ! Local

 REAL(KIND=jprb), ALLOCATABLE :: uwrk(:,:),vwrk(:,:), &
                                  lat(:,:), lon(:,:)
 ! ------------------------------------------------------

 IF (do_prepare_rotation) CALL prepare_rotation(ingeo,outgeo)

 ALLOCATE(lat(outgeo%nlon,outgeo%nlat),     &
          lon(outgeo%nlon,outgeo%nlat),     &
         uwrk(outgeo%nlon,outgeo%nlat),     &
         vwrk(outgeo%nlon,outgeo%nlat))
 !
 ! Rotate from ingeo to lat/lon winds
 !
 
 SELECT CASE (ingeo%gridtype)

 CASE('regular_ll')

    !
    ! Lat lon projection
    !

    uwrk = uin
    vwrk = vin

 CASE('lambert','polar_stereographic')

    !
    ! Lambert and polar stereograpic projection
    !

    uwrk = vin * SIN(in_alpha) + uin * COS(in_alpha)
    vwrk = vin * COS(in_alpha) - uin * SIN(in_alpha)

 CASE('rotated_ll')

    !
    ! Rotated Lat lon
    !

    CALL turnwi(uin,vin,uwrk,vwrk,              &
                in_pa_s,in_pb_s,                &
                in_pc_s,in_pd_s,                &
                lon,lat,iron,irat,              &
                outgeo%nlon,outgeo%nlat,        &
                outgeo%nlon,outgeo%nlat,        &
                ingeo%polon,ingeo%polat,-1)

 CASE('rotated_mercator','mercator')

    !
    ! (Rotated Tilted) Mercator projection
    !

    uwrk = uin*COS(in_alpha) - vin*SIN(in_alpha)
    vwrk = uin*SIN(in_alpha) + vin*COS(in_alpha)

 END SELECT

 !
 ! Rotate from lat/lon to outgeo winds
 !
 
 SELECT CASE (outgeo%gridtype)

 CASE('-lambert','-rotated_ll', &
      '-rotated_mercator','-mercator', &
      '-polar_stereographic', &
      'regular_ll')
    !
    ! Lat lon projection
    ! Do nothing
    !

    uout = uwrk
    vout = vwrk

 CASE('lambert','polar_stereographic')

    !
    ! Lambert and Polar stereographic projection
    !

    uout = vwrk * SIN(out_alpha) + uwrk * COS(out_alpha)
    vout = vwrk * COS(out_alpha) - uwrk * SIN(out_alpha)

 CASE('rotated_ll')

    !      
    ! Rotated Lat lon
    !      

    CALL turnwi(uwrk,vwrk,uout,vout,            &
                out_pa_s,out_pb_s,              &
                out_pc_s,out_pd_s,              &
                lon,lat,oron,orat,              &
                outgeo%nlon,outgeo%nlat,        &
                outgeo%nlon,outgeo%nlat,        &
                outgeo%polon,outgeo%polat,1)

 CASE('rotated_mercator','mercator')

    !
    ! (Rotated Tilted) Mercator projection
    !

    uout = uwrk*COS(out_alpha) - vwrk*SIN(out_alpha)
    vout = uwrk*SIN(out_alpha) + vwrk*COS(out_alpha)

 END SELECT

 !
 ! Make sure we protect the missing value indicators
 !

 WHERE(ABS(uin-rmisval)<1.e-4_jprb) uout = rmisval
 WHERE(ABS(vin-rmisval)<1.e-4_jprb) vout = rmisval

 DEALLOCATE(lat,lon,uwrk,vwrk)

 RETURN

 END SUBROUTINE rotate_winds

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

END MODULE rotations
