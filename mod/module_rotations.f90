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

 CHARACTER(LEN=40) :: rotation_tag = '#'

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

 INTERFACE regpol
    MODULE PROCEDURE regpol0d
    MODULE PROCEDURE regpol2d
 END INTERFACE regpol

 INTERFACE regrot
    MODULE PROCEDURE regrot0d
    MODULE PROCEDURE regrot2d
 END INTERFACE regrot

 INTERFACE reglambert2
    MODULE PROCEDURE reglambert20d
    MODULE PROCEDURE reglambert22d
 END INTERFACE reglambert2

 INTERFACE rtmercator
    MODULE PROCEDURE rtmercator0d
    MODULE PROCEDURE rtmercator2d
 END INTERFACE rtmercator

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

 CONTAINS

 SUBROUTINE clear_rotation(is_a_field)

 IMPLICIT NONE

 LOGICAL, OPTIONAL :: is_a_field
 LOGICAL :: lis_a_field

 IF (PRESENT(is_a_field))THEN
  lis_a_field = is_a_field
 ELSE
  lis_a_field = .TRUE.
 ENDIF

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

 IF ( lis_a_field ) THEN
  IF( ALLOCATED(rp_lat)) DEALLOCATE(rp_lat)
  IF( ALLOCATED(rp_lon)) DEALLOCATE(rp_lon)
  rotate_a_field = .TRUE.
 ENDIF

 do_prepare_rotation = .TRUE.
 rotation_tag        = '#'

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

 rotation_tag = TRIM(ingeo%gridtype)//'_to_'//TRIM(outgeo%gridtype)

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

 CASE('-regular_ll','regular_ll')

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
         x0,y0,                                     &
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
                    x0,y0,                       &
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
      'regular_ll','-regular_ll')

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

 CHARACTER(LEN=40) :: check_tag 
 ! ------------------------------------------------------

 check_tag = TRIM(ingeo%gridtype)//'_to_'//TRIM(outgeo%gridtype)
 IF (do_prepare_rotation .OR. &
     TRIM(check_tag) /= TRIM(rotation_tag)) THEN
   CALL clear_rotation(rotate_a_field)
   CALL prepare_rotation(ingeo,outgeo)
 ENDIF

 ALLOCATE(lat(outgeo%nlon,outgeo%nlat),     &
          lon(outgeo%nlon,outgeo%nlat),     &
         uwrk(outgeo%nlon,outgeo%nlat),     &
         vwrk(outgeo%nlon,outgeo%nlat))
 !
 ! Rotate from ingeo to lat/lon winds
 !
 
 SELECT CASE (ingeo%gridtype)

 CASE('-lambert','-rotated_ll', &
      '-rotated_mercator','-mercator', &
      '-polar_stereographic', &
      'regular_ll','-regular_ll')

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
      'regular_ll','-regular_ll')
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

 SUBROUTINE regpol0d(lfindll,lon,lat,x,y,dsm,lato,lono,latm,lonm)
 ! Wrapper for scalar version.
 USE glkind, ONLY: jprb

 IMPLICIT NONE

 REAL(KIND=jprb),    INTENT(IN   ) :: lonm,latm,lono,lato,dsm
 REAL(KIND=jprb),    INTENT(INOUT) :: lon,lat,x,y
 LOGICAL :: lfindll

 REAL(KIND=jprb), dimension(1,1) :: zlon,zlat,zx,zy

 zlon(1,1) = lon
 zlat(1,1) = lat
 zx(1,1) = x
 zy(1,1) = y

 CALL regpol2d(lfindll,zlon,zlat,zx,zy,1,1,dsm,lato,lono,latm,lonm)

 lon = zlon(1,1)
 lat = zlat(1,1)
 x = zx(1,1)
 y = zy(1,1)

 END SUBROUTINE regpol0d

 SUBROUTINE regpol2d(lfindll,lon,lat,x,y,nx,ny,dsm,lato,lono,latm,lonm)

!     Calculate gridpoint index or lat/lon in polarstereographic
!     projections.

!     lfindll     : flag for finding lat/lon
!     lon,lat     : Lon/Lat for gridpoint
!                   Input if lfindll=FALSE else output
!     lonm,latm   : Projection lon and lat
!     lono,lato   : Lon/Lat of origo (usally lower left)
!     x,y         : Gridpoint index
!                   Input if lfindll=TRUE else output
!     dsm         : Model resolution in meters
!
!     Ulf Andrae, SMHI, 2001
!

!     Modules
 USE glkind, ONLY: jpim,jprb
 USE konstants, ONLY : rearth,radi

 IMPLICIT NONE

!     Input
 INTEGER(KIND=jpim), INTENT(IN   ) ::  nx,ny

 REAL(KIND=jprb),    INTENT(IN   ) :: lonm,latm,lono,lato,dsm
 REAL(KIND=jprb),    INTENT(INOUT) :: lon(nx,ny),lat(nx,ny),x(nx,ny),y(nx,ny)

 LOGICAL :: lfindll

!     Local
 LOGICAL, PARAMETER :: lindex = .true.
 INTEGER(KIND=jpim) :: i,j

 REAL(KIND=jprb) :: sinlat1,                                            &
     &     sinlatm1,                                                    &
     &     sinlato1,                                                    &
     &     sinlswlm,coslswlm,                                           &
     &     sinllm  ,cosllm,                                             &
     &     coslat  ,coslato,                                            &
     &     xmij,ymij,                                                   &
     &     xpolm,ypolm,                                                 &
     &     dxp,dyp,wrk,                                                 &
     &     r2,                                                          &
     &     c_angle

! ------------------------------------------

!     Preparations
 !lindex = .true.

 sinlatm1 = sin(latm*radi) + 1._jprb
 sinlato1 = sin(lato*radi) + 1._jprb
 coslato  = cos(lato*radi)
 sinlswlm = sin(lono*radi-lonm*radi)
 coslswlm = cos(lono*radi-lonm*radi)


!     Find coordinates of Pole
 wrk   = - rearth * sinlatm1 * coslato / sinlato1
 xpolm =  wrk * sinlswlm
 ypolm = -wrk * coslswlm

!     Coordinates of any gridpoint
  IF (lfindll) THEN
!        Find lat,lon as function of gridpoint
    DO j=1,ny
      DO i=1,nx

        IF ( lindex ) THEN
          dxp =   (x(i,j)-1._jprb) * dsm - xpolm
          dyp = -((y(i,j)-1._jprb) * dsm - ypolm)
        ELSE
          dxp =   x(i,j) - xpolm
          dyp = -(y(i,j) - ypolm)
        ENDIF

        r2  = (dxp**2 + dyp**2)
        wrk = 1/(rearth * sinlatm1)**2 * r2

        c_angle = dyp/sqrt(r2)
        c_angle = MAX(c_angle,-1.0_jprb)
        c_angle = MIN(c_angle,1.0_jprb)

        IF ( dxp > 0 ) THEN
          lon(i,j) = lonm + acos(c_angle)/radi
        ELSE
          lon(i,j) = lonm - acos(c_angle)/radi
        ENDIF
        lat(i,j) = asin((1._jprb-wrk)/(1._jprb+wrk)) / radi

      ENDDO
    ENDDO

  ELSE
!        Find gridpoint as function of lat,lon
    DO j=1,ny
      DO i=1,nx
        sinlat1 = sin(lat(i,j)*radi) + 1._jprb
        coslat  = cos(lat(i,j)*radi)
        sinllm  = sin(lon(i,j)*radi-lonm*radi)
        cosllm  = cos(lon(i,j)*radi-lonm*radi)

        wrk  = rearth * sinlatm1 * coslat / sinlat1

        xmij = xpolm + wrk * sinllm
        ymij = ypolm - wrk * cosllm

        IF ( lindex ) THEN
          x(i,j) = xmij / dsm + 1._jprb
          y(i,j) = ymij / dsm + 1._jprb
        ELSE
          x(i,j) = xmij
          y(i,j) = ymij
        ENDIF
      ENDDO
    ENDDO

  ENDIF

 END SUBROUTINE regpol2d

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

 SUBROUTINE regrot0d(PXREG,PYREG,PXROT,PYROT,PXCEN,PYCEN,KCALL)
! Wrapper for scalar version.
 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE
!
 INTEGER(KIND=jpim) :: KCALL
 REAL(KIND=jprb) :: PXREG,PYREG,PXROT,PYROT,PXCEN,PYCEN
!
 REAL(KIND=jprb), dimension(1,1) :: ZXREG,ZYREG,ZXROT,ZYROT
!
 ZXREG(1,1) = PXREG
 ZYREG(1,1) = PYREG
 ZXROT(1,1) = PXROT
 ZYROT(1,1) = PYROT

 CALL regrot2d(ZXREG,ZYREG,ZXROT,ZYROT, 1,1,1,1,PXCEN,PYCEN,KCALL)

 PXREG = ZXREG(1,1)
 PYREG = ZYREG(1,1)
 PXROT = ZXROT(1,1)
 PYROT = ZYROT(1,1)
!
 END SUBROUTINE regrot0d

 SUBROUTINE regrot2d(PXREG,PYREG,PXROT,PYROT,KXDIM,KYDIM,KX,KY,PXCEN,PYCEN,KCALL)
!
 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE
!
!-----------------------------------------------------------------------
!
!*    CONVERSION BETWEEN REGULAR AND ROTATED SPHERICAL COORDINATES.
!*
!*    PXREG     LONGITUDES OF THE REGULAR COORDINATES
!*    PYREG     LATITUDES OF THE REGULAR COORDINATES
!*    PXROT     LONGITUDES OF THE ROTATED COORDINATES
!*    PYROT     LATITUDES OF THE ROTATED COORDINATES
!*              ALL COORDINATES GIVEN IN DEGREES N (NEGATIVE FOR S)
!*              AND DEGREES E (NEGATIVE VALUES FOR W)
!*    KXDIM     DIMENSION OF THE GRIDPOINT FIELDS IN THE X-DIRECTION
!*    KYDIM     DIMENSION OF THE GRIDPOINT FIELDS IN THE Y-DIRECTION
!*    KX        NUMBER OF GRIDPOINT IN THE X-DIRECTION
!*    KY        NUMBER OF GRIDPOINTS IN THE Y-DIRECTION
!*    PXCEN     REGULAR LONGITUDE OF THE SOUTH POLE OF THE ROTATED GRID
!*    PYCEN     REGULAR LATITUDE OF THE SOUTH POLE OF THE ROTATED GRID
!*
!*    KCALL=-1: FIND REGULAR AS FUNCTIONS OF ROTATED COORDINATES.
!*    KCALL= 1: FIND ROTATED AS FUNCTIONS OF REGULAR COORDINATES.
!*
!*    J.E. HAUGEN   HIRLAM   JUNE -92
!
!-----------------------------------------------------------------------
!
 INTEGER(KIND=jpim) :: KXDIM,KYDIM,KX,KY,KCALL
 REAL(KIND=jprb) :: PXREG(KXDIM,KYDIM),PYREG(KXDIM,KYDIM),              &
     &     PXROT(KXDIM,KYDIM),PYROT(KXDIM,KYDIM),                       &
     &     PXCEN,PYCEN
!
!-----------------------------------------------------------------------
!
 REAL(KIND=jprb) :: PI,ZRAD,ZSYCEN,ZCYCEN,ZXMXC,ZSXMXC,ZCXMXC,ZSYREG, &
     &     ZCYREG,ZSYROT,ZCYROT,ZCXROT,ZSXROT,ZRADI
 INTEGER(KIND=jpim) :: JY,JX
!
!-----------------------------------------------------------------------
!
 PI = 4._jprb*ATAN(1._jprb)
 ZRAD = PI/180._jprb
 ZRADI = 1._jprb/ZRAD
 ZSYCEN = SIN(ZRAD*(PYCEN+90._jprb))
 ZCYCEN = COS(ZRAD*(PYCEN+90._jprb))
!
 IF (KCALL .EQ. 1) THEN
!
    DO JY = 1,KY
      DO JX = 1,KX
!
        ZXMXC  = ZRAD*(PXREG(JX,JY) - PXCEN)
        ZSXMXC = SIN(ZXMXC)
        ZCXMXC = COS(ZXMXC)
        ZSYREG = SIN(ZRAD*PYREG(JX,JY))
        ZCYREG = COS(ZRAD*PYREG(JX,JY))
        ZSYROT = ZCYCEN*ZSYREG - ZSYCEN*ZCYREG*ZCXMXC
        ZSYROT = MAX(ZSYROT,-1.0_jprb)
        ZSYROT = MIN(ZSYROT,+1.0_jprb)
!
        PYROT(JX,JY) = ASIN(ZSYROT)*ZRADI
!
        ZCYROT = COS(PYROT(JX,JY)*ZRAD)
        ZCXROT = (ZCYCEN*ZCYREG*ZCXMXC + ZSYCEN*ZSYREG)/ZCYROT
        ZCXROT = MAX(ZCXROT,-1.0_jprb)
        ZCXROT = MIN(ZCXROT,+1.0_jprb)
        ZSXROT = ZCYREG*ZSXMXC/ZCYROT
!
        PXROT(JX,JY) = ACOS(ZCXROT)*ZRADI
!
        IF (ZSXROT .LT. 0.0_jprb) PXROT(JX,JY) = -PXROT(JX,JY)
!
      ENDDO
    ENDDO
!
 ELSEIF (KCALL .EQ. -1) THEN
!
    DO JY = 1,KY
      DO JX = 1,KX
!
        ZSXROT = SIN(ZRAD*PXROT(JX,JY))
        ZCXROT = COS(ZRAD*PXROT(JX,JY))
        ZSYROT = SIN(ZRAD*PYROT(JX,JY))
        ZCYROT = COS(ZRAD*PYROT(JX,JY))
        ZSYREG = ZCYCEN*ZSYROT + ZSYCEN*ZCYROT*ZCXROT
        ZSYREG = MAX(ZSYREG,-1.0_jprb)
        ZSYREG = MIN(ZSYREG,+1.0_jprb)
!
        PYREG(JX,JY) = ASIN(ZSYREG)*ZRADI
!
        ZCYREG = COS(PYREG(JX,JY)*ZRAD)
        ZCXMXC = (ZCYCEN*ZCYROT*ZCXROT - ZSYCEN*ZSYROT)/ZCYREG
        ZCXMXC = MAX(ZCXMXC,-1.0_jprb)
        ZCXMXC = MIN(ZCXMXC,+1.0_jprb)
        ZSXMXC = ZCYROT*ZSXROT/ZCYREG
        ZXMXC  = ACOS(ZCXMXC)*ZRADI
        IF (ZSXMXC .LT. 0.0_jprb) ZXMXC = -ZXMXC
!
        PXREG(JX,JY) = ZXMXC + PXCEN
!
      ENDDO
    ENDDO
!
 ELSE
    WRITE(6,'(1X,''INVALID KCALL IN REGROT'')')
    STOP
 ENDIF
!
 END SUBROUTINE regrot2d

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

 SUBROUTINE reglambert20d(lon,lat,alon,alat,lov,lat1,lat2,kcall)
! Wrapper for scalar version.
 USE glkind, ONLY: jpim,jprb

 IMPLICIT NONE
!
 INTEGER(KIND=jpim) :: kcall
 REAL(KIND=jprb) :: lon,lat,alon,alat
 REAL(KIND=jprb) :: lov,lat1,lat2
!
 REAL(KIND=jprb), dimension(1,1) :: zlon,zlat,zalon,zalat
!
 zlon(1,1) = lon
 zlat(1,1) = lat
 zalon(1,1) = alon
 zalat(1,1) = alat

 CALL reglambert2(zlon,zlat,zalon,zalat,1,1,lov,lat1,lat2,kcall)

 lon = zlon(1,1)
 lat = zlat(1,1)
 alon = zalon(1,1)
 alat = zalat(1,1)
!
 END SUBROUTINE reglambert20d

 SUBROUTINE reglambert22d(lon,lat,alon,alat,nx,ny,lov,lat1,lat2,kcall)
!
 USE glkind, ONLY: jpim,jprb
 USE konstants, ONLY : pi,rearth

 IMPLICIT NONE
!
 INTEGER(KIND=jpim) :: nx,ny,kcall
 REAL(KIND=jprb) :: lon(nx,ny),lat(nx,ny),alon(nx,ny),alat(nx,ny)
 REAL(KIND=jprb) :: lov,lat1,lat2
!
 INTEGER(KIND=jpim) :: i,j
 REAL(KIND=jprb) :: rad,radi,F
 REAL(KIND=jprb) :: rho,rho0,n,theta,x,y

 REAL(KIND=jprb) :: tang,cosd,sind,atan2d,atand,phi
!
!-------------------------------------------------------------------------------
!
 tang(phi)=tan(rad*(45._jprb+phi/2._jprb))
 sind(phi)=sin(rad*phi)
 cosd(phi)=cos(rad*phi)
 atand(rho)=radi*atan(rho)
 atan2d(rho,rho0)=radi*atan2(rho,rho0)

 rad  = pi/180._jprb
 radi = 1._jprb/rad

 IF (abs(lat1-lat2).lt. 1.e-6_jprb) THEN
    n=sind(lat1)
 ELSE
    n=log(cosd(lat1)/cosd(lat2))/(log(tang(lat2)/tang(lat1)))
 ENDIF

 F=(cosd(lat1)*tang(lat1)**n)/n
 rho0=rearth*F/(tang(lat1)**n)
!
 IF (kcall .eq. -1) THEN

    IF (n.lt.0) THEN
        rho0=-rho0
    ENDIF
!
    DO j = 1,ny
      DO i = 1,nx
        x=alon(i,j)
        y=alat(i,j)

        IF (n.lt.0) THEN
          x=-x
          y=-y
        ENDIF

        rho=SIGN(1._jprb,n)*sqrt(x*x+(rho0-y)*(rho0-y))
        theta=atan2d(x,(rho0-y))

        lon(i,j)=theta/n+lov
        lat(i,j)=(2*atand((rearth*F/rho)**(1/n)))-90._jprb
      ENDDO
    ENDDO
!
 ELSEIF (kcall .eq. 1) THEN
!
    DO j = 1,ny
      DO i = 1,nx
        rho=rearth*F/(tang(lat(i,j))**n)
        theta=n*(lon(i,j)-lov)

        alon(i,j)=rho*sind(theta)
        alat(i,j)=rho0-rho*cosd(theta)
      ENDDO
    ENDDO
!
 ELSE
    WRITE(6,"(1x,""invalid kcall in reglambert"")")
    CALL abort
 ENDIF
!
 END SUBROUTINE reglambert22d

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

 SUBROUTINE rtmercator0d(lon,lat,plon,plat,lon0,lat0,Beta,kcall)
! Wrapper for scalar version.
 USE glkind, ONLY: jpim,jprb

 IMPLICIT NONE

 INTEGER(KIND=jpim) kcall
 REAL(KIND=jprb) :: lon, lat, plon, plat
 REAL(KIND=jprb) :: lon0, lat0, Beta
!
 REAL(KIND=jprb), dimension(1,1) :: zlon,zlat,zplon,zplat

 zlon(1,1) = lon
 zlat(1,1) = lat
 zplon(1,1) = plon
 zplat(1,1) = plat

 CALL rtmercator2d(zlon,zlat,zplon,zplat,1,1,lon0,lat0,Beta,kcall)

 lon = zlon(1,1)
 lat = zlat(1,1)
 plon = zplon(1,1)
 plat = zplat(1,1)

 END SUBROUTINE rtmercator0d

 SUBROUTINE rtmercator2d(lon,lat,plon,plat,nx,ny,lon0,lat0,Beta,kcall)

 USE glkind, ONLY: jpim,jprb
 USE konstants, ONLY : rearth, pi, radi

 IMPLICIT NONE

 INTEGER(KIND=jpim) :: kcall, nx, ny
 REAL(KIND=jprb) :: lon(nx,ny), lat(nx,ny), plon(nx,ny), plat(nx,ny)
 REAL(KIND=jprb) :: lon0, lat0, Beta

!
 REAL(KIND=jprb) :: rlon0
 REAL(KIND=jprb) :: clam, slam, s_lat0, c_lat0
 REAL(KIND=jprb) :: c_Beta, s_Beta, taux, laux
 REAL(KIND=jprb) :: s_taux, c_taux, s_laux, c_laux
 REAL(KIND=jprb) :: s_angle

 INTEGER(KIND=jpim) i,j

 s_Beta = sin(radi*Beta)
 c_Beta = cos(radi*Beta)

 s_lat0 = sin(radi*lat0)
 c_lat0 = cos(radi*lat0)
 rlon0 = radi*lon0

! --------- geographic c. 2 projected c. -------------

  IF (kcall .EQ. 1) THEN
    DO j = 1, ny
      DO i = 1, nx
        laux = radi*(lon(i,j) - lon0)
        taux = radi*lat(i,j)

        IF (lat0 .ne. 0._jprb) THEN
          IF ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb)) laux = 0._jprb
          IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

          c_laux = cos(laux)
          s_laux = sin(laux)
          c_taux = cos(taux)
          s_taux = sin(taux)

          s_angle = c_lat0*s_taux - s_lat0*c_taux*c_laux
          s_angle = MAX(s_angle,-1.0_jprb)
          s_angle = MIN(s_angle,1.0_jprb)

          taux = asin(s_angle)
          IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

          IF ( laux .NE. 0._jprb) THEN
            IF ((taux.NE.pi/2._jprb).AND.(taux.NE.-pi/2._jprb)) THEN
              clam = (s_lat0*s_taux + c_lat0*c_taux*c_laux)/cos(taux)
              slam = c_taux*s_laux/cos(taux)
              IF ((clam .GT. 1) .or. (clam .LT. -1)) THEN
                laux = 0._jprb
              ELSE
                laux = SIGN(acos(clam),slam)
              ENDIF
            ELSE
              laux = 0._jprb
            ENDIF
          ENDIF
        ENDIF

        IF (Beta .ne. 0._jprb) THEN
          IF ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb)) laux = 0._jprb
          IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

          c_laux = cos(laux)
          s_laux = sin(laux)
          c_taux = cos(taux)
          s_taux = sin(taux)

          s_angle = c_Beta*s_taux + s_Beta*c_taux*s_laux
          s_angle = MAX(s_angle,-1.0_jprb)
          s_angle = MIN(s_angle,1.0_jprb)

          taux = asin(s_angle)
          IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

          IF ((taux .ne. 0._jprb).or.(laux .ne. 0._jprb)) THEN
            clam = c_taux*c_laux/cos(taux)
            slam = (c_Beta*c_taux*s_laux - s_Beta*s_taux)/cos(taux)
            IF ((clam .GT. 1) .or. (clam .LT. -1)) THEN
              laux = 0._jprb
            ELSE
              laux = SIGN(acos(clam),slam)
            ENDIF
          ENDIF
        ENDIF

        IF ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb)) laux = 0._jprb
        IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

        IF ((taux .LT.  4._jprb*pi/9._jprb) .AND. (taux .GT. -4._jprb*pi/9._jprb)) THEN
          plon(i,j) = rearth*laux
          plat(i,j) = rearth*log(tan(pi/4._jprb + taux/2._jprb))
        ELSE
          CYCLE
        ENDIF
      ENDDO
    ENDDO
  ENDIF

! --------- projected c. 2 geographic c. ---------------

  IF (kcall .EQ. -1) THEN
    DO j = 1, ny
      DO i = 1, nx
        taux = pi/2._jprb - 2._jprb*atan(exp(-plat(i,j)/rearth))
        laux = plon(i,j)/rearth

        IF (Beta .ne. 0._jprb) THEN
          IF ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb)) laux = 0._jprb
          IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

          s_taux = sin(taux)
          c_taux = cos(taux)
          s_laux = sin(laux)
          c_laux = cos(laux)

          IF ((taux .NE. 0._jprb ) .or. (laux .NE. 0._jprb)) THEN
            s_angle = c_Beta*s_taux - s_Beta*c_taux*s_laux
            s_angle = MAX(s_angle,-1.0_jprb)
            s_angle = MIN(s_angle,1.0_jprb)

            taux = asin(s_angle)
            IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

            IF ((taux.EQ.pi/2._jprb).OR.(taux.EQ.-pi/2._jprb)) then
              laux = 0._jprb
            ELSE
              clam = c_taux*c_laux/cos(taux)
              slam = (s_Beta*s_taux + c_Beta*c_taux*s_laux)/cos(taux)
              IF ((clam .LT. -1) .or. (clam .GT. 1)) THEN
                laux = 0._jprb
              ELSE
                laux = SIGN(acos(clam),slam)
              ENDIF
            ENDIF
          ENDIF
        ENDIF

        IF (lat0 .ne. 0._jprb) THEN
          IF ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb)) laux = 0._jprb
          IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

          s_taux = sin(taux)
          c_taux = cos(taux)
          s_laux = sin(laux)
          c_laux = cos(laux)

          s_angle = c_lat0*s_taux + s_lat0*c_taux*c_laux
          s_angle = MAX(s_angle,-1.0_jprb)
          s_angle = MIN(s_angle,1.0_jprb)

          taux = asin(c_lat0*s_taux + s_lat0*c_taux*c_laux)
          IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

          IF (laux .NE. 0._jprb) THEN
            IF ((taux.EQ.pi/2._jprb).OR.(taux.EQ.-pi/2._jprb)) THEN
              laux = 0._jprb
            ELSE
              clam = (-s_lat0*s_taux + c_lat0*c_taux*c_laux)/cos(taux)
              slam = c_taux*s_laux/cos(taux)

              IF ((clam .GT. 1) .or. (clam .LT. -1)) THEN
                laux = 0._jprb
              ELSE
                laux = SIGN(acos(clam),slam)
              ENDIF
            ENDIF
          ENDIF
        ENDIF

        IF ((laux .LT. 1.0e-6_jprb) .and. (laux .GT. -1.0e-6_jprb)) laux = 0._jprb
        IF ((taux .LT. 1.0e-6_jprb) .and. (taux .GT. -1.0e-6_jprb)) taux = 0._jprb

        lat(i,j) = taux
        lon(i,j) = laux + rlon0
      ENDDO
    ENDDO

    lon = lon/radi    ! radi 2 deg
    lat = lat/radi
  ENDIF

  IF ((kcall .ne. 1).and.(kcall .ne. -1)) THEN
    WRITE (6,"(1x,""INVALID kcall IN RTMERCATOR"")")
    CALL abort
  ENDIF

 END SUBROUTINE rtmercator2d

 ! ------------------------------------------------------
 ! ------------------------------------------------------
 ! ------------------------------------------------------

END MODULE rotations
