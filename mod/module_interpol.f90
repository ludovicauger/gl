MODULE interpol

 !
 ! Subroutines and variables for interpolation
 !
 ! clear_interpol : Clear all interpol allocatable variables
 ! setup_interpol : projects output gridpoints on
 !                  input grid
 ! setup_weights  : Calculate weights according to 
 !                  order of interpolation (-2,-1,0,1,2,3)
 !                  -1 means mrgp method
 ! interpolate    : Interpolation
 ! 
 ! find_mrgp      : Find most representative gridpoint 
 !                  according to some norm
 !
 ! Nearest gridpoint and bilinear interpolation can be setup
 ! separately at the same time.
 !
 ! Ulf Andrae, 2005-2008, SMHI
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry

 IMPLICIT NONE

 SAVE

 REAL(KIND=jprb), PARAMETER :: zeps = 1.0e-6_jprb

 ! Nearest gridpoint index
 INTEGER(KIND=jpim), ALLOCATABLE, TARGET :: ii_0(:,:),jj_0(:,:)

 ! MIN/MAX search variables
 INTEGER(KIND=jpim) :: sr          = 0
 CHARACTER(LEN=10)  :: search_type = 'UNDEF'
 LOGICAL            :: ltrunk_search = .FALSE.

 ! Output grid lat lon
 REAL(KIND=jprb),    ALLOCATABLE :: lat(:,:),lon(:,:)

 ! Index in the input geometry
 REAL(KIND=jprb),    ALLOCATABLE :: lat_ind(:,:),lon_ind(:,:)

 ! Bi linear index/weights
 REAL(KIND=jprb),    ALLOCATABLE :: w00(:,:),w01(:,:),w10(:,:),w11(:,:)
 INTEGER(KIND=jpim), ALLOCATABLE, TARGET :: ii_1(:,:),jj_1(:,:)

 ! MIN/MAX search index
 INTEGER(KIND=jpim), ALLOCATABLE, TARGET :: ii_m(:,:),jj_m(:,:)

 ! Bi quadratic index/weights 
 REAL(KIND=jprb),    ALLOCATABLE :: w2(:,:,:)
 INTEGER(KIND=jpim), ALLOCATABLE, TARGET :: ii_2(:,:),jj_2(:,:)

 ! Bi cubic index/weights
 REAL(KIND=jprb),    ALLOCATABLE :: w3(:,:,:)
 INTEGER(KIND=jpim), ALLOCATABLE, TARGET :: ii_3(:,:),jj_3(:,:)

 ! Most representative grid point arrays
 INTEGER(KIND=jpim), ALLOCATABLE :: mrgp_ii(:,:),mrgp_jj(:,:)

 ! Gridpoint values
 REAL(KIND=jprb),    ALLOCATABLE :: gp_lat(:),gp_lon(:)

 ! Exclude index 1 + iex < i < nlon - iex
 INTEGER(KIND=jpim) :: iex = 0

 ! Inside domain flag
 LOGICAL,              POINTER ::  inside(:,:)
 LOGICAL, ALLOCATABLE,  TARGET ::  inside_0(:,:),inside_1(:,:), &
                                   inside_2(:,:),inside_3(:,:), &
                                   inside_m(:,:)

 ! Logical flags
 LOGICAL :: done_setup         = .FALSE.,       &
            done_weights(-2:3) = .FALSE.,       &
            is_a_field         = .TRUE. ,       &
            demand_inside      = .TRUE.

 ! Missing data indicator

 REAL(KIND=jprb) :: missing_data = -9999._jprb

 ! Debug

 INTEGER(KIND=jpim) :: int_print = 0

 CONTAINS

 !
 !---------------------------------------------------
 !---------------------------------------------------
 !---------------------------------------------------
 !

 SUBROUTINE clear_interpol

  !
  ! Clear all interpol variables
  !

  IMPLICIT NONE

  IF (ALLOCATED(ii_0)     ) DEALLOCATE(ii_0)
  IF (ALLOCATED(jj_0)     ) DEALLOCATE(jj_0)
  IF (ALLOCATED(ii_1)     ) DEALLOCATE(ii_1)
  IF (ALLOCATED(jj_1)     ) DEALLOCATE(jj_1)
  IF (ALLOCATED(ii_m)     ) DEALLOCATE(ii_m)
  IF (ALLOCATED(jj_m)     ) DEALLOCATE(jj_m)
  IF (ALLOCATED(ii_2)     ) DEALLOCATE(ii_2)
  IF (ALLOCATED(jj_2)     ) DEALLOCATE(jj_2)
  IF (ALLOCATED(ii_3)     ) DEALLOCATE(ii_3)
  IF (ALLOCATED(jj_3)     ) DEALLOCATE(jj_3)
  IF (ALLOCATED(w00)      ) DEALLOCATE(w00)
  IF (ALLOCATED(w01)      ) DEALLOCATE(w01)
  IF (ALLOCATED(w10)      ) DEALLOCATE(w10)
  IF (ALLOCATED(w11)      ) DEALLOCATE(w11)
  IF (ALLOCATED(w2)       ) DEALLOCATE(w2)
  IF (ALLOCATED(w3)       ) DEALLOCATE(w3)
  IF (ALLOCATED(gp_lat)   ) DEALLOCATE(gp_lat)
  IF (ALLOCATED(gp_lon)   ) DEALLOCATE(gp_lon)
  IF (ALLOCATED(lon)      ) DEALLOCATE(lon)
  IF (ALLOCATED(lat)      ) DEALLOCATE(lat)
  IF (ALLOCATED(inside_0) ) DEALLOCATE(inside_0)
  IF (ALLOCATED(inside_1) ) DEALLOCATE(inside_1)
  IF (ALLOCATED(inside_2) ) DEALLOCATE(inside_2)
  IF (ALLOCATED(inside_3) ) DEALLOCATE(inside_3)
  IF (ALLOCATED(inside_m) ) DEALLOCATE(inside_m)
  IF (ALLOCATED(lat_ind)  ) DEALLOCATE(lat_ind)
  IF (ALLOCATED(lon_ind)  ) DEALLOCATE(lon_ind)
  IF (ALLOCATED(mrgp_ii)  ) DEALLOCATE(mrgp_ii)
  IF (ALLOCATED(mrgp_jj)  ) DEALLOCATE(mrgp_jj)

  IF (ASSOCIATED(inside)  ) NULLIFY(inside)

  done_setup    = .FALSE.
  done_weights  = .FALSE.
  is_a_field    = .TRUE.
  demand_inside = .TRUE.

  iex = 0

  missing_data = -9999._jprb

  sr            = 0
  search_type   = 'UNDEF'
  ltrunk_search = .FALSE.

 END SUBROUTINE clear_interpol

 !
 !---------------------------------------------------
 !---------------------------------------------------
 !---------------------------------------------------
 !

 SUBROUTINE set_interpol_misval(rmisval)

  IMPLICIT NONE

  REAL(KIND=jprb) :: rmisval

  missing_data = rmisval

 END SUBROUTINE set_interpol_misval

 !
 !---------------------------------------------------
 !---------------------------------------------------
 !---------------------------------------------------
 !

 SUBROUTINE setup_interpol(ingeo,outgeo)
 USE rotations, ONLY : regpol, regrot, reglambert2, rtmercator

 !
 ! Find positions of source points in target geometry via their lat,lon
 ! position
 !

 IMPLICIT NONE

 ! Input

 TYPE(geometry) :: ingeo,outgeo

 ! Local
 INTEGER(KIND=jpim) :: i,j

 REAL(KIND=jprb) :: x0,y0,rtmlat,rtmlon
 REAL(KIND=jprb) :: rat(outgeo%nlon,outgeo%nlat),ron(outgeo%nlon,outgeo%nlat)


 ! Allocat lat lon array
 ALLOCATE(lat(outgeo%nlon,outgeo%nlat),lon(outgeo%nlon,outgeo%nlat))

 IF (is_a_field) THEN

  ! ------------------------------------
  ! Transform output geometry to lat,lon
  ! ------------------------------------

  CALL grid2latlon(outgeo,lat,lon)

  ! Make sure ingeo%west is inside [-180.,180.]
  ! but allow for wrap around fields

  IF ( (ingeo%west+2*ingeo%dlon) <-180._jprb) ingeo%west = ingeo%west + 360._jprb
  IF ( (ingeo%west-2*ingeo%dlon) > 180._jprb) ingeo%west = ingeo%west - 360._jprb

 ELSE

  lat(1:outgeo%nlon,1) = gp_lat(1:outgeo%nlon)
  lon(1:outgeo%nlon,1) = gp_lon(1:outgeo%nlon)

 ENDIF

 ! Allocate index arrays

 ALLOCATE(lat_ind(outgeo%nlon,outgeo%nlat))
 ALLOCATE(lon_ind(outgeo%nlon,outgeo%nlat))


 ! ------------------------------------
 ! Transform lat/lon to input geometry
 ! ------------------------------------

 SELECT CASE(ingeo%gridtype)

 CASE('regular_ll')
 
    ! Pure Lat/Lon grid
    WHERE(lon(:,:)<(ingeo%west+ingeo%dlon)) lon(:,:) = lon(:,:) + 360._jprb

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          lat_ind(i,j) = ( lat(i,j) - ingeo%south ) / ingeo%dlat + 1._jprb
          lon_ind(i,j) = ( lon(i,j) - ingeo%west  ) / ingeo%dlon + 1._jprb
       ENDDO
    ENDDO

 CASE('lambert')

    ! Lambert Conformal, secant or tangent, 
    ! conical or bipolar (normal or oblique) Projection Grid 

    ! To avoid singularities around the pole shift the position sligthly
    ! Since lambert is really not defined at the pole it only makes
    ! a difference when we try to find the geographical North/South pole
    ! position in the model grid

    WHERE ( ABS( lat - 90.0_jprb ) < zeps ) lat = lat - zeps
    WHERE ( ABS( lat + 90.0_jprb ) < zeps ) lat = lat + zeps

    CALL reglambert2(ingeo%west,ingeo%south,             &
                     x0,y0,                              &
                     ingeo%projlon,ingeo%projlat,        &
                     ingeo%projlat2,1)

    CALL reglambert2(lon,lat,ron,rat,                    &
                     outgeo%nlon,outgeo%nlat,            &
                     ingeo%projlon,ingeo%projlat,        &
                     ingeo%projlat2,1)

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          lat_ind(i,j) = (rat(i,j) - y0 ) / ingeo%dlat + 1._jprb
          lon_ind(i,j) = (ron(i,j) - x0 ) / ingeo%dlon + 1._jprb
       ENDDO
    ENDDO

 CASE('polar_stereographic')

    WHERE ( ABS( lat - 90.0_jprb ) < zeps ) lat = lat - zeps
    WHERE ( ABS( lat + 90.0_jprb ) < zeps ) lat = lat + zeps

    !
    ! Polar stereographic
    !

    CALL regpol(.FALSE.,lon,lat,ron,rat,                 &
               outgeo%nlon,outgeo%nlat,                  &
               ingeo%dlon,ingeo%south,ingeo%west,        &
               ingeo%projlat,ingeo%projlon)

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          lat_ind(i,j) = rat(i,j) 
          lon_ind(i,j) = ron(i,j)
       ENDDO
    ENDDO

 CASE('rotated_ll')

    ! Rotated Lat/Lon grid

    CALL regrot(lon,lat,ron,rat,          &
                outgeo%nlon,outgeo%nlat,  &
                outgeo%nlon,outgeo%nlat,  &
                ingeo%polon,ingeo%polat,1)

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          lat_ind(i,j) = ( rat(i,j) - ingeo%south ) / ingeo%dlat + 1._jprb
          lon_ind(i,j) = ( ron(i,j) - ingeo%west  ) / ingeo%dlon + 1._jprb
       ENDDO
    ENDDO

 CASE('rotated_mercator','mercator')

    !
    ! ( Rotated Tilted ) Mercator
    ! 

    IF ( outgeo%gridtype == 'rotated_mercator' ) THEN
      rtmlat = ingeo%latc
      rtmlat = ingeo%projlon
    ELSE
      rtmlat = 0.0_jprb
      rtmlon = 0.0_jprb
    ENDIF

    CALL rtmercator(ingeo%west,ingeo%south,    &
                    x0,y0,                     &
                    ingeo%lonc,                &
                    rtmlat,rtmlon,             &
                    1)

    CALL rtmercator(lon,lat,ron,rat,           &
                    outgeo%nlon,outgeo%nlat,   &
                    ingeo%lonc,                &
                    rtmlat,rtmlon,             &
                    1)

    DO j = 1,outgeo%nlat
       DO i = 1, outgeo%nlon
          lat_ind(i,j) = (rat(i,j) - y0) / ingeo%dlat + 1
          lon_ind(i,j) = (ron(i,j) - x0) / ingeo%dlon + 1
       ENDDO
    ENDDO

 CASE DEFAULT

       WRITE(6,*)'Can not handle projection in setup_interpol ',ingeo%gridtype
       CALL abort

 END SELECT

 IF( int_print > 0 ) WRITE(6,*)'From latlon to input ',ingeo%gridtype

 IF (int_print > 1 ) THEN

    !WRITE(6,*)'Your points'
    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
          WRITE(6,*)'#',lat(i,j),lon(i,j),lat_ind(i,j),lon_ind(i,j)
       ENDDO
    ENDDO

 ENDIF

 done_setup = .TRUE.

 RETURN

 END SUBROUTINE setup_interpol

 !
 !---------------------------------------------------
 !---------------------------------------------------
 !---------------------------------------------------
 !

 SUBROUTINE setup_weights(order,outgeo,ingeo,mask)

 !
 ! Setup weights for nearest gridpoint or bilinear interpolation
 !

 IMPLICIT NONE

 !Input

 INTEGER(KIND=jpim), INTENT(IN) :: order
 TYPE(geometry),     INTENT(IN) :: outgeo,ingeo
 LOGICAL, OPTIONAL,  INTENT(IN) :: mask(ingeo%nlon,ingeo%nlat)

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,l,lsr,kl_max

 REAL(KIND=jprb)    :: wx,wy,wsum,      &
            zxm,zxc,zxp,zxp2,zym,zyc,zyp,zyp2, &
            lat_ind_min,lat_ind_max,    &
            lon_ind_min,lon_ind_max

 !Index pointer
 INTEGER(KIND=jpim), POINTER :: ii(:,:),jj(:,:)

 LOGICAL :: lmask(ingeo%nlon,ingeo%nlat)

 !-----------------------------------------

 kl_max = HUGE(1_jpim)

 IF (PRESENT(mask)) THEN
  lmask = mask
 ELSE
  lmask = .TRUE.
 ENDIF

 ! Check that we have set the index fields
 IF (.NOT. done_setup) THEN
    WRITE(6,*)'Call setup_interpol before setup_weights'
    CALL abort
 ENDIF

 ! Check that we are inside the grid
 SELECT CASE(order)
 CASE(0,1,2,3)
    lat_ind_min = 1              + iex
    lat_ind_max = ingeo%nlat     - iex
    lon_ind_min = 1              + iex
    lon_ind_max = ingeo%nlon     - iex
 CASE(-2)
    IF ( ltrunk_search ) THEN
       lsr=0
    ELSE
       lsr=sr
    ENDIF
    lat_ind_min = 1              + iex + lsr
    lat_ind_max = ingeo%nlat     - iex - lsr
    lon_ind_min = 1              + iex + lsr
    lon_ind_max = ingeo%nlon     - iex - lsr
 END SELECT

 SELECT CASE(order)

 CASE(0,-2)

 IF ( order == 0 ) THEN
   IF (.NOT.ALLOCATED(inside_0)) ALLOCATE(inside_0(outgeo%nlon,outgeo%nlat))
   inside => inside_0
 ELSE
   IF (.NOT.ALLOCATED(inside_m)) ALLOCATE(inside_m(outgeo%nlon,outgeo%nlat))
   inside => inside_m
 ENDIF
         
 DO j=1,outgeo%nlat
    DO i=1,outgeo%nlon
      IF ( ABS(lat_ind(i,j)) < kl_max .AND. &
           ABS(lon_ind(i,j)) < kl_max ) THEN
        k = NINT(lon_ind(i,j))
        l = NINT(lat_ind(i,j))
        inside(i,j) =( l >= lat_ind_min .AND.         &
                       l <= lat_ind_max .AND.         &
                       k >= lon_ind_min .AND.         &
                       k <= lon_ind_max)
        IF ( inside(i,j) ) inside(i,j)= lmask(k,l)
      ELSE
        inside(i,j) = .FALSE.
      ENDIF
    ENDDO
 ENDDO

 CASE(1)

 IF (.NOT.ALLOCATED(inside_1)) ALLOCATE(inside_1(outgeo%nlon,outgeo%nlat))
 inside => inside_1
         
 DO j=1,outgeo%nlat
    DO i=1,outgeo%nlon
       inside(i,j) = (lat_ind(i,j) >= lat_ind_min .AND.         &
                      lat_ind(i,j) <  lat_ind_max .AND.         &
                      lon_ind(i,j) >= lon_ind_min .AND.         &
                      lon_ind(i,j) <  lon_ind_max       )
    ENDDO
 ENDDO

 CASE(2)

 IF (.NOT.ALLOCATED(inside_2)) ALLOCATE(inside_2(outgeo%nlon,outgeo%nlat))
 inside => inside_2
         
 DO j=1,outgeo%nlat
    DO i=1,outgeo%nlon
       inside(i,j) = (lat_ind(i,j) >= lat_ind_min+1 .AND.         &
                      lat_ind(i,j) <  lat_ind_max   .AND.         &
                      lon_ind(i,j) >= lon_ind_min+1 .AND.         &
                      lon_ind(i,j) <  lon_ind_max         )
    ENDDO
 ENDDO

 CASE(3)

 IF (.NOT.ALLOCATED(inside_3)) ALLOCATE(inside_3(outgeo%nlon,outgeo%nlat))
 inside => inside_3
         
 DO j=1,outgeo%nlat
    DO i=1,outgeo%nlon
       inside(i,j) = (lat_ind(i,j) >= lat_ind_min+1 .AND.         &
                      lat_ind(i,j) <  lat_ind_max-1 .AND.         &
                      lon_ind(i,j) >= lon_ind_min+1 .AND.         &
                      lon_ind(i,j) <  lon_ind_max-1       )
    ENDDO
 ENDDO

 END SELECT

 IF ( demand_inside         .AND.       &
      (  ALL(lmask) )        .AND.       &
      ( .NOT. ALL(inside)) ) THEN
    WRITE(6,*)'You have points outside your input domain'
   IF ( is_a_field ) THEN

    WRITE(6,*)'Interpolation order is ',order
    WRITE(6,*)'IN  NLAT (min,max)',1,ingeo%nlat
    WRITE(6,*)'IN  NLON (min,max)',1,ingeo%nlon
    WRITE(6,*)'OUT NLAT (min,max)',MINVAL(lat_ind),MAXVAL(lat_ind)
    WRITE(6,*)'OUT NLON (min,max)',MINVAL(lon_ind),MAXVAL(lon_ind)

    IF ( int_print > 1 ) THEN
       DO j=1,outgeo%nlat
          DO i=1,outgeo%nlon
             IF ( .NOT. inside(i,j) ) THEN
                WRITE(6,*)i,j
                WRITE(6,*)lat_ind_min,lat_ind(i,j),lat_ind_max
                WRITE(6,*)lon_ind_min,lon_ind(i,j),lon_ind_max
             ENDIF 
          ENDDO
       ENDDO
    ENDIF

   ELSE
          DO i=1,outgeo%nlon
             IF ( .NOT. inside(i,1) ) THEN
                WRITE(6,*)i,':',lat(i,1),lon(i,1)
             ENDIF 
          ENDDO
   ENDIF
    CALL abort
 ENDIF

 ! Setup weights

 SELECT CASE(order)

 CASE(0,-2)

    !
    ! Nearest gridpoint
    !

    IF ( order == 0 ) THEN
       IF (.NOT.ALLOCATED(ii_0)) ALLOCATE(ii_0(outgeo%nlon,outgeo%nlat))
       IF (.NOT.ALLOCATED(jj_0)) ALLOCATE(jj_0(outgeo%nlon,outgeo%nlat))
       ii => ii_0
       jj => jj_0
    ELSE
       IF (.NOT.ALLOCATED(ii_m)) ALLOCATE(ii_m(outgeo%nlon,outgeo%nlat))
       IF (.NOT.ALLOCATED(jj_m)) ALLOCATE(jj_m(outgeo%nlon,outgeo%nlat))
       ii => ii_m
       jj => jj_m
    ENDIF

    ii = 0
    jj = 0

    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon
         IF ( .NOT. inside(i,j) ) CYCLE
         ii(i,j) = NINT(lon_ind(i,j))
         jj(i,j) = NINT(lat_ind(i,j))
       ENDDO
    ENDDO

 CASE(1)

    !
    ! Bi linear
    !

    IF (.NOT. ALLOCATED(ii_1)) ALLOCATE(ii_1(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED(jj_1)) ALLOCATE(jj_1(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED( w00)) ALLOCATE( w00(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED( w01)) ALLOCATE( w01(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED( w10)) ALLOCATE( w10(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED( w11)) ALLOCATE( w11(outgeo%nlon,outgeo%nlat))

!$omp parallel do private(i,j,k,l,wx,wy,wsum)
    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon

         IF ( .NOT. inside(i,j) ) CYCLE

         k         = INT(lon_ind(i,j))
         l         = INT(lat_ind(i,j))
         ii_1(i,j) = INT(lon_ind(i,j))
         jj_1(i,j) = INT(lat_ind(i,j))

         wx = lon_ind(i,j) - REAL(ii_1(i,j),jprb)
         wy = lat_ind(i,j) - REAL(jj_1(i,j),jprb)

         IF ( int_print > 1 ) WRITE(6,*)'wx,wy',wx,wy

         w00(i,j) = (1._jprb-wx)*(1._jprb-wy)
         w01(i,j) = (1._jprb-wx)*    wy
         w10(i,j) =     wx *(1._jprb-wy)
         w11(i,j) =     wx *    wy
         
         IF ( int_print > 1 ) THEN
            WRITE(6,*)'Weights before mask check',i,j
            WRITE(6,*)w00(i,j),w01(i,j),w10(i,j),w11(i,j)
            WRITE(6,*)'MASK',lmask(k,l),lmask(k,l+1),lmask(k+1,l),lmask(k+1,l+1)
         ENDIF

         IF ( ANY(lmask(k:k+1,l:l+1))) THEN

            !
            ! Reset weights according to the mask
            !

            IF (.NOT. lmask(k  ,l  )) w00(i,j) = 0._jprb
            IF (.NOT. lmask(k  ,l+1)) w01(i,j) = 0._jprb
            IF (.NOT. lmask(k+1,l  )) w10(i,j) = 0._jprb
            IF (.NOT. lmask(k+1,l+1)) w11(i,j) = 0._jprb

            wsum = w00(i,j) + w01(i,j) + &
                   w10(i,j) + w11(i,j)

            IF ( wsum > 1.e-9_jprb ) THEN
               w00(i,j) = w00(i,j) / wsum
               w01(i,j) = w01(i,j) / wsum
               w10(i,j) = w10(i,j) / wsum
               w11(i,j) = w11(i,j) / wsum

               IF ( int_print > 1 ) THEN
                 WRITE(6,*)'Weights',i,j
                 WRITE(6,*)w00(i,j),w01(i,j),w10(i,j),w11(i,j)
                 WRITE(6,*)'MASK',lmask(k,l),lmask(k,l+1),lmask(k+1,l),lmask(k+1,l+1)
                 WRITE(6,*)wsum
               ENDIF
            ELSE
               
               !
               ! The combination of weights and mask does not give 
               ! any points to use.
               !

               inside(i,j) = .FALSE.

               IF ( int_print > 1 ) THEN
                 WRITE(6,*)'Weights',i,j
                 WRITE(6,*)w00(i,j),w01(i,j),w10(i,j),w11(i,j)
                 WRITE(6,*)'MASK',lmask(k,l),lmask(k,l+1),lmask(k+1,l),lmask(k+1,l+1)
                 WRITE(6,*)wsum
               ENDIF

            ENDIF

         ELSE

            !
            ! No points available for interpolation
            ! Set this point to .NOT. inside
            !

            inside(i,j) = .FALSE.
            IF ( int_print > 1 ) THEN
               WRITE(6,*)'No data for this point',i,j,k,l
            ENDIF

         ENDIF

       ENDDO
    ENDDO
!$omp end parallel do

 CASE(2)

    !
    ! Bi quadratic, mask not respected
    !

    IF (.NOT. ALLOCATED(ii_2)) ALLOCATE(ii_2(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED(jj_2)) ALLOCATE(jj_2(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED(  w2)) ALLOCATE(w2(9,outgeo%nlon,outgeo%nlat))

!$omp parallel do private(i,j,wx,wy,zxm,zxc,zxp,zym,zyc,zyp)
    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon

         ii_2(i,j) = INT(lon_ind(i,j))
         jj_2(i,j) = INT(lat_ind(i,j))

         wx = lon_ind(i,j) - REAL(ii_2(i,j),jprb)
         wy = lat_ind(i,j) - REAL(jj_2(i,j),jprb)

         zxm = wx*(wx - 1._jprb)
         zxc = wx*wx - 1._jprb
         zxp = wx*(wx + 1._jprb)
         zym = wy*(wy - 1._jprb)
         zyc = wy*wy - 1._jprb
         zyp = wy*(wy + 1._jprb)
         w2(1,i,j) = 0.25_jprb*zxm*zym
         w2(2,i,j) = - 0.5_jprb*zxc*zym
         w2(3,i,j) = 0.25_jprb*zxp*zym
         w2(4,i,j) = - 0.5_jprb*zxm*zyc
         w2(5,i,j) = zxc*zyc
         w2(6,i,j) = - 0.5_jprb*zxp*zyc
         w2(7,i,j) = 0.25_jprb*zxm*zyp
         w2(8,i,j) = - 0.5_jprb*zxc*zyp
         w2(9,i,j) = 0.25_jprb*zxp*zyp
         
         IF ( int_print > 1 ) THEN
            WRITE(6,*)'Weights before mask check',i,j,wx,wy
            WRITE(6,*) w2(:,i,j)
         ENDIF

       ENDDO
    ENDDO
!$omp end parallel do

 CASE(3)

    !
    ! Bi cubic, mask not respected
    !

    IF (.NOT. ALLOCATED(ii_3)) ALLOCATE(ii_3(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED(jj_3)) ALLOCATE(jj_3(outgeo%nlon,outgeo%nlat))
    IF (.NOT. ALLOCATED(  w3)) ALLOCATE(w3(16,outgeo%nlon,outgeo%nlat))

!$omp parallel do private(i,j,wx,wy,zxm,zxc,zxp,zxp2,zym,zyc,zyp,zyp2)
    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon

         ii_3(i,j) = INT(lon_ind(i,j))
         jj_3(i,j) = INT(lat_ind(i,j))

         wx = lon_ind(i,j) - real(ii_3(i,j),jprb)
         wy = lat_ind(i,j) - real(jj_3(i,j),jprb)

         zxm = wx*(wx - 1._jprb)*(wx - 2._jprb)
         zxc = (wx + 1._jprb)*(wx - 1._jprb)*(wx - 2._jprb)
         zxp = (wx + 1._jprb)*wx*(wx - 2._jprb)
         zxp2= (wx + 1._jprb)*wx*(wx - 1._jprb)
         zym = wy*(wy - 1._jprb)*(wy - 2._jprb)
         zyc = (wy + 1._jprb)*(wy - 1._jprb)*(wy - 2._jprb)
         zyp = (wy + 1._jprb)*wy*(wy - 2._jprb)
         zyp2= (wy + 1._jprb)*wy*(wy - 1._jprb)
         w3(1,i,j)  = (zxm*zym)/36._jprb
         w3(2,i,j)  = - (zxc*zym)/12._jprb
         w3(3,i,j)  = (zxp*zym)/12._jprb
         w3(4,i,j)  = - (zxp2*zym)/36._jprb
         w3(5,i,j)  = - (zxm*zyc)/12._jprb
         w3(6,i,j)  = (zxc*zyc)/4._jprb
         w3(7,i,j)  = - (zxp*zyc)/4._jprb
         w3(8,i,j)  = (zxp2*zyc)/12._jprb
         w3(9,i,j)  = (zxm*zyp)/12._jprb
         w3(10,i,j) = - (zxc*zyp)/4._jprb
         w3(11,i,j) = (zxp*zyp)/4._jprb
         w3(12,i,j) = - (zxp2*zyp)/12._jprb
         w3(13,i,j) = - (zxm*zyp2)/36._jprb
         w3(14,i,j) = (zxc*zyp2)/12._jprb
         w3(15,i,j) = - (zxp*zyp2)/12._jprb
         w3(16,i,j) = (zxp2*zyp2)/36._jprb
         
         IF ( int_print > 1 ) THEN
            WRITE(6,*)'Weights before mask check',i,j,wx,wy
            WRITE(6,*) w3(:,i,j)
         ENDIF

       ENDDO
    ENDDO
!$omp end parallel do

 CASE DEFAULT

    WRITE(6,*)'Can not handle interpolation order ', order
    CALL abort
 
 END SELECT 

 ! Clear pointers
 IF (ASSOCIATED(ii)      ) NULLIFY(ii)
 IF (ASSOCIATED(jj)      ) NULLIFY(jj)

 IF (int_print > 0 ) WRITE(6,*)'Prepared interpolation order ', order

 done_weights(order) = .TRUE.

 RETURN

 END SUBROUTINE setup_weights

 !
 !-----------------------------------------------------------
 !-----------------------------------------------------------
 !-----------------------------------------------------------
 !

 SUBROUTINE interpolate(order,                &
                        ilon,ilat,ifld,       &
                        olon,olat,ofld)

 !
 ! Interpolate field according to order
 !

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN) :: order,     &
                        ilon,ilat,            &
                        olon,olat

 REAL(KIND=jprb), INTENT(IN   ) :: ifld(ilon,ilat)
 REAL(KIND=jprb), INTENT(INOUT) :: ofld(olon,olat)

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,l,is,ie,js,je, &
                       km,kp,kp2,lm,lp,lp2

 !-------------------------------------------------------------

 IF (.NOT. done_setup .OR. .NOT. done_weights(order)) THEN
    WRITE(6,*)'Call setup_interpol before setup_weights'
    IF ( order == -1 ) THEN
       WRITE(6,*)'Call find_mrgp before interpol'
    ELSE
       WRITE(6,*)'Call setup_weights before interpol'
    ENDIF
    CALL abort
 ENDIF

 SELECT CASE(order)

 CASE(-1)

    ! 
    ! Most representative grid point
    ! 

    inside => inside_0

    DO j=1,olat
       DO i=1,olon
          IF (inside(i,j)) ofld(i,j) = ifld(mrgp_ii(i,j),mrgp_jj(i,j)) 
       ENDDO
    ENDDO

 CASE(0)

    !
    ! Nearest gridpoint
    !

    inside => inside_0

    DO j=1,olat
       DO i=1,olon
          IF (inside(i,j)) THEN
            ofld(i,j) = ifld(ii_0(i,j),jj_0(i,j)) 
          ELSE
            ofld(i,j) = missing_data
          ENDIF
       ENDDO
    ENDDO

 CASE(1)

    !
    ! Bi linear
    !

    inside => inside_1

!$omp parallel do private(i,j,k,l)
    DO j=1,olat
       DO i=1,olon

          IF (.NOT. inside(i,j)) THEN
            ofld(i,j) = missing_data
            CYCLE
          ENDIF

          k = ii_1(i,j)
          l = jj_1(i,j)

          ofld(i,j) = w00(i,j)*ifld(k  ,l  ) +       &
                      w01(i,j)*ifld(k  ,l+1) +       &
                      w10(i,j)*ifld(k+1,l  ) +       &
                      w11(i,j)*ifld(k+1,l+1)
 
       ENDDO
    ENDDO
!$omp end parallel do

 CASE(-2)

    !
    ! Search radius
    !

    inside => inside_m

    DO j=1,olat
       DO i=1,olon

          IF (.NOT. inside(i,j)) CYCLE

          is=ii_m(i,j)-sr
          ie=ii_m(i,j)+sr
          js=jj_m(i,j)-sr
          je=jj_m(i,j)+sr

          IF ( ltrunk_search ) THEN
             is = MAX(is,1)
             ie = MIN(ie,ilon)
             js = MAX(js,1)
             je = MIN(je,ilat)
          ENDIF

          SELECT CASE(TRIM(search_type))
            CASE('MIN')
               ofld(i,j) = MINVAL(ifld(is:ie,js:je))
            CASE('MAX')
               ofld(i,j) = MAXVAL(ifld(is:ie,js:je))
            CASE DEFAULT
               WRITE(6,*)'Uknown search_type',TRIM(search_type)
               CALL abort
          END SELECT
       ENDDO
    ENDDO

 CASE(2)

    !
    ! Bi quadratic, but not going out of bounds
    ! (i.e., extrapolating) if ldemand_inside=F
    !

!$omp parallel do private(i,j,k,l,km,kp,lm,lp)
    DO j=1,olat
       DO i=1,olon

          k = max(1+iex,min(ii_2(i,j),ilon-iex))
          l = max(1+iex,min(jj_2(i,j),ilat-iex))
          km = max(k-1,1+iex)
          kp = min(k+1,ilon-iex)
          lm = max(l-1,1+iex)
          lp = min(l+1,ilat-iex)

          ofld(i,j) = w2(1,i,j)*ifld(km,lm) +       &
                      w2(2,i,j)*ifld(k ,lm) +       &
                      w2(3,i,j)*ifld(kp,lm) +       &
                      w2(4,i,j)*ifld(km,l ) +       &
                      w2(5,i,j)*ifld(k ,l ) +       &
                      w2(6,i,j)*ifld(kp,l ) +       &
                      w2(7,i,j)*ifld(km,lp) +       &
                      w2(8,i,j)*ifld(k ,lp) +       &
                      w2(9,i,j)*ifld(kp,lp)
 
       ENDDO
    ENDDO
!$omp end parallel do

 CASE(3)

    !
    ! Bi cubic, but not going out of bounds
    ! (i.e., extrapolating) if ldemand_inside=F
    !

!$omp parallel do private(i,j,k,l,km,kp,kp2,lm,lp,lp2)
    DO j=1,olat
       DO i=1,olon

          k = max(1+iex,min(ii_3(i,j),ilon-iex))
          l = max(1+iex,min(jj_3(i,j),ilat-iex))
          km = max(k-1,1+iex)
          kp = min(k+1,ilon-iex)
          kp2 = min(k+2,ilon-iex)
          lm = max(l-1,1+iex)
          lp = min(l+1,ilat-iex)
          lp2 = min(l+2,ilat-iex)

          ofld(i,j) = w3(1,i,j)*ifld(km ,lm ) +       &
                      w3(2,i,j)*ifld(k  ,lm ) +       &
                      w3(3,i,j)*ifld(kp ,lm ) +       &
                      w3(4,i,j)*ifld(kp2,lm ) +       &
                      w3(5,i,j)*ifld(km ,l  ) +       &
                      w3(6,i,j)*ifld(k  ,l  ) +       &
                      w3(7,i,j)*ifld(kp ,l  ) +       &
                      w3(8,i,j)*ifld(kp2,l  ) +       &
                      w3(9,i,j)*ifld(km ,lp ) +       &
                     w3(10,i,j)*ifld(k  ,lp ) +       &
                     w3(11,i,j)*ifld(kp ,lp ) +       &
                     w3(12,i,j)*ifld(kp2,lp ) +       &
                     w3(13,i,j)*ifld(km ,lp2) +       &
                     w3(14,i,j)*ifld(k  ,lp2) +       &
                     w3(15,i,j)*ifld(kp ,lp2) +       &
                     w3(16,i,j)*ifld(kp2,lp2)
 
       ENDDO
    ENDDO
!$omp end parallel do

 CASE DEFAULT

    WRITE(6,*)'Can not handle interpolation order ', order
    CALL abort
 
 END SELECT 

 RETURN
 END SUBROUTINE interpolate

 !
 !-----------------------------------------------------------
 !-----------------------------------------------------------
 !-----------------------------------------------------------
 !

 SUBROUTINE resample(ingeo,outgeo,         &
                     infld,outfld,mask)

 !
 ! Resample an input field to an arbitrary resolution
 !
 ! Ulf Andrae, SMHI, 2007
 !

 USE typez, ONLY : geometry
 USE namelist_control, ONLY : lupscale_type,printlev

 IMPLICIT NONE

 ! Input 

 TYPE(geometry), INTENT(   IN) :: ingeo,outgeo
 REAL(KIND=jprb),           INTENT(   IN) ::  infld(ingeo%nlon,ingeo%nlat)
 REAL(KIND=jprb),           INTENT(  OUT) :: outfld(outgeo%nlon,outgeo%nlat)
 LOGICAL, OPTIONAL,         INTENT(   IN) ::   mask(ingeo%nlon,ingeo%nlat)

 ! Local

 INTEGER(KIND=jpim) :: i,j,l,m

 REAL(KIND=jprb)    :: insize,outsize

 INTEGER(KIND=jpim), ALLOCATABLE :: itmp(:,:)
 REAL(KIND=jprb),    ALLOCATABLE :: rtmp(:,:)
 LOGICAL, ALLOCATABLE :: ltmp(:,:)
 LOGICAL :: lmask(ingeo%nlon,ingeo%nlat)
 CHARACTER(LEN=6)   :: upscale_type = 'MEAN' ! Default to original behaviour

 !--------------------------------------------------------------------------

 IF (PRESENT(mask)) THEN
  lmask = mask
 ELSE
  lmask = .TRUE.
 ENDIF

 ALLOCATE(itmp(outgeo%nlon,outgeo%nlat),         &
          rtmp(outgeo%nlon,outgeo%nlat),         &
          ltmp(outgeo%nlon,outgeo%nlat))

  insize =  ingeo%dlat
 outsize = outgeo%dlat

 inside => inside_0

 IF (  insize < 5._jprb )  insize =  insize * 110000
 IF ( outsize < 5._jprb ) outsize = outsize * 110000

 IF ( insize > outsize ) THEN

    !
    ! Input grid is coarser than output grid
    ! i.e. we are making an interpolation
    !

    itmp = 0
    ltmp = .TRUE.
       
    DO j=1,outgeo%nlat
       DO i=1,outgeo%nlon

          l=ii_0(i,j)
          m=jj_0(i,j)

          IF ( .NOT. inside(i,j) ) CYCLE
          IF (PRESENT(mask)) THEN
            IF ( .NOT.   mask(i,j) ) CYCLE
          ENDIF
          
          IF ( ltmp(i,j)) THEN
             rtmp(i,j) = infld(l,m)
             itmp(i,j) = 1
             ltmp(i,j) = .FALSE.
          ELSE
             rtmp(i,j) = rtmp(i,j) + infld(l,m)
             itmp(i,j) = itmp(i,j) + 1
          ENDIF

       ENDDO
    ENDDO
    
    WHERE(itmp > 0 )
       outfld(:,:) = rtmp/FLOAT(itmp)
    ELSEWHERE
       outfld(:,:) = missing_data
    ENDWHERE

 ELSE

    !
    ! Output grid is coarser than input grid
    ! i.e. we are making an average
    !

    IF(lupscale_type /= '#') THEN
      upscale_type = lupscale_type
      IF ( printlev > 1 ) write(6,*)'Upscaling with upscale_type ',upscale_type
    ENDIF

    itmp = 0
    ltmp = .TRUE.
       
    DO j=1,ingeo%nlat
       DO i=1,ingeo%nlon

          l=ii_0(i,j)
          m=jj_0(i,j)

          IF ( .NOT. inside(i,j) ) CYCLE
          IF (PRESENT(mask)) THEN
            IF ( .NOT.   mask(i,j) ) CYCLE
          ENDIF
          
          IF ( ltmp(l,m)) THEN
             rtmp(l,m) = infld(i,j)
             itmp(l,m) = 1
             ltmp(l,m) = .FALSE.
          ELSE
            SELECT CASE(upscale_type)
             CASE('MAX')
               rtmp(l,m) = MAX(rtmp(l,m), infld(i,j))
             CASE('MIN')
               rtmp(l,m) = MIN(rtmp(l,m), infld(i,j))
             CASE('MEAN')
               rtmp(l,m) = rtmp(l,m) + infld(i,j)
               itmp(l,m) = itmp(l,m) + 1
             CASE DEFAULT
               WRITE(6,*)'Can not handle lupscale_type in resample ',upscale_type
               CALL abort
            END SELECT
          ENDIF

       ENDDO
    ENDDO
    
    WHERE(itmp > 0 )
       ! itmp > 1 only for upscale_type == MEAN.  Otherwise, outfld = rtmp
       outfld(:,:) = rtmp/FLOAT(itmp)
    ELSEWHERE
       outfld(:,:) = missing_data
    ENDWHERE

 ENDIF

 DEALLOCATE(itmp,rtmp,ltmp)

 RETURN

 END SUBROUTINE resample

 !
 !---------------------------------------------------
 !---------------------------------------------------
 !---------------------------------------------------
 !

 SUBROUTINE find_mrgp(ingeo,outgeo,scan_radius,     &
                      mod_hgt,obs_hgt)

  !
  ! Method to find the 'most representative gridpoint'
  ! Nearest gridpoint is assumed to be found in setup_interpol
  ! and setup_weights
  !
  ! Available norms :
  !
  ! 1. Minimum vertical difference
  ! 
  ! Ulf Andrae, 2008, SMHI
  !

  IMPLICIT NONE

  ! Input

  TYPE(geometry), INTENT(IN) :: ingeo,outgeo

  INTEGER(KIND=jpim),        INTENT(IN) :: scan_radius
  
  REAL(KIND=jprb),           INTENT(IN) :: mod_hgt( ingeo%nlon, ingeo%nlat),  &
                                obs_hgt(outgeo%nlon,outgeo%nlat)

  ! Local

  INTEGER(KIND=jpim) :: i,j,minpos(2),     &
             istart,istop,          &
             jstart,jstop

  !------------------------------------------------------------------

  IF (.NOT. ALLOCATED(mrgp_ii)) ALLOCATE(mrgp_ii(outgeo%nlon,outgeo%nlat))
  IF (.NOT. ALLOCATED(mrgp_jj)) ALLOCATE(mrgp_jj(outgeo%nlon,outgeo%nlat))

  mrgp_ii = -1
  mrgp_jj = -1

  ! Point inside to the nearest gridpoint mask
  inside => inside_0

  !
  ! For each observation point, search for the minimum vertical
  ! difference in the neighbourhood
  !

  DO j=1,outgeo%nlat
  DO i=1,outgeo%nlon

      IF (.NOT. inside(i,j)) CYCLE

      istart = MAX(1         ,ii_0(i,j)-scan_radius)
      istop  = MIN(ingeo%nlon,ii_0(i,j)+scan_radius)
      jstart = MAX(1         ,jj_0(i,j)-scan_radius)
      jstop  = MIN(ingeo%nlat,jj_0(i,j)+scan_radius)

      minpos = MINLOC(ABS(mod_hgt(istart:istop,jstart:jstop)-obs_hgt(i,j)))

      mrgp_ii(i,j) = minpos(1) + istart - 1 
      mrgp_jj(i,j) = minpos(2) + jstart - 1

  ENDDO 
  ENDDO 

  done_weights(-1) = .TRUE.

  RETURN

 END SUBROUTINE find_mrgp

 !
 !---------------------------------------------------
 !---------------------------------------------------
 !---------------------------------------------------
 !

 SUBROUTINE grid2latlon(geo,lat,lon)

 USE rotations, ONLY : regpol, regrot, reglambert2, rtmercator

 IMPLICIT NONE

 TYPE(geometry), INTENT(IN) :: geo
 REAL(KIND=jprb), INTENT(INOUT) :: lat(geo%nlon,geo%nlat),lon(geo%nlon,geo%nlat)
 

 REAL(KIND=jprb) :: x0,y0,rtmlat,rtmlon
 REAL(KIND=jprb) :: rat(geo%nlon,geo%nlat),ron(geo%nlon,geo%nlat)

 INTEGER(KIND=jpim) :: i,j

 ! ------------------------------------
 ! Transform model geometry to lat,lon
 ! ------------------------------------

 SELECT CASE(geo%gridtype)

 CASE('regular_ll')

    !
    ! Pure Lat/Lon grid
    !

    DO j=1,geo%nlat
       DO i=1,geo%nlon
          lat(i,j) = geo%south + geo%dlat * (j - 1)
          lon(i,j) = geo%west  + geo%dlon * (i - 1)
       ENDDO
    ENDDO

 CASE('lambert')

    !
    ! Lambert Conformal, secant or tangent, 
    !

    CALL reglambert2(geo%west,geo%south,           &
                     x0,y0,                              &
                     geo%projlon,geo%projlat,      &
                     geo%projlat2,1)

    DO j=1,geo%nlat
       DO i=1,geo%nlon
          rat(i,j) = y0 + (j-1)*geo%dlat
          ron(i,j) = x0 + (i-1)*geo%dlon
       ENDDO
    ENDDO
    
    
    CALL reglambert2(lon,lat,ron,rat,                    &
                     geo%nlon,geo%nlat,            &
                     geo%projlon,geo%projlat,      &
                     geo%projlat2,-1)

 CASE('polar_stereographic')

    !
    ! Polar stereographic
    !

    DO j=1,geo%nlat
       DO i=1,geo%nlon
          rat(i,j) = j
          ron(i,j) = i
       ENDDO
    ENDDO

    CALL regpol(.TRUE.,lon,lat,ron,rat,                  &
               geo%nlon,geo%nlat,                  &
               geo%dlon,geo%south,geo%west,     &
               geo%projlat,geo%projlon)

 CASE('rotated_ll')

    ! Rotated Lat/Lon grid

    DO j=1,geo%nlat
       DO i=1,geo%nlon
          rat(i,j) = geo%south + geo%dlat * (j - 1)
          ron(i,j) = geo%west  + geo%dlon * (i - 1)
       ENDDO
    ENDDO

    CALL regrot(lon,lat,ron,rat,          &
                geo%nlon,geo%nlat,  &
                geo%nlon,geo%nlat,  &
                geo%polon,geo%polat,-1)

 CASE('rotated_mercator','mercator')

    ! ( Rotated Tilted ) Mercator
    IF ( geo%gridtype == 'rotated_mercator' ) THEN
      rtmlat = geo%latc
      rtmlon = geo%projlon
    ELSE
      rtmlat = 0.0_jprb
      rtmlon = 0.0_jprb
    ENDIF

    CALL rtmercator(geo%west,geo%south,   &
                    x0,y0,                      &
                    geo%lonc,                &
                    rtmlat,rtmlon,              &
                    1)

    DO j = 1,geo%nlat
       DO i = 1, geo%nlon
          rat(i,j) = y0 + (j-1)*geo%dlat
          ron(i,j) = x0 + (i-1)*geo%dlon
       ENDDO
    ENDDO
    
    CALL rtmercator(lon,lat,ron,rat,            &
                    geo%nlon,geo%nlat,    &
                    geo%lonc,                &
                    rtmlat,rtmlon,              &
                    -1)

 CASE DEFAULT

       WRITE(6,*)'Can not handle projection in setup_interpol ',geo%gridtype
       CALL abort

 END SELECT

 ! Make sure lon is inside [-180.,180.]

 WHERE(lon <-180._jprb) lon = lon + 360._jprb
 WHERE(lon > 180._jprb) lon = lon - 360._jprb

 IF ( int_print > 0 ) WRITE(6,*)'From model geometry to latlon ',geo%gridtype

 END SUBROUTINE grid2latlon

 !
 !---------------------------------------------------
 !---------------------------------------------------
 !---------------------------------------------------
 !



END MODULE interpol
