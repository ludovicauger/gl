SUBROUTINE set_cadre(geo,key,gid)

  USE glkind,           ONLY : jpim,jprb,jprd
  USE typez,            ONLY : grib_api_key,geometry
  USE cadre,            ONLY : icad1,icad3,icad6,icad7,icad8, &
                               zcad2,zcad4,zcad5,saved_zcad4
  USE konstants,        ONLY : pi,refpres,radi
  USE grib_api_list,    ONLY : glist
  USE glspectral,       ONLY : do_spectral,setup_spectral,fspecini, &
                               fspecfin,reorder_spectral
  USE rotations,        ONLY : reglambert2, rtmercator

  IMPLICIT NONE

  ! Input 
  TYPE(geometry),      INTENT(IN) :: geo
  TYPE(grib_api_key ), INTENT(IN) :: key
  INTEGER(KIND=jpim),  INTENT(IN) :: gid

  ! Local
  INTEGER(KIND=jpim) :: endstep_h,endstep_s

  REAL(KIND=jprb) :: ii,jj
  REAL(KIND=jprb) :: wx,wy,lonc,latc,wxi,wyi
  REAL(KIND=jprb) :: rtmlon,rtmlat

  !
  ! ---------------------------------------------------
  ! 

  CALL print_geo(geo)

  !
  ! Consistency checks
  !

  ! Cadre 1 Dimensions

  IF (.NOT. ALLOCATED(icad1)) ALLOCATE(icad1(5))

  icad1(1) = geo%truncy   !Truncation along y
  icad1(2) = geo%nlat
  icad1(3) = geo%nlon
  icad1(4) = geo%nlev
  icad1(5) = -geo%truncx  ! Truncation along x

  ! Frank Schmidt

  IF (.NOT. ALLOCATED(zcad2)) ALLOCATE(zcad2(4))
  zcad2 = 0._jprd  

  ! Redpoinpol

  IF (ALLOCATED(icad3)) DEALLOCATE(icad3)
  ALLOCATE(icad3(12+2*geo%truncy))

  icad3 = 0

  icad3(1) = 10
  icad3(2) = geo%cie
  icad3(3) = 1
  icad3(4) = geo%nlon-geo%nlon_e
  icad3(5) = 1
  icad3(6) = geo%nlat-geo%nlat_e
  icad3(7) = geo%nlon_i
  icad3(8) = geo%nlat_i

  icad3( 9) = geo%truncy
  icad3(10) = geo%truncx

  IF (do_spectral) CALL setup_spectral(geo)
  CALL reorder_spectral

  icad3(11:12+2*geo%truncy-1:2) = fspecini
  icad3(12:12+2*geo%truncy  :2) = fspecfin

  ! Sinlatitude

  IF ( ALLOCATED(saved_zcad4) ) THEN

     IF (.NOT. ALLOCATED(zcad4)) ALLOCATE(zcad4(UBOUND(saved_zcad4,1)))
     zcad4 = saved_zcad4
     DEALLOCATE(saved_zcad4)
     WRITE(6,*)'Used dimension from input climate file'
  
  ELSE

     IF (.NOT. ALLOCATED(zcad4)) ALLOCATE(zcad4(18))

     zcad4 = 0._jprd

     SELECT CASE(geo%gridtype)

     CASE('MUSC')

         icad3(1)  =  0
         zcad4(01) = -1._jprd
         zcad4(02) = 0._jprd
         zcad4(04) = geo%projlat * radi
         lonc = geo%lonc
         latc = geo%latc
         
     CASE('lambert')

         ! Find upper right corner

         CALL reglambert2(geo%west,geo%south,       &
            wx,wy,                                  &
            geo%projlon,                            &
            geo%projlat,                            &
            geo%projlat2,                           &
            1)

         wxi = wx + (geo%nlon - geo%nlon_e -1) * geo%dlon
         wyi = wy + (geo%nlat - geo%nlat_e -1) * geo%dlat
      
         CALL reglambert2(geo%east,geo%north,       &
            wxi,wyi,                                &
            geo%projlon,                            &
            geo%projlat,                            &
            geo%projlat2,                           &
            -1)

         ii = CEILING((geo%nlon-geo%nlon_e) / 2._jprb)
         jj = CEILING((geo%nlat-geo%nlat_e) / 2._jprb)

         wxi = wx + (ii-1) * geo%dlon
         wyi = wy + (jj-1) * geo%dlat

         CALL reglambert2(lonc,latc,        &
            wxi,wyi,                        &
            geo%projlon,                    &
            geo%projlat,                    &
            geo%projlat2,                   &
            -1)

         zcad4(01) = -1._jprd
         zcad4(02) = SIN( geo%projlat * radi )
         zcad4(04) = geo%projlat * radi

     CASE('rotated_mercator','mercator')

         IF ( geo%gridtype == 'rotated_mercator' ) THEN
            rtmlat = geo%latc
            rtmlon = geo%projlon
         ELSE
            rtmlat = 0.0_jprb
            rtmlon = 0.0_jprb
         ENDIF

         CALL rtmercator(geo%west,geo%south,        &
            wx,wy,                                  &
            geo%lonc,                               &
            rtmlat,                                 &
            rtmlon,                                 &
            1)

         wxi = wx + (geo%nlon - geo%nlon_e -1) * geo%dlon
         wyi = wy + (geo%nlat - geo%nlat_e -1) * geo%dlat

         CALL rtmercator(geo%east,geo%north,        &
            wxi,wyi,                                &
            geo%lonc,                               &
            rtmlat,                                 &
            rtmlon,                                 &
            -1)

         lonc = geo%lonc
         latc = geo%latc

         IF ( geo%gridtype == 'rotated_mercator' ) THEN
           zcad4(01) = -2._jprd
         ELSE
           zcad4(01) = -1._jprd
         ENDIF
         zcad4(02) = 0._jprd
         zcad4(04) = 0._jprd

     CASE DEFAULT

        ! Abort if projection not recognized
        WRITE(6,*)'Can not handle projection in set_cadre ',geo%gridtype
        CALL abort

     END SELECT

     zcad4(03) = geo%projlon * radi
     zcad4(05) = lonc * radi 
     zcad4(06) = latc * radi
     zcad4(07) = geo%dlon
     zcad4(08) = geo%dlat
     zcad4(09) = geo%nlon * geo%dlon
     zcad4(10) = geo%nlat * geo%dlat
     zcad4(11) = 2._jprd* pi / geo%dlon / REAL(geo%nlon)
     zcad4(12) = 2._jprd* pi / geo%dlat / REAL(geo%nlat)
     zcad4(13) = geo%west  * radi
     zcad4(14) = geo%south * radi
     zcad4(15) = geo%east  * radi
     zcad4(16) = geo%north * radi

  ENDIF

  ! Focohybrid

  IF (ALLOCATED(zcad5)) DEALLOCATE(zcad5)
  ALLOCATE(zcad5(1+2*(geo%nlev+1)))

  IF ( geo%nlev > 0                 .AND.               &
      (.NOT. ASSOCIATED(glist(gid)%ahalf) .OR.          &
       .NOT. ASSOCIATED(glist(gid)%ahalf))     ) THEN
     IF ( geo%nlev == 1 ) THEN
       ALLOCATE(glist(gid)%ahalf(1), &
                glist(gid)%bhalf(1))
       glist(gid)%ahalf = 0._jprd
       glist(gid)%bhalf = 0._jprd
     ELSE
       WRITE(6,*)'Please allocate ahalf and bhalf'
       CALL abort
     ENDIF
  ENDIF

  !
  ! I had problems with small values
  !

  WHERE(ABS(glist(gid)%ahalf) < 1.e-7_jprb ) glist(gid)%ahalf = 0._jprb
  WHERE(ABS(glist(gid)%bhalf) < 1.e-7_jprb ) glist(gid)%bhalf = 0._jprb

  zcad5(1)                      = refpres
  zcad5(2:geo%nlev+2)           = glist(gid)%ahalf(:) / refpres
  zcad5(geo%nlev+3:size(zcad5)) = glist(gid)%bhalf(:)

  !
  ! Ensure all A and B are >= 0.
  !

  WHERE ( zcad5 < 0._jprd ) zcad5 = 0._jprd

  ! Description
  IF (.NOT. ALLOCATED(icad6)) ALLOCATE(icad6(1))
  icad6(1) = 1

  ! Date/time

  SELECT CASE(key%stepunits)
   CASE('s')
    endstep_h = 0
    endstep_s = key%endstep
   CASE('m')
    endstep_h = CEILING(key%endstep/60._jprb)
    endstep_s = key%endstep * 60
   CASE('h','#')
    endstep_h = key%endstep
    endstep_s = key%endstep * 3600
   CASE DEFAULT
    WRITE(6,*)'No handle for key%stepunits:',key%stepunits
    CALL abort
  END SELECT

  IF (.NOT. ALLOCATED(icad7)) ALLOCATE(icad7(11))
  icad7=(/key%date/10000,MOD(key%date,10000)/100,  &
          MOD(key%date,100),key%time/10000,MOD(key%time,10000), &
          1,endstep_h,0,10,0,0/)

       WRITE(6,*) 1,'Ext date indicator  :',icad8(1)
       WRITE(6,*) 2,'Reserved            :',icad8(2)
       WRITE(6,*) 3,'Seconds of the day  :',icad8(3)
       WRITE(6,*) 4,'S since model start :',icad8(4)
       WRITE(6,*) 5,'S of event 1        :',icad8(5)
       WRITE(6,*) 6,'S of event 2        :',icad8(6)
       WRITE(6,*) 7,'Time-step           :',icad8(7)
       WRITE(6,*) 8,'Prec 0/1/2=h/m/s    :',icad8(8)
       WRITE(6,*) 9,'Reserved            :',icad8(9)
       WRITE(6,*)10,'Reserved            :',icad8(10)
       WRITE(6,*)11,'Reserved            :',icad8(11)

  IF (.NOT. ALLOCATED(icad8)) ALLOCATE(icad8(11))
  icad8=(/1,0, &
          INT(key%time/10000)*3600 + &
          INT(MOD(key%time,10000)/100)*60 + &
          MOD(key%time,100), &
          endstep_s,0,0,1,2,0,0,0/)
  RETURN

END SUBROUTINE set_cadre
