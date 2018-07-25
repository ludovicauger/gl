SUBROUTINE get_cadre(geo,key)

  USE glkind, ONLY: jpib,jpim,jprb
  USE typez 
  USE cadre 
  USE konstants 
  USE sections
  USE griblist, ONLY : glist
  USE namelist_control, ONLY : printlev,time_unit 

  IMPLICIT NONE

  ! Input
  TYPE(geometry), INTENT(INOUT) :: geo
  TYPE(gribkey ), INTENT(INOUT) :: key

  ! Local
  INTEGER(KIND=jpim) :: i,mn,mnff,hhff

  REAL(KIND=jprb) :: wx,wy,rtmlat,rtmlon
  ! ---------------------------------------------------

  !
  ! The expected FA projection is fixed at the moment
  !

  ! Cadre 1 Dimensions

  IF (ALLOCATED(icad1))  THEN

     IF ( lfainfo ) THEN
        WRITE(6,*)'icad1'
        DO i = 1,UBOUND(icad1,1)
           WRITE(6,*)i,icad1(i)
        ENDDO
     ENDIF

     geo%truncy  =  icad1(1)
     geo%nlat    =  icad1(2)
     geo%nlon    =  icad1(3)
     geo%nlev    =  icad1(4)
     geo%truncx  = -icad1(5)

  ELSE
     WRITE(6,*)'Cadre dimensions not set'
  ENDIF

  ! Cadre 2 Redpoinpol

  IF (ALLOCATED(icad3)) THEN
     IF ( lfainfo ) THEN
        WRITE(6,*)'icad3'
        DO i = 1,UBOUND(icad3,1)
           WRITE(6,*)i,icad3(i)
        ENDDO
     ENDIF

     geo%cie    = icad3(2)
     geo%nlon_e = geo%nlon - icad3(4)
     geo%nlat_e = geo%nlat - icad3(6)
     geo%nlon_i = icad3(7)
     geo%nlat_i = icad3(8)
  
  ELSE
     WRITE(6,*)'Redpoinpol not set'
  ENDIF

  ! Cadre 4 Sinlatitude

  IF (ALLOCATED(zcad4)) THEN
     IF ( lfainfo ) THEN
        WRITE(6,*)'zcad4'
        DO i = 1,UBOUND(zcad4,1)
           WRITE(6,*)i,zcad4(i)
        ENDDO
     ENDIF

     IF ( ABS(zcad4(15)-zcad4(16)) < 1.e-3_jprb .AND.      &
             (zcad4(15) > 0.0_jprb .OR. zcad4(16) > 0.0_jprb )) THEN

        ! Old file format

        geo%lonc     = zcad4(02) / radi
        geo%latc     = zcad4(03) / radi
        geo%west     = zcad4(04) / radi
        geo%south    = zcad4(05) / radi
        geo%east     = zcad4(06) / radi
        geo%north    = zcad4(07) / radi
        geo%projlon  = zcad4(08) / radi
        geo%projlat  = zcad4(09) / radi
        geo%projlat2 = zcad4(09) / radi
        geo%dlat     = zcad4(15)
        geo%dlon     = zcad4(16)

        IF ( ABS(geo%lonc) < 1.e-6_jprb .AND. &
             ABS(geo%latc) < 1.e-6_jprb .AND. &
             ABS(geo%projlon) > 1.e-6_jprb .AND. &
             ABS(geo%projlat) > 1.e-6_jprb          ) THEN

           !
           ! Very old cadre ( from Hungarian example )
           ! lonc,latc is not available so set it to lon0,lat0
           !

           geo%lonc = geo%projlon
           geo%latc = geo%projlat
 
        ENDIF

        IF ( ABS(zcad4(10)) < 1.e-6_jprb )                   geo%projection = 1   !  Mercator
        IF ( zcad4(10) > 0._jprb .AND.  zcad4(2) < 1._jprb ) geo%projection = 3   !  Lambert
        IF ( ABS(zcad4(10)-1._jprb) < 1.e-6_jprb )           geo%projection = 5   !  Polar stereographic


      ELSEIF ( ABS(zcad4(07)-zcad4(08)) < 1.e-2_jprb) THEN

        ! New file format

        IF ( ABS(zcad4(2)) < 1.e-6_jprb )                   geo%projection = 1   !  Mercator
        IF ( zcad4(2) > 0._jprb .AND.  zcad4(2) < 1._jprb ) geo%projection = 3   !  Lambert
        IF ( ABS(zcad4(2)-1._jprb) < 1.e-6_jprb )           geo%projection = 5   !  Polar stereographic
        IF ( ABS(zcad4(1)+2._jprb) < 1.e-6_jprb)            geo%projection = 11  !  Rotated Tilted Mercator 

        geo%projlon  = zcad4(03) / radi
        geo%projlat  = zcad4(04) / radi
        geo%projlat2 = zcad4(04) / radi
        geo%lonc     = zcad4(05) / radi
        geo%latc     = zcad4(06) / radi
        geo%dlat     = zcad4(07)
        geo%dlon     = zcad4(08)
        geo%west     = zcad4(13) / radi
        geo%south    = zcad4(14) / radi
        geo%east     = zcad4(15) / radi
        geo%north    = zcad4(16) / radi
     ELSE
        WRITE(6,*)'Can not handle this cadre in get_cadre'
        CALL abort
     ENDIF

     IF (geo%west >    180._jprb ) geo%west    = geo%west    - 360._jprb
     IF (geo%east >    180._jprb ) geo%east    = geo%east    - 360._jprb
     IF (geo%projlon > 180._jprb ) geo%projlon = geo%projlon - 360._jprb
     IF (geo%lonc >    180._jprb ) geo%lonc    = geo%lonc    - 360._jprb

     ! 
     ! In aladin the geographical boundaries defines only the C+I point. 
     ! Here we recalculate (east,north) to reflect the C+I+E point
     ! else we will have an inconsistency in adjust_area when
     ! converting to GRIB
     ! 

     SELECT CASE(geo%projection)

     CASE(3)

       CALL reglambert2(geo%west,geo%south,   &
          wx,wy,1,1,                          &
          geo%projlon,                        &
          geo%projlat,                        &
          geo%projlat2,                       &
          1)
    
       wx = wx + (geo%nlon - 1 ) * geo%dlon
       wy = wy + (geo%nlat - 1 ) * geo%dlat

       CALL reglambert2(geo%east,geo%north,   &
          wx,wy,1,1,                          &
          geo%projlon,                        &
          geo%projlat,                        &
          geo%projlat2,                       &
          -1)

     CASE(5)

       wx = geo%nlon
       wy = geo%nlat

       CALL regpol(.TRUE.,geo%east,geo%north,      &
                   wx,wy,1,1,                      &
                   geo%dlon,geo%south,geo%west,    &
                   geo%projlat,geo%projlon)

     CASE(1,11)

       IF ( geo%projection == 11 ) THEN
         rtmlat = geo%latc
         rtmlon = geo%projlon
       ELSE
         rtmlat = 0.0_jprb
         rtmlon = 0.0_jprb
       ENDIF


       CALL rtmercator(geo%west,geo%south,       &
          wx,wy,1,1,                             &
          geo%lonc,                              &
          rtmlat,                                &
          rtmlon,                                &
          1)
   
         wx = wx + (geo%nlon - 1 ) * geo%dlon
         wy = wy + (geo%nlat - 1 ) * geo%dlat


       CALL rtmercator(geo%east,geo%north,        &
         wx,wy,1,1,                               &
         geo%lonc,                                &
         rtmlat,                                  &
         rtmlon,                                  &
         -1)

     CASE DEFAULT
    
        WRITE(6,*)'Cannot handle this projection in get_cadre ',geo%projection

     END SELECT

  ELSE
     WRITE(6,*)'Sinlatitude not set'
  ENDIF

  ! Focohybrid

  IF (ALLOCATED(zcad5).AND.geo%nlev > 2) THEN

     IF ( lfainfo ) THEN
        WRITE(6,*)'zcad5'
        DO i = 1,UBOUND(zcad5,1)
           WRITE(6,*)i,zcad5(i)
        ENDDO
     ENDIF

     IF (ASSOCIATED(glist%ahalf)) DEALLOCATE(glist%ahalf,glist%bhalf)
     IF (ASSOCIATED(glist%afull)) DEALLOCATE(glist%afull,glist%bfull)

     ALLOCATE(glist%ahalf(geo%nlev+1),glist%bhalf(geo%nlev+1))
     ALLOCATE(glist%afull(geo%nlev  ),glist%bfull(geo%nlev  ))

     refpres     = zcad5(1)
     glist%ahalf = zcad5(2:geo%nlev+2) * refpres
     glist%bhalf = zcad5(geo%nlev+3:size(zcad5))

     !
     ! Calculate full levels
     !

     DO i=geo%nlev,1,-1
        glist%afull(i) = 0.5_jprb * SUM(glist%ahalf(i:i+1))
        glist%bfull(i) = 0.5_jprb * SUM(glist%bhalf(i:i+1))
     ENDDO

     glist%afull = MAX(0._jprb,glist%afull)
     glist%bfull = MAX(0._jprb,glist%bfull)

  ELSE
     ALLOCATE(glist%ahalf(geo%nlev+1),glist%bhalf(geo%nlev+1))
     ALLOCATE(glist%afull(geo%nlev  ),glist%bfull(geo%nlev  ))
     glist%afull = 0._jprb
     glist%bfull = 1._jprb
     glist%ahalf = 0._jprb
     glist%bhalf = 1._jprb

     IF (printlev > 1 ) WRITE(6,*)'Focohybrid not set'
  ENDIF

  ! Description

  IF (ALLOCATED(icad7)) THEN
     IF ( lfainfo ) THEN
        WRITE(6,*)'icad7'
        DO i = 1,UBOUND(icad7,1)
           WRITE(6,*)i,icad7(i)
        ENDDO
     ENDIF
     mn   = 0
     mnff = 0
     hhff = icad7(7)
     IF (ALLOCATED(icad8)) THEN
       IF ( lfainfo ) THEN
        WRITE(6,*)'icad8'
        DO i = 1,UBOUND(icad8,1)
           WRITE(6,*)i,icad8(i)
        ENDDO
        CALL FLUSH(6)
       ENDIF
       mn   = MOD(icad8(3),3600)/60
       mnff = MOD(icad8(4),3600)/60
       hhff = icad8(4)/3600
     ENDIF
     IF ( mn /= 0 .OR. mnff /= 0 ) THEN
       IF ( time_unit == 1 ) THEN
         ! Try with 15 minutes output and fall back to 1 minute
         time_unit = 13
         IF ( MOD(mnff,unit_of_time(time_unit)) /= 0 ) THEN
           time_unit = 0
           IF ( MOD(mnff,unit_of_time(time_unit)) /= 0 ) THEN
            WRITE(6,*)'Cannot handle this output step with time_unit ',time_unit
            CALL abort
           ENDIF
         ENDIF
       ENDIF
       mnff = (hhff*60+mnff)/unit_of_time(time_unit)
     ELSE
       mnff = icad7(7)
     ENDIF
     key = gribkey(0,0,0,0,icad7(1),icad7(2),icad7(3),icad7(4),mn,mnff,0,0,0,0,0,0,&
                   -1,0._jprb,0._jprb,0._jprb,0._jprb,'#',.TRUE.,.FALSE.)
  ELSE
     key = gribkey(0,0,0,0,2000,01,01,00,00,00,0,0,0,0,0,0,                            &
                   -1,0._jprb,0._jprb,0._jprb,0._jprb,'#',.TRUE.,.FALSE.)
  ENDIF

  geo%arakawa = 'A'
 
  RETURN

END SUBROUTINE get_cadre
