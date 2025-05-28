SUBROUTINE get_cadre(geo,key)

  USE glkind,           ONLY : jpim,jprb,jprd,jpib
  USE typez,            ONLY : geometry,grib_api_key
  USE cadre,            ONLY : lfainfo,icad1,icad3,icad7,icad8,zcad4
  USE konstants,        ONLY : radi
  USE namelist_control, ONLY : printlev
  USE rotations,        ONLY : regpol, reglambert2, rtmercator

  IMPLICIT NONE

  ! Input
  TYPE(geometry),      INTENT(INOUT) :: geo
  TYPE(grib_api_key ), INTENT(INOUT) :: key

  ! Local
  INTEGER(KIND=jpim) :: i,seconds
  INTEGER(KIND=jpim) :: endstep = 0

  REAL(KIND=jprb) :: wx,wy,rtmlat,rtmlon

  CHARACTER(LEN=10) :: stepunits = '#'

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

     IF ( ABS(zcad4(15)-zcad4(16)) < 1.e-3_jprd .AND.      &
             (zcad4(15) > 0.0_jprd .OR. zcad4(16) > 0.0_jprd )) THEN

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

        IF ( ABS(zcad4(10)+9._jprd) < 1.e-6_jprd ) THEN
          geo%gridtype = 'regular_ll'
          geo%dlon     = zcad4(15) / radi
          geo%dlat     = zcad4(16) / radi
          geo%lonc     = (geo%west + geo%east ) / 2._jprb
          geo%latc     = (geo%north + geo%south ) / 2._jprb
          geo%polon    =   0.0_jprb
          geo%polat    = -90.0_jprb
        ELSEIF ( ABS(zcad4(10)) < 1.e-6_jprd ) THEN
          geo%gridtype = 'mercator'
        ELSEIF ( ABS(zcad4(10)-1._jprd) < 1.e-6_jprd ) THEN
          geo%gridtype = 'polar_stereographic'
        ELSEIF ( zcad4(10) > 0._jprd .AND.  zcad4(2) < 1._jprd ) THEN
          geo%gridtype = 'lambert'
          geo%gridtype_output = 'lambert_lam'
        ELSE
          WRITE(6,*)'This case not considered in get_cadre'
          CALL abort
        ENDIF


      ELSEIF ( ALL(ABS(zcad4(13:16)) < 1.e-3_jprd ) ) THEN
        ! CY43T2 SURFEX FA file style

        IF ( ABS(zcad4(1)+2._jprd) < 1.e-6_jprd) THEN
          geo%gridtype = 'rotated_mercator'
        ELSEIF ( ABS(zcad4(2)) < 1.e-6_jprd ) THEN
          geo%gridtype = 'mercator'
        ELSEIF ( ABS(zcad4(2)-1._jprd) < 1.e-6_jprd ) THEN
          geo%gridtype = 'polar_stereographic'
        ELSEIF ( zcad4(2) > 0._jprd .AND. zcad4(2) < 1._jprd ) THEN
          geo%gridtype = 'lambert'
          geo%gridtype_output = 'lambert_lam'
        ELSE
          WRITE(6,*)'This case not considered in get_cadre'
          CALL abort
        ENDIF

        geo%projlon  = zcad4(03) / radi
        geo%projlat  = zcad4(04) / radi
        geo%projlat2 = zcad4(04) / radi
        geo%lonc     = zcad4(05) / radi
        geo%latc     = zcad4(06) / radi
        geo%dlat     = zcad4(07)
        geo%dlon     = zcad4(08)

        CALL check_geo(geo)

      ELSEIF ( ABS(zcad4(07)-zcad4(08)) < 1.e-2_jprd) THEN

        ! New file format

        IF ( ABS(zcad4(1)+2._jprd) < 1.e-6_jprd)  THEN
          geo%gridtype = 'rotated_mercator'
        ELSEIF ( ABS(zcad4(2)) < 1.e-6_jprd ) THEN
          geo%gridtype = 'mercator'
        ELSEIF ( ABS(zcad4(2)-1._jprd) < 1.e-6_jprd ) THEN
          geo%gridtype = 'polar_stereographic'
        ELSEIF ( zcad4(2) > 0._jprd .AND. zcad4(2) < 1._jprd ) THEN
          geo%gridtype = 'lambert'
          geo%gridtype_output = 'lambert_lam'
        ELSE
          WRITE(6,*)'This case not considered in get_cadre'
          CALL abort
        ENDIF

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

     SELECT CASE(geo%gridtype)

     CASE('regular_ll')
        ! No E-zone in this case, hence no action
     CASE('MUSC')
        WRITE(6,*)'No projection, MUSC'
     CASE('lambert')


       CALL reglambert2(geo%west,geo%south,   &
          wx,wy,                              &
          geo%projlon,                        &
          geo%projlat,                        &
          geo%projlat2,                       &
          1)
    
       wx = wx + (geo%nlon - 1 ) * geo%dlon
       wy = wy + (geo%nlat - 1 ) * geo%dlat

       CALL reglambert2(geo%east,geo%north,   &
          wx,wy,                              &
          geo%projlon,                        &
          geo%projlat,                        &
          geo%projlat2,                       &
          -1)

     CASE('polar_stereographic')

       wx = geo%nlon
       wy = geo%nlat

       CALL regpol(.TRUE.,geo%east,geo%north,      &
                   wx,wy,                          &
                   geo%dlon,geo%south,geo%west,    &
                   geo%projlat,geo%projlon)

     CASE('rotated_mercator','mercator')

       IF ( geo%gridtype == 'rotated_mercator' ) THEN
         rtmlat = geo%latc
         rtmlon = geo%projlon
       ELSE
         rtmlat = 0.0_jprb
         rtmlon = 0.0_jprb
       ENDIF

       CALL rtmercator(geo%west,geo%south,       &
          wx,wy,                                 &
          geo%lonc,                              &
          rtmlat,                                &
          rtmlon,                                &
          1)

         wx = wx + (geo%nlon - 1 ) * geo%dlon
         wy = wy + (geo%nlat - 1 ) * geo%dlat

       CALL rtmercator(geo%east,geo%north,        &
         wx,wy,                                   &
         geo%lonc,                                &
         rtmlat,                                  &
         rtmlon,                                  &
         -1)

     CASE DEFAULT
    
        WRITE(6,*)'Cannot handle this projection in get_cadre ',geo%gridtype

     END SELECT

  ELSE
     WRITE(6,*)'Sinlatitude not set'
  ENDIF

  ! HARMONIE runs arakawa A
  geo%arakawa = 'A'

  ! Description

  IF (ALLOCATED(icad7)) THEN

   IF ( lfainfo ) THEN
     WRITE(6,*)'icad7'
     WRITE(6,*) 1,'Year                :',icad7(1)
     WRITE(6,*) 2,'Month               :',icad7(2)
     WRITE(6,*) 3,'Day                 :',icad7(3)
     WRITE(6,*) 4,'Hour                :',icad7(4)
     WRITE(6,*) 5,'Minute              :',icad7(5)
     WRITE(6,*) 6,'Term unit 1/2=h/day :',icad7(6)
     WRITE(6,*) 7,'FC term in h/day    :',icad7(7)
     WRITE(6,*) 8,'                    :',icad7(8)
     WRITE(6,*) 9,'1=init an,10=fc     :',icad7(9)
     WRITE(6,*)10,'Average             :',icad7(10)
     WRITE(6,*)11,'Accumulation        :',icad7(11)
     
     IF ( ALLOCATED(icad8))THEN
       WRITE(6,*)'icad8'
       WRITE(6,*) 1,12,'Ext date indicator  :',icad8(1)
       WRITE(6,*) 2,13,'Reserved            :',icad8(2)
       WRITE(6,*) 3,14,'Seconds of the day  :',icad8(3)
       WRITE(6,*) 4,15,'S since model start :',icad8(4)
       WRITE(6,*) 5,16,'S of event 1        :',icad8(5)
       WRITE(6,*) 6,17,'S of event 2        :',icad8(6)
       WRITE(6,*) 7,18,'Time-step           :',icad8(7)
       WRITE(6,*) 8,19,'Prec 0/1/2=h/m/s    :',icad8(8)
       WRITE(6,*) 9,20,'Reserved            :',icad8(9)
       WRITE(6,*)10,21,'Reserved            :',icad8(10)
       WRITE(6,*)11,22,'Reserved            :',icad8(11)
     ENDIF
   ENDIF

   IF ( ALLOCATED(icad8))THEN

     ! Check the extended date array

     ! Time resolution may not be coded correctly
     IF ( MOD(icad8(4),60) /= 0 .OR. &
          MOD(icad8(3),60) /= 0 ) THEN
          ! We need to worry about seconds
          icad8(8) = 2
     ELSEIF ( MOD(INT(icad8(4)/60),60) /= 0 .OR. &
              MOD(INT(icad8(3)/60),60) /= 0 ) THEN
          ! We need to worry about minutes
          icad8(8) = 1
     ENDIF

     SELECT CASE (icad8(8))
      CASE(0)
       stepunits='h'
       endstep = icad7(7)
      CASE(1)
       stepunits='m'
       endstep = icad8(4)/60_JPIB
      CASE(2)
       stepunits='s'
       endstep = icad8(4)
      CASE DEFAULT
       WRITE(6,*)'Cannot handle time precision',icad8(8)
       CALL ABORT
     END SELECT 
     seconds = MOD(icad8(3),60_jpib)

   ELSE
     stepunits='h'
     endstep = icad7(7)
     seconds = 0
   ENDIF
    
   key = grib_api_key('#','#','#','#','#','#',  &
                      stepunits, &
                      0,0,0,0,                  &
                      icad7(1)*10000+icad7(2)*100+icad7(3), &
                      icad7(4)*10000+icad7(5)*100+seconds, &
                      0,endstep,0,0,0,0,0,-1,0,-1,    &
                      -1,0,-1,0,-1, &
                      0._jprb,0._jprb,0._jprb,0._jprb,.TRUE.,.FALSE.)
  ELSE
   key = grib_api_key('#','#','#','#','#','#','#', &
                      0,0,0,0,20130128,0,0,0,0,0,0,0,0,-1,0,-1, &
                      -1,0,-1,0,-1, &
                      0._jprb,0._jprb,0._jprb,0._jprb,.TRUE.,.FALSE.)
  ENDIF
  WRITE(6,*)'stepUnits:',stepunits

  RETURN

END SUBROUTINE get_cadre
