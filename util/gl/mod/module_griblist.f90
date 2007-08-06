MODULE griblist

 !
 ! Subroutines and variables for grib ksec handling
 !

 USE types,       ONLY : gribkey,gribhead,geometry,init_geo
 USE sections
 USE fa_and_grib, ONLY : grib_text
 USE mars  

 IMPLICIT NONE

 SAVE

 INTEGER,PARAMETER :: maxkey = 25000

 TYPE (gribhead) :: glist
 SAVE glist

 LOGICAL :: lgribinfo    = .false.
 LOGICAL :: lgribprint   = .true.
 LOGICAL :: lmakemean    = .false.
 LOGICAL :: do_set_ksec  = .true.

 ! MARS specifics

 LOGICAL :: set_mars = .TRUE.

 INTEGER :: mclass   = 0
 INTEGER :: mtype    = 0
 INTEGER :: mstream  = 0

 CHARACTER(LEN=4) :: mexp =''

 CONTAINS

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE allocate_gribhead

    IMPLICIT NONE

    !------------------------------------------

    IF (glist%allocated) DEALLOCATE(glist%key)
    ALLOCATE(glist%key(maxkey))

    glist%key = gribkey(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0.,0.,0.,'#',.TRUE.)

    glist%nkey       = 0
    glist%allocated  = .true.
    glist%get_vlev   = .true.

    CALL init_geo(glist%geo)

    IF (ASSOCIATED(glist%ahalf)) DEALLOCATE(glist%ahalf)
    IF (ASSOCIATED(glist%bhalf)) DEALLOCATE(glist%bhalf)
    IF (ASSOCIATED(glist%afull)) DEALLOCATE(glist%afull)
    IF (ASSOCIATED(glist%bfull)) DEALLOCATE(glist%bfull)

    glist%geo%nlev = 0

    RETURN

 END SUBROUTINE allocate_gribhead

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE clear_gribhead

    IMPLICIT NONE

    IF (glist%allocated) DEALLOCATE(glist%key)
    IF (ASSOCIATED(glist%ahalf)) DEALLOCATE(glist%ahalf)
    IF (ASSOCIATED(glist%bhalf)) DEALLOCATE(glist%bhalf)
    IF (ASSOCIATED(glist%afull)) DEALLOCATE(glist%afull)
    IF (ASSOCIATED(glist%bfull)) DEALLOCATE(glist%bfull)

    glist%nkey       = 0
    glist%allocated  = .false.
    glist%geo%do_geo = .true.
    glist%get_vlev   = .true.

    glist%geo%nlev = 0

    RETURN

 END SUBROUTINE clear_gribhead

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE print_allkeys(k,n)

    IMPLICIT NONE

    INTEGER,       INTENT(IN) :: n
    TYPE(gribkey), INTENT(IN) :: k(n)

    INTEGER :: i

    CHARACTER(LEN=20) :: prefix = ' '

    
    WRITE(6,*)'Number of keys ',n

    DO i=1,n
       prefix = ' '
       IF (k(i)%name /= '#' ) prefix = k(i)%name//'>'
       CALL print_gribkey(prefix,k(i))
    ENDDO

    RETURN

 END SUBROUTINE print_allkeys

 !
 !------------------------------------------------
 !

 SUBROUTINE check_geo(geo)
 
    !
    ! Check consistency of geometry given in namelist
    !

    IMPLICIT NONE

    ! Input
    TYPE(geometry), INTENT(INOUT) :: geo

    ! Local
    REAL :: wx,wy
    !------------------------------------------------

    SELECT CASE(geo%projection)

    CASE(0,10)

       geo%north = ( geo%nlat - 1 ) * geo%dlat + geo%south
       geo%east  = ( geo%nlon - 1 ) * geo%dlon + geo%west
            
    CASE(3)

       IF ( ABS(geo%south) < 1.e-06 .AND.         &
            ABS(geo%west ) < 1.e-06       ) THEN 

          ! Find lower left corner
      
          CALL reglambert2(geo%east,geo%north,	&
               wx,wy,1,1,					&
               geo%projlon,				&
               geo%projlat,				&
               geo%projlat2,				&
               1)

          wx = wx - (geo%nlon - 1 ) * geo%dlon
          wy = wy - (geo%nlat - 1 ) * geo%dlat

          CALL reglambert2(geo%west,geo%south,	&
               wx,wy,1,1,					&
               geo%projlon,				&
               geo%projlat,				&
               geo%projlat2,				&
               -1)

       ELSEIF ( ABS(geo%north) < 1.e-06 .AND.         &
                ABS(geo%east ) < 1.e-06       ) THEN 

          ! Find upper right corner

          CALL reglambert2(geo%west,geo%south,	&
               wx,wy,1,1,					&
               geo%projlon,				&
               geo%projlat,				&
               geo%projlat2,				&
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat
      
          CALL reglambert2(geo%east,geo%north,	        &
              wx,wy,1,1,				&
              geo%projlon,				&
              geo%projlat,				&
              geo%projlat2,				&
              -1)

       ENDIF

    CASE(5)

       IF ( ABS(geo%north) < 1.e-06 .AND.         &
            ABS(geo%east ) < 1.e-06       ) THEN 

          wx = geo%nlon
          wy = geo%nlat

          CALL regpol(.TRUE.,geo%east,geo%north,   &
                   wx,wy,1,1,                   &
                   geo%dlon,geo%south,geo%west, &
                   geo%projlat,geo%projlon)
              
       ENDIF

    CASE DEFAULT

       WRITE(6,*)' No check implemented for projection ',geo%projection

    END SELECT

    RETURN
 END SUBROUTINE check_geo

 !
 !------------------------------------------------
 !

 SUBROUTINE fill_geo

    IMPLICIT NONE


    REAL :: wx,wy


    ! Set center and process

    glist%geo%center     = isec1( 2)
    glist%geo%subcenter  = isec1(22)
    glist%geo%process    = isec1( 3)

    SELECT CASE(isec2(1))

    CASE(0,10)

       ! Regular/rotated lat/lon

       glist%geo%projection = isec2( 1)
       glist%geo%nlon       = isec2( 2)
       glist%geo%nlat       = isec2( 3)
       IF (isec2(11) == 0 ) THEN 
          glist%geo%south      = FLOAT(isec2( 7))*.001
          glist%geo%north      = FLOAT(isec2( 4))*.001
          glist%geo%west       = FLOAT(isec2( 5))*.001
          glist%geo%east       = FLOAT(isec2( 8))*.001
       ELSE
          glist%geo%south      = FLOAT(isec2( 4))*.001
          glist%geo%north      = FLOAT(isec2( 7))*.001
          glist%geo%west       = FLOAT(isec2( 5))*.001
          glist%geo%east       = FLOAT(isec2( 8))*.001
       ENDIF
       glist%geo%dlon       = FLOAT(isec2( 9))*.001
       glist%geo%dlat       = FLOAT(isec2(10))*.001

       IF ( isec2(13) == 0 .AND. isec2(14) == 0 ) THEN
          glist%geo%polat = -90.
          glist%geo%polon =   0.
       ELSE
          glist%geo%polat = FLOAT(isec2(13))*.001
          glist%geo%polon = FLOAT(isec2(14))*.001
       ENDIF

    CASE(3)

       ! Lambert

       glist%geo%projection = isec2(1)
       glist%geo%nlon       = isec2(2)
       glist%geo%nlat       = isec2(3)
      
       glist%geo%projlon    = FLOAT(isec2( 7))*.001
       IF (glist%geo%projlon > 180. )           &
       glist%geo%projlon = glist%geo%projlon - 360.

       glist%geo%dlon       = FLOAT(isec2( 9))
       glist%geo%dlat       = FLOAT(isec2(10))

       glist%geo%projlat    = FLOAT(isec2(14))*.001
       glist%geo%projlat2   = FLOAT(isec2(15))*.001

       IF (isec2(11) == 0 ) THEN 

          ! Upper right corner is first gridpoint
          glist%geo%north      = FLOAT(isec2( 4))*.001
          glist%geo%east       = FLOAT(isec2( 5))*.001

          ! Find lower left corner
      
          CALL reglambert2(glist%geo%east,glist%geo%north,	&
               wx,wy,1,1,					&
               glist%geo%projlon,				&
               glist%geo%projlat,				&
               glist%geo%projlat2,				&
               1)

          wx = wx - (glist%geo%nlon - 1 ) * glist%geo%dlon
          wy = wy - (glist%geo%nlat - 1 ) * glist%geo%dlat

          CALL reglambert2(glist%geo%west,glist%geo%south,	&
               wx,wy,1,1,					&
               glist%geo%projlon,				&
               glist%geo%projlat,				&
               glist%geo%projlat2,				&
               -1)

       CALL print_geo(glist%geo)
       ELSE

          ! Lower left corner is first gridpoint
          glist%geo%south      = FLOAT(isec2( 4))*.001
          glist%geo%west       = FLOAT(isec2( 5))*.001

          ! Find upper right corner

          CALL reglambert2(glist%geo%west,glist%geo%south,	&
               wx,wy,1,1,					&
               glist%geo%projlon,				&
               glist%geo%projlat,				&
               glist%geo%projlat2,				&
               1)
          
          wx = wx + (glist%geo%nlon - 1 ) * glist%geo%dlon
          wy = wy + (glist%geo%nlat - 1 ) * glist%geo%dlat

          CALL reglambert2(glist%geo%east,glist%geo%north,	&
               wx,wy,1,1,					&
               glist%geo%projlon,				&
               glist%geo%projlat,				&
               glist%geo%projlat2,				&
               -1)

       ENDIF


    CASE(5)

       ! Polar stereographic

       glist%geo%projection = isec2(1)
       glist%geo%nlon       = isec2(2)
       glist%geo%nlat       = isec2(3)
      
       glist%geo%projlon    = FLOAT(isec2( 7))*.001
       IF (glist%geo%projlon > 180. )           &
       glist%geo%projlon = glist%geo%projlon - 360.

       glist%geo%dlon       = FLOAT(isec2( 9))
       glist%geo%dlat       = FLOAT(isec2(10))

       !glist%geo%projlat   = FLOAT(isec2(14))*.001
       !
       ! EMOSLIB does not store the projection latitude
       !
       glist%geo%projlat    = 60.

       glist%geo%south      = FLOAT(isec2( 4))*.001
       glist%geo%west       = FLOAT(isec2( 5))*.001

       wx = glist%geo%nlon
       wy = glist%geo%nlat

       CALL regpol(.TRUE.,glist%geo%east,glist%geo%north,         &
                   wx,wy,1,1,                                     &
                   glist%geo%dlon,glist%geo%south,glist%geo%west, &
                   glist%geo%projlat,glist%geo%projlon)

    CASE DEFAULT

       WRITE(6,*)'Can not handle projection in fill_geo ',isec2(1)
       glist%geo%projection = 0

    END SELECT

    glist%geo%do_geo = .FALSE.


    RETURN
 END SUBROUTINE fill_geo
 !
 !------------------------------------------------
 !
 SUBROUTINE print_vlev(nlev,a,b)

 INTEGER, INTENT(IN) :: nlev
 REAL   , INTENT(IN) :: a(nlev),b(nlev)

 INTEGER :: i

 WRITE(6,*)'Vertical levels'
 DO i=1,nlev
    WRITE(6,*)i,a(i),b(i)
 ENDDO
 WRITE(6,*)'-------------'
 END SUBROUTINE print_vlev
 !
 !------------------------------------------------
 !
 SUBROUTINE print_geo(geo)

    IMPLICIT NONE 

    TYPE(geometry), INTENT(IN) :: geo

    INTEGER :: i

    CHARACTER(LEN=10) :: cmclass,cmstream,cmtype

    WRITE(6,*)
    IF ( geo%center + geo%subcenter + geo%process /= -3 ) &
    WRITE(6,*)'Data comes from:',geo%center ,geo%subcenter,geo%process
    WRITE(6,*)'Projection     :',geo%projection 
    WRITE(6,*)'Nlon,Nlat,Nlev :', &
    geo%nlon,geo%nlat,geo%nlev     
    WRITE(6,*)'South,West     :', &
    geo%south,geo%west 
    WRITE(6,*)'North,East     :', &
    geo%north,geo%east 
    WRITE(6,*)'Dlon,Dlat      :', &
    geo%dlon,geo%dlat    

    SELECT CASE (geo%projection)

    CASE(0,10)
       WRITE(6,*)'Polon,Polat    :', &
       geo%polon,geo%polat    

    CASE(3)
       WRITE(6,*)'Projlon,Projlat(1,2)    :', &
       geo%projlon,geo%projlat,geo%projlat2    

    CASE(5)
       WRITE(6,*)'Projlon,Projlat    :', &
       geo%projlon,geo%projlat

    END SELECT

       IF ( geo%nlon_e /=-1 .OR. &
            geo%nlat_e /=-1 .OR. &
            geo%nlon_i /=-1 .OR. &
            geo%nlat_i /=-1 .OR. &
            geo%truncx /=0  .OR. &
            geo%truncy /=0         ) THEN

          ! This is a FA file
          WRITE(6,*)'E - zone   (x,y) ',geo%nlon_e,geo%nlat_e
          WRITE(6,*)'I - zone   (x,y) ',geo%nlon_i,geo%nlat_i
          WRITE(6,*)'Truncation (x,y) ',geo%truncx,geo%truncy

          SELECT CASE(geo%cie)
          CASE (-1) ; WRITE(6,*)'Data is C+I+E gridpoint'
          CASE ( 0) ; WRITE(6,*)'Data is C+I   gridpoint'
          CASE ( 1) ; WRITE(6,*)'Data is C+I+E spectral/gridpoint'
          CASE DEFAULT
             WRITE(6,*)'Can not handle cie == ',geo%cie
             CALL abort

          END SELECT

       ENDIF

    IF ( geo%arakawa /= '#' ) WRITE(6,*)'Grid staggering is of type arakawa:',geo%arakawa

    WRITE(6,*)

    IF ( .NOT. set_mars ) THEN

       IF ( do_ini_mars ) CALL ini_mars
       CALL check_stream(cmstream,mstream)
       CALL check_class(cmclass,mclass)
       CALL check_type(cmtype,mtype)

       WRITE(6,*)'MARS information in file '
       WRITE(6,*)'class  : ',TRIM(cmclass )
       WRITE(6,*)'type   : ',TRIM(cmtype  )
       WRITE(6,*)'stream : ',TRIM(cmstream)
       WRITE(6,*)'exp    : ',TRIM(mexp    )
       WRITE(6,*)
    ENDIF

    RETURN
 END SUBROUTINE print_geo
 !
 !------------------------------------------------
 !
 SUBROUTINE check_key(k,g,n)

    IMPLICIT NONE

    ! Input
    INTEGER,       INTENT(IN   ) :: n
    TYPE(gribkey), INTENT(IN   ) :: g(n)
    TYPE(gribkey), INTENT(INOUT) :: k

    ! Local
    INTEGER :: i
    LOGICAL :: found

    !--------------------------------------------

    k%pos = -1

    CHECK : DO i=1,n

       found = (                &
       k%GGG == g(i)%GGG .AND.  &
       k%TTT == g(i)%TTT .AND.  &
       k%PPP == g(i)%PPP .AND.  &
       k%LLL == g(i)%LLL .AND.  &
       k%YY  == g(i)%YY  .AND.  &
       k%MM  == g(i)%MM  .AND.  &
       k%DD  == g(i)%DD  .AND.  &
       k%HH  == g(i)%HH  .AND.  &
       k%FF  == g(i)%FF  .AND.  &
       k%F0  == g(i)%F0 )

      IF ( found ) THEN 
         k%pos = g(i)%pos
         EXIT CHECK
      ENDIF

    ENDDO CHECK

    RETURN

 END SUBROUTINE check_key
 !
 !------------------------------------------------
 !
 SUBROUTINE soft_check_key(k,g,n)

    IMPLICIT NONE

    ! Input
    INTEGER,       INTENT(IN   ) :: n
    TYPE(gribkey), INTENT(IN   ) :: g(n)
    TYPE(gribkey), INTENT(INOUT) :: k

    ! Local
    INTEGER :: i,nnn
    LOGICAL :: found,lwrite

    !--------------------------------------------

    ! Set and store data
    k%pos  = -1
    nnn    = k%nnn
    lwrite = k%lwrite

    CHECK : DO i=1,n

       found = (                &
       k%TTT == g(i)%TTT .AND.  &
       k%PPP == g(i)%PPP .AND.  &
       k%LLL == g(i)%LLL )

      IF ( found ) THEN 

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i

         EXIT CHECK

      ENDIF

    ENDDO CHECK

    RETURN

 END SUBROUTINE soft_check_key

 !
 !------------------------------------------------
 !

 SUBROUTINE full_check_key(k,g,n)

    IMPLICIT NONE

    ! Input
    INTEGER,       INTENT(IN   ) :: n
    TYPE(gribkey), INTENT(IN   ) :: g(n)
    TYPE(gribkey), INTENT(INOUT) :: k

    ! Local
    INTEGER :: i,nnn
    LOGICAL :: found,lwrite

    !--------------------------------------------

    ! Set and store data
    k%pos  = -1
    nnn    = k%nnn
    lwrite = k%lwrite

    CHECK : DO i=1,n

       found = (                &
       k%GGG == g(i)%GGG .AND.  &
       k%TTT == g(i)%TTT .AND.  &
       k%PPP == g(i)%PPP .AND.  &
       k%LLL == g(i)%LLL .AND.  &
       k%YY  == g(i)%YY  .AND.  &
       k%MM  == g(i)%MM  .AND.  &
       k%DD  == g(i)%DD  .AND.  &
       k%HH  == g(i)%HH  .AND.  &
       k%FF  == g(i)%FF  .AND.  &
       k%F0  == g(i)%F0 )

      IF ( found ) THEN 

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i

         EXIT CHECK

      ENDIF

    ENDDO CHECK

    RETURN

 END SUBROUTINE full_check_key

 !
 !------------------------------------------------
 !

 SUBROUTINE get_vertical_levels

  !
  ! Extract A and B from grib section 2
  ! Set staggering depending on origin Centre
  ! 
  ! Ulf Andrae, SMHI, 2005
  !

  IMPLICIT NONE

  INTEGER :: j,zstart,zlength

  !
  ! Check the length of section 2
  !

  IF (MOD(glist%geo%nlev,2) /= 0 ) THEN
     !
     ! ALADIN files includes the reference pressure 
     ! in section 2
     !
     zstart  = 11
     zlength = isec2(12)-1
  ELSE
     !
     ! Normal length assumed
     !
     zstart  = 10
     zlength = isec2(12)
  ENDIF

  !
  ! Store vertical levels as half or full levles
  !

  IF (ABS(zsec2(zstart+isec2(12))-1.) < 1.e-9) THEN

     ! Levels are stored as half levels

     glist%geo%nlev =  zlength/2-1
     ALLOCATE(glist%ahalf(glist%geo%nlev+1))
     ALLOCATE(glist%bhalf(glist%geo%nlev+1))
     IF (ABS(zsec2(zstart+isec2(12)-1))< 1.e-9 ) THEN
        ! A and B are stored mixed
        DO j=1,glist%geo%nlev+1
           glist%ahalf(j)=zsec2(zstart+2*j-1)
           glist%bhalf(j)=zsec2(zstart+2*j  )
        ENDDO
     ELSE
        glist%ahalf=zsec2(zstart+1:zstart+glist%geo%nlev+1)
        glist%bhalf=zsec2(zstart+glist%geo%nlev+2:zstart+2*(glist%geo%nlev+1))
     ENDIF
  ELSE

     ! Levels are stored as full levels

     glist%geo%nlev =  zlength/2
     ALLOCATE(glist%afull(glist%geo%nlev))
     ALLOCATE(glist%bfull(glist%geo%nlev))
     IF (zsec2(zstart+isec2(12)-1)> 1.) THEN
        ! A and B are stored mixed 
        ! and are pressure levels
        DO j=1,glist%geo%nlev
           glist%afull(j)=zsec2(zstart+2*j-1)
           glist%bfull(j)=zsec2(zstart+2*j  )
        ENDDO
     ELSEIF (ABS(zsec2(zstart+isec2(12)-1))< 1.e-9 ) THEN
        ! A and B are stored mixed
        DO j=1,glist%geo%nlev
           glist%afull(j)=zsec2(zstart+2*j-1)
           glist%bfull(j)=zsec2(zstart+2*j  )
        ENDDO
     ELSE
        ! A and B are stored separated
        glist%afull=zsec2(zstart+1:zstart+glist%geo%nlev)
        glist%bfull=zsec2(zstart+glist%geo%nlev+1:zstart+1+2*glist%geo%nlev)
     ENDIF
  ENDIF


  ! Set staggering depending on Centre
  SELECT CASE(isec1(2))

    CASE(82,94,96,196)

       IF (isec1(22) == 99 ) THEN

          !
          ! HIRALD
          !

          glist%geo%arakawa = 'A'

       ELSE

          !
          ! HIRLAM
          !
   
          glist%geo%arakawa = 'C'

       ENDIF

    CASE(85)

       !
       ! ALADIN
       !

       glist%geo%arakawa = 'A'

    CASE(98)
 
        !
        ! ECMWF
        !
 
        glist%geo%arakawa = 'A'

    CASE DEFAULT

       IF (lgribprint) WRITE(6,*)'Can not handle center ',glist%geo%center

    END SELECT

    !
    ! Make sure we have all types of levels
    !

    IF (    ASSOCIATED(glist%afull) .AND. .NOT. ASSOCIATED(glist%ahalf) )  THEN
   
       !
       ! Get half levels if full levels are available
       !

       ALLOCATE(glist%ahalf(glist%geo%nlev+1),glist%bhalf(glist%geo%nlev+1))

       glist%ahalf(glist%geo%nlev+1) = 0.
       glist%bhalf(glist%geo%nlev+1) = 1.

       DO j=glist%geo%nlev,1,-1
          glist%ahalf(j) = 2. * glist%afull(j) - glist%ahalf(j+1)
          glist%bhalf(j) = 2. * glist%bfull(j) - glist%bhalf(j+1)
       ENDDO

       glist%ahalf = MAX(0.,glist%ahalf)
       glist%bhalf = MAX(0.,glist%bhalf)

    ELSEIF (ASSOCIATED(glist%ahalf) .AND. .NOT. ASSOCIATED(glist%afull) )  THEN

       !
       ! Get full levels if half levels are available
       !

       ALLOCATE(glist%afull(glist%geo%nlev),glist%bfull(glist%geo%nlev))

       DO j=glist%geo%nlev,1,-1
          glist%afull(j) = 0.5 * SUM(glist%ahalf(j:j+1))
          glist%bfull(j) = 0.5 * SUM(glist%bhalf(j:j+1))
       ENDDO

       glist%afull = MAX(0.,glist%afull)
       glist%bfull = MAX(0.,glist%bfull)

    ENDIF

    glist%get_vlev = .FALSE.

    RETURN

 END SUBROUTINE get_vertical_levels

 !
 !------------------------------------------------
 !



 !
 !------------------------------------------------
 !

 SUBROUTINE print_gribkey(prefix,key)

    !
    ! Print a gribkey
    !

    IMPLICIT NONE

    CHARACTER(LEN=*), INTENT(IN) :: prefix

    CHARACTER(LEN=30) :: txt = ' '

    TYPE(gribkey) :: key

    CALL grib_text(key,txt)

    IF ( lmakemean ) THEN
       IF ( key%f0 /= 0 ) THEN
       WRITE(6,'(3A,2(I3.3,A1),I5.5,A1,I3.3,A1,I4,3I2.2,2(A1,I4.4),1X,I3.3,1X,A30,3en13.3e2)') &
       ' ',TRIM(prefix),' ',       &
       key%GGG,':', &
       key%PPP,'-', &
       key%LLL,'-', &
       key%TTT,'@', &
       key%yy,  &
       key%mm,  &
       key%dd,  &
       key%hh,'+', &
       key%ff,'-', &
       key%f0, &
       key%nnn, &
       txt,          &
       key%fmin,      &
       key%fmen,      &
       key%fmax
       ELSE
       WRITE(6,'(3A,2(I3.3,A1),I5.5,A1,I3.3,A1,I4,3I2.2,A1,I4.4,1X,I3.3,1X,A30,3en13.3e2)') &
       ' ',TRIM(prefix),' ',       &
       key%GGG,':', &
       key%PPP,'-', &
       key%LLL,'-', &
       key%TTT,'@', &
       key%yy,  &
       key%mm,  &
       key%dd,  &
       key%hh,'+', &
       key%ff, &
       key%nnn, &
       txt,          &
       key%fmin,      &
       key%fmen,      &
       key%fmax
       ENDIF
    ELSE
       IF ( key%f0 /= 0 ) THEN
       WRITE(6,'(3A,2(I3.3,A1),I5.5,A1,I3.3,A1,I4,3I2.2,2(A1,I4.4),1X,I3.3,1X,A30)') &
       ' ',TRIM(prefix),' ',       &
       key%GGG,':', &
       key%PPP,'-', &
       key%LLL,'-', &
       key%TTT,'@', &
       key%yy,  &
       key%mm,  &
       key%dd,  &
       key%hh,'+', &
       key%ff,'-', &
       key%f0, &
       key%nnn, &
       txt
       ELSE
       WRITE(6,'(3A,2(I3.3,A1),I5.5,A1,I3.3,A1,I4,3I2.2,A1,I4.4,1X,I3.3,1X,A30)') &
       ' ',TRIM(prefix),' ',       &
       key%GGG,':', &
       key%PPP,'-', &
       key%LLL,'-', &
       key%TTT,'@', &
       key%yy,  &
       key%mm,  &
       key%dd,  &
       key%hh,'+', &
       key%ff, &
       key%nnn, &
       txt
       ENDIF
    ENDIF

    RETURN

 END SUBROUTINE print_gribkey

END MODULE griblist
