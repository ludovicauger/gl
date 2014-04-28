MODULE griblist

 !
 ! Subroutines and variables for grib ksec handling
 !

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : gribkey,gribhead,geometry,init_geo
 USE sections
 USE namelist_control, ONLY : maxkey,input_format,time_unit
 USE fa_and_grib,      ONLY : grib_text
 USE mars  

 IMPLICIT NONE

 SAVE

 TYPE (gribhead) :: glist,mem

 LOGICAL :: lgribinfo    = .false.
 LOGICAL :: lgribprint   = .true.
 LOGICAL :: lmakemean    = .false.
 LOGICAL :: do_set_ksec  = .true.

 ! MARS specifics

 LOGICAL :: set_mars = .TRUE.

 INTEGER(KIND=jpim) :: mclass   = 0
 INTEGER(KIND=jpim) :: mtype    = 0
 INTEGER(KIND=jpim) :: mstream  = 0

 CHARACTER(LEN=4) :: mexp =''

 CONTAINS

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE allocate_gribhead(g,nkey)

    IMPLICIT NONE

    TYPE(gribhead), INTENT(INOUT) :: g
    INTEGER, INTENT(IN)           :: nkey

    !------------------------------------------

    IF (g%allocated) CALL abort
    ALLOCATE(g%key(nkey))

    glist%key = gribkey(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,0,-1,-1, &
         0._jprb,0._jprb,0._jprb,0._jprb,'#',.TRUE.,.FALSE.)

    g%nkey       = 0
    g%allocated  = .true.
    g%get_vlev   = .true.

    CALL init_geo(g%geo)
    g%geo%nlev = 0

    RETURN

 END SUBROUTINE allocate_gribhead

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE clear_gribhead(g)

    IMPLICIT NONE

    TYPE(gribhead), INTENT(INOUT) :: g

    INTEGER(KIND=jpim) :: i

    IF (ASSOCIATED(g%key  )) DEALLOCATE(g%key  )
    IF (ASSOCIATED(g%ahalf)) DEALLOCATE(g%ahalf)
    IF (ASSOCIATED(g%bhalf)) DEALLOCATE(g%bhalf)
    IF (ASSOCIATED(g%afull)) DEALLOCATE(g%afull)
    IF (ASSOCIATED(g%bfull)) DEALLOCATE(g%bfull)
    IF (ASSOCIATED(g%fld  )) DEALLOCATE(g%fld  )

    IF (ASSOCIATED(g%fl   )) THEN
      DO i=1,g%ml
        IF ( ASSOCIATED(g%fl(i)%fld)) &
        DEALLOCATE(g%fl(i)%fld)
        NULLIFY(g%fl(i)%fld)
      ENDDO
      DEALLOCATE(g%fl)
      NULLIFY(g%fl)
    ENDIF

    NULLIFY(g%key  )
    NULLIFY(g%ahalf)
    NULLIFY(g%bhalf)
    NULLIFY(g%afull)
    NULLIFY(g%bfull)
    NULLIFY(g%fld  )

    g%nkey       = 0
    g%allocated  = .FALSE.
    g%geo%do_geo = .TRUE.
    g%get_vlev   = .TRUE.

    g%geo%nlev = 0
    g%geo%lonc = 999._jprb
    g%geo%latc = 999._jprb

    RETURN

 END SUBROUTINE clear_gribhead

 !
 !------------------------------------------------
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE print_allkeys(k,n)

    IMPLICIT NONE

    INTEGER(KIND=jpim),       INTENT(IN) :: n
    TYPE(gribkey), INTENT(IN) :: k(n)

    INTEGER(KIND=jpim) :: i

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
    REAL(KIND=jprb) :: wx,wy
    !------------------------------------------------

    SELECT CASE(geo%projection)

    CASE(0,10)

       geo%north = ( geo%nlat - 1 ) * geo%dlat + geo%south
       geo%east  = ( geo%nlon - 1 ) * geo%dlon + geo%west
            
    CASE(1)

       !
       ! Calculate central point of domain
       !

       IF ( geo%lonc > 998._jprb .AND. geo%latc > 998._jprb ) THEN

          ! Find center 

          CALL rtmercator(geo%west,geo%south,  &
               wx,wy,1,1,                      &
               geo%west,                       &
               0.0_jprb, 0.0_jprb,             &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon / 2._jprb
          wy = wy + (geo%nlat - 1 ) * geo%dlat / 2._jprb

          CALL rtmercator(geo%lonc,geo%latc,   &
              wx,wy,1,1,                       &
              geo%west,                        &
              0.0_jprb, 0.0_jprb,              &
              -1)

       ENDIF

       IF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
            ABS(geo%east ) < 1.e-06_jprb       ) THEN

          ! Find upper right corner

          CALL rtmercator(geo%west,geo%south,  &
               wx,wy,1,1,                      &
               geo%lonc,                       &
               0.0_jprb, 0.0_jprb,             &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat

          CALL rtmercator(geo%east,geo%north,  &
              wx,wy,1,1,                       &
              geo%lonc,                        &
              0.0_jprb, 0.0_jprb,              &
              -1)

       ENDIF

    CASE(3)

       !
       ! Calculate south/west if central point is given
       !

       IF ( geo%lonc < 998._jprb .AND. geo%latc < 998._jprb .AND. &
          ( ABS(geo%south) < 1.e-06_jprb .AND.         &
            ABS(geo%west ) < 1.e-06_jprb .AND.         &
            ABS(geo%north) < 1.e-06_jprb .AND.         &
            ABS(geo%east ) < 1.e-06_jprb       )       &
          ) THEN

          CALL reglambert2(geo%lonc,geo%latc,           &
              wx,wy,1,1,                                &
              geo%projlon,                              &
              geo%projlat,                              &
              geo%projlat2,                             &
              1)

          wx = wx - (geo%nlon - geo%nlon_e - 1 ) * geo%dlon / 2._jprb
          wy = wy - (geo%nlat - geo%nlon_e - 1 ) * geo%dlat / 2._jprb

          CALL reglambert2(geo%west,geo%south,          &
               wx,wy,1,1,                               &
               geo%projlon,                             &
               geo%projlat,                             &
               geo%projlat2,                            &
               -1)

       ENDIF


       IF ( ABS(geo%south) < 1.e-06_jprb .AND.          &
            ABS(geo%west ) < 1.e-06_jprb       ) THEN 

          ! Find lower left corner
      
          CALL reglambert2(geo%east,geo%north,          &
               wx,wy,1,1,                               &
               geo%projlon,                             &
               geo%projlat,                             &
               geo%projlat2,                            &
               1)

          wx = wx - (geo%nlon - 1 ) * geo%dlon
          wy = wy - (geo%nlat - 1 ) * geo%dlat

          CALL reglambert2(geo%west,geo%south,  &
               wx,wy,1,1,                       &
               geo%projlon,                     &
               geo%projlat,                     &
               geo%projlat2,                    &
               -1)

       ELSEIF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
                ABS(geo%east ) < 1.e-06_jprb       ) THEN 

          ! Find upper right corner

          CALL reglambert2(geo%west,geo%south,  &
               wx,wy,1,1,                       &
               geo%projlon,                     &
               geo%projlat,                     &
               geo%projlat2,                    &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat
      
          CALL reglambert2(geo%east,geo%north,          &
              wx,wy,1,1,                                &
              geo%projlon,                              &
              geo%projlat,                              &
              geo%projlat2,                             &
              -1)

       ENDIF

       !
       ! Calculate central point of domain
       !

       IF ( geo%lonc > 998._jprb .AND. geo%latc > 998._jprb ) THEN

          ! Find center 

          CALL reglambert2(geo%west,geo%south,  &
               wx,wy,1,1,                                       &
               geo%projlon,                             &
               geo%projlat,                             &
               geo%projlat2,                            &
               1)

          wx = wx + (geo%nlon + 1 ) * geo%dlon / 2._jprb
          wy = wy + (geo%nlat + 1 ) * geo%dlat / 2._jprb

          CALL reglambert2(geo%lonc,geo%latc,           &
              wx,wy,1,1,                                &
              geo%projlon,                              &
              geo%projlat,                              &
              geo%projlat2,                             &
              -1)

       ENDIF

    CASE(5)

       IF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
            ABS(geo%east ) < 1.e-06_jprb       ) THEN 

          wx = geo%nlon
          wy = geo%nlat

          CALL regpol(.TRUE.,geo%east,geo%north,   &
                   wx,wy,1,1,                   &
                   geo%dlon,geo%south,geo%west, &
                   geo%projlat,geo%projlon)
              
       ENDIF

    CASE(11)

       IF ( ABS(geo%south) < 1.e-06_jprb .AND.         &
            ABS(geo%west ) < 1.e-06_jprb       ) THEN

          ! Find lower left corner

          CALL rtmercator(geo%east,geo%north,  &
               wx,wy,1,1,                      &
               geo%lonc,                       &
               geo%latc,                       &
               geo%projlon,                    &
               1)

          wx = wx - (geo%nlon - 1 ) * geo%dlon
          wy = wy - (geo%nlat - 1 ) * geo%dlat

          CALL rtmercator(geo%west,geo%south,  &
               wx,wy,1,1,                      &
               geo%lonc,                       &
               geo%latc,                       &
               geo%projlon,                    &
               -1)

       ELSEIF ( ABS(geo%north) < 1.e-06_jprb .AND.         &
                ABS(geo%east ) < 1.e-06_jprb       ) THEN

          ! Find upper right corner

          CALL rtmercator(geo%west,geo%south,  &
               wx,wy,1,1,                      &
               geo%lonc,                       &
               geo%latc,                       &
               geo%projlon,                    &
               1)

          wx = wx + (geo%nlon - 1 ) * geo%dlon
          wy = wy + (geo%nlat - 1 ) * geo%dlat

          CALL rtmercator(geo%east,geo%north,  &
              wx,wy,1,1,                       &
              geo%lonc,                        &
              geo%latc,                        &
              geo%projlon,                     &
              -1)

       ENDIF

    CASE DEFAULT

       WRITE(6,*)' No check implemented for projection ',geo%projection

    END SELECT

    RETURN
 END SUBROUTINE check_geo

 !
 !------------------------------------------------
 !

 SUBROUTINE print_vlev(nlev,a,b)

 INTEGER(KIND=jpim), INTENT(IN) :: nlev
 REAL(KIND=jprb)   , INTENT(IN) :: a(nlev),b(nlev)

 INTEGER(KIND=jpim) :: i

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
    IF ( geo%lonc < 998._jprb .AND. geo%latc < 998._jprb ) &
    WRITE(6,*)'Latc,Lonc      :', &
    geo%latc,geo%lonc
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

    CASE(11)
       WRITE(6,*)'Lonc, Latc, Beta    :', &
       geo%lonc,geo%latc,geo%projlon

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
    INTEGER(KIND=jpim),       INTENT(IN   ) :: n
    TYPE(gribkey), INTENT(IN   ) :: g(n)
    TYPE(gribkey), INTENT(INOUT) :: k

    ! Local
    INTEGER(KIND=jpim) :: i
    LOGICAL :: found

    !--------------------------------------------

    k%pos = -1

    CHECK : DO i=1,n

       found = (                &
       k%GGG == g(i)%GGG .AND.  &
       k%TTT == g(i)%TTT .AND.  &
       k%PPP == g(i)%PPP .AND.  &
       k%LLL == g(i)%LLL .AND.  &
       k%TRI == g(i)%TRI .AND.  &
       k%YY  == g(i)%YY  .AND.  &
       k%MM  == g(i)%MM  .AND.  &
       k%DD  == g(i)%DD  .AND.  &
       k%HH  == g(i)%HH  .AND.  &
       k%MN  == g(i)%MN  .AND.  &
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
 SUBROUTINE soft_check_key_name(k,g,n)

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim),       INTENT(IN   ) :: n
    TYPE(gribkey), INTENT(IN   ) :: g(n)
    TYPE(gribkey), INTENT(INOUT) :: k

    ! Local
    INTEGER(KIND=jpim) :: i,nnn,nobits
    LOGICAL            :: found,lwrite
    CHARACTER(LEN=16)  :: cname

    !--------------------------------------------

    ! Set and store data
    k%pos  = -1
    nnn    = k%nnn
    cname  = TRIM(k%name)
    lwrite = k%lwrite
    nobits = k%nobits

    CHECK : DO i=1,n

      found = ( TRIM(k%name) == TRIM(g(i)%name) )

      IF ( found ) THEN 

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i
         k%nobits = nobits

         EXIT CHECK

      ENDIF

    ENDDO CHECK

    RETURN

 END SUBROUTINE soft_check_key_name
 !
 !------------------------------------------------
 !
 SUBROUTINE soft_check_key(k,g,n)

    IMPLICIT NONE

    ! Input
    INTEGER(KIND=jpim),       INTENT(IN   ) :: n
    TYPE(gribkey), INTENT(IN   ) :: g(n)
    TYPE(gribkey), INTENT(INOUT) :: k

    ! Local
    INTEGER(KIND=jpim) :: i,nnn,nobits
    LOGICAL            :: found,lwrite
    CHARACTER(LEN=16)  :: cname

    !--------------------------------------------

    ! Set and store data
    k%pos  = -1
    nnn    = k%nnn
    cname  = TRIM(k%name)
    lwrite = k%lwrite
    nobits = k%nobits

    CHECK : DO i=1,n

       found = (                &
       k%tri == g(i)%tri .AND.  &
       k%ttt == g(i)%ttt .AND.  &
       k%ppp == g(i)%ppp .AND.  &
       k%lll == g(i)%lll )

      IF ( found ) THEN 

         k        = g(i)
         k%nnn    = nnn
         k%lwrite = lwrite
         k%pos    = i
         k%name   = TRIM(cname)
         k%nobits = nobits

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
    INTEGER(KIND=jpim),       INTENT(IN   ) :: n
    TYPE(gribkey), INTENT(IN   ) :: g(n)
    TYPE(gribkey), INTENT(INOUT) :: k

    ! Local
    INTEGER(KIND=jpim) :: i,nnn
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
       k%TRI == g(i)%TRI .AND.  &
       k%YY  == g(i)%YY  .AND.  &
       k%MM  == g(i)%MM  .AND.  &
       k%DD  == g(i)%DD  .AND.  &
       k%HH  == g(i)%HH  .AND.  &
       k%MN  == g(i)%MN  .AND.  &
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

  INTEGER(KIND=jpim) :: j,zstart,zlength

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

  IF (ABS(zsec2(zstart+isec2(12))-1._jprb) < 1.e-9_jprb) THEN

     ! Levels are stored as half levels

     glist%geo%nlev =  zlength/2-1
     ALLOCATE(glist%ahalf(glist%geo%nlev+1))
     ALLOCATE(glist%bhalf(glist%geo%nlev+1))
     IF (ABS(zsec2(zstart+isec2(12)-1)) < 1.e-9_jprb ) THEN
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
     IF (zsec2(zstart+isec2(12)-1)> 1._jprb) THEN
        ! A and B are stored mixed 
        ! and are pressure levels
        DO j=1,glist%geo%nlev
           glist%afull(j)=zsec2(zstart+2*j-1)
           glist%bfull(j)=zsec2(zstart+2*j  )
        ENDDO
     ELSEIF (zsec2(zstart+isec2(12))-zsec2(zstart+isec2(12)-1) > 0.5_jprb ) THEN
        ! A and B are stored mixed
        DO j=1,glist%geo%nlev
           glist%afull(j)=zsec2(zstart+2*j-1)
           glist%bfull(j)=zsec2(zstart+2*j  )
        ENDDO
     ELSE
        ! A and B are stored separated
        glist%afull=zsec2(zstart+1:zstart+glist%geo%nlev)
        glist%bfull=zsec2(zstart+glist%geo%nlev+1:zstart+2*glist%geo%nlev)
     ENDIF
  ENDIF


  ! Set staggering depending on Centre
  SELECT CASE(isec1(2))

    CASE(82,94,86,96,196,233,214,253)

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

 
    CASE(88)
 
       IF (isec1(22) == 150 .AND. isec1(3) > 0 )  THEN
 
         !
         ! GLAMEPS general output
         !

         glist%geo%arakawa = 'A'

       ENDIF
 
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

       glist%ahalf(glist%geo%nlev+1) = 0._jprb
       glist%bhalf(glist%geo%nlev+1) = 1._jprb

       DO j=glist%geo%nlev,1,-1
          glist%ahalf(j) = 2._jprb * glist%afull(j) - glist%ahalf(j+1)
          glist%bhalf(j) = 2._jprb * glist%bfull(j) - glist%bhalf(j+1)
       ENDDO

       glist%ahalf = MAX(0._jprb,glist%ahalf)
       glist%bhalf = MAX(0._jprb,glist%bhalf)

    ELSEIF (ASSOCIATED(glist%ahalf) .AND. .NOT. ASSOCIATED(glist%afull) )  THEN

       !
       ! Get full levels if half levels are available
       !

       ALLOCATE(glist%afull(glist%geo%nlev),glist%bfull(glist%geo%nlev))

       DO j=glist%geo%nlev,1,-1
          glist%afull(j) = 0.5_jprb * SUM(glist%ahalf(j:j+1))
          glist%bfull(j) = 0.5_jprb * SUM(glist%bhalf(j:j+1))
       ENDDO

       glist%afull = MAX(0._jprb,glist%afull)
       glist%bfull = MAX(0._jprb,glist%bfull)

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

    CHARACTER(LEN=100) :: tmp = ' ', unit = ' '
    CHARACTER(LEN=200) :: wrk = ' '
    CHARACTER(LEN=19) :: par,dtg
    CHARACTER(LEN=35) :: txt = ''
    CHARACTER(LEN=56) :: mmm = ''
    CHARACTER(LEN=4) :: nnn
    CHARACTER(LEN=8) :: tri,ll,f0

    TYPE(gribkey) :: key

    INTEGER :: ff,fh,fm


    wrk = ''
    txt = ''
    CALL grib_text(key,txt,unit)

    IF ( key%ggg > 0 ) THEN
      ! Write the basic information
      WRITE(par,'(1X,2(I3.3,A1),I5.3,A1,I3.3,A1)')     &
      key%GGG,':', &
      key%PPP,'-', &
      key%LLL,'-', &
      key%TTT,'@'
    ELSE
      WRITE(par,'(19X)')
    ENDIF

    WRITE(dtg,'(I4,I2.2,3(I2.2,A1))')     &
    key%yy,      &
    key%mm,      &
    key%dd,'_',  &
    key%hh,':',  &
    key%mn,'+'

    SELECT CASE(time_unit) 
     CASE(0,1,13,14)
      ff = key%ff*unit_of_time(time_unit)
      fh = ff/60
      fm = MOD(ff,60)
      WRITE(ll,'(I3.3,A1,I2.2,A1)')fh,'h',fm,'m'
     CASE(254)
      WRITE(ll,'(I6.6,A1)')key%ff,'s'
     CASE DEFAULT
      WRITE(ll,'(I4.4)')key%ff
    END SELECT
    
    ! Add prefix
    IF ( TRIM(prefix) /= '' ) THEN
      wrk = ' '//TRIM(prefix)//TRIM(wrk)
    ENDIF

    IF ( key%ggg > 0 ) THEN
      ! Add forecast start interval
      IF ( key%f0 /= 0 ) THEN
        SELECT CASE(time_unit) 
         CASE(0,1,13,14)
          ff = key%f0*unit_of_time(time_unit)
          fh = ff/60
          fm = MOD(ff,60)
          WRITE(f0,'(I3.3,A1,I2.2,A1,A1)')fh,'h',fm,'m','-'
         CASE(254)
          WRITE(f0,'(I5.5,A1)')key%f0,'-'
         CASE DEFAULT
          WRITE(f0,'(I3.3,A1)')key%f0,'-'
        END SELECT
      ELSE
         WRITE(f0,'(3X)')
      ENDIF
  
      ! Add Time range indicator
      tmp = ''
      WRITE(tri,'(A5:I3.3)')' tri:',key%tri
    ELSE
      WRITE(f0,'(3X)')
      WRITE(tri,'(8X)')
    ENDIF

    ! Spectral information if this looks like an FA file.....
    IF ( TRIM(input_format) == 'FA' ) THEN
      WRITE(nnn,'(I3.3)')key%nnn
    ELSE
      WRITE(nnn,'(3X)')
    ENDIF

    IF ( key%ggg > 0 ) THEN
      txt = txt(1:25)//' '//unit(1:9)
    ELSE
      WRITE(txt,'(35X)')
    ENDIF

    ! Add min/mean/max information
    IF ( lmakemean ) THEN
       WRITE(mmm,'(4en14.3e3)')key%fmin,key%fmen,key%fmax,key%fstd
    ENDIF

    wrk = TRIM(prefix)//par//TRIM(dtg)//TRIM(f0)//TRIM(ll)//tri//' '//TRIM(nnn)//' '//txt//' '//TRIM(mmm)
    WRITE(6,'(A)')TRIM(wrk)

    RETURN

 END SUBROUTINE print_gribkey

END MODULE griblist
