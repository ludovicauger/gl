SUBROUTINE gropen (lunit,gribfile)

 USE glkind, ONLY: jpim,jprb
 USE sections
 USE griblist
 USE namelist_control, ONLY : imisval,rmisval,nobits_default, &
                              qgropen
               
 !
 ! Open gribfile using emoslib and fill table of content
 ! 
 ! Ulf Andrae, SMHI, 2004-2005
 !

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),          INTENT(OUT) :: lunit

 CHARACTER(LEN=*), INTENT(IN ) :: gribfile

 ! Local
 INTEGER(KIND=jpim) :: i,iret,                     &
            olen,ilen,                  &
            word,                       &
            grib(jpack),                &
            retnew,retold,              &
            offset,start
 
 CHARACTER(LEN=01) :: CF='J'

 REAL(KIND=jprb) :: zsec4 (jpack * jpbyte)

 ! -----------------------------------------------------------------

 ! Open gribfile
 glist%file = gribfile
 CALL pbopen(lunit,glist%file,'r',iret)
     
 IF(iret /= 0) STOP 'Error from pbopen'

 IF (lgribprint ) WRITE(6,'(2A)')'Open:', TRIM(gribfile)

 ilen = jpack * jpbyte

 ! Allocate space for grib header information

 CALL allocate_gribhead

 ! Init counters

 offset = 0
 start  = 1
 retnew = 0
 retold = 0

 glist%geo%nlev = 0

 set_mars = .TRUE.

 !
 ! Loop over all fields in the file
 ! Extract information about geometry
 ! Decode when asked for
 !

 GRIB_DECODE : DO

    CF='J'

    CALL pbgrib(lunit,grib,ilen,olen,iret)

    IF(iret == -1) EXIT GRIB_DECODE
    IF(iret /= 0)THEN
       WRITE(6,*)'Error from pgrib ',iret
       CALL abort
    ENDIF
 
    ! Set pointer
    retold=retnew
    CALL pbseek(lunit,offset,start,retnew)
    ! Decode sections 1 and 2
    olen = olen / jpbyte

    isec3 = (/  0_jpim,imisval/)
    zsec3 = (/0.0_jprb,rmisval/)

    IF (lmakemean) CF='D'
    CALL gribex(isec0,isec1,isec2,zsec2,isec3,zsec3,isec4,      &
                zsec4,ilen,grib,olen,word,CF,iret)
 
    IF(iret > 0)THEN
       CALL abort
    ENDIF

    IF (lgribinfo)CALL printksec
    IF (lgribinfo)CALL gribinfo(zsec4)

    ! Extract geometry if not done

    IF ( isec1(6) /= 254 .AND. glist%geo%do_geo ) CALL fill_geo
    IF ( isec2(12) > 2   .AND. glist%get_vlev   ) CALL get_vertical_levels

    ! Set MARS information if present
    
    IF ( isec1(41) /= 0 .AND. set_mars ) THEN
       mclass   = isec1(38)
       mtype    = isec1(39)
       mstream  = isec1(40)
       mexp     = TRANSFER(isec1(41),mexp)
       set_mars = .FALSE.
       
    ENDIF

    !
    !   Positioning in the GRIB-file is done with the help of a key
    !   the key is defined as: 
    !
    !   GGG is the version of code table 2
    !   TTT is the level type
    !   PPP is the parameter code (according to the table defined by GGG)
    !   LLLL is the level (4 char allows for 1000mb. - sorry, 1000hPa!)
    !   YYYY is the year
    !   MMDDHH is month_day_hour (I think minutes are unnecessary!)
    !   FFF is forecast length (allows for ECMWF)
    !   NNN is a gridpoint/spectral field flag
    !

    glist%nkey = glist%nkey + 1
    i = glist%nkey

    IF ( i > maxkey ) THEN
       WRITE(6,*)'Number of fields in file > maxkey, recompile'
       CALL abort
    ENDIF

    glist%key(i)%GGG = isec1( 1) 
    glist%key(i)%TTT = isec1( 7)
    glist%key(i)%PPP = isec1( 6)
    glist%key(i)%LLL = mod(isec1( 8),100000)
    glist%key(i)%YY  =(isec1(21)-1)*100+isec1(10)
    glist%key(i)%MM  = isec1(11)
    glist%key(i)%DD  = isec1(12)
    glist%key(i)%HH  = isec1(13)
    glist%key(i)%MN  = isec1(14)
    glist%key(i)%NACC= isec1(19)
    glist%key(i)%NMISS= isec1(20)

    IF ( isec1(18) >= 02 .AND. isec1(18) <= 04) THEN
       glist%key(i)%FF=isec1(17)
       glist%key(i)%F0=isec1(16)
    ELSE
       glist%key(i)%FF=isec1(16)
       glist%key(i)%F0=0
    ENDIF

    IF ( isec4(2) == 0 ) THEN
       glist%key(i)%nobits  = nobits_default
    ELSE
       glist%key(i)%nobits  = isec4(2)
    ENDIF

    glist%key(i)%nnn = 0
    glist%key(i)%pos = retold

    IF (lmakemean) THEN
       glist%key(i)%fmin = MINVAL(zsec4(1:glist%geo%nlon*glist%geo%nlat))
       glist%key(i)%fmax = MAXVAL(zsec4(1:glist%geo%nlon*glist%geo%nlat))
       glist%key(i)%fmen = SUM(zsec4(1:glist%geo%nlon*glist%geo%nlat))/ &
                           FLOAT(glist%geo%nlon*glist%geo%nlat)
       glist%key(i)%fstd = SQRT(                                             &
                           SUM((zsec4(1:glist%geo%nlon*glist%geo%nlat))**2)/ &
                           FLOAT(glist%geo%nlon*glist%geo%nlat) -            &
                           ( SUM(zsec4(1:glist%geo%nlon*glist%geo%nlat))/    &
                           FLOAT(glist%geo%nlon*glist%geo%nlat))**2 )
    ENDIF

    IF (lgribprint) CALL print_gribkey(' ',glist%key(i))

    IF ( qgropen .AND. .NOT. &
         (glist%geo%do_geo .OR. glist%get_vlev )) exit GRIB_DECODE

 ENDDO GRIB_DECODE


 ! Allocate ahalf bhalf in case it's not set
 IF ( glist%get_vlev ) THEN
   ALLOCATE(glist%ahalf(glist%geo%nlev + 1 ),   &
            glist%bhalf(glist%geo%nlev + 1 ))
      glist%get_vlev = .FALSE.
   glist%ahalf = 0.0_jprb
   glist%bhalf = 1.0_jprb
 ENDIF


 IF (lgribprint) THEN

    ! Print the vertical levels and the geometry

    WRITE(6,*)'Found keys ',glist%nkey
    IF ( glist%geo%nlev > 1 ) THEN
       IF ( glist%ahalf(glist%geo%nlev) > 1._jprb ) THEN
          CALL print_vlev(glist%geo%nlev,glist%afull,glist%bfull)
       ELSE 
          CALL print_vlev(glist%geo%nlev+1,glist%ahalf,glist%bhalf)
       ENDIF
    ENDIF

    WRITE(6,*)
    WRITE(6,*)'Input geometry:'
    CALL print_geo(glist%geo)

 ENDIF

 RETURN

END SUBROUTINE gropen
