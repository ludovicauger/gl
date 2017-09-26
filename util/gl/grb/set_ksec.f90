SUBROUTINE set_ksec(inkey,ingeo,time_unit,    &
                    lbitmap,imisval,rmisval)

  USE glkind, ONLY: jpim,jprb
  USE typez
  USE sections

  IMPLICIT NONE

  TYPE(gribkey),  INTENT(IN   ) :: inkey
  TYPE(geometry), INTENT(INOUT) :: ingeo
  LOGICAL,        INTENT(IN   ) :: lbitmap
  INTEGER(KIND=jpim),        INTENT(IN   ) :: imisval,time_unit
  REAL(KIND=jprb),           INTENT(IN   ) :: rmisval

  !------------------------------------------------

  !
  ! Section 0
  !

  oisec0 = 0

  oisec0(01) = 0
  oisec0(02) = 1


  !
  ! Section 1
  !
  IF (ingeo%center    == -1) ingeo%center    = 233
  IF (ingeo%subcenter == -1) ingeo%subcenter = 255 
  IF (ingeo%process   == -1) ingeo%process   = 40

  oisec1 = 0

  !  KSEC1(1)  : version number of Code table 2 (=1 for HIRLAM-files)
  oisec1(01) = inkey%ggg
  !  KSEC1(2)  : identification of centre (=96 for HIRLAM-files)
  oisec1(02) = ingeo%center
  !  KSEC1(3)  : identification number
  oisec1(03) = ingeo%process
  !  KSEC1(4)  : grid definition
  oisec1(04) = 255
  !  KSEC1(5)  : flag indication
  IF ( lbitmap ) THEN
     oisec1(05) = 196
  ELSE
     oisec1(05) = 128
  ENDIF
  !  KSEC1(6)  : indicator of parameter
  oisec1(06) = inkey%ppp
  !  KSEC1(7)  : indicator of type of level
  oisec1(07) = inkey%ttt
  !  KSEC1(8)  : height, pressure, etc. of level
  !  KSEC1(9)  : height, pressure, etc. of level
  oisec1(08) = inkey%lll
  !  KSEC1(9)  : height, pressure, etc. of level
  oisec1(09) = 0
  !  KSEC1(10) : year
  oisec1(10) = MOD(inkey%yy,100)
  !  KSEC1(11) : month
  oisec1(11) = inkey%mm
  !  KSEC1(12) : day
  oisec1(12) = inkey%dd
  !  KSEC1(13) : hour
  oisec1(13) = inkey%hh
  !  KSEC1(14) : minute
  oisec1(14) = inkey%mn

  !  KSEC1(15) : indicator of unit of time
   oisec1(15) = time_unit

  !  KSEC1(16) : P1 period of time
  !  KSEC1(17) : P2 period of time
  IF( inkey%tri == 4 .or. inkey%tri == 2 ) THEN
    IF ( inkey%f0 == -1 ) THEN
     oisec1(16) = 0
    ELSE
     oisec1(16) = inkey%f0
    ENDIF
    oisec1(17) = inkey%ff
  ELSE
    oisec1(16) = inkey%ff
    oisec1(17) = 0
  ENDIF


  !  KSEC1(18) : time range indicator
  oisec1(18) = inkey%tri

  !  KSEC1(19) : number included in average
  oisec1(19) = inkey%nacc
  !  KSEC1(20) : number missing from average (=0)
  oisec1(20) = inkey%nmiss
  !  KSEC1(21) : century of reference time of data
  oisec1(21) = inkey%yy/100 + 1
  !  KSEC1(22) : Subcenter ID
  oisec1(22) = ingeo%subcenter
  !  KSEC1(23) : decimal scale factor (=0)
  oisec1(23) = 0

  !
  ! Section 2
  !

  oisec2 = 0

  !  KSEC2(1)  : Data representation type 
  oisec2(01) = ingeo%projection

  SELECT CASE(ingeo%projection) 

  CASE(1)

     !  KSEC2(2)  : number of points along a parallel
     oisec2(02) = ingeo%nlon
     !  KSEC2(3)  : number of points along a meridian
     oisec2(03) = ingeo%nlat
     !  KSEC2(4)  : latitude of first grid point
     oisec2(04) = NINT( ingeo%south * 1000._jprb)
     !  KSEC2(5)  : longitude of first grid point
     oisec2(05) = NINT( ingeo%west  * 1000._jprb)
     !  KSEC2(6)  : increments flag, wind component direction is given
     oisec2(06) = 128
     !  KSEC2(7)  : latitude of last grid point
     oisec2(07) = NINT(ingeo%north * 1000._jprb)
     !  KSEC2(8)  : longitude of last grid point
     oisec2(08) = NINT(ingeo%east * 1000._jprb)
     !  KSEC2(9)  : Latitude at which the Mercator projection cylinder intersects the Earth
     oisec2(09) = 0
     !  KSEC2(10) : Reserved
     oisec2(10) = 0
     !  KSEC2(11) : scanning mode flags
     oisec2(11) = 64
     !  KSEC2(12) : number of vertical coordinate parameters
     !  Set later
     !  KSEC2(13) : i direction grid length 
     oisec2(13) = NINT(ingeo%dlon )
     !  KSEC2(14) : j direction grid length
     oisec2(14) = NINT(ingeo%dlat )
     !  KSEC2(15) : Reserved
     oisec2(15) = 0
     !  KSEC2(16) : Reserved
     oisec2(16) = 0
     !  KSEC2(17) : regular of quasi-regular grid (=0)
     oisec2(17) = 0
     !  KSEC2(18) : earth flag (=0)
     oisec2(18) = 0
     !  KSEC2(19) : components flag, wind components along grid
     oisec2(19) = 8

  CASE(3)

     !
     ! Lambert conical tangential projection
     !

     !  KSEC2(2)  : number of points along a parallel
     oisec2(02) = ingeo%nlon
     !  KSEC2(3)  : number of points along a meridian
     oisec2(03) = ingeo%nlat
     !  KSEC2(4)  : latitude of first grid point
     oisec2(04) = NINT( ingeo%south * 1000._jprb )
     !  KSEC2(5)  : longitude of first grid point
     oisec2(05) = NINT( ingeo%west  * 1000._jprb )
     !  KSEC2(6)  : increments flag
     oisec2(06) = 128
     !  KSEC2(7)  : Orientation of the grid
     oisec2(07) = NINT( ingeo%projlon * 1000._jprb )
     !  KSEC2(9)  : i - direction increment
     oisec2(09) = NINT( ingeo%dlon )
     !  KSEC2(10) : j - direction increment
     oisec2(10) = NINT( ingeo%dlat )
     !  KSEC2(11) : scanning mode flags
     oisec2(11) = 64
     !  KSEC2(12) : number of vertical coordinate parameters
     !  Set later
     !  KSEC2(13) : Projection centre flag
     oisec2(13) = 0
     !  KSEC2(14) : Latitude intersection 1 - Latin 1 -.         
     oisec2(14) = NINT( ingeo%projlat  * 1000._jprb )
     !  KSEC2(15) : 'Latitude intersection 2 - Latin 2 -.       
     oisec2(15) = NINT( ingeo%projlat2 * 1000._jprb )
     !  KSEC2(18) : earth flag (=0)
     oisec2(18) = 0
     !  KSEC2(19) : components flag, wind components along grid
     oisec2(19) = 8
     !  KSEC2(20) : latitude of southern pole projection
     oisec2(20) = NINT( ingeo%polat * 1000._jprb )
     !  KSEC2(21) : longitude of southern pole of projection
     oisec2(21) = NINT( ingeo%polon * 1000._jprb )

  CASE(5)

     !
     ! Polar stereographic
     !

     !  KSEC2(2)  : number of points along a parallel
     oisec2(02) = ingeo%nlon
     !  KSEC2(3)  : number of points along a meridian
     oisec2(03) = ingeo%nlat
     !  KSEC2(4)  : latitude of first grid point
     oisec2(04) = NINT( ingeo%south * 1000._jprb )
     !  KSEC2(5)  : longitude of first grid point
     oisec2(05) = NINT( ingeo%west  * 1000._jprb )
     !  KSEC2(6)  : increments flag, wind component direction is given
     oisec2(06) = 128
     !  KSEC2(7)  : Orientation of the grid
     oisec2(07) = NINT( ingeo%projlon * 1000._jprb )
     !  KSEC2(9)  : i - direction increment
     oisec2(09) = NINT( ingeo%dlon )
     !  KSEC2(10) : j - direction increment
     oisec2(10) = NINT( ingeo%dlat )
     !  KSEC2(11) : scanning mode flags
     oisec2(11) = 64
     !  KSEC2(12) : number of vertical coordinate parameters
     !  Set later
     !  KSEC2(13) : Projection centre flag
     oisec2(13) = 0
     !  KSEC2(18) : earth flag (=0)
     oisec2(18) = 0
     !  KSEC2(19) : components flag, wind components along grid
     oisec2(19) = 8

  CASE(0,10)

     !  KSEC2(2)  : number of points along a parallel
     oisec2(02) = ingeo%nlon
     !  KSEC2(3)  : number of points along a meridian
     oisec2(03) = ingeo%nlat
     !  KSEC2(4)  : latitude of first grid point
     oisec2(04) = NINT(ingeo%south * 1000._jprb)
     !  KSEC2(5)  : longitude of first grid point
     oisec2(05) = NINT(ingeo%west  * 1000._jprb)
     !  KSEC2(6)  : increments flag, wind component direction is given
     oisec2(06) = 128
     !  KSEC2(7)  : latitude of last grid point
     oisec2(07) = NINT(ingeo%north * 1000._jprb)
     !  KSEC2(8)  : longitude of last grid point
     oisec2(08) = NINT(ingeo%east * 1000._jprb)
     !  KSEC2(9)  : i - direction increment
     oisec2(09) = NINT(ingeo%dlon * 1000._jprb)
     !  KSEC2(10) : j - direction increment
     oisec2(10) = NINT(ingeo%dlat * 1000._jprb)
     !  KSEC2(11) : scanning mode flags
     oisec2(11) = 64
     !  KSEC2(12) : number of vertical coordinate parameters
     !  Set later
     !  KSEC2(13) : latitude of southern pole of rotation
     oisec2(13) = NINT(ingeo%polat * 1000._jprb)
     !  KSEC2(14) : longitude of southern pole of rotation
     oisec2(14) = NINT(ingeo%polon * 1000._jprb)
     !  KSEC2(15) : latitude of pole of stretching
     oisec2(15) = 0
     !  KSEC2(16) : longitude of pole of stretching
     oisec2(16) = 0
     !  KSEC2(17) : regular of quasi-regular grid (=0)
     oisec2(17) = 0
     !  KSEC2(18) : earth flag (=0)
     oisec2(18) = 0
     !  KSEC2(19) : components flag, wind components along grid
     oisec2(19) = 8

  CASE(11)

     !  KSEC2(2)  : number of points along a parallel
     oisec2(02) = ingeo%nlon
     !  KSEC2(3)  : number of points along a meridian
     oisec2(03) = ingeo%nlat
     !  KSEC2(4)  : latitude of first grid point
     oisec2(04) = NINT( ingeo%south * 1000._jprb)
     !  KSEC2(5)  : longitude of first grid point
     oisec2(05) = NINT( ingeo%west  * 1000._jprb)
     !  KSEC2(6)  : increments flag, wind component direction is given
     oisec2(06) = 128
     !  KSEC2(7)  : latitude of last grid point
     oisec2(07) = NINT(ingeo%north * 1000._jprb)
     !  KSEC2(8)  : longitude of last grid point
     oisec2(08) = NINT(ingeo%east * 1000._jprb)
     !  KSEC2(9)  : i - direction increment
     oisec2(09) = NINT(ingeo%dlon)
     !  KSEC2(10) : j - direction increment
     oisec2(10) = NINT(ingeo%dlat)
     !  KSEC2(11) : scanning mode flags
     oisec2(11) = 64
     !  KSEC2(12) : number of vertical coordinate parameters
     !  Set later
     !  KSEC2(13) : latitude of centre of grid
     oisec2(13) = NINT(ingeo%latc * 1000._jprb)
     !  KSEC2(14) : longitude of centre of grid
     oisec2(14) = NINT(ingeo%lonc * 1000._jprb)
     !  KSEC2(15) :
     oisec2(15) = 0
     !  KSEC2(16) : angle of tilting
     oisec2(16) = NINT(ingeo%projlon * 1000._jprb)
     !  KSEC2(17) : regular of quasi-regular grid (=0)
     oisec2(17) = 0
     !  KSEC2(18) : earth flag (=0)
     oisec2(18) = 0
     !  KSEC2(19) : components flag, wind components along grid
     oisec2(19) = 8

  CASE DEFAULT

     WRITE(6,*)'Can not handle projection ',ingeo%projection
     CALL abort

  END SELECT

  !
  ! Section 3
  !

  IF ( lbitmap ) THEN
     oisec3 = (/  0_jpim,imisval/)
     ozsec3 = (/0.0_jprb,rmisval/)
  ELSE
     oisec3 = 0
     ozsec3 = 0._jprb
  ENDIF

  !
  ! Section 4
  !

  oisec4 = 0
  !  KSEC4(1) : number of data values coded/decoded
  oisec4(01) = ingeo%nlon*ingeo%nlat
  !  KSEC4(2) : number of bits used for each packed value
!!ke  oisec4(02) = 16
  oisec4(02) = inkey%nobits
  !  KSEC4(3) : type of data 0=grid pt
  oisec4(03) = 0
  !  KSEC4(4) : type of packing 0=simple
  oisec4(04) = 0
  !  KSEC4(5) : type of data 0=float
  oisec4(05) = 0
  !  KSEC4(6) : secondary bit-maps (=0 for HIRLAM-files)
  oisec4(06) = 0
  !  KSEC4(7) : second order values (=0 for HIRLAM-files)
  oisec4(07) = 0
  !  KSEC4(8) : number of bits for second order values (=0 for HIRLAM-file
  oisec4(08) = 0

  ! Clear real(kind=jprb) sections

  ozsec2 = 0._jprb

  RETURN

END SUBROUTINE set_ksec
