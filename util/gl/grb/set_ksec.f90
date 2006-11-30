SUBROUTINE set_ksec(inkey,ingeo)

  USE griblist
  USE types
  USE sections
  USE namelist_control

  IMPLICIT NONE

  TYPE(gribkey),  INTENT(IN   ) :: inkey
  TYPE(geometry), INTENT(INOUT) :: ingeo

  !------------------------------------------------

  !
  ! Section 0
  !

  isec0 = 0

  isec0(01) = 0
  isec0(02) = 1


  !
  ! Section 1
  !
  IF (ingeo%center    == -1) ingeo%center    = 96
  IF (ingeo%subcenter == -1) ingeo%subcenter = 99
  IF (ingeo%process   == -1) ingeo%process   = 99

  isec1 = 0

  !  KSEC1(1)  : version number of Code table 2 (=1 for HIRLAM-files)
  isec1(01) = inkey%ggg
  !  KSEC1(2)  : identification of centre (=96 for HIRLAM-files)
  isec1(02) = ingeo%center
  !  KSEC1(3)  : identification number
  isec1(03) = ingeo%process
  !  KSEC1(4)  : grid definition
  isec1(04) = 255
  !  KSEC1(5)  : flag indication
  isec1(05) = 128
  !  KSEC1(6)  : indicator of parameter
  isec1(06) = inkey%ppp
  !  KSEC1(7)  : indicator of type of level
  isec1(07) = inkey%ttt
  !  KSEC1(8)  : height, pressure, etc. of level
  !  KSEC1(9)  : height, pressure, etc. of level
  isec1(08) = inkey%lll
  !  KSEC1(9)  : height, pressure, etc. of level
  isec1(09) = 0
  !  KSEC1(10) : year
  isec1(10) = MOD(inkey%yy,100)
  !  KSEC1(11) : month
  isec1(11) = inkey%mm
  !  KSEC1(12) : day
  isec1(12) = inkey%dd
  !  KSEC1(13) : hour
  isec1(13) = inkey%hh
  !  KSEC1(14) : minute
  isec1(14) = 0
  !  KSEC1(15) : indicator of unit of time
!sn-b
  IF( LFFMIN ) THEN
   isec1(15) = 0
  ELSE
   isec1(15) = 1
  ENDIF
!sn-e
  !  KSEC1(16) : period of time
!sn-b
  IF( LFFMIN ) THEN
   isec1(16) = ffmin 
  ELSE
   isec1(16) = inkey%ff
  ENDIF
!sn-e
  !  KSEC1(17) : period of time
  isec1(17) = 0
  !  KSEC1(18) : time range indicator
!sn-b
  IF( LFFMIN ) THEN
   isec1(18) = 10
  ELSE
   isec1(18) = 0
  ENDIF
!sn-e
  !  KSEC1(19) : number included in average
  isec1(19) = 0
  !  KSEC1(20) : number missing from average (=0)
  isec1(20) = 0
  !  KSEC1(21) : century of reference time of data
  isec1(21) = inkey%yy/100 + 1
  !  KSEC1(22) : Subcenter ID
  isec1(22) = ingeo%subcenter
  !  KSEC1(23) : decimal scale factor (=0)
  isec1(23) = 0


  !
  ! Section 2
  !

  isec2 = 0

  !  KSEC2(1)  : Data representation type 
  isec2(01) = ingeo%projection

  SELECT CASE(ingeo%projection) 

  CASE(3)

     !
     ! Lambert conical tangential projection
     !

     !  KSEC2(2)  : number of points along a parallel
     isec2(02) = ingeo%nlon
     !  KSEC2(3)  : number of points along a meridian
     isec2(03) = ingeo%nlat
     !  KSEC2(4)  : latitude of first grid point
     isec2(04) = NINT( ingeo%south * 1000. )
     !  KSEC2(5)  : longitude of first grid point
     isec2(05) = NINT( ingeo%west  * 1000. )
     !  KSEC2(6)  : increments flag
     isec2(06) = 0
     !  KSEC2(7)  : Orientation of the grid
     isec2(07) = NINT( ingeo%projlon * 1000. )
     !  KSEC2(9)  : i - direction increment
     isec2(09) = NINT( ingeo%dlon )
     !  KSEC2(10) : j - direction increment
     isec2(10) = NINT( ingeo%dlat )
     !  KSEC2(11) : scanning mode flags
     isec2(11) = 64
     !  KSEC2(12) : number of vertical coordinate parameters
     !  Set later
     !  KSEC2(13) : Projection centre flag
     isec2(13) = 0
     !  KSEC2(14) : Latitude intersection 1 - Latin 1 -.         
     isec2(14) = NINT( ingeo%projlat  * 1000. )
     !  KSEC2(15) : 'Latitude intersection 2 - Latin 2 -.       
     isec2(15) = NINT( ingeo%projlat2 * 1000. )
     !  KSEC2(20) : latitude of southern pole projection
     isec2(20) = NINT( ingeo%polat * 1000. )
     !  KSEC2(21) : longitude of southern pole of projection
     isec2(21) = NINT( ingeo%polon * 1000. )

  CASE(5)

     !
     ! Polar stereographic
     !

     !  KSEC2(2)  : number of points along a parallel
     isec2(02) = ingeo%nlon
     !  KSEC2(3)  : number of points along a meridian
     isec2(03) = ingeo%nlat
     !  KSEC2(4)  : latitude of first grid point
     isec2(04) = NINT( ingeo%south * 1000. )
     !  KSEC2(5)  : longitude of first grid point
     isec2(05) = NINT( ingeo%west  * 1000. )
     !  KSEC2(6)  : increments flag
     isec2(06) = 0
     !  KSEC2(7)  : Orientation of the grid
     isec2(07) = NINT( ingeo%projlon * 1000. )
     !  KSEC2(9)  : i - direction increment
     isec2(09) = NINT( ingeo%dlon )
     !  KSEC2(10) : j - direction increment
     isec2(10) = NINT( ingeo%dlat )
     !  KSEC2(11) : scanning mode flags
     isec2(11) = 64
     !  KSEC2(12) : number of vertical coordinate parameters
     !  Set later
     !  KSEC2(13) : Projection centre flag
     isec2(13) = 0
     !  KSEC2(14) : Latitude intersection 1 - Latin 1 -.         
     isec2(14) = NINT( ingeo%projlat  * 1000. )
     !  KSEC2(15) : 'Latitude intersection 2 - Latin 2 -.       
     isec2(15) = NINT( ingeo%projlat  * 1000. )
     !  KSEC2(20) : latitude of southern pole projection
     isec2(20) = NINT( ingeo%polat * 1000. )
     !  KSEC2(21) : longitude of southern pole of projection
     isec2(21) = NINT( ingeo%polon * 1000. )

  CASE(0,10)

     !  KSEC2(2)  : number of points along a parallel
     isec2(02) = ingeo%nlon
     !  KSEC2(3)  : number of points along a meridian
     isec2(03) = ingeo%nlat
     !  KSEC2(4)  : latitude of first grid point
     isec2(04) = ingeo%south * 1000.
     !  KSEC2(5)  : longitude of first grid point
     isec2(05) = ingeo%west  * 1000.
     !  KSEC2(6)  : increments flag
     isec2(06) = 128
     !  KSEC2(7)  : latitude of last grid point
     isec2(07) = ingeo%north * 1000.
     !  KSEC2(8)  : longitude of last grid point
     isec2(08) = ingeo%east * 1000.
     !  KSEC2(9)  : i - direction increment
     isec2(09) = ingeo%dlon * 1000.
     !  KSEC2(10) : j - direction increment
     isec2(10) = ingeo%dlat * 1000.
     !  KSEC2(11) : scanning mode flags
     isec2(11) = 64
     !  KSEC2(12) : number of vertical coordinate parameters
     !  Set later
     !  KSEC2(13) : latitude of southern pole of rotation
     isec2(13) = ingeo%polat * 1000.
     !  KSEC2(14) : longitude of southern pole of rotation
     isec2(14) = ingeo%polon * 1000.
     !  KSEC2(15) : latitude of pole of stretching
     isec2(15) = 0
     !  KSEC2(16) : longitude of pole of stretching
     isec2(16) = 0
     !  KSEC2(17) : regular of quasi-regular grid (=0)
     isec2(17) = 0
     !  KSEC2(18) : earth flag (=0)
     isec2(18) = 0
     !  KSEC2(19) : components flag (=0)
     isec2(19) = 0

  CASE DEFAULT

     WRITE(6,*)'Can not handle projection ',ingeo%projection
     CALL abort

  END SELECT

  !
  ! Section 4
  !

  isec4 = 0
  !  KSEC4(1) : number of data values coded/decoded
  isec4(01) = ingeo%nlon*ingeo%nlat
  !  KSEC4(2) : number of bits used for each packed value
  isec4(02) = 16
  !  KSEC4(3) : type of data 0=grid pt
  isec4(03) = 0
  !  KSEC4(4) : type of packing 0=simple
  isec4(04) = 0
  !  KSEC4(5) : type of data 0=float
  isec4(05) = 0
  !  KSEC4(6) : secondary bit-maps (=0 for HIRLAM-files)
  isec4(06) = 0
  !  KSEC4(7) : second order values (=0 for HIRLAM-files)
  isec4(07) = 0
  !  KSEC4(8) : number of bits for second order values (=0 for HIRLAM-file
  isec4(08) = 0

  ! Clear real sections

  zsec2 = 0.
  zsec3 = 0.
  zsec4 = 0.

  do_set_ksec = .false.

  RETURN

END SUBROUTINE set_ksec
