SUBROUTINE RGB_GRIDCTRL2( KREP, KGRIDNB, KSEC2)

USE RGB_MODULE, ONLY: JPSEC2, NGRIDDES

IMPLICIT NONE

!**** *RGB_GRIDCTRL2*  - TO VERIFY THAT THE ASKED GRID (number KGRIDNB)
!                        IS THE SAME AS THE ONE READ ON THE GRIB PRODUCT
!                        (KSEC2).
!                        IF YES KREP = 0, ELSE KREP = -1 (or -9 if error)
!
!  Note that the number of grid points along a meridian and along a parallel
!  have already been controled (through PBGBFIND call) for lat-lon, spaceview
!  and regular gaussian grids. Moreover, the total number of data values
!  have been verified for all grids.

!  Note also that the lat-lon of the first/last grid points have already been
!  controled (through RGB_GRIDCTRL1 call) for lat-lon and gaussian grids.

!        EXPLICIT ARGUMENTS
!        --------------------

INTEGER KREP                              ! output: response code
                                          !          0: grids are the same
                                          !         -1: grids are different
                                          !         -9: error encountered
INTEGER KGRIDNB                           ! input: grid number corresponding to
                                          !        the grid asked by the user
INTEGER KSEC2(JPSEC2)                     ! input: section 2 of the GRIB product
                                          !        read on the file
!
!     EXTERNALS.
!     ----------
!     NONE

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2004-02-13
!
!     ------------------------------------------------------------------

!
! Local variables
!
INTEGER ILOOP

#ifdef DEBUG
WRITE(*,*) '-------------------'
WRITE(*,*) 'RGB_GRIDCTRL2: CALL'
WRITE(*,*) '-------------------'
#endif

KREP = 0

!
! Control of the lat-lon of the southern pole of rotation
SELECT CASE (KSEC2(1))
CASE (10, 30, 14, 34, 60, 80)
  IF ( NGRIDDES(KGRIDNB,10).NE.KSEC2(13) .OR.  &
     & NGRIDDES(KGRIDNB,11).NE.KSEC2(14) ) THEN
    KREP=-1
#ifdef DEBUG
    WRITE(*,*) ''
    WRITE(*,*) 'RGB_GRIDCTRL2: pb with the lat-lon of the pole of rotation'
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',10:11)=',&
    &                          NGRIDDES(KGRIDNB,10:11)
    WRITE(*,*) '               different from KSEC2(13:14)=',KSEC2(13:14)
    WRITE(*,*) ''
#endif
    RETURN
  ENDIF
END SELECT

!
! Control of the lat-lon of the pole of stretching
SELECT CASE (KSEC2(1))
CASE (20, 30, 24, 34, 70, 80)
  IF ( NGRIDDES(KGRIDNB,12).NE.KSEC2(15) .OR.  &
     & NGRIDDES(KGRIDNB,13).NE.KSEC2(16) ) THEN
    KREP=-1
#ifdef DEBUG
    WRITE(*,*) ''
    WRITE(*,*) 'RGB_GRIDCTRL2: pb with the lat-lon of the pole of stretching'
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',12:13)=',&
    &                          NGRIDDES(KGRIDNB,12:13)
    WRITE(*,*) '               different from KSEC2(15:16)=',KSEC2(15:16)
    WRITE(*,*) ''
#endif
    RETURN
  ENDIF
END SELECT

!
! Other controls
SELECT CASE (KSEC2(1))
!
! gaussian grid: control of the gaussian grid number and of the regular/reduced type
CASE (4, 14, 24, 34)
  IF ( NGRIDDES(KGRIDNB,8).NE.KSEC2(10) .OR.  &
     & NGRIDDES(KGRIDNB,9).NE.KSEC2(17) ) THEN
    KREP=-1
#ifdef DEBUG
    WRITE(*,*) ''
    WRITE(*,*) 'RGB_GRIDCTRL2: pb with the gaussian grid number or/and'
    WRITE(*,*) '               the kind of grid (regular/reduced)'
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',8)',NGRIDDES(KGRIDNB,8)
    WRITE(*,*) '               must be equal to KSEC2(10)=',KSEC2(10)
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',9)',NGRIDDES(KGRIDNB,9)
    WRITE(*,*) '               must be equal to KSEC2(17)=',KSEC2(17)
    WRITE(*,*) ''
#endif
    RETURN
  ENDIF
!
! Spectral: control of the truncation
CASE (50, 60, 70, 80)
  IF ( NGRIDDES(KGRIDNB,4).NE.KSEC2(2) .OR.  &
     & NGRIDDES(KGRIDNB,4).NE.KSEC2(3) .OR.  &
     & NGRIDDES(KGRIDNB,4).NE.KSEC2(4) ) THEN
    KREP=-1
#ifdef DEBUG
    WRITE(*,*) ''
    WRITE(*,*) 'RGB_GRIDCTRL2: pb with the truncation number'
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',4)',NGRIDDES(KGRIDNB,4)
    WRITE(*,*) '               must be equal to KSEC2(2)=',KSEC2(2)
    WRITE(*,*) '                       equal to KSEC2(3)=',KSEC2(3)
    WRITE(*,*) '                       equal to KSEC2(4)=',KSEC2(4)
    WRITE(*,*) ''
#endif
    RETURN
  ENDIF
!
! Spaceview: control of the nb of points along X and Y axis
!                    of the lat-lon of the sub-satellite point
!                    of the X,Y coordinates of the sub-satellite point
!                    of the X,Y coordinates of the origin of the sector image
CASE (90)
  IF ( NGRIDDES(KGRIDNB,2).NE.KSEC2(2)  .OR.  &
     & NGRIDDES(KGRIDNB,3).NE.KSEC2(3)  .OR.  &
     & NGRIDDES(KGRIDNB,4).NE.KSEC2(4)  .OR.  &
     & NGRIDDES(KGRIDNB,5).NE.KSEC2(5)  .OR.  &
     & NGRIDDES(KGRIDNB,6).NE.KSEC2(9)  .OR.  &
     & NGRIDDES(KGRIDNB,7).NE.KSEC2(10) .OR.  &
     & NGRIDDES(KGRIDNB,8).NE.KSEC2(15) .OR.  &
     & NGRIDDES(KGRIDNB,9).NE.KSEC2(16) )       THEN
    KREP=-1
#ifdef DEBUG
    WRITE(*,*) ''
    WRITE(*,*) 'RGB_GRIDCTRL2: Control rejects this space view grid due to:'
    WRITE(*,*) '               pb with the nb of points along X and Y axis'
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',2:3)',NGRIDDES(KGRIDNB,2:3)
    WRITE(*,*) '               must be equal to KSEC2(2:3)=',KSEC2(2:3)
    WRITE(*,*) '        or/and pb with the lat-lon of the sub-satellite point'
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',4:5)',NGRIDDES(KGRIDNB,4:5)
    WRITE(*,*) '               must be equal to KSEC2(4:5)=',KSEC2(4:5)
    WRITE(*,*) '        or/and pb with the X,Y coordinates of the sub-satellite point'
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',6:7)',NGRIDDES(KGRIDNB,6:7)
    WRITE(*,*) '               must be equal to KSEC2(9:10)=',KSEC2(9:10)
    WRITE(*,*) '        or/and pb with the X,Y coordinates of the origin of the sector image'
    WRITE(*,*) '               NGRIDDES(',KGRIDNB,',8:9)',NGRIDDES(KGRIDNB,8:9)
    WRITE(*,*) '               must be equal to KSEC2(15:16)=',KSEC2(15:16)
    WRITE(*,*) ''
#endif
    RETURN
  ENDIF
END SELECT


RETURN
END
