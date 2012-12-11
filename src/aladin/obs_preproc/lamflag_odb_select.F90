SUBROUTINE lamflag_odb_select

!**** *LAMFLAG_ODB_SELECT* - Select C+I observations and flag them

!-----------------------------------------------------------------------

!   PURPOSE
!   ---------

!     This subroutine signals those reports in ODB which are needed
!     for ALADIN data assimilation input.

!   METHOD
!   --------------

!     This subroutine is able to work in two modes, controlled by logical
!     key LOBSONLY.

!     -Selection based on geographical position and observation
!      type (LOBSONLY=.F.).
!      In this mode the program scans through ODB for reports and if
!      the logical key for the observation type of a report is .T.
!      (see namelist NAMFOBS) and it is inside the C+I zone, then
!      the following values will be put into ODB:

!        subtype@hdr=1
!        trlat@hdr=Y coordinate of report on the model grid
!        trlon@hdr=X coordinate of report on the model grid

!      If the LVAR=.F. (CANARI case), then reports in a CANZONE size
!      zone around the C+I domain are also accepted. The coordinates
!      can be computed in two ways: if LNEWGEOM=.F., then the origin of
!      the coordinate system is the "SW" corner of the whole domain
!      otherwise the
!      origin of the coordinate system is the centre of the C+I zone.
!      For the rest of the reports the following values will be set:

!        subtype@hdr=0
!        trlat@hd=RMDI
!        trlon@hdr=RMDI

!      (For RMDI see module YOMANCS)

!     -Selection based on observation type only (LOBSONLY=.T.).
!      In this case the program scans through ODB for reports and
!      if the logical key for the observation type of a report is .T.
!      then the following value will be put into ODB:

!        subtype@hdr=1

!      Otherwise subtype will have a zero value:

!        subtype@hdr=0

!   NAMELISTS
!   ------------

!     For namelist description please see program documentation.

!   AUTHOR
!   ---------

!     W. SADIKI  2001-07

!   MODIFICATIONS
!   ---------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     S. KERTESZ 2001-09-28  rearrangement and selection based on obs type
!     Z. SAHLAOUI  02-04-01  phase to CY25
!     S. KERTESZ 2002-07-05  fixing bugs
!     C. FISCHER 2002-09-19  plug in the model library geometry EGG* and
!                            change SUBTYPE into ZONE
!     C. FISCHER 2002-10-10  introduce REDZONE (reduction inside C+I border)
!     C. FISCHER 2003-04-09  phase to CY26
!     C. FISCHER 2004-03-31  4 redzones (one for each border)
!     Z. SAHLAOUI 2004-10-14 explicit SW corner as origin of the coordinate
!                            system when LNEWGEOM=.F.
!     JD. Gril 24-Nov-2004   Modifs for Mercator Rotated Tilted
!     C. Fischer 2005-04-29  Add new obstypes to cope with Arome
!     JD. Gril 01-Feb-2006   fixing bug and rename namelist variables
!---------------------------------------------------------------------------

USE YOMDB    ,ONLY : O_
USE OML_MOD  ,ONLY : OML_MY_THREAD   !only used in itdef.h just to get ==1_
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE EGGANGLES , ONLY : ANGLE_DOMAIN
USE EGGPACK  , ONLY : LOLA,PARAM_PROJ,XY,LATLON_TO_XY,REF_DATAS, &
 & XY_STD_TO_NEW_ORIGIN,INFO_PP_PRINT
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMLUN    ,ONLY : NULOUT

!---------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: JPOBST=15
LOGICAL :: LVAR,LNEWGEOM,LOBSONLY
LOGICAL :: LSYNOP,LAIREP,LSATOB,LDRIBU,LTEMP,LPILOT,LSATEM,LPAOB,LSCATT
LOGICAL :: LSLIMB,LOBT11,LOBT12,LRADAR,LOBT14,LOBT15
LOGICAL :: LLOBSOK,LLOBSCHK(1:JPOBST)
LOGICAL :: LFMRT
CHARACTER(LEN=80) :: CL_CN
INTEGER(KIND=JPIM) :: INFO(2), JOBS, INBOBS, INBOBSVAR, INBOBSOI, IN=13
INTEGER(KIND=JPIM) :: NFDLUN, NFDLUX, NFDGUX, NFDGUN, IOTP, IOBSSEL(1:JPOBST),IOBSTOTAL(1:JPOBST)

TYPE (LOLA) :: YL_REF_COORD,YL_CEN_COORD,YL_ORIGIN_COORD,YL_ORIGIN0_COORD,&
 & YL_OBS0_COORD,YL_OBS_COORD
TYPE (XY) :: YL_OBS0_XY, YL_OBS_XY
TYPE (PARAM_PROJ) :: YL_P_PJ

REAL(KIND=JPRB) :: ZINFO, ZEXTX, ZEXTY, ZX, ZY, ZX1, ZX2, ZY1, ZY2, ZXL1, ZXL2,&
 & ZYL1, ZYL2, ZLATLIM, ZD2R, ZTPI, ZRT, ZRMDI, ZXHALF, ZYHALF
REAL(KIND=JPRB) :: EFLON0, EFLAT0, EFLONC, EFLATC, EFLON1, EFLAT1, EFDELX, EFDELY
REAL(KIND=JPRB) :: Z_CANZONE, REDZONE, REDZONE_N, REDZONE_S, REDZONE_W, REDZONE_E
REAL(KIND=JPRB) :: Z_ORIGIN_LAT_IN_RAD
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------------

NAMELIST /NAMFCNT/LOBSONLY
NAMELIST /NAMFGEOM/EFLAT0, EFLON0, EFLONC, EFLATC, LFMRT, EFLAT1, EFLON1, EFDELX, EFDELY, &
 & NFDLUN, NFDGUN, NFDLUX, NFDGUX,&
 & Z_CANZONE, LVAR, LNEWGEOM, REDZONE, REDZONE_N, REDZONE_S, REDZONE_W, REDZONE_E
NAMELIST /NAMFOBS/LSYNOP, LAIREP, LSATOB, LDRIBU, LTEMP, LPILOT, LSATEM,&
 & LPAOB, LSCATT, LSLIMB, LOBT11, LOBT12, LRADAR, LOBT14, LOBT15

!---------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "openmp_obs.h"

!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAMFLAG_ODB_SELECT',0,ZHOOK_HANDLE)
!---------------------------------------------------------------------------

print*,"############  ENTERING LAMFLAG_OBS_SELECT #################"

!-------------------------------------------
! Default namelist values
!-------------------------------------------
ZEPS=EPSILON(1.0_JPRB)*100.0_JPRB
REDZONE=0.0_JPRB
REDZONE_N=3.1415927_JPRB
REDZONE_S=3.1415927_JPRB
REDZONE_W=3.1415927_JPRB
REDZONE_E=3.1415927_JPRB

LOBSONLY=.FALSE.
LSYNOP=.TRUE.
LAIREP=.TRUE.
LSATOB=.TRUE.
LDRIBU=.TRUE.
LTEMP=.TRUE.
LPILOT=.TRUE.
LSATEM=.TRUE.
LPAOB=.TRUE.
LSCATT=.TRUE.
LSLIMB=.FALSE.
LOBT11=.FALSE.
LOBT12=.FALSE.
LRADAR=.FALSE.
LOBT14=.FALSE.
LOBT15=.FALSE.
LNEWGEOM=.TRUE.
LFMRT=.FALSE.

!--------------------------------------------
!  Get namelists
!--------------------------------------------

CL_CN='NAMELIST'
OPEN (IN,file=CL_CN,STATUS='UNKNOWN')
READ(IN,NAMFCNT)
READ(IN,NAMFGEOM)
READ(IN,NAMFOBS)
CLOSE(IN)

LLOBSCHK(1)=LSYNOP
LLOBSCHK(2)=LAIREP
LLOBSCHK(3)=LSATOB
LLOBSCHK(4)=LDRIBU
LLOBSCHK(5)=LTEMP
LLOBSCHK(6)=LPILOT
LLOBSCHK(7)=LSATEM
LLOBSCHK(8)=LPAOB
LLOBSCHK(9)=LSCATT
LLOBSCHK(10)=LSLIMB
LLOBSCHK(11)=LOBT11
LLOBSCHK(12)=LOBT12
LLOBSCHK(13)=LRADAR
LLOBSCHK(14)=LOBT14
LLOBSCHK(15)=LOBT15

ZEXTX=1000.0_JPRB*Z_CANZONE/EFDELX
ZEXTY=1000.0_JPRB*Z_CANZONE/EFDELY

! Either actual values were read from namelist, or we reset defaults to redzone
IF (REDZONE_S == 3.1415927_JPRB) REDZONE_S=REDZONE
IF (REDZONE_N == 3.1415927_JPRB) REDZONE_N=REDZONE
IF (REDZONE_W == 3.1415927_JPRB) REDZONE_W=REDZONE
IF (REDZONE_E == 3.1415927_JPRB) REDZONE_E=REDZONE

!------------------------------------------
!   1 - Prepare geographical selection
!------------------------------------------

IF(.NOT.LOBSONLY) THEN

   !------------------------------------------
   ! 1.1 -  Define fundamental constants
   !------------------------------------------

  ZTPI=2._JPRB*asin(1.)
  ZRT=6371229._JPRB
  ZRMDI=-2147483647
  ZD2R=ZTPI/180._JPRB
  ZLATLIM=ZTPI/4.0_JPRB

   !-----------------------------------------------------------
   ! 1.2 -  Creation of structure definition projection type
   !-----------------------------------------------------------
  IF (LFMRT .AND. (ABS(EFLAT0) >= ZEPS)) THEN
    WRITE(NULOUT,*) 'lamflag_odb_select: EFLAT0=',EFLAT0,&
    & ' MUST EQUAL ZERO IF LFMRT IS TRUE!'
    CALL ABOR1('lamflag_odb_select: LFMRT & EFLAT0 INCONSISTENT')
  ENDIF
  YL_REF_COORD%LAT=EFLAT0
  YL_REF_COORD%LON=EFLON0
  YL_CEN_COORD%LAT=EFLATC
  YL_CEN_COORD%LON=EFLONC
  YL_REF_COORD=ANGLE_DOMAIN(YL_REF_COORD,ZTPI,"-+","D")
  YL_CEN_COORD=ANGLE_DOMAIN(YL_CEN_COORD,ZTPI,"-+","D")
  YL_P_PJ=REF_DATAS(YL_REF_COORD,ZRT,YL_CEN_COORD,LFMRT)
  CALL  INFO_PP_PRINT(YL_P_PJ)

   !------------------------------------------------------------------
   ! 1.3 -  Compute the origin of the coordinate system: domain center
   !        when LNEWGEOM or southwest corner otherwise
   !------------------------------------------------------------------

  IF ( LNEWGEOM ) THEN
    YL_ORIGIN0_COORD%LAT=EFLATC
    YL_ORIGIN0_COORD%LON=EFLONC
    YL_ORIGIN_COORD=ANGLE_DOMAIN(YL_ORIGIN0_COORD,ZTPI,"-+","D")
    Z_ORIGIN_LAT_IN_RAD=EFLATC*ZD2R
  ELSE
    YL_ORIGIN0_COORD%LAT=EFLAT1
    YL_ORIGIN0_COORD%LON=EFLON1
    YL_ORIGIN_COORD=ANGLE_DOMAIN(YL_ORIGIN0_COORD,ZTPI,"-+","D")
    Z_ORIGIN_LAT_IN_RAD=EFLAT1*ZD2R
  ENDIF
  print*,'ORIG_COORIN',YL_ORIGIN_COORD%LAT,' ',YL_ORIGIN_COORD%LON

   !------------------------------------------------------------------------
   ! 1.4 - Compute the limits of C+I domain in the working grid
   !------------------------------------------------------------------------

  IF ( LNEWGEOM ) THEN
    ZX1 = - REAL(NFDLUX-NFDLUN)/2._JPRB
    ZX2 =   REAL(NFDLUX-NFDLUN)/2._JPRB
    ZY1 = - REAL(NFDGUX-NFDGUN)/2._JPRB
    ZY2 =   REAL(NFDGUX-NFDGUN)/2._JPRB
  ELSE
    ZX1 = REAL(NFDLUN-1)
    ZX2 = REAL(NFDLUX-1)
    ZY1 = REAL(NFDGUN-1)
    ZY2 = REAL(NFDGUX-1)
    ZXHALF=REAL(NFDLUX-NFDLUN)/2._JPRB
    ZYHALF=REAL(NFDGUX-NFDGUN)/2._JPRB
  ENDIF

  print*,' Limits of C+I before reduction of zone '
  print*,'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

  ZX1 = ZX1 + 1000.0_JPRB*REDZONE_S/EFDELX
  ZX2 = ZX2 - 1000.0_JPRB*REDZONE_N/EFDELX
  ZY1 = ZY1 + 1000.0_JPRB*REDZONE_W/EFDELY
  ZY2 = ZY2 - 1000.0_JPRB*REDZONE_E/EFDELY

  print*,' Limits of C+I after reduction of zone '
  print*,'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

   !---------------------------------------------------------------------------
   ! 1.5 - Compute the limits of the CANARI domain in the working grid
   !       (default value = C+I+1500km)
   !---------------------------------------------------------------------------

  IF (.NOT. LVAR) THEN
    ZXL1 = ZX1 - ZEXTX
    ZXL2 = ZX2 + ZEXTX
    ZYL1 = ZY1 - ZEXTY
    ZYL2 = ZY2 + ZEXTY
    print*,'ZXL1=',ZXL1,' ZXL2=',ZXL2,' ZYL1=',ZYL1,' ZYL2=',ZYL2
  ENDIF
ENDIF

!------------------------------------------------
! 2. get db:
!------------------------------------------------

INFO(:)=0

CALL GETDB('SMALL',0,INBOBS,INFO,0,ZINFO,0,-1,-1,-1,-1,-1,-1)

IF (INBOBS == 0 .AND. LHOOK) CALL DR_HOOK('LAMFLAG_ODB_SELECT',1,ZHOOK_HANDLE)
IF (INBOBS == 0) RETURN

INBOBSVAR=0
INBOBSOI=0
IOBSTOTAL(:)=0
IOBSSEL(:)=0

!----------------------------------------------------------
! 3. Loop over obs if only obstype selection is recquired
!----------------------------------------------------------

IF (LOBSONLY) THEN
  loop_obs1 : DO JOBS=1,INBOBS
    ROBHDR(JOBS,MDB_ZONE_AT_HDR)=0
    IOTP=NINT(ROBHDR(JOBS,MDBOTP))

    IF (IOTP >= 1 .AND. IOTP <= JPOBST) THEN
      IOBSTOTAL(IOTP)=IOBSTOTAL(IOTP)+1
      IF(LLOBSCHK(IOTP)) THEN
        ROBHDR(JOBS,MDB_ZONE_AT_HDR)=1
        IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
      ENDIF
    ELSE
      print *,'INVALID OBSTYPE =', IOTP
    ENDIF
  ENDDO loop_obs1
ENDIF

!----------------------------------------------------------
! 4. - Loop over obs if geogr. (and obstype) selection is
!      recquired
!----------------------------------------------------------

IF (.NOT.LOBSONLY) THEN

  loop_obs2 : DO JOBS=1,INBOBS
    ROBHDR(JOBS,MDB_ZONE_AT_HDR)=0

    IOTP=NINT(ROBHDR(JOBS,MDBOTP))
    YL_OBS0_COORD%LAT=ROBHDR(JOBS,MDBLAT)
    YL_OBS0_COORD%LON=ROBHDR(JOBS,MDBLON)
    YL_OBS_COORD=ANGLE_DOMAIN(YL_OBS0_COORD,ZTPI,"-+","R")
     !print*, 'OBSOLAT:',ROBHDR(JOBS,MDBLAT),'->',YL_OBS_COORD%LAT
     !print*, 'OBSOLON:',ROBHDR(JOBS,MDBLON),'->',YL_OBS_COORD%LON
    IF (IOTP >= 1 .AND. IOTP <= JPOBST) THEN
      LLOBSOK=LLOBSCHK(IOTP)
      IOBSTOTAL(IOTP)=IOBSTOTAL(IOTP)+1
    ELSE
      LLOBSOK=.FALSE.
      print *,'INVALID OBSTYPE =', IOTP
    ENDIF

     !----------------------------------------------------------
     !  Check whether obs-lat is not too far from center-lat.
     !----------------------------------------------------------

    IF ( LLOBSOK .AND. ABS(YL_OBS_COORD%LAT-Z_ORIGIN_LAT_IN_RAD) < ZLATLIM ) THEN

        !---------------------------------------------------------------
        ! Transformation from the sphere to the working grid
        !---------------------------------------------------------------

      YL_OBS0_XY=LATLON_TO_XY(YL_OBS_COORD,YL_P_PJ,ZTPI)

        !print*, 'OBSOX:',(YL_OBS0_XY%X/EFDELX)+ZXHALF
        !print*, 'OBSOY:',(YL_OBS0_XY%Y/EFDELY)+ZXHALF

        !---------------------------------------------------------------
        ! COMPUTE COORDINATES (WITH DOMAIN CENTER/ SW CORNER  AS ORIGIN)
        !---------------------------------------------------------------

      YL_OBS_XY=XY_STD_TO_NEW_ORIGIN(YL_ORIGIN_COORD,YL_OBS0_XY,YL_P_PJ,ZTPI)
      ZX=YL_OBS_XY%X/EFDELX
      ZY=YL_OBS_XY%Y/EFDELY
        !print*, '   OBS:',YL_OBS0_XY%X,YL_OBS0_XY%Y

        !---------------------------
        ! Select C+I
        !---------------------------

      IF ( ZX >= ZX1.AND. ZX <= ZX2.AND.ZY >= ZY1.AND. ZY <= ZY2 ) then
        INBOBSVAR=INBOBSVAR+1
        ROBHDR(JOBS,MDB_ZONE_AT_HDR)=1
        ROBHDR(JOBS,MDBTLA) = ZY
        ROBHDR(JOBS,MDBTLO) = ZX
        IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
           !print*,'ZX_C+I=',ZX,' ZY_C+I=',ZY
           !print*,'lat(obs)_C+I=',YL_OBS0_COORD%LAT/ZD2R,' lon(obs)_C+I=',YL_OBS0_COORD%LON/ZD2R
           !print*, 'OBS:',YL_OBS_COORD%LAT/ZD2R,YL_OBS_COORD%LON/ZD2R,ZX,ZY
      ENDIF

        !------------------------------------------
        ! Select data in the 1500km region around
        ! C+I for CANARI
        !------------------------------------------

      IF ( .NOT.LVAR ) THEN
        IF (( ZX >= ZXL1.AND. ZX < ZX1.AND.ZY >= ZY1.AND. ZY <= ZY2 ).OR.&
           & ( ZX >= ZXL1.AND. ZX <= ZXL2.AND.ZY >= ZYL1.AND. ZY < ZY1 ).OR.&
           & ( ZX >= ZXL1.AND. ZX <= ZXL2.AND.ZY > ZY2.AND. ZY <= ZYL2 ).OR.&
           & ( ZX > ZX2.AND. ZX <= ZXL2.AND.ZY >= ZY1.AND. ZY <= ZY2 )) then
          INBOBSOI=INBOBSOI+1
          ROBHDR(JOBS,MDB_ZONE_AT_HDR)=1
          ROBHDR(JOBS,MDBTLA)=ZY
          ROBHDR(JOBS,MDBTLO)=ZX
          IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
        ENDIF
      ENDIF
    ENDIF

  ENDDO loop_obs2

  !--------------------------------------
  ! Output listing
  !--------------------------------------

  print*,''
  print*,'LAMFLAG: C+I LISTING'
  print*,'------------------------------------'
  print*,'Obs num=',INBOBS
  print*,'Obs for C+I=',INBOBSVAR
  print*,'Obs around C+I for CANARI=',INBOBSOI
  print*,'------------------------------------'
  print*,''

ENDIF

!----------------------------------------------
! 5. put db
!----------------------------------------------

CALL PUTDB('SMALL',0,INBOBS,INFO,0,ZINFO,0)

!------------------------------------------
! 6. Output listing obstype
!------------------------------------------

print*,''
print*,'LAMFLAG: OBSERVATION LISTING'
print*,'---------------------------------------------'
print*,'OBSTYPE      STATUS      TOTAL      SELECTED'
print*,'---------------------------------------------'
print "(A,3x,L8,6x,I7,7X,I7)", " SYNOP ",LLOBSCHK(1),IOBSTOTAL(1),IOBSSEL(1)
print "(A,3x,L8,6x,I7,7X,I7)", " AIREP ",LLOBSCHK(2),IOBSTOTAL(2),IOBSSEL(2)
print "(A,3x,L8,6x,I7,7X,I7)", " SATOB ",LLOBSCHK(3),IOBSTOTAL(3),IOBSSEL(3)
print "(A,3x,L8,6x,I7,7X,I7)", " DRIBU ",LLOBSCHK(4),IOBSTOTAL(4),IOBSSEL(4)
print "(A,3x,L8,6x,I7,7X,I7)", " TEMP  ",LLOBSCHK(5),IOBSTOTAL(5),IOBSSEL(5)
print "(A,3x,L8,6x,I7,7X,I7)", " PILOT ",LLOBSCHK(6),IOBSTOTAL(6),IOBSSEL(6)
print "(A,3x,L8,6x,I7,7X,I7)", " SATEM ",LLOBSCHK(7),IOBSTOTAL(7),IOBSSEL(7)
print "(A,3x,L8,6x,I7,7X,I7)", " PAOB  ",LLOBSCHK(8),IOBSTOTAL(8),IOBSSEL(8)
print "(A,3x,L8,6x,I7,7X,I7)", " SCATT ",LLOBSCHK(9),IOBSTOTAL(9),IOBSSEL(9)
print "(A,3x,L8,6x,I7,7X,I7)", " SLIMB ",LLOBSCHK(10),IOBSTOTAL(10),IOBSSEL(10)
print "(A,3x,L8,6x,I7,7X,I7)", " OBT11 ",LLOBSCHK(11),IOBSTOTAL(11),IOBSSEL(11)
print "(A,3x,L8,6x,I7,7X,I7)", " OBT12 ",LLOBSCHK(12),IOBSTOTAL(12),IOBSSEL(12)
print "(A,3x,L8,6x,I7,7X,I7)", " RADAR ",LLOBSCHK(13),IOBSTOTAL(13),IOBSSEL(13)
print "(A,3x,L8,6x,I7,7X,I7)", " OBT14 ",LLOBSCHK(14),IOBSTOTAL(14),IOBSSEL(14)
print "(A,3x,L8,6x,I7,7X,I7)", " OBT15 ",LLOBSCHK(15),IOBSTOTAL(15),IOBSSEL(15)
print*,''

!---------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('LAMFLAG_ODB_SELECT',1,ZHOOK_HANDLE)
END SUBROUTINE lamflag_odb_select
