MODULE BATOR_UTIL_MOD

!**************************************************************************************************
! Source Filename  | bator_util_mod.F90
! Author           | D. PUECH (CNRM/GMAP/AAD)
! Creation Date    | 
!--------------------------------------------------------------------------------------------------
! Description :
!
!==================================================================================================
! FSIGDZ
! DDFF
! UVCOM
! bator_lamflag
! BATOR_FILTER_RADAR
! BATOR_RADAR_WIND_CLEANER
! map_mfids
!--------------------------------------------------------------------------------------------------
! History :
!           08/07/2009 F. Guillaume : ajout de : print_satsel, print_satsid, print_satsens,
!                                     print_satsurf, SelSclAndFov et SelChannels.
!           16/09/2009 F. Guillaume : déplacement des routines precedentes dans bator_decodbufr_mod
!           07/10/2009 F. Guillaume : supression de la routine bator_ctrltab
!           18/06/2010 F. Guillaume : call to ABOR1() instead using STOP
!           26/09/2012 C. Payan     : map_mfids added (mf map_reportype obverse)
!           31/01/2019 R. El Khatib : fix for single precision compilation
!**************************************************************************************************

USE PARKIND1, ONLY           : JPIM, JPRD, JPIB
USE YOMHOOK, ONLY            : LHOOK, DR_HOOK
USE BATOR_MODULE, ONLY       :  &
                             & batout, nmxsur, radians,idatdeb, idatfin, inbobs, zent,  zentsup, zwagon, clsid, &
                             & ncizon, nciotp, ncilat, ncilon,  ncilet,  nabso,  rabso, ncinlv,  ncitla, ncitlo,&
                             & abor1,  rabsi
USE BATOR_DATETIME_MOD, ONLY : NewDate,ReturnDateArray,TDate,DiffDate
USE YOMDB
USE EGGANGLES, ONLY    : ANGLE_DOMAIN
USE EGGPACK, ONLY      : LOLA, PARAM_PROJ, XY, LATLON_TO_XY, REF_DATAS, &
                       & XY_STD_TO_NEW_ORIGIN, INFO_PP_PRINT

IMPLICIT NONE

CONTAINS

FUNCTION FSIGDZ(PETZS,PETZI,PS,PI,PKZ)  ! bator_yomfonc
  REAL(KIND=JPRD) :: FSIGDZ
  REAL(KIND=JPRD) :: PETZS, PETZI, PS, PI, PKZ
  REAL(KIND=JPRD) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('FSIGDZ',0,ZHOOK_HANDLE)
  FSIGDZ = SQRT( PETZS**2 + PETZI**2 - 2. *PETZS*PETZI/(1.0_JPRD + PKZ * ((PI-PS) * (PI-PS))) )  

  IF (LHOOK) CALL DR_HOOK('FSIGDZ',1,ZHOOK_HANDLE)
END FUNCTION FSIGDZ

!=====================================================================

SUBROUTINE DDFF(zuu,zvv,zdd,zff)

  REAL(KIND=JPRD), INTENT(IN) :: zuu, zvv
  REAL(KIND=JPRD), INTENT(OUT) :: zdd, zff
  REAL(KIND=JPRD) :: RAD2DEG, zdir
  RAD2DEG(zdir) = 57.295779513082323_JPRD * zdir
  REAL(KIND=JPRD) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('DDFF',0,ZHOOK_HANDLE)
  zff = SQRT(zuu*zuu + zvv*zvv)
  IF ((zuu==0).AND.(zvv == 0)) THEN
    zdd=0
  ELSE
    zdd = RAD2DEG(ATAN2(zuu,zvv))+180
  ENDIF
  zdd = NINT(zdd)

  IF (LHOOK) CALL DR_HOOK('DDFF',1,ZHOOK_HANDLE)
END SUBROUTINE DDFF

!=====================================================================

SUBROUTINE UVCOM(zdd,zff,zuu,zvv)

  REAL(KIND=JPRD), INTENT(IN) :: zdd, zff
  REAL(KIND=JPRD), INTENT(OUT) :: zuu, zvv
  REAL(KIND=JPRD) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('UVCOM',0,ZHOOK_HANDLE)

  zuu = -zff * SIN(zdd*RADIANS)
  zvv = -zff * COS(zdd*RADIANS)

  IF (LHOOK) CALL DR_HOOK('UVCOM',1,ZHOOK_HANDLE)
END SUBROUTINE UVCOM

!=====================================================================

SUBROUTINE bator_lamflag
!**************************************************************************************************
!**** *BATOR_LAMFLAG* - Select C+I observations and flag them
!--------------------------------------------------------------------------------------------------
!   PURPOSE
!   ---------
!     This subroutine signals those reports in ODB which are needed
!     for ALADIN data assimilation input.  
!
!   METHOD
!   --------------
!     This subroutine is able to work in two modes, controlled by logical
!     key LOBSONLY.
!
!     -Selection based on geographical position and observation
!      type (LOBSONLY=.F.).
!      In this mode the program scans through ODB for reports and if
!      the logical key for the observation type of a report is .T. 
!      (see namelist NAMFOBS) and it is inside the C+I zone, then
!      the following values will be put into ODB:
!        subtype@hdr=1
!        trlat@hdr=Y coordinate of report on the model grid
!        trlon@hdr=X coordinate of report on the model grid
!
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
! 
!      (For RMDI see module YOMANCS)
!
!     -Selection based on observation type only (LOBSONLY=.T.).
!      In this case the program scans through ODB for reports and 
!      if the logical key for the observation type of a report is .T. 
!      then the following value will be put into ODB:
!        subtype@hdr=1
!
!      Otherwise subtype will have a zero value:
!        subtype@hdr=0
!
!   NAMELISTS
!   ------------
!     For namelist description please see program documentation.
!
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
!     D. Puech               bator adaptation
!     F. Taillefer  12-2015  Force redzone to 0 in canari
!     P. Brousseau  04-2018  cancels forcing redzone to 0 in canari
!**************************************************************************************************

!  Declaration of variables
!-------------------------------------------------------

  INTEGER(KIND=JPIM), PARAMETER :: JPOBST=15
  LOGICAL                       :: LVAR, LNEWGEOM, LOBSONLY
  LOGICAL                       :: LSYNOP, LAIREP, LSATOB, LDRIBU, LTEMP, LPILOT, LSATEM, LPAOB, &
                                 & LSCATT, LSLIMB, LOBT11, LOBT12, LRADAR, LOBT14, LOBT15
  LOGICAL                       :: LLOBSOK, LLOBSCHK(1:JPOBST)
  LOGICAL                       :: LFMRT
  CHARACTER(LEN=80)             :: CL_CN  
  INTEGER(KIND=JPIM)            :: JOBS, INBOBSVAR, INBOBSOI, IN=13, KULOUT=6
  INTEGER(KIND=JPIM)            :: NFDLUN, NFDLUX, NFDGUX, NFDGUN, IOTP, IOBSSEL(1:JPOBST), &
                                 & IOBSTOTAL(1:JPOBST)

  TYPE (LOLA)                   :: YL_REF_COORD, YL_CEN_COORD, YL_ORIGIN_COORD, YL_ORIGIN0_COORD,&
                                 & YL_OBS0_COORD, YL_OBS_COORD
  TYPE (XY)                     :: YL_OBS0_XY, YL_OBS_XY
  TYPE (PARAM_PROJ)             :: YL_P_PJ

  REAL(KIND=JPRD)               :: ZEXTX, ZEXTY, ZX, ZY, ZX1, ZX2, ZY1, ZY2, ZXL1, ZXL2,&
                                 & ZYL1, ZYL2, ZLATLIM, ZD2R, ZTPI, ZRT, ZRMDI, ZXHALF, ZYHALF  
  REAL(KIND=JPRD)               :: EFLON0, EFLAT0, EFLONC, EFLATC, EFLON1, EFLAT1, EFDELX, EFDELY
  REAL(KIND=JPRD)               :: Z_CANZONE, REDZONE, REDZONE_N, REDZONE_S, REDZONE_W, REDZONE_E
  REAL(KIND=JPRD)               :: Z_ORIGIN_LAT_IN_RAD
  REAL(KIND=JPRD)               :: ZEPS
  REAL(KIND=JPRD)               :: ZHOOK_HANDLE


  NAMELIST /NAMFCNT/LOBSONLY
  NAMELIST /NAMFGEOM/EFLAT0, EFLON0, EFLONC, EFLATC, LFMRT, EFLAT1, EFLON1, EFDELX, EFDELY, &
          & NFDLUN, NFDGUN, NFDLUX, NFDGUX,&
          & Z_CANZONE, LVAR, LNEWGEOM, REDZONE, REDZONE_N, REDZONE_S, REDZONE_W, REDZONE_E
  NAMELIST /NAMFOBS/LSYNOP, LAIREP, LSATOB, LDRIBU, LTEMP, LPILOT, LSATEM,&
          & LPAOB, LSCATT, LSLIMB, LOBT11, LOBT12, LRADAR, LOBT14, LOBT15 

#include "openmp_obs.h"

!VERIFICATION
!-------------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',0,ZHOOK_HANDLE)
  write(BATOUT,*)
  write(BATOUT,*) "############  ENTERING LAMFLAG_OBS_SELECT #################"

! Default namelist values
!-------------------------------------------
  ZEPS      = EPSILON(1.0_JPRD)*100.0_JPRD
  REDZONE   = 0.0_JPRD
  REDZONE_N = 3.1415927_JPRD
  REDZONE_S = 3.1415927_JPRD
  REDZONE_W = 3.1415927_JPRD
  REDZONE_E = 3.1415927_JPRD
  Z_CANZONE = 0.0_JPRD

  LOBSONLY  = .FALSE.
  LSYNOP    = .TRUE.
  LAIREP    = .TRUE.
  LSATOB    = .TRUE.
  LDRIBU    = .TRUE.
  LTEMP     = .TRUE.
  LPILOT    = .TRUE.
  LSATEM    = .TRUE.
  LPAOB     = .TRUE.
  LSCATT    = .TRUE.
  LSLIMB    = .FALSE.
  LOBT11    = .FALSE.
  LOBT12    = .FALSE.
  LRADAR    = .TRUE.
  LOBT14    = .FALSE.
  LOBT15    = .FALSE.
  LNEWGEOM  = .TRUE.

  LFMRT     = .FALSE.

!  Get namelists
!--------------------------------------------
  CL_CN = 'NAM_lamflag'
  OPEN (IN,file=CL_CN,STATUS='UNKNOWN')
  READ(IN,NAMFCNT)
  READ(IN,NAMFGEOM)
  READ(IN,NAMFOBS) 
  CLOSE(IN)

  LLOBSCHK(1)  = LSYNOP
  LLOBSCHK(2)  = LAIREP
  LLOBSCHK(3)  = LSATOB
  LLOBSCHK(4)  = LDRIBU
  LLOBSCHK(5)  = LTEMP
  LLOBSCHK(6)  = LPILOT
  LLOBSCHK(7)  = LSATEM
  LLOBSCHK(8)  = LPAOB
  LLOBSCHK(9)  = LSCATT
  LLOBSCHK(10) = LSLIMB
  LLOBSCHK(11) = LOBT11
  LLOBSCHK(12) = LOBT12
  LLOBSCHK(13) = LRADAR
  LLOBSCHK(14) = LOBT14
  LLOBSCHK(15) = LOBT15
 
  ZEXTX = 1000.0_JPRD*Z_CANZONE/EFDELX
  ZEXTY = 1000.0_JPRD*Z_CANZONE/EFDELY 

!  IF (.NOT.LVAR) REDZONE = 0.0_JPRD
 
! Either actual values were read from namelist, or we reset defaults to redzone
!--------------------------------------------
  IF (REDZONE_S == 3.1415927_JPRD) REDZONE_S = REDZONE
  IF (REDZONE_N == 3.1415927_JPRD) REDZONE_N = REDZONE
  IF (REDZONE_W == 3.1415927_JPRD) REDZONE_W = REDZONE
  IF (REDZONE_E == 3.1415927_JPRD) REDZONE_E = REDZONE

!   1 - Prepare geographical selection
!------------------------------------------
  IF(.NOT.LOBSONLY) THEN
  
   ! 1.1 -  Define fundamental constants
   !------------------------------------------
    ZTPI = 2.0_JPRD*ASIN(1.0_JPRD)
    ZRT  = 6371229._JPRD
    ZRMDI = -2147483647
    ZD2R = ZTPI/180._JPRD
    ZLATLIM = ZTPI/4.0_JPRD

   ! 1.2 -  Creation of structure definition projection type
   !-----------------------------------------------------------
    IF (LFMRT .AND. (ABS(EFLAT0) >= ZEPS)) THEN
      WRITE(KULOUT,*) 'bator_lamflag: EFLAT0=',EFLAT0,&
                     & ' MUST EQUAL ZERO IF LFMRT IS TRUE!'
      CALL ABOR1('bator_lamflag: LFMRT & EFLAT0 INCONSISTENT')
    ENDIF    
    YL_REF_COORD%LAT = EFLAT0
    YL_REF_COORD%LON = EFLON0
    YL_CEN_COORD%LAT = EFLATC
    YL_CEN_COORD%LON = EFLONC
    YL_REF_COORD     = ANGLE_DOMAIN(YL_REF_COORD,REAL(ZTPI,KIND=jprd),"-+","D")
    YL_CEN_COORD     = ANGLE_DOMAIN(YL_CEN_COORD,REAL(ZTPI,KIND=jprd),"-+","D")
    YL_P_PJ          = REF_DATAS(YL_REF_COORD,REAL(ZRT,KIND=jprd),YL_CEN_COORD,LFMRT)
    CALL  INFO_PP_PRINT(YL_P_PJ)
 
   ! 1.3 -  Compute the origin of the coordinate system: domain center
   !        when LNEWGEOM or southwest corner otherwise
   !------------------------------------------------------------------
    IF ( LNEWGEOM ) THEN
      YL_ORIGIN0_COORD%LAT = EFLATC
      YL_ORIGIN0_COORD%LON = EFLONC
      YL_ORIGIN_COORD      = ANGLE_DOMAIN(YL_ORIGIN0_COORD,REAL(ZTPI,KIND=jprd),"-+","D")
      Z_ORIGIN_LAT_IN_RAD  = EFLATC*ZD2R
    ELSE
      YL_ORIGIN0_COORD%LAT = EFLAT1
      YL_ORIGIN0_COORD%LON = EFLON1
      YL_ORIGIN_COORD      = ANGLE_DOMAIN(YL_ORIGIN0_COORD,REAL(ZTPI,KIND=jprd),"-+","D")
      Z_ORIGIN_LAT_IN_RAD  = EFLAT1*ZD2R
    ENDIF
    WRITE(BATOUT,*) 'ORIG_COORIN',YL_ORIGIN_COORD%LAT,' ',YL_ORIGIN_COORD%LON

   ! 1.4 - Compute the limits of C+I domain in the working grid
   !------------------------------------------------------------------------    
    IF ( LNEWGEOM ) THEN
      ZX1 = - REAL(NFDLUX-NFDLUN)/2._JPRD
      ZX2 =   REAL(NFDLUX-NFDLUN)/2._JPRD
      ZY1 = - REAL(NFDGUX-NFDGUN)/2._JPRD
      ZY2 =   REAL(NFDGUX-NFDGUN)/2._JPRD
    ELSE 
      ZX1 = REAL(NFDLUN-1)
      ZX2 = REAL(NFDLUX-1)
      ZY1 = REAL(NFDGUN-1)
      ZY2 = REAL(NFDGUX-1)
      ZXHALF=REAL(NFDLUX-NFDLUN)/2._JPRD
      ZYHALF=REAL(NFDGUX-NFDGUN)/2._JPRD
    ENDIF 

    WRITE(BATOUT,*) ' Limits of C+I before reduction of zone '
    WRITE(BATOUT,*) 'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

    ZX1 = ZX1 + 1000.0_JPRD*REDZONE_S/EFDELX
    ZX2 = ZX2 - 1000.0_JPRD*REDZONE_N/EFDELX
    ZY1 = ZY1 + 1000.0_JPRD*REDZONE_W/EFDELY
    ZY2 = ZY2 - 1000.0_JPRD*REDZONE_E/EFDELY

    WRITE(BATOUT,*) ' Limits of C+I after reduction of zone '
    WRITE(BATOUT,*) 'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

   ! 1.5 - Compute the limits of the CANARI domain in the working grid 
   !       (default value = C+I+1500km)
   !--------------------------------------------------------------------------- 
    IF (.NOT. LVAR) THEN
      ZXL1 = ZX1 - ZEXTX
      ZXL2 = ZX2 + ZEXTX
      ZYL1 = ZY1 - ZEXTY
      ZYL2 = ZY2 + ZEXTY
      WRITE(BATOUT,*) 'ZXL1=',ZXL1,' ZXL2=',ZXL2,' ZYL1=',ZYL1,' ZYL2=',ZYL2
    ENDIF
  ENDIF

! 2. "get db"
!------------------------------------------------ 
  IF (INBOBS == 0 .AND. LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',1,ZHOOK_HANDLE)
  IF (INBOBS == 0) RETURN
  
  INBOBSVAR    = 0
  INBOBSOI     = 0
  IOBSTOTAL(:) = 0
  IOBSSEL(:)   = 0

! 3. Loop over obs if only obstype selection is recquired
!---------------------------------------------------------- 
  IF (LOBSONLY) THEN   
    loop_obs1 : DO JOBS=1,INBOBS
      ZENT(JOBS,NCIZON) = 0 
      IOTP = NINT(ZENT(JOBS,NCIOTP))
    
      IF (IOTP >= 1 .AND. IOTP <= JPOBST) THEN
        IOBSTOTAL(IOTP) = IOBSTOTAL(IOTP) + 1
        IF(LLOBSCHK(IOTP)) THEN
          ZENT(JOBS,NCIZON) = 1
          IOBSSEL(IOTP)     = IOBSSEL(IOTP) + 1
        ENDIF
      ELSE
        WRITE(BATOUT,*) 'INVALID OBSTYPE =', IOTP
      ENDIF 
    ENDDO loop_obs1
  ENDIF 

! 4. - Loop over obs if geogr. (and obstype) selection is
!      recquired
!---------------------------------------------------------- 
  IF (.NOT.LOBSONLY) THEN 
   
    loop_obs2 : DO JOBS=1,INBOBS
      ZENT(JOBS,NCIZON) = 0 
   
      IOTP              = NINT(ZENT(JOBS,NCIOTP))
      YL_OBS0_COORD%LAT = ZENT(JOBS,NCILAT) * ZD2R
      YL_OBS0_COORD%LON = ZENT(JOBS,NCILON) * ZD2R
      YL_OBS_COORD      = ANGLE_DOMAIN(YL_OBS0_COORD,REAL(ZTPI,KIND=jprd),"-+","R")
     !write(BATOUT,*)  'OBSOLAT:',ZENT(JOBS,NCILAT)*ZD2R,'->',YL_OBS_COORD%LAT
     !write(BATOUT,*)  'OBSOLON:',ZENT(JOBS,NCILON)*ZD2R,'->',YL_OBS_COORD%LON
      IF (IOTP >= 1 .AND. IOTP <= JPOBST) THEN
        LLOBSOK         = LLOBSCHK(IOTP)
        IOBSTOTAL(IOTP) = IOBSTOTAL(IOTP) + 1    
      ELSE
        LLOBSOK = .FALSE.
        WRITE(BATOUT,*) 'INVALID OBSTYPE =', IOTP
      ENDIF 
    
     !  Check whether obs-lat is not too far from center-lat.
     !----------------------------------------------------------
      IF ( LLOBSOK .AND. ABS(YL_OBS_COORD%LAT-Z_ORIGIN_LAT_IN_RAD) < ZLATLIM ) THEN
       
        ! Transformation from the sphere to the working grid
        !---------------------------------------------------------------
        YL_OBS0_XY = LATLON_TO_XY(YL_OBS_COORD,YL_P_PJ,REAL(ZTPI,KIND=jprd))

        !write(BATOUT,*)  'OBSOX:',(YL_OBS0_XY%X/EFDELX)+ZXHALF,YL_OBS0_XY%X,EFDELX,ZXHALF
        !write(BATOUT,*)  'OBSOY:',(YL_OBS0_XY%Y/EFDELY)+ZXHALF

        ! COMPUTE COORDINATES (WITH DOMAIN CENTER/ SW CORNER  AS ORIGIN)
        !---------------------------------------------------------------
        YL_OBS_XY = XY_STD_TO_NEW_ORIGIN(YL_ORIGIN_COORD,YL_OBS0_XY,YL_P_PJ,REAL(ZTPI,KIND=jprd))
        ZX        = YL_OBS_XY%X/EFDELX
        ZY        = YL_OBS_XY%Y/EFDELY
        !write(BATOUT,*)  '   OBS:',YL_OBS0_XY%X,YL_OBS0_XY%Y
  
        ! Select C+I 
        !---------------------------
        IF ( ZX >= ZX1.AND. ZX <= ZX2.AND.ZY >= ZY1.AND. ZY <= ZY2 ) THEN
          INBOBSVAR         = INBOBSVAR+1
          ZENT(JOBS,NCIZON) = 1
          ZENT(JOBS,NCITLA) = ZY
          ZENT(JOBS,NCITLO) = ZX 
          IOBSSEL(IOTP)     =IOBSSEL(IOTP)+1
           !write(BATOUT,*) 'ZX_C+I=',ZX,' ZY_C+I=',ZY
           !write(BATOUT,*) 'lat(obs)_C+I=',YL_OBS0_COORD%LAT/ZD2R,' lon(obs)_C+I=',YL_OBS0_COORD%LON/ZD2R
           !write(BATOUT,*)  'OBS:',YL_OBS_COORD%LAT/ZD2R,YL_OBS_COORD%LON/ZD2R,ZX,ZY
        ENDIF
  
        ! Select data in the 1500km region around 
        ! C+I for CANARI
        !------------------------------------------
        IF ( .NOT.LVAR ) THEN
          IF (( ZX >= ZXL1.AND. ZX < ZX1.AND.ZY >= ZY1.AND. ZY <= ZY2 ).OR.&
             & ( ZX >= ZXL1.AND. ZX <= ZXL2.AND.ZY >= ZYL1.AND. ZY < ZY1 ).OR.&
             & ( ZX >= ZXL1.AND. ZX <= ZXL2.AND.ZY > ZY2.AND. ZY <= ZYL2 ).OR.&
             & ( ZX > ZX2.AND. ZX <= ZXL2.AND.ZY >= ZY1.AND. ZY <= ZY2 )) THEN  
            INBOBSOI          = INBOBSOI+1
            ZENT(JOBS,NCIZON) = 1
            ZENT(JOBS,NCITLA) = ZY
            ZENT(JOBS,NCITLO) = ZX
            IOBSSEL(IOTP)     = IOBSSEL(IOTP)+1
          ENDIF
        ENDIF
      ENDIF
  
    ENDDO loop_obs2
  
  ! Output listing
  !--------------------------------------
    WRITE(BATOUT,*) '' 
    WRITE(BATOUT,*) 'LAMFLAG: C+I LISTING'
    WRITE(BATOUT,*) '------------------------------------' 
    WRITE(BATOUT,*) 'Obs num=',INBOBS
    WRITE(BATOUT,*) 'Obs for C+I=',INBOBSVAR
    WRITE(BATOUT,*) 'Obs around C+I for CANARI=',INBOBSOI
    WRITE(BATOUT,*) '------------------------------------'  
    WRITE(BATOUT,*) ''

  ENDIF


! 5. Output listing obstype
!------------------------------------------
  WRITE(BATOUT,*) ''
  WRITE(BATOUT,*) 'LAMFLAG: OBSERVATION LISTING'
  WRITE(BATOUT,*) '---------------------------------------------'
  WRITE(BATOUT,*) 'OBSTYPE      STATUS      TOTAL      SELECTED'
  WRITE(BATOUT,*) '---------------------------------------------'
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " SYNOP ",LLOBSCHK(1),IOBSTOTAL(1),IOBSSEL(1)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " AIREP ",LLOBSCHK(2),IOBSTOTAL(2),IOBSSEL(2)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " SATOB ",LLOBSCHK(3),IOBSTOTAL(3),IOBSSEL(3)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " DRIBU ",LLOBSCHK(4),IOBSTOTAL(4),IOBSSEL(4)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " TEMP  ",LLOBSCHK(5),IOBSTOTAL(5),IOBSSEL(5)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " PILOT ",LLOBSCHK(6),IOBSTOTAL(6),IOBSSEL(6)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " SATEM ",LLOBSCHK(7),IOBSTOTAL(7),IOBSSEL(7)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " PAOB  ",LLOBSCHK(8),IOBSTOTAL(8),IOBSSEL(8)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " SCATT ",LLOBSCHK(9),IOBSTOTAL(9),IOBSSEL(9)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " SLIMB ",LLOBSCHK(10),IOBSTOTAL(10),IOBSSEL(10)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT11 ",LLOBSCHK(11),IOBSTOTAL(11),IOBSSEL(11)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT12 ",LLOBSCHK(12),IOBSTOTAL(12),IOBSSEL(12)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " RADAR ",LLOBSCHK(13),IOBSTOTAL(13),IOBSSEL(13)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT14 ",LLOBSCHK(14),IOBSTOTAL(14),IOBSSEL(14)
  WRITE(BATOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT15 ",LLOBSCHK(15),IOBSTOTAL(15),IOBSSEL(15)
  WRITE(BATOUT,*)

  IF (LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE bator_lamflag

!=============================================================

SUBROUTINE BATOR_FILTER_RADAR(cvar,ztent,ztwag,kbw,klw,i_elev,nb_elev,NLIN,NCOL)
!#############################################################
!
! Routine effectuant le filtrage median de la vitesse radiale Doppler
!
! NLIN,NCOL : nombre delignes et de colonnes du tableau (en general 512 x 512)
! DX,DY: demie-largeur de la fenetre de filtrage
!   (2*DX+1)*(2*DY+1) donne le nombre total maximal de points dans la fenetre de filtrage
! COEFMEDIAN=% du nomre de pixels non manquants necessaires pour
!   le calcul de la mediane
!
!  Th. Montmerle (CNRM/GMAP) : fevrier 2007

! Declarations
!--------------
  INTEGER(KIND=JPIM), INTENT(IN) :: klw, i_elev, nb_elev
  INTEGER(KIND=JPIB), INTENT(IN) :: kbw
  INTEGER(KIND=JPIM), INTENT(IN) :: NLIN, NCOL
  REAL(KIND=JPRD), INTENT(INOUT) :: ztent(NLIN*NCOL,NCILET)
  REAL(KIND=JPRD), INTENT(INOUT) :: ztwag(kbw,klw)
  CHARACTER(len=4), INTENT(IN)   :: cvar

  REAL(KIND=JPRD), PARAMETER     :: ZVRMAX     = 60.
  INTEGER(KIND=JPIM), PARAMETER  :: DX         = 2
  INTEGER(KIND=JPIM), PARAMETER  :: DY         = 2
  INTEGER(KIND=JPIM), PARAMETER  :: COEFMEDIAN = 50
  REAL(KIND=JPRD), ALLOCATABLE   :: PTAB_FILTRE(:,:)
  REAL(KIND=JPRD), ALLOCATABLE   :: PTAB_LOC(:), PSORT_TAB_LOC(:)
  REAL(KIND=JPRD)                :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM),ALLOCATABLE :: NBWAG(:,:)
  INTEGER(KIND=JPIM)             :: NELT, II, JJ, KI, KJ, KK, IMIN, IMAX, JMIN, JMAX
  INTEGER(KIND=JPIM)             :: ICOUNT, iobs, iw, ioff, iret, iretalloc
!-----------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR_FILTER_RADAR',0,ZHOOK_HANDLE)

  WRITE(BATOUT,*) '- MEDIAN FILTER FOR ',cvar
! nombre d elements du sous-tableau:
  NELT = (2*DX+1)*(2*DY+1)

  ALLOCATE(PTAB_FILTRE(NCOL,NLIN),NBWAG(NCOL,NLIN),STAT=iretalloc)
  IF (iretalloc /= 0) CALL Abor1('** ERROR : BATOR_FILTER_RADAR() cannot allocate memory for PTAB_FILTRE(:,:),NBWAG(:,:)')
  NBWAG(:,:) = 0

   SELECT CASE(cvar)
  CASE ('REFL')
    ioff = 0
  CASE ('DOPW')
    ioff = 2
  CASE DEFAULT
    iret = 1
  END SELECT

  DO JJ=1,NLIN
    DO II=1,NCOL
      iobs = II + (JJ-1)*NCOL
      iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      IF (ztwag(iw+ioff,4) /= RABSO) NBWAG(II,JJ) = 1
      PTAB_FILTRE(II,JJ) = ztwag(iw+ioff,4)
    ENDDO
  ENDDO

  DO JJ=1,NLIN
    JMIN = JJ-DY
    JMAX = JJ+DY
    IF (JMIN < 1) JMIN = 1
    IF (JMAX > NLIN) JMAX = NLIN
    DO II=1,NCOL
      IMIN = II-DX
      IMAX = II+DX
      IF (IMIN < 1) IMIN = 1
      IF (IMAX > NCOL) IMAX = NCOL

      ICOUNT = 0
      DO KI=IMIN,IMAX
        DO KJ=JMIN,JMAX
          iobs = KI + (KJ-1)*NCOL
          iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
          IF (ABS(ztwag(iw+ioff,4)) < ZVRMAX) ICOUNT = ICOUNT+1
        ENDDO
      ENDDO
      IF (FLOAT(ICOUNT)*100. > (NELT*COEFMEDIAN)) THEN
        ALLOCATE(PTAB_LOC(ICOUNT),PSORT_TAB_LOC(ICOUNT),STAT=iretalloc)
        IF (iretalloc /= 0) CALL Abor1('** ERROR : BATOR_FILTER_RADAR() cannot allocate memory for PTAB_LOC(:), PSORT_TAB_LOC(:)')
        KK = 0
        DO KI=IMIN,IMAX
          DO KJ=JMIN,JMAX
          iobs = KI + (KJ-1)*NCOL
            iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
            IF (ABS(ztwag(iw+ioff,4)) < ZVRMAX) THEN
              KK = KK+1
              PTAB_LOC(KK) = ztwag(iw+ioff,4)
            ENDIF
          ENDDO
        ENDDO

        !* Classement des valeurs du tableau
        PSORT_TAB_LOC = PTAB_LOC
        DO KK=2,ICOUNT
          DO KI=1,KK-1
            IF (PSORT_TAB_LOC(KK) < PSORT_TAB_LOC(KI)) THEN
               DO KJ=KK-1,KI,-1
                 PSORT_TAB_LOC(KJ+1) = PSORT_TAB_LOC(KJ)
               ENDDO
               PSORT_TAB_LOC(KI) = PTAB_LOC(KK)
            ENDIF
          ENDDO
        ENDDO

        !* Median value
        PTAB_FILTRE(II,JJ) = PSORT_TAB_LOC(ICOUNT/2+1)
        DEALLOCATE(PTAB_LOC)
        DEALLOCATE(PSORT_TAB_LOC)
      ELSE
        PTAB_FILTRE(II,JJ) = RABSO
      ENDIF
    ENDDO
  ENDDO

  DO JJ=1,NLIN
    DO II=1,NCOL
      iobs = II + (JJ-1)*NCOL
      iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      IF (PTAB_FILTRE(II,JJ) == RABSO) THEN
        IF (NBWAG(II,JJ) == 1) ztent(iobs,NCINLV) = ztent(iobs,NCINLV) - 1
      ELSE
        IF (NBWAG(II,JJ) == 0) ztent(iobs,NCINLV) = ztent(iobs,NCINLV) + 1
      ENDIF
! obs which were RABSO before and now are /=RABSO have a quality flag=9.
      IF (ztwag(iw+ioff,4) == RABSO .AND. PTAB_FILTRE(II,JJ) /= RABSO) THEN
         ztwag(iw+ioff,8) = 9.
      ENDIF
      ztwag(iw+ioff,4) = PTAB_FILTRE(II,JJ)
    ENDDO
  ENDDO

  DEALLOCATE(NBWAG)

  IF (LHOOK) CALL DR_HOOK('BATOR_FILTER_RADAR',1,ZHOOK_HANDLE)

END SUBROUTINE BATOR_FILTER_RADAR

!=============================================================

SUBROUTINE BATOR_RADAR_WIND_CLEANER(cvar,ztent,ztwag,kbw,klw,i_elev,nb_elev,NLIN,NCOL,filter,EMPTY)
!#############################################################
!
! Routine effectuant l'elimination des pixels mauvais 
! ou des elevations avec un probleme de CAF (Capture Automatique de Frequence`)
! pour la vitesse radiale.
!
! NLIN,NCOL : nombre delignes et de colonnes du tableau (en general 512 x 512)
! DX,DY: demie-largeur de la fenetre de filtrage: 
! DX=DY=2 pour le premier call (avant le filtre median)
! DX=DY=1 pour le deuxieme call (apres le filtre median)
!   (2*DX+1)*(2*DY+1) donne le nombre total maximal de points dans la fenetre de filtrage
! COEFMEDIAN= nombre minimum de pixels pour le calcul des moyennes (MEAN_ERR et MEAN_VAL)
!
!  C. Faccani (CNRM/GMAP) : Mars 2007
!  F. Guillaume 07/2012   : bugfix
! -------------------------------------------------------------------------

! Declarations
!--------------
  TYPE error
    REAL(KIND=JPRD)    :: ERR
    INTEGER(KIND=JPIM) :: IX, JY
  END TYPE error

  TYPE(error), ALLOCATABLE    :: LINE(:)
  TYPE(error)                 :: TEMP

  INTEGER(KIND=JPIM), INTENT(IN) :: klw,i_elev,nb_elev
  INTEGER(KIND=JPIB), INTENT(IN) :: kbw
  INTEGER(KIND=JPIM), INTENT(IN) :: NLIN,NCOL
  REAL(KIND=JPRD), INTENT(INOUT) :: ztent(NLIN*NCOL,NCILET)
  REAL(KIND=JPRD), INTENT(INOUT) :: ztwag(kbw,klw)
  INTEGER(KIND=JPIM)   :: DX, DY
  CHARACTER(len=4), INTENT(IN)   :: cvar
  LOGICAL :: filter        ! .TRUE. analyse des elevations  --> MEAN_VAL=5
                           ! .FALSE. elimination des pixels --> MEAN_VAL=10
  LOGICAL   :: EMPTY       ! .FALSE. = doppler radar ---> wind available

  INTEGER(KIND=JPIM), PARAMETER :: COEFMEDIAN=5
  REAL(KIND=JPRD)   ,ALLOCATABLE  :: PTAB(:,:)
  REAL(KIND=JPRD) ::  MEAN_ERR , MEAN_VAL, THRESHOLD
  REAL(KIND=JPRD) :: ZHOOK_HANDLE
  INTEGER(KIND=JPIM),ALLOCATABLE   :: NBWAG(:,:)
  INTEGER(KIND=JPIM) ::  II,JJ,KI,KJ,KK
  INTEGER(KIND=JPIM) ::  ptab_obs_init, ptab_obs_final
  REAL(KIND=jprd)    ::  ptab_obs_ratio
  INTEGER(KIND=JPIM) ::  icount, iobs, iw, iretalloc
!-----------------------------------------
  IF (LHOOK) CALL DR_HOOK('BATOR_RADAR_WIND_CLEANER',0,ZHOOK_HANDLE)

  IF (filter) THEN
    WRITE(BATOUT,*) '- FILTER CLEANER for elevation check'
  ELSE
    WRITE(BATOUT,*) '- FILTER CLEANER for pixel check'
  ENDIF

  DX = 2
  DY = 2

  ALLOCATE (LINE((2*DX+1)*(2*DY+1)),PTAB(NCOL,NLIN),NBWAG(NCOL,NLIN),STAT=iretalloc)
  IF (iretalloc /= 0) CALL Abor1('** ERROR : BATOR_RADAR_WIND_CLEANER() cannot allocate memory for LINE(:),PTAB(:,:),NBWAG(:,:)')
  NBWAG(:,:) = 0

  EMPTY = .FALSE.

  IF (cvar /= 'DOPW') CALL Abor1('BATOR_RADAR_WIND_CLEANER: BAD ARGUMENT !!')

  DO JJ=1,NLIN
    DO II=1,NCOL
      iobs = II + (JJ-1)*NCOL
      iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      IF(ztwag(iw+2,4) /= RABSO) NBWAG(II,JJ)=1
      PTAB(II,JJ) = ztwag(iw+2,4)
    ENDDO
  ENDDO

  IF (COUNT(NBWAG==1) == 0) THEN    ! no radar wind available
    EMPTY = .TRUE.
    WRITE(BATOUT,*)' NO RADAR WIND'
    IF (ALLOCATED(LINE)) DEALLOCATE(LINE)
    IF (ALLOCATED(PTAB)) DEALLOCATE(PTAB)
    IF (ALLOCATED(NBWAG)) DEALLOCATE(NBWAG)
    IF (LHOOK) CALL DR_HOOK('BATOR_RADAR_WIND_CLEANER',1,ZHOOK_HANDLE)
    RETURN  
  ENDIF


  ptab_obs_init= COUNT (ABS(PTAB) <= 60._JPRD)
  WRITE(BATOUT,*)'   Begin of Cleaner. N of obs :', ptab_obs_init

  DO JJ=1,NLIN
    DO II=1,NCOL

    KK = 0

! abs(60 m/s) is the maximum speed for French radars  
!---------------------------------------------- 

 if_value_exists :    IF (ABS(PTAB(II,JJ)) < 60.) THEN

        DO KI=-DX,DX
          DO KJ=-DY,DY
            IF (KI == 0 .AND. KJ == 0.) CYCLE

            IF (((II+KI) > 0 .AND. (II+KI) <= NCOL) .AND. &
               & ((JJ+KJ) > 0 .AND. (JJ+KJ) <= NLIN))  THEN
              IF (ABS(PTAB(II+KI,JJ+KJ)) < 60.) THEN
                KK=KK+1
                LINE(KK)%ERR = PTAB(II,JJ) - PTAB(II+KI,JJ+KJ)
                LINE(KK)%IX  = II+KI
                LINE(KK)%JY  = JJ+KJ
              ENDIF
            ENDIF
          ENDDO
        ENDDO

        if_of_kk :  IF ( KK > 0 ) THEN

 ! order the errors from the smallest to the biggest 
 ! -------------------------------------------------
          DO KI= 1,KK-1
            DO KJ = KI+1, KK
              IF (LINE(KI)%ERR > LINE(KJ)%ERR) THEN
                TEMP = LINE(KI)
                LINE(KI)=LINE(KJ)
                LINE(KJ)= TEMP 
              ENDIF
            ENDDO
          ENDDO

 !   DO KI= 1,KK
 ! write(BATOUT, *)'ordered errors: ', LINE(KI), PTAB(LINE(KI)%IX,LINE(KI)%JY)
 !   ENDDO

          MEAN_ERR  = 0.
          MEAN_VAL = 0.
          IF (MOD(KK, 2) == 0  .AND. KK >= (COEFMEDIAN - 1)) THEN

            MEAN_ERR =( LINE(KK/2)%ERR + LINE(KK/2 +1)%ERR )/2.
            MEAN_VAL= (PTAB(LINE(KK/2)%IX,LINE(KK/2)%JY) + &
                    &  PTAB(LINE(KK/2 +1)%IX,LINE(KK/2 +1)%JY) )/2.

          ELSEIF ( (MOD(KK, 2) /= 0) .AND. KK >= COEFMEDIAN ) THEN

            DO KI = NINT(FLOAT(KK)/2.) -1, NINT(FLOAT(KK)/2.) +1
              MEAN_ERR = MEAN_ERR + LINE(KI)%ERR
              MEAN_VAL= MEAN_VAL + PTAB(LINE(KI)%IX,LINE(KI)%JY)
            ENDDO

            MEAN_ERR = MEAN_ERR /3.
            MEAN_VAL= MEAN_VAL /3.
          ELSE  ! not enough obs
            PTAB(II,JJ)  = RABSO  
            CYCLE
          ENDIF


          IF (filter) THEN  
            THRESHOLD = 5.   ! elevation check 
          ELSE               
            THRESHOLD = 10.  ! pixel check
          ENDIF
          IF (ABS(PTAB(II,JJ) - MEAN_VAL) > THRESHOLD)  THEN
            IF (filter) THEN
              PTAB(II,JJ)  = RABSO   ! remove the obs if elevation check
            ELSE
              PTAB(II,JJ)  = MEAN_VAL ! change the obs if pixel check
            ENDIF
          ELSE

            DO KI= 1,KK
              IF (ABS(MEAN_ERR - LINE(KI)%ERR) > 10.) THEN    ! error > 10 m/s --->
                PTAB(LINE(KI)%IX,LINE(KI)%JY)=RABSO   ! valore eliminato
              ENDIF
            ENDDO
          ENDIF

        ELSE    ! if_of_kk
       
 !  KK=0 ---> no other observations around! this is noise

          PTAB(II,JJ)  = RABSO
      
        ENDIF   if_of_kk
   
      ENDIF if_value_exists
    ENDDO
  ENDDO

  DEALLOCATE (LINE)

  ptab_obs_final =  COUNT (ABS(PTAB) <= 60.)
  ptab_obs_ratio = 0.
  IF (ptab_obs_init > 0) THEN
    ptab_obs_ratio = FLOAT(ptab_obs_final) / FLOAT(ptab_obs_init)
  ENDIF

  WRITE(BATOUT,*)'   End of Cleaner. N of obs :', ptab_obs_final
  WRITE(BATOUT,'(F6.1,a)') ptab_obs_ratio*100., &
                         & '%  observations left'
!----------------------------------------------

  IF (filter) THEN       ! elevation check

    IF (ptab_obs_ratio <= 0.15 ) THEN  !only 15% of obs saved. discard all

      WRITE(BATOUT,*)' '
      WRITE(BATOUT,*) ' !!!!!!  ELEVATION WRONG !!!!!!!   ----> all data rejected'
      WRITE(BATOUT,*)' '
      EMPTY= .TRUE.      ! don't use this observation

      icount =0
      DO JJ=1,NLIN
        DO II=1,NCOL
          iobs = II + (JJ-1)*NCOL
          iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
          ztwag((iw+2),4) = RABSO 
          IF (NBWAG(II,JJ) == 1) THEN
            ztent(iobs,NCINLV) = ztent(iobs,NCINLV) - 1
            icount = icount + 1
          ENDIF
        ENDDO
      ENDDO
      WRITE(BATOUT,*)' obs eliminate ', icount
    ENDIF
  ELSE            ! pixel check
   
    DO JJ=1,NLIN
      DO II=1,NCOL
        iobs = II + (JJ-1)*NCOL
        iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
        ztwag((iw+2),4) = PTAB(II,JJ)
        IF (PTAB(II,JJ) == RABSO .AND. NBWAG(II,JJ) == 1) &  ! value changed to RABSO by cleaner
          &  ztent(iobs,NCINLV) = ztent(iobs,NCINLV) - 1
      ENDDO
    ENDDO

  ENDIF

  IF (ALLOCATED(LINE)) DEALLOCATE(LINE)
  IF (ALLOCATED(PTAB)) DEALLOCATE(PTAB)
  IF (ALLOCATED(NBWAG)) DEALLOCATE(NBWAG)

  IF (LHOOK) CALL DR_HOOK('BATOR_RADAR_WIND_CLEANER',1,ZHOOK_HANDLE)

END SUBROUTINE BATOR_RADAR_WIND_CLEANER
!=============================================================

SUBROUTINE map_mfids(groupid, satid, obstype, codetype, sensor, reportype, satinst)
!#########################################################################################
!
! Routine doing mapping between obs subsets ids from the IFS/AAA's old world to a new world,
!   based on (ECMWF/...?) ODB governance, http://data-portal.ecmwf.int/odbgov/
! Try to paste to ECMWF routine ~odb/cma2odb/map_reportype, for what is useful for MF (and
!   Harmonie?) use.
!
! Author: christophe.payan@meteo.fr Date:27/09/2012 Base: cy38t1_r2, cy38t1
!
! Modifications:
!                31/07/13 : F. Guillaume : add mapping for MHS
!                22/08/13 : F. Guillaume  :add mapping for MF's data except
!                           SYNOR, RADOMEH, PAOBVENT and RADAR (not referenced and to
!                           be validated ? at ECMWF)
!#########################################################################################

! Declarations
!--------------

integer(kind=JPIM), intent(out)  :: groupid
integer(kind=JPIM), intent(in)   :: sensor, satid
integer(kind=JPIM), intent(in)   :: obstype, codetype
integer(kind=JPIM), intent(out)  :: reportype, satinst
real(kind=JPRD) :: ZHOOK_HANDLE

! LHOOK set
!--------------
IF (LHOOK) CALL DR_HOOK('MAP_MFIDS',0,ZHOOK_HANDLE)

groupid   = NABSO
reportype = NABSO
satinst   = NABSO

! Mapping
!--------------
!AEOLUS
if ((obstype ==  15) .and. (codetype == 187)) then
  groupid   =   46
  reportype = 45001
  satinst   =  sensor
endif
! SCAT & ERS
if ((sensor == 150) .and. (satid ==   2) .and. (obstype ==  9) .and. (codetype == 122)) then
  groupid   =   10
  reportype = 9003
  satinst   =  sensor
endif
if ((sensor == 313) .and. (satid == 281) .and. (obstype ==  9) .and. (codetype == 301)) then
  groupid   =   10
  reportype = 9004
  satinst   =  sensor
endif
if ((sensor == 190) .and. (satid ==   4) .and. (obstype ==  9) .and. (codetype == 139)) then
  groupid   =   10
  reportype = 9005
  satinst   =  sensor
endif
if ((sensor == 288) .and. (satid == 421) .and. (obstype ==  9) .and. (codetype == 302)) then
  groupid   =   10
  reportype = 9006
  satinst   =  sensor
endif
if ((sensor == 190) .and. (satid ==   3) .and. (obstype ==  9) .and. (codetype == 139)) then
  groupid   =   10
  reportype = 9007
  satinst   =  sensor
endif
if ((sensor == 314) .and. (satid == 801) .and. (obstype ==  9) .and. (codetype == 302)) then
  groupid   =   10
  reportype = 9008
  satinst   =  sensor
endif
if ((sensor == 686) .and. (satid == 502) .and. (obstype ==  9) .and. (codetype == 302)) then
  groupid   =   10
  reportype = 9009
  satinst   =  sensor
endif
if ((sensor == 288) .and. (satid == 422 ) .and. (obstype == 9) .and. (codetype == 302)) then
  groupid = 10
  reportype = 9010
  satinst = sensor
endif
if ((sensor == 190) .and. (satid == 5 ) .and. (obstype == 9) .and. (codetype == 139)) then
  groupid = 10
  reportype = 9011
  satinst = sensor
endif
if ((sensor == 288) .and. (satid == 423 ) .and. (obstype == 9) .and. (codetype == 302)) then
  groupid = 10
  reportype = 9012
  satinst = sensor
endif
if ((sensor == 686) .and. (satid == 503 ) .and. (obstype == 9) .and. (codetype == 302)) then
  groupid = 10
  reportype = 9013
  satinst = sensor
endif
if ((sensor == 943) .and. (satid == 802 ) .and. (obstype == 9) .and. (codetype == 303)) then
  groupid = 10
  reportype = 9014
  satinst = sensor
endif
!if ((sensor == ) .and. (satid == 998 (EC temp id) ) .and. (obstype == 9) .and. (codetype == 304)) then !CP for fy-3e sensor/satid TBD
!  groupid = 10
!  reportype = 9015
!  satinst = sensor
!endif

! AMSUB & MHS
if ((sensor == 15) .and. (satid == 223) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    4
  reportype = 3001
  satinst   =  203
end if
if ((sensor == 15) .and. (satid ==   4) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    4
  reportype = 3002
  satinst   =  203
end if
if ((sensor == 15) .and. (satid ==   3) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    4
  reportype = 3004
  satinst   =  203
end if
if ((sensor ==  4) .and. (satid == 209) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    3
  reportype = 2004
  satinst   =  574
end if
if ((sensor ==  4) .and. (satid == 208) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    3
  reportype = 2003
  satinst   =  574
end if
if ((sensor ==  4) .and. (satid == 207) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    3
  reportype = 2002
  satinst   =  574
end if

! AMSUA
if ((sensor ==  3) .and. (satid ==   3) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    2
  reportype = 1009
  satinst   =  570
end if
if ((sensor ==  3) .and. (satid ==   4) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    2
  reportype = 1007
  satinst   =  570
end if
if ((sensor ==  3) .and. (satid == 206) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    2
  reportype = 1001
  satinst   =  570
end if
if ((sensor ==  3) .and. (satid == 207) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    2
  reportype = 1002
  satinst   =  570
end if
if ((sensor ==  3) .and. (satid == 208) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    2
  reportype = 1003
  satinst   =  570
end if
if ((sensor ==  3) .and. (satid == 209) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    2
  reportype = 1004
  satinst   =  570
end if
if ((sensor ==  3) .and. (satid == 223) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    2
  reportype = 1005
  satinst   =  570
end if
if ((sensor ==  3) .and. (satid == 222) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    2
  reportype = 1008
  satinst   =  570
end if

! HIRS
if ((sensor ==  0) .and. (satid ==   3) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    1
  reportype =   25
  satinst   =  607
end if
if ((sensor ==  0) .and. (satid ==   4) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    1
  reportype =   15
  satinst   =  607
end if
if ((sensor ==  0) .and. (satid == 206) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    1
  reportype =   10
  satinst   =  606
end if
if ((sensor ==  0) .and. (satid == 207) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    1
  reportype =   11
  satinst   =  606
end if
if ((sensor ==  0) .and. (satid == 208) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    1
  reportype =   12
  satinst   =  606
end if
if ((sensor ==  0) .and. (satid == 209) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    1
  reportype =   12
  satinst   =  607
end if
if ((sensor ==  0) .and. (satid == 223) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    1
  reportype =   14
  satinst   =  607
end if

! AIRS
if ((sensor == 11) .and. (satid == 784) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    13
  reportype = 12001
  satinst   =   420
end if

! ATMS
if ((sensor == 19) .and. (satid == 224) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    35
  reportype = 34001
  satinst   =   621
end if

! CRIS
if ((sensor == 27) .and. (satid == 224) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    37
  reportype = 36001
  satinst   =   620
end if

! GEOWIND
if ((satid ==   3) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8030
end if
if ((satid ==   4) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8027
end if
if ((satid ==   5) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  !reportype = TBC !probably 8060 (or 59)
end if
if ((satid ==  54) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8006
end if
if ((satid ==  55) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8007
end if
if ((satid ==  56) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8008
end if
if ((satid ==  57) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8031
end if
if ((satid ==  70) .and. (obstype ==  3) .and. (codetype ==  90)) then
  groupid   =    9
  reportype = 8056
end if
if ((satid == 171) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8010
end if
if ((satid == 172) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8026
end if
if ((satid == 173) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8053
end if
if ((satid == 174) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8058
end if
if ((satid == 206) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8015
end if
if ((satid == 207) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8016
end if
if ((satid == 208) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8017
end if
if ((satid == 209) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8018
end if
if ((satid == 223) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8019
end if
if ((satid == 224) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8050
end if
if ((satid == 255) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8013
end if
if ((satid == 256) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8014
end if
if ((satid == 257) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8025
end if
if ((satid == 258) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8028
end if
if ((satid == 259) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8029
end if
if ((satid == 270) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8057
end if
if ((satid == 271) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  !reportype = TBC !8059 (else 8060)
end if
if ((satid == 783) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8020
end if
if ((satid == 784) .and. (obstype ==  3) .and. (codetype ==  90)) then 
  groupid   =    9
  reportype = 8021
end if

! SSMIS/GMI
if ((sensor == 10) .and. (satid == 249) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    25
  reportype = 24001
  satinst   =   908
end if
if ((sensor == 10) .and. (satid == 285) .and. (obstype ==  7) .and. (codetype == 210)) then     !MF -> ECMWF=16/215
  groupid   =    14  ! ECMWF - MF=25
  reportype = 13002  ! ECMWF - MF=24002
  satinst   =   908
end if
if ((sensor == 10) .and. (satid == 286) .and. (obstype ==  7) .and. (codetype == 210)) then     !MF -> ECMWF=16/215
  groupid   =    14  ! ECMWF - MF=25
  reportype = 13003  ! ECMWF - MF=24003
  satinst   =   908
end if
if ((sensor == 10) .and. (satid == 288) .and. (obstype ==  7) .and. (codetype == 210)) then     !MF -> ECMWF=16/215
  groupid   =    51  ! 
  reportype = 50001  ! 
  satinst   =   908
end if

! GPSRO
if ((satid ==   3) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7013
end if
if ((satid ==   4) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7001
end if
if ((satid ==  41) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7002
end if
if ((satid ==  42) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7010
end if
if ((satid == 722) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7003
end if
!if ((satid == 723) .and. (obstype == 10) .and. (codetype == 250)) then     ! non existent at ECMWF
!  groupid   =    8
!  reportype = ???
!end if
if ((satid == 740) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7004
end if
if ((satid == 741) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7005
end if
if ((satid == 742) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7006
end if
if ((satid == 743) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7007
end if
if ((satid == 744) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7008
end if
if ((satid == 745) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7009
end if
if ((satid == 786) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7011
end if
if ((satid == 820) .and. (obstype == 10) .and. (codetype == 250)) then 
  groupid   =    8
  reportype = 7012
end if

! IASI
if ((sensor == 16) .and. (satid ==   3) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    12
  reportype = 11001
  satinst   =   221
end if
if ((sensor == 16) .and. (satid ==   4) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    12
  reportype = 11002
  satinst   =   221
end if

! CSR/SEVIRI (bufr)
if ((sensor == 21) .and. (satid ==  55) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    5
  reportype = 4008
  satinst   =  207
end if
if ((sensor == 21) .and. (satid ==  56) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    5
  reportype = 4009
  satinst   =  207
end if
if ((sensor == 21) .and. (satid ==  57) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    5
  reportype = 4016
  satinst   =  207
end if
if ((sensor == 21) .and. (satid ==  70) .and. (obstype ==  7) .and. (codetype == 210)) then
  groupid   =    5
  reportype = 4023
  satinst   =  207
end if
if ((sensor == 22) .and. (satid == 257) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    5
  reportype = 4011
  satinst   =  615
end if
if ((sensor == 22) .and. (satid == 259) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    5
  reportype = 4015
  satinst   =  615
end if
if ((sensor == 24) .and. (satid == 171) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    5
  reportype = 4010
  satinst   =  294
end if
if ((sensor == 24) .and. (satid == 172) .and. (obstype ==  7) .and. (codetype == 210)) then 
  groupid   =    5
  reportype = 4012
  satinst   =  294
end if

! CONV data
if ((obstype ==  1) .and. (codetype ==  14)) then
  groupid   =    17
  reportype = 16001
endif
if ((obstype ==  1) .and. (codetype ==  11)) then
  groupid   =    17
  reportype = 16002
endif
if ((obstype ==  1) .and. (codetype ==  24)) then
  groupid   =    17
  reportype = 16006
endif
if ((obstype ==  1) .and. (codetype ==  23)) then
  groupid   =    17
  reportype = 16007
endif
if ((obstype ==  1) .and. (codetype ==  21)) then
  groupid   =    17
  reportype = 16008
endif
if ((obstype ==  1) .and. (codetype == 110)) then
  groupid   =    17
  reportype = 16012
endif
if ((obstype ==  1) .and. (codetype == 170)) then
  groupid   =    17
  reportype = 16076
endif
if ((obstype ==  1) .and. (codetype == 172)) then
  groupid   =    17
  reportype = 16076
endif
if ((obstype ==  1) .and. (codetype == 176)) then
  groupid   =    17
  reportype = 16076
endif
if ((obstype ==  1) .and. (codetype == 178)) then
  groupid   =    17
  reportype = 16076
endif
if ((obstype ==  1) .and. (codetype == 182)) then
  groupid   =    17
  reportype = 16074
endif

if ((obstype ==  2) .and. (codetype == 141)) then
  groupid   =    17
  reportype = 16026
endif
if ((obstype ==  2) .and. (codetype == 144)) then
  groupid   =    17
  reportype = 16029
endif
if ((obstype ==  2) .and. (codetype == 145)) then
  groupid   =    17
  reportype = 16030
endif
if ((obstype ==  2) .and. (codetype == 146)) then
  groupid   =    17
  reportype = 16082
endif
if ((obstype ==  2) .and. (codetype == 147)) then
  groupid   =    17
  reportype = 16082
endif
if ((obstype ==  2) .and. (codetype == 148)) then
  groupid   =    17
  reportype = 16066
endif
if ((obstype ==  2) .and. (codetype == 149)) then
  groupid   =    17
  reportype = 16067
endif

if ((obstype ==  4) .and. (codetype ==  63)) then
  groupid   =    17
  reportype = 16010
endif
if ((obstype ==  4) .and. (codetype ==  64)) then
  groupid   =    17
  reportype = 16011
endif
if ((obstype ==  4) .and. (codetype == 165)) then
  groupid   =    17
  reportype = 16005
endif
if ((obstype ==  4) .and. (codetype == 188)) then
  groupid   =    17
  reportype = 16083
endif
if ((obstype ==  4) .and. (codetype == 189)) then
  groupid   =    17
  reportype = 16084
endif

if ((obstype ==  5) .and. (codetype ==  36)) then
  groupid   =    17
  reportype = 16019
endif
if ((obstype ==  5) .and. (codetype == 135)) then
  groupid   =    17
  reportype = 16020
endif
if ((obstype ==  5) .and. (codetype ==  37)) then
  groupid   =    17
  reportype = 16021
endif
if ((obstype ==  5) .and. (codetype ==  35)) then
  groupid   =    17
  reportype = 16022
endif
if ((obstype ==  5) .and. (codetype ==  109)) then
  groupid   =    17
  reportype = 16045
endif
if ((obstype ==  5) .and. (codetype ==  111)) then
  groupid   =    17
  reportype = 16046
endif
if ((obstype ==  5) .and. (codetype ==  230)) then
  groupid   =    17
  reportype = 16086
endif

if ((obstype ==  6) .and. (codetype ==  32)) then
  groupid   =    17
  reportype = 16013
endif
if ((obstype ==  6) .and. (codetype ==  33)) then
  groupid   =    17
  reportype = 16014
endif
if ((obstype ==  6) .and. (codetype ==  34)) then
  groupid   =    17
  reportype = 16016
endif
if ((obstype ==  6) .and. (codetype ==  112)) then
  groupid   =    17
  reportype = 16068
endif
if ((obstype ==  6) .and. (codetype ==  113)) then
  groupid   =    17
  reportype = 16069
endif
if ((obstype ==  6) .and. (codetype == 134)) then
  groupid   =    17
  reportype = 16017
endif
if ((obstype ==  6) .and. (codetype == 131)) then
  groupid   =    17
  reportype = 16018
endif

!if ((obstype ==  8) .and. (codetype == 181)) then     ! PAOBVENT non existent at ECMWF 
!  groupid   =    ??
!  reportype = ?????
!endif

!if ((obstype == 13) .and. (codetype == 2)) then       ! RADAR (MF) non existent at ECMWF
!  groupid   =    ??
!  reportype = ?????
!endif

!if ((obstype ==  1) .and. (codetype ==  16)) then     ! RADOMEH (MF) non existent at ECMWF 
!  groupid   =    ??
!  reportype = ?????
!endif

!if ((obstype ==  1) .and. (codetype ==  15)) then     ! SYNOR (MF) non existent at ECMWF 
!  groupid   =    ??
!  reportype = ?????
!endif


! Mapping end
!--------------
 
! LHOOK unset
!--------------
IF (LHOOK) CALL DR_HOOK('MAP_MFIDS',1,ZHOOK_HANDLE)

END SUBROUTINE map_mfids

!=====================================================================

subroutine Thinning(CurrentThinning,PreviousObs,PreviousW,kobs,kw,NewObs,NewW)
  integer(kind=jpim), intent(in)  :: CurrentThinning, PreviousObs, kobs
  integer(kind=jpib), intent(in)  :: PreviousW, kw
  integer(kind=jpim), intent(out) :: NewObs
  integer(kind=jpib), intent(out) :: NewW
  integer(kind=jpim)              :: NbInputObs ,NbWagToShift, i, j, k
  integer(kind=jpib)              :: NbWagons, PosWagToShift
  REAL(KIND=jprd)                 :: zhook_handle

  IF (LHOOK) CALL DR_HOOK('thinning',0,ZHOOK_HANDLE)

  NbInputObs = kobs - PreviousObs


  if (NbInputObs < CurrentThinning .or. CurrentThinning < 2) then
    NewObs = kobs
    NewW   = kw
  else
    write(batout,'("*** INFO - BATOR : thinning for validation 1/",I6.6)') CurrentThinning
    NewObs        = PreviousObs
    NewW          = PreviousW
    PosWagToShift = NewW + 1
    do i= PreviousObs+1 ,kobs, CurrentThinning
      NewObs            = NewObs + 1
      NbWagToShift      = zent(i,ncinlv)
      zent(NewObs,:)    = zent(i,:)
      zentsup(NewObs,:) = zentsup(i,:)
      clsid(NewObs)     = clsid(i)

      do j= 0,NbWagToShift - 1
        NewW           = NewW + 1
        zwagon(NewW,:) = zwagon(PosWagToShift+j,:)
      enddo
      do k= i, min(i+CurrentThinning-1,kobs)
        PosWagToShift = PosWagToShift + zent(k,ncinlv)
      enddo

    enddo
    zwagon(NewW+1:,:) = rabsi
    zent(NewObs+1:,:) = rabsi
    zentsup(NewObs+1:,:) = rabsi
    clsid(NewObs+1:) = "xxxxxTBD"
  endif

  IF (LHOOK) CALL DR_HOOK('thinning',1,ZHOOK_HANDLE)

end subroutine thinning

!=====================================================================

END MODULE BATOR_UTIL_MOD
!=====================================================================

