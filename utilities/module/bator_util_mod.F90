MODULE BATOR_UTIL_MOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE BATOR_MODULE

INTERFACE BATOR_CTRLTAB
  MODULE PROCEDURE BATOR_CTRLTAB
END INTERFACE

CONTAINS

!=====================================================================
! FSIGDZ
! DDFF
! UVCOM
! batpor_verifdate
! bator_formdate
! bator_ctrltab
! bator_lamflag
! BATOR_FILTER_RADAR
! BATOR_RADAR_WIND_CLEANER
!=====================================================================

FUNCTION FSIGDZ(PETZS,PETZI,PS,PI,PKZ)  ! bator_yomfonc

implicit none
REAL(KIND=JPRB) :: FSIGDZ
REAL(KIND=JPRB) :: PETZS,PETZI,PS,PI,PKZ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('FSIGDZ',0,ZHOOK_HANDLE)
FSIGDZ = SQRT( PETZS**2 + PETZI**2 &
 & - 2. *PETZS*PETZI/(1.0_JPRB + PKZ * ((PI-PS) * (PI-PS))) )  

IF (LHOOK) CALL DR_HOOK('FSIGDZ',1,ZHOOK_HANDLE)
END FUNCTION FSIGDZ

!=====================================================================

SUBROUTINE DDFF(zuu,zvv,zdd,zff)

implicit none

REAL(KIND=JPRB), INTENT(IN) :: zuu,zvv
REAL(KIND=JPRB), INTENT(OUT) :: zdd,zff
REAL(KIND=JPRB) :: RAD2DEG, zdir
RAD2DEG(zdir) = 57.295779513082323_JPRB * zdir
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('DDFF',0,ZHOOK_HANDLE)
zff = SQRT(zuu*zuu + zvv*zvv)
if ((zuu==0).and.(zvv == 0)) then
  zdd=0
else
  zdd = RAD2DEG(ATAN2(zuu,zvv))+180
endif
zdd=nint(zdd)

IF (LHOOK) CALL DR_HOOK('DDFF',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE DDFF

!=====================================================================

SUBROUTINE UVCOM(zdd,zff,zuu,zvv)

implicit none

REAL(KIND=JPRB), INTENT(IN) :: zdd,zff
REAL(KIND=JPRB), INTENT(OUT) :: zuu,zvv
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('UVCOM',0,ZHOOK_HANDLE)

zuu = -zff * sin(zdd*RADIANS)
zvv = -zff * cos(zdd*RADIANS)

IF (LHOOK) CALL DR_HOOK('UVCOM',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE UVCOM

!=====================================================================

SUBROUTINE bator_verifdate(kdate,kerr)

implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kdate(6)
INTEGER(KIND=JPIM), INTENT(OUT) :: kerr
INTEGER(KIND=JPIM) :: idate
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('BATOR_VERIFDATE',0,ZHOOK_HANDLE)

kerr=1
! tests validite
if ((kdate(2) > 12).or.(kdate(3) > 31).or. &
 & (kdate(4) > 59).or.(kdate(5) > 59).or.(kdate(6) > 59)) goto 111

! test zone horaire
idate=(kdate(1)-2000)*100000000+kdate(2)*1000000+kdate(3)*10000+ &
 &     kdate(4)*100 + kdate(5)
if ((idate < IDATDEB).or.(idate > IDATFIN)) goto 111
if ((idate == IDATFIN).and.(kdate(6) > 0)) goto 111
kerr=0

111 continue
IF (LHOOK) CALL DR_HOOK('BATOR_VERIFDATE',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_verifdate

!=====================================================================

SUBROUTINE bator_formdate(kdate,Kheure,ktdate)
 
implicit none
INTEGER(KIND=JPIM), INTENT(IN) :: kdate, kheure
INTEGER(KIND=JPIM), INTENT(OUT) :: ktdate(6)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('BATOR_FORMDATE',0,ZHOOK_HANDLE)

ktdate(1)=int(kdate/10000)         ! annee
ktdate(2)=mod(int(kdate/100),100)  ! mois
ktdate(3)=mod(kdate,100)           ! jour
ktdate(4)=kheure/10000             ! heure
ktdate(5)=mod(int(kheure/100),100) ! minutes 
ktdate(6)=mod(kheure,100)          ! secondes

IF (LHOOK) CALL DR_HOOK('BATOR_FORMDATE',1,ZHOOK_HANDLE)
END SUBROUTINE bator_formdate

!=====================================================================

SUBROUTINE bator_ctrltab(ktabref,ktabverif,kerr)

implicit none
INTEGER(KIND=JPIM) ,DIMENSION(:) ,INTENT(IN) :: ktabref ,ktabverif
INTEGER(KIND=JPIM) ,INTENT(OUT) :: kerr
INTEGER(KIND=JPIM) :: j
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('BATOR_CTRLTAB',0,ZHOOK_HANDLE)

kerr=1

! test taille ktabverif
if ( size(ktabverif) < size(ktabref) ) goto 111

! test valeurs ktilst
verif_valeurs : do j=1,size(ktabref)  ! controle du type de codage
      if (ktabverif(j) /= ktabref(j)) goto 111
enddo verif_valeurs
! ok pas d'erreur
kerr=0

111 continue
IF (LHOOK) CALL DR_HOOK('BATOR_CTRLTAB',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE bator_ctrltab

!=================================================================
!**** *BATOR_LAMFLAG* - Select C+I observations and flag them
!-----------------------------------------------------------------------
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
!=============================================================

SUBROUTINE bator_lamflag

!-------------------------------------------------------
!  Declaration of variables
!-------------------------------------------------------

USE YOMDB
USE EGGANGLES , ONLY : ANGLE_DOMAIN
USE EGGPACK  , ONLY : LOLA,PARAM_PROJ,XY,LATLON_TO_XY,REF_DATAS, &
 & XY_STD_TO_NEW_ORIGIN,INFO_PP_PRINT

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: JPOBST=15
LOGICAL :: LVAR,LNEWGEOM,LOBSONLY
LOGICAL :: LSYNOP,LAIREP,LSATOB,LDRIBU,LTEMP,LPILOT,LSATEM,LPAOB,LSCATT
LOGICAL :: LSLIMB,LOBT11,LOBT12,LRADAR,LOBT14,LOBT15
LOGICAL :: LLOBSOK,LLOBSCHK(1:JPOBST)
LOGICAL :: LFMRT
CHARACTER(LEN=80) :: CL_CN  
INTEGER(KIND=JPIM) :: JOBS, INBOBSVAR, INBOBSOI, IN=13 ,  KULOUT=6
INTEGER(KIND=JPIM) :: NFDLUN, NFDLUX, NFDGUX, NFDGUN, IOTP, IOBSSEL(1:JPOBST),IOBSTOTAL(1:JPOBST)

TYPE (LOLA) :: YL_REF_COORD,YL_CEN_COORD,YL_ORIGIN_COORD,YL_ORIGIN0_COORD,&
 & YL_OBS0_COORD,YL_OBS_COORD
TYPE (XY) :: YL_OBS0_XY, YL_OBS_XY
TYPE (PARAM_PROJ) :: YL_P_PJ

REAL(KIND=JPRB) :: ZEXTX, ZEXTY, ZX, ZY, ZX1, ZX2, ZY1, ZY2, ZXL1, ZXL2,&
 & ZYL1, ZYL2, ZLATLIM, ZD2R, ZTPI, ZRT, ZRMDI, ZXHALF, ZYHALF  
REAL(KIND=JPRB) :: EFLON0, EFLAT0, EFLONC, EFLATC, EFLON1, EFLAT1, EFDELX, EFDELY
REAL(KIND=JPRB) :: Z_CANZONE, REDZONE, REDZONE_N, REDZONE_S, REDZONE_W, REDZONE_E
REAL(KIND=JPRB) :: Z_ORIGIN_LAT_IN_RAD
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE


NAMELIST /NAMFCNT/LOBSONLY
NAMELIST /NAMFGEOM/EFLAT0, EFLON0, EFLONC, EFLATC, LFMRT, EFLAT1, EFLON1, EFDELX, EFDELY, &
 & NFDLUN, NFDGUN, NFDLUX, NFDGUX,&
 & Z_CANZONE, LVAR, LNEWGEOM, REDZONE, REDZONE_N, REDZONE_S, REDZONE_W, REDZONE_E
NAMELIST /NAMFOBS/LSYNOP, LAIREP, LSATOB, LDRIBU, LTEMP, LPILOT, LSATEM,&
 & LPAOB, LSCATT, LSLIMB, LOBT11, LOBT12, LRADAR, LOBT14, LOBT15 

#include "abor1.intfb.h"
#include "openmp_obs.h"
!VERIFICATION
IF (LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',0,ZHOOK_HANDLE)
write(NULOUT,*)
write(NULOUT,*) "############  ENTERING LAMFLAG_OBS_SELECT #################"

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
  
CL_CN='NAM_lamflag'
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

  ZTPI=2.0_JPRB*ASIN(1.0_JPRB)
  ZRT=6371229._JPRB
  ZRMDI=-2147483647
  ZD2R=ZTPI/180._JPRB
  ZLATLIM=ZTPI/4.0_JPRB

   !-----------------------------------------------------------
   ! 1.2 -  Creation of structure definition projection type
   !-----------------------------------------------------------
  IF (LFMRT .AND. (ABS(EFLAT0) >= ZEPS)) THEN
    WRITE(KULOUT,*) 'bator_lamflag: EFLAT0=',EFLAT0,&
    & ' MUST EQUAL ZERO IF LFMRT IS TRUE!'
    CALL ABOR1('bator_lamflag: LFMRT & EFLAT0 INCONSISTENT')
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
  write(NULOUT,*) 'ORIG_COORIN',YL_ORIGIN_COORD%LAT,' ',YL_ORIGIN_COORD%LON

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

  write(NULOUT,*) ' Limits of C+I before reduction of zone '
  write(NULOUT,*) 'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

  ZX1 = ZX1 + 1000.0_JPRB*REDZONE_S/EFDELX
  ZX2 = ZX2 - 1000.0_JPRB*REDZONE_N/EFDELX
  ZY1 = ZY1 + 1000.0_JPRB*REDZONE_W/EFDELY
  ZY2 = ZY2 - 1000.0_JPRB*REDZONE_E/EFDELY

  write(NULOUT,*) ' Limits of C+I after reduction of zone '
  write(NULOUT,*) 'ZX1=',ZX1,' ZX2=',ZX2,' ZY1=',ZY1,' ZY2=',ZY2

   !---------------------------------------------------------------------------
   ! 1.5 - Compute the limits of the CANARI domain in the working grid 
   !       (default value = C+I+1500km)
   !--------------------------------------------------------------------------- 
 
  IF (.NOT. LVAR) THEN
    ZXL1 = ZX1 - ZEXTX
    ZXL2 = ZX2 + ZEXTX
    ZYL1 = ZY1 - ZEXTY
    ZYL2 = ZY2 + ZEXTY
    write(NULOUT,*) 'ZXL1=',ZXL1,' ZXL2=',ZXL2,' ZYL1=',ZYL1,' ZYL2=',ZYL2
  ENDIF
ENDIF

!------------------------------------------------ 
! 2. "get db"
!------------------------------------------------ 
  
IF (INBOBS == 0 .AND. LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',1,ZHOOK_HANDLE)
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
    ZENT(JOBS,NCIZON)=0 
    IOTP=NINT(ZENT(JOBS,NCIOTP))
    
    IF (IOTP >= 1 .AND. IOTP <= JPOBST) THEN
      IOBSTOTAL(IOTP)=IOBSTOTAL(IOTP)+1
      IF(LLOBSCHK(IOTP)) THEN
        ZENT(JOBS,NCIZON)=1
        IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
      ENDIF
    ELSE
      write(NULOUT,*) 'INVALID OBSTYPE =', IOTP
    ENDIF 
  ENDDO loop_obs1
ENDIF 

!---------------------------------------------------------- 
! 4. - Loop over obs if geogr. (and obstype) selection is
!      recquired
!---------------------------------------------------------- 
 
IF (.NOT.LOBSONLY) THEN 
   
  loop_obs2 : DO JOBS=1,INBOBS
    ZENT(JOBS,NCIZON)=0 
   
    IOTP=NINT(ZENT(JOBS,NCIOTP))
    YL_OBS0_COORD%LAT=ZENT(JOBS,NCILAT)*ZD2R
    YL_OBS0_COORD%LON=ZENT(JOBS,NCILON)*ZD2R
    YL_OBS_COORD=ANGLE_DOMAIN(YL_OBS0_COORD,ZTPI,"-+","R")
     !write(NULOUT,*)  'OBSOLAT:',ZENT(JOBS,NCILAT)*ZD2R,'->',YL_OBS_COORD%LAT
     !write(NULOUT,*)  'OBSOLON:',ZENT(JOBS,NCILON)*ZD2R,'->',YL_OBS_COORD%LON
    IF (IOTP >= 1 .AND. IOTP <= JPOBST) THEN
      LLOBSOK=LLOBSCHK(IOTP)
      IOBSTOTAL(IOTP)=IOBSTOTAL(IOTP)+1    
    ELSE
      LLOBSOK=.FALSE.
      write(NULOUT,*) 'INVALID OBSTYPE =', IOTP
    ENDIF 
    
     !---------------------------------------------------------- 
     !  Check whether obs-lat is not too far from center-lat.
     !----------------------------------------------------------

    IF ( LLOBSOK .AND. ABS(YL_OBS_COORD%LAT-Z_ORIGIN_LAT_IN_RAD) < ZLATLIM ) THEN
       
        !---------------------------------------------------------------
        ! Transformation from the sphere to the working grid
        !---------------------------------------------------------------
       
      YL_OBS0_XY=LATLON_TO_XY(YL_OBS_COORD,YL_P_PJ,ZTPI)

        !write(NULOUT,*)  'OBSOX:',(YL_OBS0_XY%X/EFDELX)+ZXHALF,YL_OBS0_XY%X,EFDELX,ZXHALF
        !write(NULOUT,*)  'OBSOY:',(YL_OBS0_XY%Y/EFDELY)+ZXHALF

        !---------------------------------------------------------------
        ! COMPUTE COORDINATES (WITH DOMAIN CENTER/ SW CORNER  AS ORIGIN)
        !---------------------------------------------------------------
        
      YL_OBS_XY=XY_STD_TO_NEW_ORIGIN(YL_ORIGIN_COORD,YL_OBS0_XY,YL_P_PJ,ZTPI)
      ZX=YL_OBS_XY%X/EFDELX
      ZY=YL_OBS_XY%Y/EFDELY
        !write(NULOUT,*)  '   OBS:',YL_OBS0_XY%X,YL_OBS0_XY%Y
  
        !---------------------------
        ! Select C+I 
        !---------------------------

      IF ( ZX >= ZX1.AND. ZX <= ZX2.AND.ZY >= ZY1.AND. ZY <= ZY2 ) then
        INBOBSVAR=INBOBSVAR+1
        ZENT(JOBS,NCIZON)=1
        ZENT(JOBS,NCITLA) = ZY
        ZENT(JOBS,NCITLO) = ZX 
        IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
           !write(NULOUT,*) 'ZX_C+I=',ZX,' ZY_C+I=',ZY
           !write(NULOUT,*) 'lat(obs)_C+I=',YL_OBS0_COORD%LAT/ZD2R,' lon(obs)_C+I=',YL_OBS0_COORD%LON/ZD2R
           !write(NULOUT,*)  'OBS:',YL_OBS_COORD%LAT/ZD2R,YL_OBS_COORD%LON/ZD2R,ZX,ZY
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
          ZENT(JOBS,NCIZON)=1
          ZENT(JOBS,NCITLA)=ZY
          ZENT(JOBS,NCITLO)=ZX
          IOBSSEL(IOTP)=IOBSSEL(IOTP)+1
        ENDIF
      ENDIF
    ENDIF
  
  ENDDO loop_obs2
  
  !--------------------------------------
  ! Output listing
  !--------------------------------------
   
  write(NULOUT,*) '' 
  write(NULOUT,*) 'LAMFLAG: C+I LISTING'
  write(NULOUT,*) '------------------------------------' 
  write(NULOUT,*) 'Obs num=',INBOBS
  write(NULOUT,*) 'Obs for C+I=',INBOBSVAR
  write(NULOUT,*) 'Obs around C+I for CANARI=',INBOBSOI
  write(NULOUT,*) '------------------------------------'  
  write(NULOUT,*) ''

ENDIF

!------------------------------------------
! 5. Output listing obstype
!------------------------------------------

write(NULOUT,*) ''
write(NULOUT,*) 'LAMFLAG: OBSERVATION LISTING'
write(NULOUT,*) '---------------------------------------------'
write(NULOUT,*) 'OBSTYPE      STATUS      TOTAL      SELECTED'
write(NULOUT,*) '---------------------------------------------'
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SYNOP ",LLOBSCHK(1),IOBSTOTAL(1),IOBSSEL(1)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " AIREP ",LLOBSCHK(2),IOBSTOTAL(2),IOBSSEL(2)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SATOB ",LLOBSCHK(3),IOBSTOTAL(3),IOBSSEL(3)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " DRIBU ",LLOBSCHK(4),IOBSTOTAL(4),IOBSSEL(4)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " TEMP  ",LLOBSCHK(5),IOBSTOTAL(5),IOBSSEL(5)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " PILOT ",LLOBSCHK(6),IOBSTOTAL(6),IOBSSEL(6)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SATEM ",LLOBSCHK(7),IOBSTOTAL(7),IOBSSEL(7)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " PAOB  ",LLOBSCHK(8),IOBSTOTAL(8),IOBSSEL(8)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SCATT ",LLOBSCHK(9),IOBSTOTAL(9),IOBSSEL(9)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " SLIMB ",LLOBSCHK(10),IOBSTOTAL(10),IOBSSEL(10)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT11 ",LLOBSCHK(11),IOBSTOTAL(11),IOBSSEL(11)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT12 ",LLOBSCHK(12),IOBSTOTAL(12),IOBSSEL(12)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " RADAR ",LLOBSCHK(13),IOBSTOTAL(13),IOBSSEL(13)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT14 ",LLOBSCHK(14),IOBSTOTAL(14),IOBSSEL(14)
write(NULOUT,'(A,3x,L8,6x,I7,7X,I7)') " OBT15 ",LLOBSCHK(15),IOBSTOTAL(15),IOBSSEL(15)
write(NULOUT,*)

IF (LHOOK) CALL DR_HOOK('BATOR_LAMFLAG',1,ZHOOK_HANDLE)
RETURN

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

IMPLICIT NONE

! Declarations
!--------------
INTEGER(KIND=JPIM), INTENT(IN) :: klw,i_elev,nb_elev
INTEGER(KIND=JPIB), INTENT(IN) :: kbw
INTEGER(KIND=JPIM), INTENT(IN) :: NLIN,NCOL
REAL(KIND=JPRB), INTENT(INOUT) :: ztent(NLIN*NCOL,NCILET)
!REAL(KIND=JPRB), INTENT(INOUT) :: ztwag(NLIN*NCOL*kbw*nb_elev,klw)
REAL(KIND=JPRB), INTENT(INOUT) :: ztwag(kbw,klw)
CHARACTER(len=4), INTENT(IN)   :: cvar

REAL(KIND=JPRB), PARAMETER :: ZVRMAX=200.
INTEGER(KIND=JPIM), PARAMETER :: DX=2
INTEGER(KIND=JPIM), PARAMETER :: DY=2
INTEGER(KIND=JPIM), PARAMETER :: COEFMEDIAN=50
REAL(KIND=JPRB)   ,ALLOCATABLE   :: PTAB_FILTRE(:,:)
REAL(KIND=JPRB)   ,ALLOCATABLE   :: PTAB_LOC(:),PSORT_TAB_LOC(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM),ALLOCATABLE   :: NBWAG(:,:)
INTEGER(KIND=JPIM) ::  NELT,II,JJ,KI,KJ,KK,IMIN,IMAX,JMIN,JMAX
INTEGER(KIND=JPIM) ::  ICOUNT,iobs,iw,ioff, iret
!-----------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_FILTER_RADAR',0,ZHOOK_HANDLE)

WRITE(NULOUT,*) '===>> MEDIAN FILTER'
WRITE(NULOUT,*) '  Variable traitee:',cvar
WRITE(NULOUT,*) '  Nb de pixels :',NLIN,'x',NCOL
! nombre d elements du sous-tableau:
NELT=(2*DX+1)*(2*DY+1)
WRITE(NULOUT,*) '  Filtre median applique a ',NELT,' pixels'

ALLOCATE(PTAB_FILTRE(NLIN,NCOL))
ALLOCATE(NBWAG(NLIN,NCOL))
NBWAG(:,:) = 0

select case (cvar)
case ('REFL')
  ioff=0
case ('DOPW')
  ioff=2
case default
  iret=1
end select

DO JJ=1,NLIN
   DO II=1,NCOL
      iobs = II + (JJ-1)*NCOL
      iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      IF (ztwag(iw+ioff,4) /= RABSO) NBWAG(II,JJ)=1
      PTAB_FILTRE(II,JJ)=ztwag(iw+ioff,4)
   ENDDO
ENDDO

DO JJ=1,NLIN
   JMIN=JJ-DY
   JMAX=JJ+DY
   IF (JMIN < 1) JMIN=1
   IF (JMAX > NLIN) JMAX=NLIN
   DO II=1,NCOL
      IMIN=II-DX
      IMAX=II+DX
      IF (IMIN < 1) IMIN=1
      IF (IMAX > NCOL) IMAX=NCOL

      ICOUNT=0
      DO KI=IMIN,IMAX
        DO KJ=JMIN,JMAX
          iobs = KI + (KJ-1)*NCOL
          iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
          IF (ABS(ztwag(iw+ioff,4)) < ZVRMAX) ICOUNT=ICOUNT+1
        ENDDO
      ENDDO
      IF (FLOAT(ICOUNT)*100. > (NELT*COEFMEDIAN)) THEN
        ALLOCATE(PTAB_LOC(ICOUNT))
        ALLOCATE(PSORT_TAB_LOC(ICOUNT))
        KK=0
        DO KI=IMIN,IMAX
          DO KJ=JMIN,JMAX
          iobs = KI + (KJ-1)*NCOL
            iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
            IF (ABS(ztwag(iw+ioff,4)) < ZVRMAX) THEN
              KK=KK+1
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
                 PSORT_TAB_LOC(KJ+1)=PSORT_TAB_LOC(KJ)
               ENDDO
               PSORT_TAB_LOC(KI)=PTAB_LOC(KK)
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
      else
        if (NBWAG(II,JJ) == 0) ztent(iobs,NCINLV) = ztent(iobs,NCINLV) + 1
      ENDIF
      ztwag(iw+ioff,4) = PTAB_FILTRE(II,JJ)
   ENDDO
ENDDO

deallocate(NBWAG)

IF (LHOOK) CALL DR_HOOK('BATOR_FILTER_RADAR',1,ZHOOK_HANDLE)

RETURN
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
! -------------------------------------------------------------------------

IMPLICIT NONE

! Declarations
!--------------
TYPE error
  REAL(KIND=JPRB)    :: ERR
  INTEGER(KIND=JPIM) :: IX, JY
END TYPE error

TYPE(error), ALLOCATABLE    :: LINE(:)
TYPE(error)                 :: TEMP

INTEGER(KIND=JPIM), INTENT(IN) :: klw,i_elev,nb_elev
INTEGER(KIND=JPIB), INTENT(IN) :: kbw
INTEGER(KIND=JPIM), INTENT(IN) :: NLIN,NCOL
REAL(KIND=JPRB), INTENT(INOUT) :: ztent(NLIN*NCOL,NCILET)
!REAL(KIND=JPRB), INTENT(INOUT) :: ztwag(NLIN*NCOL*kbw*nb_elev,klw)
REAL(KIND=JPRB), INTENT(INOUT) :: ztwag(kbw,klw)
INTEGER(KIND=JPIM)   :: DX, DY
CHARACTER(len=4), INTENT(IN)   :: cvar
LOGICAL :: filter        ! .TRUE. analyse des elevations  --> DX=DY=2, MEAN_VAL=5
                         ! .FALSE. elimination des pixels --> DX=DY=1, MEAN_VAL=10
LOGICAL   :: EMPTY         ! .TRUE. = doppler radar ---> radar wind available

INTEGER(KIND=JPIM), PARAMETER :: COEFMEDIAN=5
REAL(KIND=JPRB)   ,ALLOCATABLE  :: PTAB(:,:)
REAL(KIND=JPRB) ::  MEAN_ERR , MEAN_VAL, THRESHOLD
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM),ALLOCATABLE   :: NBWAG(:,:)
INTEGER(KIND=JPIM) ::  II,JJ,KI,KJ,KK
INTEGER(KIND=JPIM) ::  ptab_obs_init, ptab_obs_final
INTEGER(KIND=JPIM) ::  icount, iobs, iw
!-----------------------------------------
IF (LHOOK) CALL DR_HOOK('BATOR_RADAR_WIND_CLEANER',0,ZHOOK_HANDLE)

IF (filter) THEN
   WRITE(NULOUT,*)' '
   WRITE(NULOUT,*) '===>> FILTER CLEANER for elevation check'
   WRITE(NULOUT,*)' '
ELSE
   WRITE(NULOUT,*)' '
   WRITE(NULOUT,*) '===>> FILTER CLEANER for pixel check'
   WRITE(NULOUT,*)' '
ENDIF

WRITE(NULOUT,*) '  Variable traitee:',cvar
WRITE(NULOUT,*) '  Nb d elevations totales :',nb_elev,' Elevation #',i_elev
!w WRITE(NULOUT,*) '  Nb de wagons traites:',kw
WRITE(NULOUT,*) '  Nb de pixels :',NLIN,'x',NCOL
  !    write(NULOUT,*) "kobs:",kobs,"  kw:",kw

!IF (filter) THEN    ! check elevation
   DX = 2
   DY = 2
!ELSE                ! check pixel
!  DX = 1
!  DY = 1
!ENDIF

  ALLOCATE ( LINE((2*DX+1)*(2*DY+1)) )

WRITE(NULOUT,*) '  Filtre cleaner applique a ',(2*DX+1)*(2*DY+1),' pixels'

ALLOCATE(PTAB(NLIN,NCOL))
ALLOCATE(NBWAG(NLIN,NCOL))
NBWAG(:,:) = 0

 EMPTY = .FALSE.

  write(NULOUT,*)' Cleaner. NLIN,NCOL: ',NLIN,NCOL

IF (cvar /= 'DOPW') THEN
  WRITE(NULOUT,*)"BATOR_RADAR_WIND_CLEANER: BAD ARGUMENT!!"
  STOP
endif

DO JJ=1,NLIN
   DO II=1,NCOL
      iobs = II + (JJ-1)*NCOL
      iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
      if(ztwag(iw+2,4) /= RABSO) NBWAG(II,JJ)=1
      PTAB(II,JJ) = ztwag(iw+2,4)
   ENDDO
ENDDO

  IF (count(NBWAG==1) == 0 ) THEN    ! no radar wind available
    EMPTY = .TRUE.
    WRITE(NULOUT,*)' NO RADAR WIND'
    if (allocated(LINE)) deallocate(LINE)
    if (allocated(PTAB)) deallocate(PTAB)
    if (allocated(NBWAG)) deallocate(NBWAG)
    RETURN  
  ENDIF

  ptab_obs_init= count (abs(PTAB) <= 70._JPRB)
  write(NULOUT,*)' '
  write(NULOUT,*)'Begin of Cleaner. N of obs :', ptab_obs_init
  write(NULOUT,*)' '

DO JJ=1,NLIN
   DO II=1,NCOL

   KK = 0

! abs(70 m/s) is the maximum speed for French radars  
!---------------------------------------------- 

 if_value_exists :    IF (ABS(PTAB(II,JJ)) < 70.) THEN
 ! write(NULOUT, *)'Read:', PTAB(II,JJ)
 ! write(NULOUT, *)' '

     DO KI=-DX,DX
       DO KJ=-DY,DY

       IF ( KI == 0 .AND. KJ == 0.) CYCLE

          IF ( ( (II+KI) > 0 .AND. (II+KI) <= NCOL) .AND. &
               ( (JJ+KJ) > 0 .AND. (JJ+KJ) <= NLIN) )  THEN
             IF (ABS(PTAB(II+KI,JJ+KJ)) < 70.) THEN
               KK=KK+1
              LINE(KK)%ERR = PTAB(II,JJ) - PTAB(II+KI,JJ+KJ)
              LINE(KK)%IX  = II+KI
              LINE(KK)%JY  = JJ+KJ

 ! write(NULOUT, *)'Klapa', PTAB(II,JJ), PTAB(II+KI,JJ+KJ), &
 !   &        LINE(KK)%ERR, II,JJ,KI, KJ

             ENDIF
          ENDIF

       ENDDO
     ENDDO

   if_of_kk :  IF ( KK > 0 ) THEN

 ! order the errors from the smallest to the biggest 
 ! -------------------------------------------------
     DO KI= 1,KK-1
       DO KJ = KI+1, KK
        IF (  LINE(KI)%ERR > LINE(KJ)%ERR ) THEN
             TEMP = LINE(KI)
             LINE(KI)=LINE(KJ)
             LINE(KJ)= TEMP 
        ENDIF
       ENDDO
     ENDDO

 !   DO KI= 1,KK
 ! write(NULOUT, *)'ordered errors: ', LINE(KI), PTAB(LINE(KI)%IX,LINE(KI)%JY)
 !   ENDDO

     MEAN_ERR  = 0.
     MEAN_VAL = 0.
      if ( mod (KK, 2) == 0  .AND. KK >= (COEFMEDIAN - 1) ) then

          MEAN_ERR =( LINE(KK/2)%ERR + LINE(KK/2 +1)%ERR )/2.
          MEAN_VAL= (PTAB(LINE(KK/2)%IX,LINE(KK/2)%JY) + &
              &  PTAB(LINE(KK/2 +1)%IX,LINE(KK/2 +1)%JY) )/2.

      elseif ( (mod(KK, 2) /= 0) .AND. KK >= COEFMEDIAN ) then

         do KI = nint(float(KK)/2.) -1, nint(float(KK)/2.) +1

             MEAN_ERR = MEAN_ERR + LINE(KI)%ERR
             MEAN_VAL= MEAN_VAL + PTAB(LINE(KI)%IX,LINE(KI)%JY)

         enddo

         MEAN_ERR = MEAN_ERR /3.
         MEAN_VAL= MEAN_VAL /3.
      else  ! not enough obs
      !  write(NULOUT, *)' '
      !  write(NULOUT, '(a,x,I3,a)')' Not enough observations for the analysis (',KK,&
      !   '). Observation rejected'
      !  write(NULOUT, *)' '
         PTAB(II,JJ)  = RABSO  
         CYCLE
      endif

 ! write(NULOUT, *)' '
 ! write(NULOUT, *)' Error mean : ', MEAN_ERR, KK
 ! write(NULOUT, *)' Values mean: ', MEAN_VAL, KK
 ! write(NULOUT, *)' '

 ! check on PTAB(II,JJ): if PTAB(II,JJ) - MEAN_VAL is 
 ! too big, PTAB(II,JJ) is wrong! it must be rejected.
 ! -----------------------------------------------------------

    if (filter) then  
        THRESHOLD = 5.   ! elevation check 
    else               
        THRESHOLD = 10.  ! pixel check
    endif
       IF (ABS(PTAB(II,JJ) - MEAN_VAL) > THRESHOLD)  THEN
      !   write(NULOUT, *)' Difference with MEAN_VAL too big' 
      !   write(NULOUT, *) PTAB(II,JJ),'  Rejected'
      !   write(NULOUT, *)' '
           if (filter) then
                PTAB(II,JJ)  = RABSO   ! remove the obs if elevation check
           else
                PTAB(II,JJ)  = MEAN_VAL ! change the obs if pixel check
           endif
       ELSE

         DO KI= 1,KK
      !    write(NULOUT, *)' Diff: ', MEAN_ERR - LINE(KI)%ERR
           if ( abs(MEAN_ERR - LINE(KI)%ERR) > 10. ) THEN    ! error > 10 m/s --->
      !     write(NULOUT, *)'remove: ', PTAB(LINE(KI)%IX,LINE(KI)%JY)
            PTAB(LINE(KI)%IX,LINE(KI)%JY)=RABSO   ! valore eliminato
           endif
         ENDDO
      !  write(NULOUT, *) PTAB(II,JJ),' is good'
      !  write(NULOUT, *)' '
       ENDIF

   ELSE    ! if_of_kk
       
 !  KK=0 ---> no other observations around! this is noise
 ! ------------------------------------------------------

      !   write(NULOUT, *)' KK=0. No observations around'
      !   write(NULOUT, *) PTAB(II,JJ),' rejected '
      !   write(NULOUT, *)' '
          PTAB(II,JJ)  = RABSO
      
   ENDIF   if_of_kk

  !write(NULOUT, *)' '
   
   ENDIF if_value_exists
   ENDDO
ENDDO

 DEALLOCATE (LINE)

 ptab_obs_final =  count (abs(PTAB) <= 70.)

   write(NULOUT,*)'End of Cleaner. N of obs :', ptab_obs_final
   write(NULOUT,*)' '
   WRITE(NULOUT,'(F6.1,a)') float(ptab_obs_final)/float(ptab_obs_init)*100., &
   &                       '%  observations left'
!----------------------------------------------

IF ( filter ) THEN       ! elevation check

  if (float(ptab_obs_final)/float(ptab_obs_init) <= 0.15 ) then  !only 15% of obs saved. discard all

       WRITE(NULOUT,*)' '
       WRITE(NULOUT,*) ' !!!!!!  ELEVATION WRONG !!!!!!!   ----> all data rejected'
       WRITE(NULOUT,*)' '
       EMPTY= .TRUE.      ! don't use this observation

  icount =0
       DO JJ=1,NLIN
          DO II=1,NCOL
             iobs = II + (JJ-1)*NCOL
             iw = 3 * ((i_elev-1) + nb_elev * (iobs-1)) + 1
             ztwag((iw+2),4) = RABSO 
             IF ( NBWAG(II,JJ) == 1) then
                ztent(iobs,NCINLV) = ztent(iobs,NCINLV) - 1
                icount = icount + 1
             ENDIF
          ENDDO
       ENDDO
       WRITE(NULOUT,*)' '
   write(NULOUT,*)' obs eliminate ', icount
       WRITE(NULOUT,*)' '
  endif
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

!wWRITE(NULOUT,*) '  kw0', kw0, ' iops0 ', iobs0
ENDIF

if (allocated(LINE)) deallocate(LINE)
if (allocated(PTAB)) deallocate(PTAB)
if (allocated(NBWAG)) deallocate(NBWAG)

IF (LHOOK) CALL DR_HOOK('BATOR_RADAR_WIND_CLEANER',1,ZHOOK_HANDLE)

RETURN
END SUBROUTINE BATOR_RADAR_WIND_CLEANER

END MODULE BATOR_UTIL_MOD
!=============================================================
