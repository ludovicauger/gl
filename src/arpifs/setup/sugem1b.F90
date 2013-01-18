SUBROUTINE SUGEM1B

!**** *SUGEM1B*  - Initialize geometry parameters - first part - b

!     Purpose.
!     --------
!           Initialize geometry

!        Initialize some quantities of YOMGEM:
!         * part 1: R4JP,RC2P1,RC2M1,RCOR0,RCOR1
!         * part 2: NLOEN,NMEN,NMENTC
!         * part 3: NSTAGP,NTSTAGP
!         * Part 4: TEQK,TEQC,TEQK.

!**   Interface.
!     ----------
!        *CALL* *SUGEM1B

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMGEM
!        COMMON YOMARG

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None
!        Is called by SUGEM.

!     Reference
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      MPP Group *ECMWF*
!      Original : 95-10-01

!     Modifications.
!     --------------
!      Modified 02-10-23 by K. YESSAD: make possible the use of NTCMAX=NDLON/2.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified: 05-03-01 F. Bouyssel (REFLRHC, TEQH).
!      K. Yessad (Aug 2009): prune conf 912; externalise conf 911.
!      G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGEOM and TCSGLEG
!      K. Yessad (jul 2011): move YRGSGEOM and YRCSGEOM calculations in SUGEM2.
!      K. Yessad (jul 2011): reorder calculations for better consistency LAM/global model.
!      K. Yessad (dec 2011): ensure consistency with LAM model (comments); rm useless RCOR2.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RPI      ,RA
USE YOMDIM   , ONLY : NDGLG    ,NDGLL    ,NDGSAL   ,NDGENL   ,NTCMAX   ,NDLON
USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,&
 & NMEN     ,NMENTC   ,NMENG    ,NSTAGP   ,RMUCEN   ,RSTRET   ,&
 & R4JP     ,RC2P1    ,RC2M1    ,RCOR0    ,RCOR1    ,&
 & REFLCAPE ,REFLKUO  ,REFLRHC  ,TEQC     ,TEQK     ,TEQH
USE YOMCT0   , ONLY : NPRINTLEV,LOUTPUT  ,LALLOPR  ,LRETCFOU ,LWRTCFOU   
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MY_REGION_EW   ,MYSETW   ,NPTRLS   ,NSTA     ,&
 & NONL     ,MYLATS   ,NPTRFLOFF  
USE YOMLEG   , ONLY : RMU      ,RSQM2

IMPLICIT NONE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IENDL, IENDLAT, IGL, IGLGLO,&
 & IROF, ISTAL, ISTALAT, IU, JGL, JGLLOC, JLON, JGLGLO  

LOGICAL :: LLP

REAL(KIND=JPRB) :: ZC, ZX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGEM1B',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.     Initialize constants
!                --------------------

! ky: LAM counterpart of these calculations is in part 1 of SUEGEM1B.

R4JP=(4._JPRB*REAL(NDGLG,JPRB)+2)/(4._JPRB*RPI)
ZC=RSTRET
RC2P1=ZC*ZC+1.0_JPRB
RC2M1=ZC*ZC-1.0_JPRB
! if c > 1. :
! RCOR0/sin(latP)= a/b + (1-(a/b)**2)*ln(sqrt((a+b)/(a-b)))
! RCOR1/sin(latP)= sqrt(3)* (1-(a/b)**2) * (1-(a/b)*ln(sqrt((a+b)/(a-b))) )
! if c = 1. :
! RCOR0= 0
! RCOR1= sin(latP)/sqrt(3)
! a=(c+1/c)/2 ; b=(c-1/c)/2 ; latP = latitude of the pole on the real sphere
IF (ABS(RSTRET-1.0_JPRB) < 1.E-14_JPRB) THEN
  RCOR0=0._JPRB
  RCOR1=RMUCEN/SQRT(3._JPRB)
ELSE
  ZX=RC2P1/RC2M1
  RCOR0=RMUCEN*(ZX+(1.0_JPRB-ZX*ZX)*LOG(ZC))
  RCOR1=RMUCEN*SQRT(3._JPRB)*(1.0_JPRB-ZX*ZX)*(1.0_JPRB-ZX*LOG(ZC))
ENDIF
WRITE(UNIT=NULOUT,FMT='('' CORIOLIS EXPANSION : '',&
 & ''RCOR0 = '',E13.7,''  RCOR1 = '',E13.7)') RCOR0,RCOR1

!     ------------------------------------------------------------------

!*       2.    Initialize NLOEN, NMEN, NMENTC.
!              -------------------------------

! ky: LAM counterpart of these calculations is in part 2 of SUEGEM1B.

ISTAL=1
IENDL=NDGLL

! * Compute NMEN and NLOEN:
DO JGL=ISTAL,IENDL
  IGLGLO = NPTRLS(MYSETW)+JGL-1
  NMEN(JGL)=NMENG(IGLGLO)
  NLOEN(JGL)=NLOENG(IGLGLO)
ENDDO

! * Compute NMENTC:
IF (LRETCFOU.OR.LWRTCFOU) THEN

  ! * Case NTCMAX=NDLON/2:
  IF (NTCMAX == NDLON/2) NMENTC(1:NDGLG)=NLOENG(1:NDGLG)/2

  ! * Other cases: one always assumes that:
  !   - NTCMAX <= NSMAX in spherical geometry.
  !   - NTCMAX <= NMSMAX in plane geometry.
  IF (.NOT.(NTCMAX == NDLON/2)) THEN
    DO JGLGLO=1,NDGLG
      NMENTC(JGLGLO)=MIN(NMENG(JGLGLO),NTCMAX)
    ENDDO
  ENDIF

ENDIF

! * Print NLOEN, NMEN, NMENTC.
IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN

  WRITE(UNIT=NULOUT,FMT='('' (JGL,NLOEN,NMEN) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')&
   & (JGL,NLOEN(JGL),NMEN(JGL),JGL=ISTAL,IENDL)  
  IF (LRETCFOU.OR.LWRTCFOU) THEN
    WRITE(UNIT=NULOUT,FMT='('' (-- print DM-global array NMENTC --) '')')
    WRITE(UNIT=NULOUT,FMT='('' (JGLGLO,NMENTC) '')')
    WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,'')''))')&
     & (JGLGLO,NMENTC(JGLGLO),JGLGLO=1,NDGLG)  
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.     Initialize constants
!                --------------------

R4JP=(4._JPRB*REAL(NDGLG,JPRB)+2)/(4._JPRB*RPI)
ZC=RSTRET
RC2P1=ZC*ZC+1.0_JPRB
RC2M1=ZC*ZC-1.0_JPRB
! f/(2*omega) = sin(latP) *(a*mu+b)/(a+b*mu)
!             + cos(latP) *cos(lon) *sqrt(1-mu*mu)/(a+b*mu)
!             # RCOR0 +RCOR1*sqrt(3)*mu +RCOR2*sqrt(3/2)*sqrt(1-mu*mu)*2cos(lon)
! if c > 1. :
! RCOR0/sin(latP)= a/b + (1-(a/b)**2)*ln(sqrt((a+b)/(a-b)))
! RCOR1/sin(latP)= sqrt(3)* (1-(a/b)**2) * (1-(a/b)*ln(sqrt((a+b)/(a-b))) )
! RCOR2/cos(latP)= sqrt(3/2)/2b * (a/b+(1-(a/b)**2)*ln(sqrt((a+b)/(a-b)))
! if c = 1. :
! RCOR0= 0
! RCOR1= sin(latP)/sqrt(3)
! RCOR2= cos(latP)/sqrt(3/2)/2
! a=(c+1/c)/2 ; b=(c-1/c)/2 ; latP = latitude of the pole on the real sphere
IF (ABS(RSTRET-1.0_JPRB) < 1.E-14_JPRB) THEN
  RCOR0=0._JPRB
  RCOR1=RMUCEN/SQRT(3._JPRB)
  RCOR2=SQRT(1.0_JPRB-RMUCEN*RMUCEN)/SQRT(3._JPRB/2.0_JPRB)/2.0_JPRB
ELSE
  ZX=RC2P1/RC2M1
  RCOR0=RMUCEN*(ZX+(1.0_JPRB-ZX*ZX)*LOG(ZC))
  RCOR1=RMUCEN*SQRT(3._JPRB)*(1.0_JPRB-ZX*ZX)*(1.0_JPRB-ZX*LOG(ZC))
  RCOR2=SQRT(1.0_JPRB-RMUCEN*RMUCEN)*ZC*SQRT(3._JPRB/2.0_JPRB)/RC2M1 &
   & *(ZX+(1.0_JPRB-ZX*ZX)*LOG(ZC))  
ENDIF
WRITE(UNIT=NULOUT,FMT='('' CORIOLIS EXPANSION : (N,M)= '',&
 & ''(0,0) : '',E13.7,''  (1,0) : '',E13.7,''  (1,1) : '',E13.7)')&
 & RCOR0,RCOR1,RCOR2  

!     Constant TEQC, TEQK, TEQH used as a threshold in the physics for
!     inhibating convection.
!     WARNING: THIS EXPRESSION OF TEQC, TEQK, TEQH  IS INITIALIZED IN THE
!     PRESENT ROUTINE FOR ARPEGE-IFS AND IN SUEBIG FOR ALADIN.
!     IN CASE OF MODIFICATION YOU HAVE TO CONTROL CONSISTENCY
!     BETWEEN THE TWO EXPRESSIONS.
TEQK=REFLKUO*NDLON/(2.0_JPRB*RPI*RA)
TEQC=REFLCAPE*NDLON/(2.0_JPRB*RPI*RA)
TEQH=REFLRHC*NDLON/(2.0_JPRB*RPI*RA)

! ky: LAM counterpart of these calculations is in part 3 of SUEGEM1B.

ISTALAT=NDGSAL
IENDLAT=NDGENL

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
ALLOCATE(NSTAGP(ISTALAT:IENDLAT))
IF(LLP)WRITE(IU,9) 'NSTAGP   ',SIZE(NSTAGP ),SHAPE(NSTAGP )

IROF=1
DO JGL=ISTALAT,IENDLAT
  IF (NONL(NPTRFLOFF+JGL,MY_REGION_EW) > 0) THEN
    NSTAGP(JGL)=IROF
    IROF=IROF+NONL(NPTRFLOFF+JGL,MY_REGION_EW)
  ELSE
    NSTAGP(JGL)=0
  ENDIF
ENDDO

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' NSTAGP'')')
  WRITE(UNIT=NULOUT,FMT='(16(1X,I6))')(NSTAGP(JGL),JGL=ISTALAT,IENDLAT)
ENDIF

!     ------------------------------------------------------------------

!*       6.     Compute the curvature terms RATATH and RATATX.
!               ----------------------------------------------

! ky: LAM counterpart of these calculations is in part 4 of SUEGEM1B.
!     In case of modification consistency must be checked between SUEGEM1B and SUGEM1B.

!     Constant TEQC, TEQK, TEQH used as a threshold in the physics for inhibating convection.
TEQK=REFLKUO*NDLON/(2.0_JPRB*RPI*RA)
TEQC=REFLCAPE*NDLON/(2.0_JPRB*RPI*RA)
TEQH=REFLRHC*NDLON/(2.0_JPRB*RPI*RA)

WRITE(UNIT=NULOUT,FMT='(6(A,E16.7))')&
 & ' REFLKUO= ',REFLKUO,' TEQK= ',TEQK,&
 & ' REFLCAPE= ',REFLCAPE,' TEQC= ',TEQC,&
 & ' REFLRHC= ',REFLRHC,' TEQH= ',TEQH

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGEM1B',1,ZHOOK_HANDLE)
END SUBROUTINE SUGEM1B
