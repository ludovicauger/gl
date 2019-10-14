SUBROUTINE SUEGEM_NAML(YDGEOMETRY,PGM,PGNORX,PGNORY,PGELAM,PGELAT,KSUPERSEDE)

!**** *SUEGEM_NAML*  - Initialize geometry parameters in LAM models: namelist variables

!     Purpose.
!     --------
!        Initialize geometry and biperiodicisation keys in LAM models: namelist variables
!        LAM version of SUGEM_NAML.

!        Initialize some quantities of YOMGEM, YEMGEO and YEMGSL:
!        Reads NAMGEM and NEMGEO.

!**   Interface.
!     ----------
!        *CALL* *SUEGEM_NAML

!        Explicit arguments :
!        --------------------
!        OUTPUT:
!           PGM       : mapping factor.
!           PGNORX    : zonal component of compass (cf. GNORDL in YRGSGEOM).
!           PGNORY    : meridian component of compass (cf. GNORDM in YRGSGEOM).
!           PGELAM    : geographic longitude in radians (cf. GELAM in YRGSGEOM).
!           PGELAT    : geographic latitude in radians (cf. GELAT in YRGSGEOM).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MAKDO   -  initialize ALADIN geometry

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!      Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!      Original : 92-02-24
!      Initial name: SUEGEO1

!     Modifications.
!     --------------
!      C. Fischer & J.D. Gril 02-04-16 : Improve new EGGX calls
!      O.Spaniel    : 03-04-15 cleaning-a same named entity from modules
!      R. El Khatib : 04-08-06 Initialize RNLGINC
!      J-D Gril : 04-11-16  calls modif. for Mercator Rotated/tilted
!      S. Ivatek-Sahdan : 04-12-03 Initialization of ERPK for LAT-LON e923
!      F. Bouyssel 05-03-01: REFLRHC
!      J-D Gril : 06-01-31 Initialization at 0,0 of ELAT0,ELON0 for latlon Clim Files
!      K. Yessad (Dec 2011): renaming into SUEGEM1A; make it the mirror of SUGEM1A.
!      D. Degrauwe  : Feb 2012 alternative extension zone (E')
!      K. Yessad (July 2012): renaming into SUEGEM_NAML; make it the mirror of SUGEM_NAML.
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                              and renamed namelists and functions
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (April 2014) Fix bugs, improve comments and printings.
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMARG   , ONLY : NSUPERSEDE, UGEMU, USTRET
USE YOMCT0   , ONLY : LRPLANE, LALLOPR
USE YOMMP0   , ONLY : LOUTPUT, MYPROC, NPRINTLEV
USE YOMLUN   , ONLY : NULOUT, NULNAM, NULERR
USE YOMCST   , ONLY : RPI, RA, ROMEGA
USE EGGPACK  , ONLY : LOLA     ,NBPTS    ,PGN      ,DELTA    ,ERROR    ,&
 & DOMI     ,XY       ,PARAM_PROJ,ANGLE_DOMAIN,LATLON_TO_XY,MAKDO

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT),TARGET    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGM(0:YDGEOMETRY%YRDIM%NDLSUR,YDGEOMETRY%YRDIM%NDGSAG:YDGEOMETRY%YRDIM%NDGENG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGNORX(0:YDGEOMETRY%YRDIM%NDLSUR,YDGEOMETRY%YRDIM%NDGSAG:YDGEOMETRY%YRDIM%NDGENG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGNORY(0:YDGEOMETRY%YRDIM%NDLSUR,YDGEOMETRY%YRDIM%NDGSAG:YDGEOMETRY%YRDIM%NDGENG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGELAM(0:YDGEOMETRY%YRDIM%NDLSUR,YDGEOMETRY%YRDIM%NDGSAG:YDGEOMETRY%YRDIM%NDGENG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGELAT(0:YDGEOMETRY%YRDIM%NDLSUR,YDGEOMETRY%YRDIM%NDGSAG:YDGEOMETRY%YRDIM%NDGENG) 
INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL :: KSUPERSEDE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IULERR, JGL, JLON
INTEGER(KIND=JPIM) :: IDNLGINC

LOGICAL :: LLMAP, LLMRT, LLP, LLSUPERSEDE

REAL(KIND=JPRB) :: ZRDTODG, ZIRDTODG
REAL(KIND=JPRB) :: ZEPS, Z2PI
REAL(KIND=JPRB) :: ZSINLAT
REAL(KIND=JPRB) :: ZNLGINC1, ZNLGINC2, ZNLGINC

REAL(KIND=JPRB) , ALLOCATABLE :: ZGRID_MF(:,:)

TYPE (LOLA)                :: YL_TLKRES, YL_TLCENT, YL_TLREFC
TYPE (LOLA) , ALLOCATABLE  :: YL_TLGRID_LOLA(:,:)
TYPE (NBPTS)               :: YL_TLNB_PTS
TYPE (PGN)  , ALLOCATABLE  :: YL_TLGRID_PGN(:,:)
TYPE (DELTA)               :: YL_TLDEL
TYPE (ERROR)               :: YL_TLERR
TYPE (DOMI)                :: YL_TLGRID_INFO
TYPE (PARAM_PROJ)          :: YL_TLMODDOM
TYPE (XY)                  :: YL_TLP_XY

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

REAL(KIND=JPRB), POINTER :: RMUCEN,RLOCEN,RSTRET,RNLGINC
INTEGER(KIND=JPIM), POINTER :: NSTTYP,NHTYP
REAL(KIND=JPRB), POINTER :: ELON0,ELAT0,ELONC,ELATC,EDELX,EDELY,RCORI_ACAD,RLAT_ACAD,&
                          & RLON_ACAD,ELON1,ELAT1,ELON2,ELAT2

LOGICAL, POINTER ::  LMAP, LMRT, LREDEL_IN_METRES
#include "namgem.nam.h"
#include "nemgeo.nam.h"

!     ------------------------------------------------------------------

#include "posnam.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

RMUCEN  => YDGEOMETRY%YRGEM%RMUCEN
RLOCEN  => YDGEOMETRY%YRGEM%RLOCEN
RSTRET  => YDGEOMETRY%YRGEM%RSTRET
RNLGINC => YDGEOMETRY%YRGEM%RNLGINC
NSTTYP  => YDGEOMETRY%YRGEM%NSTTYP
NHTYP   => YDGEOMETRY%YRGEM%NHTYP

ELONC=>YDGEOMETRY%YREGEO%ELONC
ELATC=>YDGEOMETRY%YREGEO%ELATC
ELON1=>YDGEOMETRY%YREGEO%ELON1
ELAT1=>YDGEOMETRY%YREGEO%ELAT1
ELON2=>YDGEOMETRY%YREGEO%ELON2
ELAT2=>YDGEOMETRY%YREGEO%ELAT2
ELON0=>YDGEOMETRY%YREGEO%ELON0
ELAT0=>YDGEOMETRY%YREGEO%ELAT0
LMAP=>YDGEOMETRY%YREGEO%LMAP
LMRT=>YDGEOMETRY%YREGEO%LMRT
EDELX=>YDGEOMETRY%YREGEO%EDELX
EDELY=>YDGEOMETRY%YREGEO%EDELY
RCORI_ACAD=>YDGEOMETRY%YREGEO%RCORI_ACAD
RLAT_ACAD=>YDGEOMETRY%YREGEO%RLAT_ACAD
RLON_ACAD=>YDGEOMETRY%YREGEO%RLON_ACAD
LREDEL_IN_METRES=>YDGEOMETRY%YREGEO%LREDEL_IN_METRES

IF (LHOOK) CALL DR_HOOK('SUEGEM_NAML',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & NNOEXTZL=>YDGEOMETRY%YREDIM%NNOEXTZL, NNOEXTZG=>YDGEOMETRY%YREDIM%NNOEXTZG, &
 & NDGLG=>YDGEOMETRY%YRDIM%NDGLG, NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NDGSAG=>YDGEOMETRY%YRDIM%NDGSAG, &
 & NDGENG=>YDGEOMETRY%YRDIM%NDGENG, NDLON=>YDGEOMETRY%YRDIM%NDLON, NMSMAX=>YDGEOMETRY%YRDIM%NMSMAX, &
 & NDGUNG=>YDGEOMETRY%YRDIM%NDGUNG, NDGUXG=>YDGEOMETRY%YRDIM%NDGUXG, NDLUNG=>YDGEOMETRY%YRDIM%NDLUNG, &
 & NDLUXG=>YDGEOMETRY%YRDIM%NDLUXG, &
 & RIPORE=>YDGEOMETRY%YREGSL%RIPORE, RJPORE=>YDGEOMETRY%YREGSL%RJPORE, REGPK=>YDGEOMETRY%YREGSL%REGPK, &
 & RNOBILE=>YDGEOMETRY%YREGSL%RNOBILE, RLON0R=>YDGEOMETRY%YREGSL%RLON0R, RHSUD=>YDGEOMETRY%YREGSL%RHSUD, &
 & RMERCAT=>YDGEOMETRY%YREGSL%RMERCAT, RELONC=>YDGEOMETRY%YREGSL%RELONC, RELATC=>YDGEOMETRY%YREGSL%RELATC, &
 & ERPK=>YDGEOMETRY%YREGEO%ERPK, &
 & ELX=>YDGEOMETRY%YREGEO%ELX, ELY=>YDGEOMETRY%YREGEO%ELY, &
 & EXWN=>YDGEOMETRY%YREGEO%EXWN, EYWN=>YDGEOMETRY%YREGEO%EYWN )
!     ------------------------------------------------------------------

!*       1.    SET THE DEFAULT VALUES AND MODIFY THEM
!              ---------------------------------------

IF (PRESENT(KSUPERSEDE)) THEN
  LLSUPERSEDE=(KSUPERSEDE == 1)
ELSE
  LLSUPERSEDE=(NSUPERSEDE == 1)
ENDIF

! * Default values (angles are given in degrees).

PGELAT=0.0_JPRB
PGELAM=0.0_JPRB
PGNORX=0.0_JPRB
PGNORY=0.0_JPRB
PGM=0.0_JPRB
ZEPS=EPSILON(1.0_JPRB)*100.0_JPRB
ZRDTODG=180._JPRB/RPI
IF (MYPROC == 1) THEN
  IULERR=NULERR
ELSE
  IULERR=NULOUT
ENDIF
RCORI_ACAD=-999999._JPRB
RLAT_ACAD=-999999._JPRB
RLON_ACAD=-999999._JPRB
Z2PI=2.0_JPRB*RPI

IF (LLSUPERSEDE) THEN
  LMAP=(USTRET >= 0.0_JPRB)

  IF(LMAP .AND. .NOT.LRPLANE) THEN
    ZIRDTODG=ZRDTODG
    LMRT = .FALSE.
  ELSE
    ZIRDTODG=1.0_JPRB
    LMRT = (INT(UGEMU(1)) == -2)
  ENDIF
  ELON0=ZRDTODG*UGEMU(3)
  ELAT0=ZRDTODG*UGEMU(4)
  ELONC=ZRDTODG*UGEMU(5)
  ELATC=ZRDTODG*UGEMU(6)
  EDELX=ZIRDTODG*UGEMU(7)
  EDELY=ZIRDTODG*UGEMU(8)
  ! We try to guess the value of RNLGINC : 0., 0.1, 0.2, ...,0.5, ... or 1. : 
  IF (NMSMAX > 0) THEN
    ZNLGINC1=REAL(NDLON-1-2*NMSMAX,JPRB)/REAL(NMSMAX,JPRB)
  ELSE
    ZNLGINC1=1._JPRB
  ENDIF
  IF (NSMAX > 0) THEN
    ZNLGINC2=REAL(NDGLG-1-2*NSMAX,JPRB)/REAL(NSMAX,JPRB)
  ELSE
    ZNLGINC2=1._JPRB
  ENDIF
  ZNLGINC=SQRT(ZNLGINC1*ZNLGINC2)
  IDNLGINC=NINT(ZNLGINC*10._JPRB)
  YDGEOMETRY%YRGEM%RNLGINC=REAL(IDNLGINC,JPRB)/10._JPRB
ELSE
  ELONC = 10._JPRB
  ELATC = 60._JPRB
  ELON0 = 10._JPRB
  ELAT0 = 60._JPRB
  EDELX = 10000._JPRB
  EDELY = 10000._JPRB
  LMAP  =.TRUE.
  YDGEOMETRY%YRGEM%RNLGINC=1._JPRB
  LMRT  = .FALSE.
ENDIF

! * Read namelist NEMGEO (angles are given in degrees).

CALL POSNAM(NULNAM,'NEMGEO')
READ(NULNAM,NEMGEO)

! * Overwrite default/namelist values with former command line arguments for YEMGEO/NEMGEO variables).

IF (LLSUPERSEDE) THEN
  LLMAP=USTRET >= 0.0_JPRB
  IF (ABS(ELON0-(ZRDTODG*UGEMU(3))) > ZEPS) THEN
    ELON0=ZRDTODG*UGEMU(3)
    WRITE(IULERR,*) 'ELON0 OVERWRITTEN BY COMMAND LINE TO ',ELON0
  ENDIF
  IF (ABS(ELAT0-(ZRDTODG*UGEMU(4))) > ZEPS) THEN
    ELAT0=ZRDTODG*UGEMU(4)
    WRITE(IULERR,*) 'ELAT0 OVERWRITTEN BY COMMAND LINE TO ',ELAT0
  ENDIF
  IF (ABS(ELONC-(ZRDTODG*UGEMU(5))) > ZEPS) THEN
    ELONC=ZRDTODG*UGEMU(5)
    WRITE(IULERR,*) 'ELONC OVERWRITTEN BY COMMAND LINE TO ',ELONC
  ENDIF
  IF (ABS(ELATC-(ZRDTODG*UGEMU(6))) > ZEPS) THEN
    ELATC=ZRDTODG*UGEMU(6)
    WRITE(IULERR,*) 'ELATC OVERWRITTEN BY COMMAND LINE TO ',ELATC
  ENDIF
  IF (ABS(EDELX-(ZIRDTODG*UGEMU(7))) > ZEPS) THEN
    EDELX=ZIRDTODG*UGEMU(7)
    WRITE(IULERR,*) 'EDELX OVERWRITTEN BY COMMAND LINE TO ',EDELX
  ENDIF
  IF (ABS(EDELY-(ZIRDTODG*UGEMU(8))) > ZEPS) THEN
    EDELY=ZIRDTODG*UGEMU(8)
    WRITE(IULERR,*) 'EDELY OVERWRITTEN BY COMMAND LINE TO ',EDELY
  ENDIF
  IF ((LMAP.AND..NOT.LLMAP).OR.(LLMAP.AND..NOT.LMAP)) THEN
    LMAP=LLMAP
    WRITE(IULERR,*) 'LMAP OVERWRITTEN BY COMMAND LINE TO ',LMAP
  ENDIF
  LLMRT = (INT(UGEMU(1)) == -2)
  IF ((LMRT.AND..NOT.LLMRT).OR.(LLMRT.AND..NOT.LMRT)) THEN
    LMRT=LLMRT
    WRITE(IULERR,*) 'LMRT OVERWRITTEN BY COMMAND LINE TO ',LMRT
  ENDIF
ENDIF

! * Read namelist NAMGEM.

CALL POSNAM(NULNAM,'NAMGEM')
READ(NULNAM,NAMGEM)

YDGEOMETRY%YRGEM%RNLGINC=MIN(2.0_JPRB,MAX(0.0_JPRB,YDGEOMETRY%YRGEM%RNLGINC))

IF (LOUTPUT) THEN
  WRITE(NULOUT,*) ' '
  WRITE(NULOUT,*) ' --- Printings in SUEGEM_NAML:'
  WRITE(NULOUT,FMT='('' RNLGINC  = '',E13.7)') YDGEOMETRY%YRGEM%RNLGINC
ENDIF

!     ------------------------------------------------------------------

!*       2.    Allocations (moved from SUALLO)
!              -------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR

ALLOCATE(YDGEOMETRY%YRGEM%NLOEN  (NDGSAG:NDGENG))
IF(LLP)WRITE(NULOUT,'(1X,"ARRAY ",A10," ALLOCATED ",8I8)') 'NLOEN    ',SIZE(YDGEOMETRY%YRGEM%NLOEN    ), &
 & SHAPE(YDGEOMETRY%YRGEM%NLOEN    )
ALLOCATE(YDGEOMETRY%YRGEM%NLOENG (NDGSAG:NDGENG))
IF(LLP)WRITE(NULOUT,'(1X,"ARRAY ",A10," ALLOCATED ",8I8)') 'NLOENG   ',SIZE(YDGEOMETRY%YRGEM%NLOENG   ), &
 & SHAPE(YDGEOMETRY%YRGEM%NLOENG   )

!     ------------------------------------------------------------------

!*       3.   Initialize NLOENG
!             -----------------

DO JGL=NDGSAG,NDGENG
  YDGEOMETRY%YRGEM%NLOENG(JGL)=NDLON
ENDDO

!*    Prints NLOENG
IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(NULOUT,FMT='(''(JGL,NLOENG) '')')
  WRITE(NULOUT,FMT='(8(1X,''('',I4,I5,'')''))')&
   & (JGL,YDGEOMETRY%YRGEM%NLOENG(JGL),JGL=NDGSAG,NDGENG)
ENDIF

!     ------------------------------------------------------------------

!*       4.   Initialize part of YEMGEO for LAM models.
!             -----------------------------------------

! * In what unit are EDELX, EDELY, ELX, ELY?
IF(LMAP .AND. .NOT.LRPLANE) THEN
  ! Case where (EDELX,EDELY) are given in degrees in NEMGEO, then converted into radians.
  !  ELX and ELY are in radians.
  LREDEL_IN_METRES=.FALSE.
ELSE
  ! Case where EDELX, EDELY, ELX, ELY are in metres.
  LREDEL_IN_METRES=.TRUE.
ENDIF

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' GEOMETRICAL DIRECTIVES IN ALADIN: '')')
  WRITE(NULOUT,'('' LMAP   = '',L2)') LMAP
  WRITE(NULOUT,'('' LMRT   = '',L2)') LMRT
  WRITE(NULOUT,'('' ELON0 in degrees = '',F15.8,'' ELAT0 in degrees = '',F15.8)') ELON0,ELAT0
  WRITE(NULOUT,'('' ELONC in degrees = '',F15.8,'' ELATC in degrees = '',F15.8)') ELONC,ELATC
  IF (LREDEL_IN_METRES) THEN
    WRITE(NULOUT,'('' EDELX in metres = '',F15.8,'' EDELY in metres = '',F15.8)') EDELX,EDELY
  ELSE
    WRITE(NULOUT,'('' EDELX in degrees = '',F15.8,'' EDELY in degrees = '',F15.8)') EDELX,EDELY
  ENDIF
ENDIF

!     ---------------------------------------------------------------------

!*       5.    Fail-save variables of YOMGEM not used in Aladin
!              ------------------------------------------------

YDGEOMETRY%YRGEM%RMUCEN = 1.0_JPRB
YDGEOMETRY%YRGEM%RLOCEN = 0.0_JPRB
YDGEOMETRY%YRGEM%RSTRET = 1.0_JPRB
YDGEOMETRY%YRGEM%NSTTYP = 1
YDGEOMETRY%YRGEM%NHTYP  = 0

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
  WRITE(NULOUT,'('' RMUCEN= '',E14.7,'' RLOCEN= '',E14.7,&
   & '' RSTRET = '',E14.7,'' NSTTYP = '',I4,'' NHTYP = '',I4)')&
   & YDGEOMETRY%YRGEM%RMUCEN, YDGEOMETRY%YRGEM%RLOCEN, YDGEOMETRY%YRGEM%RSTRET, YDGEOMETRY%YRGEM%NSTTYP, YDGEOMETRY%YRGEM%NHTYP  
ENDIF

!     ------------------------------------------------------------------

!*       6.    Call MAKDO (successor of EGGX), complete calculations.
!              ------------------------------------------------------

! * Convert ELAT0, ELON0, ELATC, ELONC from degrees to radians:
ELAT0=ELAT0/ZRDTODG
ELON0=ELON0/ZRDTODG
ELATC=ELATC/ZRDTODG
ELONC=ELONC/ZRDTODG

! * Compute YEMGEO variables which are not in NEMGEO, and (PGM,PGNORX,PGNORY,PGELAM,PGELAT) too.
!   These calculations should provide ELON1, ELAT1, ELON2, ELAT2 in radians.
IF (LMAP) THEN

  IF (LRPLANE) THEN

    YL_TLKRES%LON       = ELON0*ZRDTODG
    YL_TLKRES%LAT       = ELAT0*ZRDTODG
    YL_TLCENT%LON       = ELONC*ZRDTODG
    YL_TLCENT%LAT       = ELATC*ZRDTODG
    YL_TLKRES=ANGLE_DOMAIN(YL_TLKRES,RPI,'+-','D')
    YL_TLCENT=ANGLE_DOMAIN(YL_TLCENT,RPI,'+-','D')
    YL_TLDEL%ONX        = EDELX
    YL_TLDEL%ONY        = EDELY
    YL_TLNB_PTS%ONX     = NDLUXG-NDLUNG+1
    YL_TLNB_PTS%ONY     = NDGUXG-NDGUNG+1

    ALLOCATE(ZGRID_MF(YL_TLNB_PTS%ONX,YL_TLNB_PTS%ONY))
    ALLOCATE(YL_TLGRID_LOLA(YL_TLNB_PTS%ONX,YL_TLNB_PTS%ONY))
    ALLOCATE(YL_TLGRID_PGN(YL_TLNB_PTS%ONX,YL_TLNB_PTS%ONY))

    IF (LMRT .AND. (ABS(ELAT0) >= ZEPS)) THEN
      WRITE(NULOUT,*) 'SUEGEM_NAML: ELAT0=',ELAT0,&
       & ' MUST BE EQUAL ZERO IF LMRT IS TRUE!'
      CALL ABOR1('SUEGEM_NAML: LMRT & ELAT0 INCONSISTENT')
    ENDIF 

    CALL MAKDO(YL_TLKRES,YL_TLCENT,YL_TLDEL,YL_TLNB_PTS,YL_TLGRID_LOLA,&
     & ZGRID_MF,YL_TLGRID_PGN,YL_TLGRID_INFO,YL_TLERR,.TRUE.,.TRUE.,&
     & RPI,RA,NULOUT,LMRT)  

    YL_TLMODDOM=YL_TLGRID_INFO%INFO_PROJ
    ERPK = YL_TLMODDOM%KL

    ELON1= YL_TLGRID_LOLA(1,1)%LON
    ELAT1= YL_TLGRID_LOLA(1,1)%LAT
    ELON2= YL_TLGRID_LOLA(YL_TLNB_PTS%ONX,YL_TLNB_PTS%ONY)%LON
    ELAT2= YL_TLGRID_LOLA(YL_TLNB_PTS%ONX,YL_TLNB_PTS%ONY)%LAT
    PGELAM(NDLUNG:NDLUXG,NDGUNG:NDGUXG) = YL_TLGRID_LOLA(:,:)%LON
    PGELAT(NDLUNG:NDLUXG,NDGUNG:NDGUXG) = YL_TLGRID_LOLA(:,:)%LAT
    PGM(NDLUNG:NDLUXG,NDGUNG:NDGUXG)    = ZGRID_MF(:,:)
    PGNORX(NDLUNG:NDLUXG,NDGUNG:NDGUXG) = YL_TLGRID_PGN(:,:)%ONX
    PGNORY(NDLUNG:NDLUXG,NDGUNG:NDGUXG) = YL_TLGRID_PGN(:,:)%ONY

    DEALLOCATE(ZGRID_MF)
    DEALLOCATE(YL_TLGRID_LOLA)
    DEALLOCATE(YL_TLGRID_PGN)

    ! Computing of projection parameters needed for RxOmega
    ! (temporary, ELARCHE should be remade to use EGGPACK)

    YL_TLREFC%LON=ELON1 ; YL_TLREFC%LAT=ELAT1
    YL_TLREFC=ANGLE_DOMAIN(YL_TLREFC,RPI,'-+','R')
    YL_TLP_XY=LATLON_TO_XY(YL_TLREFC,YL_TLMODDOM,RPI)
    RIPORE= - YL_TLP_XY%X / EDELX
    RJPORE= - YL_TLP_XY%Y / EDELY
    RHSUD=YL_TLMODDOM%POLE
    RMERCAT=1.0_JPRB/YL_TLMODDOM%R_EQUATEUR
    RNOBILE=1.0_JPRB/YL_TLMODDOM%R_EQUATEUR**2
    
    RLON0R=ELON0 ; REGPK=ERPK
    RELATC=ELATC ; RELONC=ELONC ! Radians

    WRITE(NULOUT,*) 'RIPORE = ',RIPORE
    WRITE(NULOUT,*) 'RJPORE = ',RJPORE
    WRITE(NULOUT,*) 'RHSUD  = ',RHSUD
    WRITE(NULOUT,*) 'RMERCAT= ',RMERCAT
    WRITE(NULOUT,*) 'RNOBILE= ',RNOBILE
    WRITE(NULOUT,*) 'REGPK  = ',REGPK
    WRITE(NULOUT,*) 'RLON0R in radians = ',RLON0R
    WRITE(NULOUT,*) 'RELATC in radians = ',RELATC   
    WRITE(NULOUT,*) 'RELONC in radians = ',RELONC    
    WRITE(NULOUT,*) 'PGNORX_SW(',NDLUNG,',',NDGUNG,') = ',PGNORX(NDLUNG,NDGUNG)
    WRITE(NULOUT,*) 'PGNORY_SW(',NDLUNG,',',NDGUNG,') = ',PGNORY(NDLUNG,NDGUNG)
    WRITE(NULOUT,*) 'PGNORX_NE(',NDLUXG,',',NDGUXG,') = ',PGNORX(NDLUXG,NDGUXG)
    WRITE(NULOUT,*) 'PGNORY_NE(',NDLUXG,',',NDGUXG,') = ',PGNORY(NDLUXG,NDGUXG)

  ELSE

    ELON0 = 0.0_JPRB
    ELAT0 = 0.0_JPRB
    EDELX=EDELX/ZRDTODG
    EDELY=EDELY/ZRDTODG
    ELON1 = ELONC-REAL(NDLUXG-NDLUNG,JPRB)*EDELX*0.5_JPRB
    ELAT1 = ELATC-REAL(NDGUXG-NDGUNG,JPRB)*EDELY*0.5_JPRB
    ELON2 = ELONC+REAL(NDLUXG-NDLUNG,JPRB)*EDELX*0.5_JPRB
    ELAT2 = ELATC+REAL(NDGUXG-NDGUNG,JPRB)*EDELY*0.5_JPRB
    IF (ELON1 < -Z2PI) ELON1=ELON1+Z2PI
    IF (ELON2 >  Z2PI) ELON2=ELON2-Z2PI
    ERPK = -9.0_JPRB
    DO JGL = NDGUNG,NDGUXG
      DO JLON = NDLUNG,NDLUXG
        PGELAM(JLON,JGL) = ELON1+REAL(JLON-NDLUNG,JPRB)*EDELX
        IF (PGELAM(JLON,JGL) > Z2PI) THEN
          PGELAM(JLON,JGL)=PGELAM(JLON,JGL)-Z2PI
        ELSEIF (PGELAM(JLON,JGL) < -Z2PI) THEN
          PGELAM(JLON,JGL)=PGELAM(JLON,JGL)+Z2PI
        ENDIF
        PGELAT(JLON,JGL) = ELAT1+REAL(JGL-NDGUNG,JPRB)*EDELY
      ENDDO
    ENDDO
    PGM (:,:)   = 1.0_JPRB
    PGNORX(:,:) = 0.0_JPRB
    PGNORY(:,:) = 1.0_JPRB

  ENDIF

ELSE

  PGM(:,:)=1.0_JPRB
  PGNORX(:,:)=0.0_JPRB
  PGNORY(:,:)=1.0_JPRB
  PGELAM(:,:)=0.0_JPRB

  ! check if academic latitude was supplied
  IF ( NINT(RLAT_ACAD) /= -999999 ) THEN
    PGELAT(:,:)= RLAT_ACAD/ZRDTODG
  ELSE
    ! check if Coriolis parameter was supplied (and no academic latitude)
    IF ( NINT(RCORI_ACAD) == -999999 ) THEN

      ! set latitude to default value
      IF ( NSMAX==0 .OR. NMSMAX==0 ) THEN

        ! 2D academic case => set latitude to 0 (no Coriolis)
        PGELAT(:,:)=0.0_JPRB

        IF ( LOUTPUT ) THEN
          WRITE(NULOUT,*) '2D acad, RCORI_ACAD not supplied => setting latitude to zero'  
        ENDIF

      ELSE

        ! 3D academic case => set latitude to 45 degrees (constant Coriolis)
        PGELAT(:,:)=RPI/4._JPRB

        IF ( LOUTPUT ) THEN
          WRITE(NULOUT,*) '3D acad, RCORI_ACAD not supplied => setting latitude to +45 deg'  
        ENDIF

      ENDIF

    ELSE

      ! determine latitude corresponding to supplied value
      ! of Coriolis parameter
      ZSINLAT=0.5_JPRB*RCORI_ACAD/ROMEGA
      IF ( ZSINLAT > 1.0_JPRB ) THEN
        PGELAT(:,:) = RPI/2.0_JPRB
        IF ( LOUTPUT ) THEN
          WRITE(NULOUT,*) 'RCORI_ACAD too big, setting latitude to +90 deg'  
        ENDIF
      ELSEIF ( ZSINLAT < -1.0_JPRB ) THEN
        PGELAT(:,:) = -RPI/2.0_JPRB
        IF ( LOUTPUT ) THEN
          WRITE(NULOUT,*) 'RCORI_ACAD too small, setting latitude to -90 deg'  
        ENDIF
      ELSE
        PGELAT(:,:)=ASIN(ZSINLAT)
      ENDIF

    ENDIF

  ENDIF

  ! check if academic longitude was supplied (for radiation only)
  IF ( NINT(RLON_ACAD) /= -999999 ) THEN
    PGELAM(:,:)= RLON_ACAD/ZRDTODG
  ENDIF

ENDIF

ELX=REAL(NDLON+NNOEXTZL,JPRB)*EDELX
ELY=REAL(NDGLG+NNOEXTZG,JPRB)*EDELY
EXWN=Z2PI/ELX
EYWN=Z2PI/ELY

! * Print YEMGEO variables which are not in NEMGEO.
IF (LOUTPUT) THEN
  WRITE(NULOUT,'(1X,A,E20.13)') 'RLON_ACAD in degrees =',RLON_ACAD
  WRITE(NULOUT,'(1X,A,E20.13)') 'RLAT_ACAD in degrees =',RLAT_ACAD
  IF (LREDEL_IN_METRES) THEN
    WRITE(NULOUT,'('' ELX in metres = '',E14.7,'' ELY in metres = '',E14.7)') ELX,ELY
  ELSE
    WRITE(NULOUT,'('' ELX in degrees = '',E14.7,'' ELY in degrees = '',E14.7)') ELX*ZRDTODG,ELY*ZRDTODG
  ENDIF
  WRITE(NULOUT,'('' EXWN  = '',E14.7,'' EYWN  = '',E14.7)') EXWN,EYWN
  WRITE(NULOUT,'('' ELON1 in degrees = '',F15.8,'' ELAT1 in degrees = '',F15.8)') ELON1*ZRDTODG,ELAT1*ZRDTODG
  WRITE(NULOUT,'('' ELON2 in degrees = '',F15.8,'' ELAT2 in degrees = '',F15.8)') ELON2*ZRDTODG,ELAT2*ZRDTODG
ENDIF

! * Convert RLON_ACAD, RLAT_ACAD from degrees to radians:
IF ( NINT(RLAT_ACAD) /= -999999 ) THEN
  RLAT_ACAD=RLAT_ACAD/ZRDTODG
ENDIF
IF ( NINT(RLON_ACAD) /= -999999 ) THEN
  RLON_ACAD=RLON_ACAD/ZRDTODG
ENDIF

!     ------------------------------------------------------------------

! From now on:
!  - Variables of YEMGEO should not be modified anymore.
!  - Angles in YEMGEO should be in radians.
!  - Variables of YEMGSL should not be modified anymore.
!  - Angles in YEMGSL should be in radians.

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEGEM_NAML',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEM_NAML
