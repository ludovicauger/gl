
SUBROUTINE SUEGEO1(PGM,PGNORX,PGNORY,PGELAM,PGELAT)

!**** *SUEGEO1*  - Initialize geometry parameters

!     Purpose.
!     --------
!           Initialize geometry and biperiodicisation keys (first part)

!**   Interface.
!     ----------
!        *CALL* *SUEGEO1

!        Explicit arguments :
!        --------------------
!        OUTPUT:
!           PGM
!           PGNORX
!           PGNORY
!           PGELAM
!           PGELAT

!        Implicit arguments :
!        --------------------
!        COMMON YEMGEO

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
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
<<<<<<< .working
!        Original : 92-02-24
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!        Radmila Bubnova 92-07-04: Separation of horizontal and
!                                  vertical parts.
!        Radmila Bubnova 92-09-24: Set up biperiodicisation keys
!        Radmila Bubnova 95-02-03: Some corrections and cleaning
!        Modified  95-06-01 :  F90
!        Radmila Bubnova 96-02-08: New geometrical comdeck yemgsl
!        L. Gerard 98-11-30: REFLKUO, REFLCAPE instead of TEQREF
!        Ryad El Khatib  98-08-26: bugfix on setup ELX/ELY/LMAP
!        M. Janousek 01-03-23 : Move of CALL EGGX from SUEGEO2 here
!        Ryad El Khatib  00-12-20: Remove erroneous prints after reading command line
!        R. El Khatib : 01-08-07 Pruning options
!        J. Masek 2001-05-25: Setting of Coriolis via namelist for acad. case
!    R. El Khatib : 01-12-06 Cleaning sm variables
!        M. Janousek 01-04-09 : Port of new EGGX parameters
!        C. Fischer & J.D. Gril 02-04-16 : Improve new EGGX calls
!        O.Spaniel    : 03-04-15 cleaning-a same named entity from modules
!        R. El Khatib : 04-08-06 Initialize RNLGINC
!        J-D Gril : 04-11-16  calls modif. for Mercator Rotated/tilted
!    S. Ivatek-Sahdan : 04-12-03 Initialization of ERPK for LAT-LON e923
!        F. Bouyssel 05-03-01: REFLRHC
!        J-D Gril : 06-01-31 Initialization at 0,0 of ELAT0,ELON0
!                   for latlon Clim Files
!        m. Hortal 2010-10-28 : Eliminate extension zone from GP comp.
=======
!      M. Janousek 01-03-23 : Move of CALL EGGX from SUEGEO2 here
!      R. El Khatib : 01-08-07 Pruning options
!      J. Masek 2001-05-25: Setting of Coriolis via namelist for acad. case
!      R. El Khatib : 01-12-06 Cleaning sm variables
!      M. Janousek 01-04-09 : Port of new EGGX parameters
!      C. Fischer & J.D. Gril 02-04-16 : Improve new EGGX calls
!      O.Spaniel    : 03-04-15 cleaning-a same named entity from modules
!      R. El Khatib : 04-08-06 Initialize RNLGINC
!      J-D Gril : 04-11-16  calls modif. for Mercator Rotated/tilted
!      S. Ivatek-Sahdan : 04-12-03 Initialization of ERPK for LAT-LON e923
!      F. Bouyssel 05-03-01: REFLRHC
!      J-D Gril : 06-01-31 Initialization at 0,0 of ELAT0,ELON0 for latlon Clim Files
>>>>>>> .merge-right.r9315
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY :     NDGSAG   ,NDGENG   ,NDLON    ,&
 & NSMAX   ,NMSMAX   ,NDGNH    ,NDLSUR   ,&
 & NDGUNG  ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NDGLG  
USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,NSTTYP   ,NHTYP    ,&
 & RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,&
 & RC2M1    ,RCOR0    ,RCOR1    ,REFLCAPE ,REFLKUO  ,&
 & REFLRHC  ,RNLGINC  ,NDGLU  
USE YEMGEO   , ONLY : ERPK     ,&
 & ELONC    ,ELATC    ,ELON1    ,ELAT1    ,ELON2    ,&
 & ELAT2    ,ELON0    ,ELAT0    ,ELX      ,ELY      ,&
 & LMAP     ,LMRT     ,&
 & EXWN     ,EYWN     ,EDELX    ,EDELY              ,&
 & RCORI_ACAD, RLAT_ACAD, RLON_ACAD  
USE YEMGSL   , ONLY : RIPORE   ,RJPORE   ,REGPK    ,RNOBILE  ,&
 & RLON0R   ,RHSUD    ,RMERCAT  ,RELONC   ,RELATC  
USE YOMCT0   , ONLY : LFPART2  ,LRPLANE  ,LOUTPUT
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMCST   , ONLY : RPI      ,RA       ,ROMEGA
USE YOMARG   , ONLY : NARGS    ,UGEMU    ,USTRET
USE YOMMP    , ONLY : MYPROC
USE YOMFPG   , ONLY : FPNLGINC

USE EGGPACK  , ONLY : LOLA     ,NBPTS    ,PGN      ,DELTA    ,ERROR    ,&
 & DOMI     ,XY       ,PARAM_PROJ,ANGLE_DOMAIN,LATLON_TO_XY,MAKDO

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGM(0:NDLSUR,NDGSAG:NDGENG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGNORX(0:NDLSUR,NDGSAG:NDGENG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGNORY(0:NDLSUR,NDGSAG:NDGENG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGELAM(0:NDLSUR,NDGSAG:NDGENG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGELAT(0:NDLSUR,NDGSAG:NDGENG) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISGL, IULERR, JGL, JLON,  JM
INTEGER(KIND=JPIM) :: IDNLGINC
INTEGER(KIND=JPIM) :: IDGLU(0:NMSMAX,NDGSAG:NDGNH)

LOGICAL :: LLMAP, LLMRT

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

#include "posnam.intfb.h"
#include "abor1.intfb.h"
#include "namgem.h"
#include "nemgeo.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEGEO1',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    SET THE DEFAULT VALUES AND MODIFY THEM
!              ---------------------------------------

!       Initialisation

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

IF (NARGS /= 0.OR.LFPART2) THEN
  LMAP=(USTRET >= 0.0_JPRB)

  IF(UGEMU(2) < 0.0_JPRB .AND. LMAP) THEN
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
  RNLGINC=REAL(IDNLGINC,JPRB)/10._JPRB
ELSE
  ELONC = 10._JPRB
  ELATC = 60._JPRB
  ELON0 = 10._JPRB
  ELAT0 = 60._JPRB
  EDELX = 10000._JPRB
  EDELY = 10000._JPRB
  LMAP  =.TRUE.
  RNLGINC=1._JPRB
  LMRT  = .FALSE.
ENDIF

CALL POSNAM(NULNAM,'NEMGEO')
READ(NULNAM,NEMGEO)

!       1.1 OVERWRITE DEFAULT/NAME LIST VALUES WITH COMMAND LINE ARGUMENTS

IF (NARGS /= 0.OR.LFPART2) THEN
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

! Reference lengths for deep convetion closure
REFLKUO=17558._JPRB
REFLCAPE=89558._JPRB
REFLRHC=150000._JPRB

CALL POSNAM(NULNAM,'NAMGEM')
READ(NULNAM,NAMGEM)

IF (LFPART2) THEN
  RNLGINC=FPNLGINC
ENDIF
RNLGINC=MIN(1.0_JPRB,MAX(0.0_JPRB,RNLGINC))

IF (LOUTPUT) THEN
  WRITE(NULOUT,FMT='('' RNLGINC  = '',E13.7)') RNLGINC
ENDIF
!     ------------------------------------------------------------------

!*       2.   Initialize NLOENG AND NMENG
!             -------------------------

DO JGL=NDGSAG,NDGENG
  NLOENG(JGL)=NDLON
  NMENG (JGL)=NMSMAX
ENDDO

IF (LOUTPUT) THEN
  WRITE(UNIT=NULOUT,FMT='(''(JGL,NLOENG,NMENG) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')&
   & (JGL,NLOENG(JGL),NMENG(JGL),JGL=NDGSAG,NDGENG)  
ENDIF

!     ------------------------------------------------------------------

!*       4.   Initialize part of YOMGC and YEMGEO for Arpege-Aladin
!             -----------------------------------------------------

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' GEOMETRICAL DIRECTIVES IN ALADIN: '')')
  WRITE(NULOUT,'('' LMAP   = '',L2)') LMAP
  WRITE(NULOUT,'('' LMRT   = '',L2)') LMRT
  WRITE(NULOUT,'('' ELON0 = '',F15.8,'' ELAT0 = '',F15.8)') ELON0,ELAT0
  WRITE(NULOUT,'('' ELONC = '',F15.8,'' ELATC = '',F15.8)') ELONC,ELATC
  WRITE(NULOUT,'('' EDELX = '',F15.8,'' EDELY = '',F15.8)') EDELX,EDELY
ENDIF

!     ---------------------------------------------------------------------

!*       5.    Fail-save variables of YOMGEM, YOMGC not used in Aladin
!              -------------------------------------------------------

RMUCEN = 1.0_JPRB
RLOCEN = 0.0_JPRB
RSTRET = 1.0_JPRB
NSTTYP = 1
NHTYP  = 0
R4JP   = REAL(NDGLG,JPRB)/RPI
RC2P1  = 2.0_JPRB
RC2M1  = 0.0_JPRB

RCOR0  = 0.0_JPRB
RCOR1  = 0.0_JPRB
IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
  WRITE(NULOUT,'('' RMUCEN= '',E14.7,'' RLOCEN= '',E14.7,&
   & '' RSTRET = '',E14.7,'' NSTTYP = '',I4,'' NHTYP = '',I4)')&
   & RMUCEN, RLOCEN, RSTRET, NSTTYP, NHTYP  
  WRITE(NULOUT,'('' R4JP  = '',E14.7,'' RC2P1 = '',E14.7,&
   & '' RC2M1  = '',E14.7)') R4JP, RC2P1, RC2M1  
  WRITE(NULOUT,'('' RCOR0 = '',E14.7,'' RCOR1 = '',E14.7)') RCOR0,RCOR1
  WRITE(NULOUT,'('' REFLKUO = '',E14.7,'' REFLCAPE = '',E14.7,&
   & '' REFLRHC = '',E14.7)') REFLKUO, REFLCAPE, REFLRHC
ENDIF

!     ------------------------------------------------------------------

!*       3.   Initialize NDGLU
!             ----------------

DO JGL=NDGSAG,NDGNH
  DO JM =NMENG(JGL)+1,NMSMAX
    IDGLU(JM,JGL)=0
  ENDDO
ENDDO

DO JGL=NDGSAG,NDGNH
  DO JM =0,NMENG(JGL)
    IDGLU(JM,JGL)=1
  ENDDO
ENDDO

ISGL=1
DO JM =0,NMSMAX
  NDGLU(JM)=0
  DO JGL=ISGL,NDGNH
    NDGLU(JM)=NDGLU(JM)+IDGLU(JM,JGL)
  ENDDO
ENDDO

IF (LOUTPUT) THEN
  WRITE(UNIT=NULOUT,FMT='(''(JM,NDGLU) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,'')''))')&
   & (JM,NDGLU(JM),JM=0,NMSMAX)  
ENDIF

!     ------------------------------------------------------------------

!*       4.   Call MAKDO (successor of EGGX)
!             ----------

ELAT0=ELAT0/ZRDTODG
ELON0=ELON0/ZRDTODG
ELATC=ELATC/ZRDTODG
ELONC=ELONC/ZRDTODG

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
      WRITE(NULOUT,*) 'SUEGEO1: ELAT0=',ELAT0,&
       & ' MUST BE EQUAL ZERO IF LMRT IS TRUE!'
      CALL ABOR1('SUEGEO1: LMRT & ELAT0 INCONSISTENT')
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
    WRITE(NULOUT,*) 'RLON0R = ',RLON0R
    WRITE(NULOUT,*) 'REGPK  = ',REGPK
    WRITE(NULOUT,*) 'RELATC = ',RELATC   
    WRITE(NULOUT,*) 'RELONC = ',RELONC    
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
    PGELAT(:,:)= RLAT_ACAD/180._JPRB*RPI
  ELSE
    ! check if Coriolis parameter was supplied (and no academic latitude)
    IF ( NINT(RCORI_ACAD) == -999999 ) THEN

      ! set latitude to default value
      IF ( NSMAX==0 .OR. NMSMAX==0 ) THEN

        ! 2D academic case => set latitude to 0 (no Coriolis)
        PGELAT(:,:)=0.0_JPRB

        IF ( LOUTPUT ) THEN
          WRITE(NULOUT,*)  &
           & '2D acad, RCORI_ACAD not supplied => setting latitude to zero'  
        ENDIF

      ELSE

        ! 3D academic case => set latitude to 45 degrees (constant Coriolis)
        PGELAT(:,:)=RPI/4._JPRB

        IF ( LOUTPUT ) THEN
          WRITE(NULOUT,*)  &
           & '3D acad, RCORI_ACAD not supplied => setting latitude to +45 deg'  
        ENDIF

      ENDIF

    ELSE

      ! determine latitude corresponding to supplied value
      ! of Coriolis parameter
      ZSINLAT=0.5_JPRB*RCORI_ACAD/ROMEGA
      IF ( ZSINLAT > 1.0_JPRB ) THEN
        PGELAT(:,:) = RPI/2.0_JPRB
        IF ( LOUTPUT ) THEN
          WRITE(NULOUT,*)  &
           & 'RCORI_ACAD too big, setting latitude to +90 deg'  
        ENDIF
      ELSEIF ( ZSINLAT < -1.0_JPRB ) THEN
        PGELAT(:,:) = -RPI/2.0_JPRB
        IF ( LOUTPUT ) THEN
          WRITE(NULOUT,*)  &
           & 'RCORI_ACAD too small, setting latitude to -90 deg'  
        ENDIF
      ELSE
        PGELAT(:,:)=ASIN(ZSINLAT)
      ENDIF

    ENDIF

  ENDIF

  ! check if academic longitude was supplied (for radiation only)
  IF ( NINT(RLON_ACAD) /= -999999 ) THEN
    PGELAM(:,:)= RLON_ACAD/180._JPRB*RPI
  ENDIF

ENDIF

ELX=REAL(NDLON,JPRB)*EDELX
ELY=REAL(NDGLG,JPRB)*EDELY
EXWN=Z2PI/ELX
EYWN=Z2PI/ELY

IF (LOUTPUT) THEN
  WRITE(NULOUT,'(1X,A,E20.13)') 'RLON_ACAD=',RLON_ACAD
  WRITE(NULOUT,'(1X,A,E20.13)') 'RLAT_ACAD=',RLAT_ACAD
  WRITE(NULOUT,'('' ELX   = '',E14.7,'' ELY   = '',E14.7)') ELX,ELY
  WRITE(NULOUT,'('' EXWN  = '',E14.7,'' EYWN  = '',E14.7)') EXWN,EYWN
  WRITE(NULOUT,'('' ELON1 = '',F15.8,'' ELAT1 = '',F15.8)')&
   & ELON1*ZRDTODG,ELAT1*ZRDTODG  
  WRITE(NULOUT,'('' ELON2 = '',F15.8,'' ELAT2 = '',F15.8)')&
   & ELON2*ZRDTODG,ELAT2*ZRDTODG  
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEGEO1',1,ZHOOK_HANDLE)
END SUBROUTINE SUEGEO1
