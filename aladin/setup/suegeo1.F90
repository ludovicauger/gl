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
!        Original : 92-02-24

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
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG   ,NDLON    ,&
            &NSMAX   ,NMSMAX   ,NDGNH    ,NDLSUR   ,&
            &NDGUNG  ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NDGLG
USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,NSTTYP   ,NHTYP    ,&
            &RMUCEN   ,RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,&
            &RC2M1    ,RCOR0    ,RCOR1    ,REFLCAPE ,REFLKUO  ,&
            &RNLGINC  ,NDGLU
USE YEMGEO   , ONLY : ERPK     ,&
            &ELONC    ,ELATC    ,ELON1    ,ELAT1    ,ELON2    ,&
            &ELAT2    ,ELON0    ,ELAT0    ,ELX      ,ELY      ,&
            &LMAP     ,&
            &EXWN     ,EYWN     ,EDELX    ,EDELY    ,RCORI_ACAD
USE YEMGSL   , ONLY : RIPORE   ,RJPORE   ,REGPK    ,RNOBILE  ,&
            &RLON0R   ,REBETA   ,RHSUD    ,RMERCAT  ,RESBETA  ,&
            &RECBETA
USE YEMGGCM  , ONLY : XGGPK    ,XRPKSM   ,XLAT0R   ,XLON0R   ,&
            &XIPORE   ,XJPORE   ,HSUD     ,XBETA
USE YOMCT0   , ONLY : LFPART2  ,LRPLANE  ,LOUTPUT
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMCST   , ONLY : RPI      ,RA       ,ROMEGA
USE YOMARG   , ONLY : NARGS    ,UGEMU    ,USTRET
USE YOMMP    , ONLY : MYPROC

USE EGGPACK

IMPLICIT NONE

!     DUMMY:
REAL_B, INTENT(OUT) :: PGELAT(0:NDLSUR,NDGSAG:NDGENG),&
                      &PGELAM(0:NDLSUR,NDGSAG:NDGENG),&
                      &PGNORX(0:NDLSUR,NDGSAG:NDGENG),&
                      &PGNORY(0:NDLSUR,NDGSAG:NDGENG),&
                      &PGM   (0:NDLSUR,NDGSAG:NDGENG)


!     LOCAL INTEGER SCALARS
INTEGER_M :: ISGL, IULERR, JGL, JLON,  JM
INTEGER_M :: IDGLU(0:NMSMAX,NDGSAG:NDGNH)

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLMAP

!     LOCAL REAL SCALARS
REAL_B :: ZRDTODG, ZIRDTODG
REAL_B :: ZEPS
REAL_B :: ZSINLAT

!     LOCAL REAL ARRAYS
REAL_B , ALLOCATABLE :: ZGRID_MF(:,:)

!     LOCAL TYPES
TYPE (LOLA)                :: TLKRES, TLCENT, TLREFC, TLP_LOLA
TYPE (LOLA) , ALLOCATABLE  :: TLGRID_LOLA(:,:)
TYPE (NBPTS)               :: TLNB_PTS
TYPE (PGN)  , ALLOCATABLE  :: TLGRID_PGN(:,:)
TYPE (DELTA)               :: TLDEL
TYPE (ERROR)               :: TLERR
TYPE (DOMI)                :: TLGRID_INFO
TYPE (PARAM_PROJ)          :: TLMODDOM
TYPE (XY)                  :: TLP_XY


#include "namgem.h"
#include "nemgeo.h"

!     ------------------------------------------------------------------

!*       1.    SET THE DEFAULT VALUES AND MODIFY THEM
!              ---------------------------------------

!       Initialisation

PGELAT=_ZERO_
PGELAM=_ZERO_
PGNORX=_ZERO_
PGNORY=_ZERO_
PGM=_ZERO_
ZEPS=EPSILON(_ONE_)*100.0_JPRB
ZRDTODG=180._JPRB/RPI
IF (MYPROC == 1) THEN
  IULERR=NULERR
ELSE
  IULERR=NULOUT
ENDIF
RCORI_ACAD=-999999._JPRB

IF (NARGS /= 0.OR.LFPART2) THEN
  LMAP=(USTRET >= _ZERO_)

  IF(UGEMU(2) < _ZERO_ .AND. LMAP) THEN
    ZIRDTODG=ZRDTODG
  ELSE
    ZIRDTODG=_ONE_
  ENDIF
  ELON0=ZRDTODG*UGEMU(3)
  ELAT0=ZRDTODG*UGEMU(4)
  ELONC=ZRDTODG*UGEMU(5)
  ELATC=ZRDTODG*UGEMU(6)
  EDELX=ZIRDTODG*UGEMU(7)
  EDELY=ZIRDTODG*UGEMU(8)
ELSE
  ELONC = 10._JPRB
  ELATC = 60._JPRB
  ELON0 = 10._JPRB
  ELAT0 = 60._JPRB
  EDELX = 10000._JPRB
  EDELY = 10000._JPRB
  LMAP  =.TRUE.
ENDIF

CALL POSNAM(NULNAM,'NEMGEO')
READ(NULNAM,NEMGEO)

!       1.1 OVERWRITE DEFAULT/NAME LIST VALUES WITH COMMAND LINE ARGUMENTS

IF (NARGS /= 0.OR.LFPART2) THEN
  LLMAP=USTRET >= _ZERO_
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
ENDIF

! Reference lengths for deep convetion closure
REFLKUO=17558._JPRB
REFLCAPE=89558._JPRB

CALL POSNAM(NULNAM,'NAMGEM')
READ(NULNAM,NAMGEM)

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
   &(JGL,NLOENG(JGL),NMENG(JGL),JGL=NDGSAG,NDGENG)
ENDIF

!     ------------------------------------------------------------------

!*       4.   Initialize part of YOMGC and YEMGEO for Arpege-Aladin
!             -----------------------------------------------------

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' GEOMETRICAL DIRECTIVES IN ALADIN: '')')
  WRITE(NULOUT,'('' LMAP   = '',L2)') LMAP
  WRITE(NULOUT,'('' ELON0 = '',F15.8,'' ELAT0 = '',F15.8)') ELON0,ELAT0
  WRITE(NULOUT,'('' ELONC = '',F15.8,'' ELATC = '',F15.8)') ELONC,ELATC
  WRITE(NULOUT,'('' EDELX = '',F15.8,'' EDELY = '',F15.8)') EDELX,EDELY
ENDIF

!     ---------------------------------------------------------------------

!*       5.    Fail-save variables of YOMGEM, YOMGC not used in Aladin
!              -------------------------------------------------------



RMUCEN = _ONE_
RLOCEN = _ZERO_
RSTRET = _ONE_
NSTTYP = 1
NHTYP  = 0
R4JP   = REAL(NDGLG,JPRB)/RPI
RC2P1  = _TWO_
RC2M1  = _ZERO_

RCOR0  = _ZERO_
RCOR1  = _ZERO_
IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' FAILE - SAFE VARIABLES IN ALADIN: '')')
  WRITE(NULOUT,'('' RMUCEN= '',E14.7,'' RLOCEN= '',E14.7,&
   &'' RSTRET = '',E14.7,'' NSTTYP = '',I4,'' NHTYP = '',I4)')&
   &RMUCEN, RLOCEN, RSTRET, NSTTYP, NHTYP
  WRITE(NULOUT,'('' R4JP  = '',E14.7,'' RC2P1 = '',E14.7,&
   &'' RC2M1  = '',E14.7)') R4JP, RC2P1, RC2M1
  WRITE(NULOUT,'('' RCOR0 = '',E14.7,'' RCOR1 = '',E14.7)') RCOR0,RCOR1
  WRITE(NULOUT,'('' REFLKUO = '',E14.7,'' REFLCAPE = '',E14.7)')&
   &REFLKUO, REFLCAPE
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
   &(JM,NDGLU(JM),JM=0,NMSMAX)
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

     TLKRES%LON       = ELON0*ZRDTODG
     TLKRES%LAT       = ELAT0*ZRDTODG
     TLCENT%LON       = ELONC*ZRDTODG
     TLCENT%LAT       = ELATC*ZRDTODG
     TLKRES=ANGLE_DOMAIN(TLKRES,RPI,'+-','D')
     TLCENT=ANGLE_DOMAIN(TLCENT,RPI,'+-','D')
     TLDEL%ONX        = EDELX
     TLDEL%ONY        = EDELY
     TLNB_PTS%ONX     = NDLUXG-NDLUNG+1
     TLNB_PTS%ONY     = NDGUXG-NDGUNG+1

     ALLOCATE(ZGRID_MF(TLNB_PTS%ONX,TLNB_PTS%ONY))
     ALLOCATE(TLGRID_LOLA(TLNB_PTS%ONX,TLNB_PTS%ONY))
     ALLOCATE(TLGRID_PGN(TLNB_PTS%ONX,TLNB_PTS%ONY))

     CALL MAKDO(TLKRES,TLCENT,TLDEL,TLNB_PTS,TLGRID_LOLA,&
               &ZGRID_MF,TLGRID_PGN,TLGRID_INFO,TLERR,.TRUE.,.TRUE.,&
               &RPI,RA,NULOUT)

     TLMODDOM=TLGRID_INFO%INFO_PROJ
     ERPK = TLMODDOM%KL

     ELON1= TLGRID_LOLA(1,1)%LON
     ELAT1= TLGRID_LOLA(1,1)%LAT
     ELON2= TLGRID_LOLA(TLNB_PTS%ONX,TLNB_PTS%ONY)%LON
     ELAT2= TLGRID_LOLA(TLNB_PTS%ONX,TLNB_PTS%ONY)%LAT
     PGELAM(NDLUNG:NDLUXG,NDGUNG:NDGUXG) = TLGRID_LOLA(:,:)%LON
     PGELAT(NDLUNG:NDLUXG,NDGUNG:NDGUXG) = TLGRID_LOLA(:,:)%LAT
     PGM(NDLUNG:NDLUXG,NDGUNG:NDGUXG)    = ZGRID_MF(:,:)
     PGNORX(NDLUNG:NDLUXG,NDGUNG:NDGUXG) = TLGRID_PGN(:,:)%ONX
     PGNORY(NDLUNG:NDLUXG,NDGUNG:NDGUXG) = TLGRID_PGN(:,:)%ONY

     DEALLOCATE(ZGRID_MF)
     DEALLOCATE(TLGRID_LOLA)
     DEALLOCATE(TLGRID_PGN)

     ! Computing of projection parameters needed for RxOmega
     ! (temporary, ELARCHE should be remade to use EGGPACK)

     TLREFC%LON=ELON1 ; TLREFC%LAT=ELAT1
     TLREFC=ANGLE_DOMAIN(TLREFC,RPI,'-+','R')
     TLP_XY=LATLON_TO_XY(TLREFC,TLMODDOM,RPI)
     RIPORE= - TLP_XY%X / EDELX
     RJPORE= - TLP_XY%Y / EDELY
     RHSUD=TLMODDOM%POLE
     RMERCAT=_ONE_/TLMODDOM%R_EQUATEUR
     RNOBILE=_ONE_/TLMODDOM%R_EQUATEUR**2
     RESBETA=_ZERO_ ; RECBETA=_ONE_ ; REBETA=_ZERO_
     RLON0R=ELON0 ; REGPK=ERPK

     WRITE(NULOUT,*) 'RIPORE = ',RIPORE
     WRITE(NULOUT,*) 'RJPORE = ',RJPORE
     WRITE(NULOUT,*) 'RHSUD  = ',RHSUD
     WRITE(NULOUT,*) 'RMERCAT= ',RMERCAT
     WRITE(NULOUT,*) 'RNOBILE= ',RNOBILE
     WRITE(NULOUT,*) 'RLON0R = ',RLON0R
     WRITE(NULOUT,*) 'REGPK  = ',REGPK
     WRITE(NULOUT,*) 'PGNORX_SW(',NDLUNG,',',NDGUNG,') = ',PGNORX(NDLUNG,NDGUNG)
     WRITE(NULOUT,*) 'PGNORY_SW(',NDLUNG,',',NDGUNG,') = ',PGNORY(NDLUNG,NDGUNG)
     WRITE(NULOUT,*) 'PGNORX_NE(',NDLUXG,',',NDGUXG,') = ',PGNORX(NDLUXG,NDGUXG)
     WRITE(NULOUT,*) 'PGNORY_NE(',NDLUXG,',',NDGUXG,') = ',PGNORY(NDLUXG,NDGUXG)

  ELSE

     EDELX=EDELX/ZRDTODG
     EDELY=EDELY/ZRDTODG
     ELON1 = ELONC-REAL(NDLUXG-NDLUNG,JPRB)*EDELX*_HALF_
     ELAT1 = ELATC-REAL(NDGUXG-NDGUNG,JPRB)*EDELY*_HALF_
     ELON2 = ELONC+REAL(NDLUXG-NDLUNG,JPRB)*EDELX*_HALF_
     ELAT2 = ELATC+REAL(NDGUXG-NDGUNG,JPRB)*EDELY*_HALF_
     IF (ELON1 < -RPI) ELON1=ELON1+_TWO_*RPI
     IF (ELON2 >  RPI) ELON2=ELON2-_TWO_*RPI
     DO JGL = NDGUNG,NDGUXG
     DO JLON = NDLUNG,NDLUXG
       PGELAM(JLON,JGL) = ELON1+REAL(JLON-NDLUNG,JPRB)*EDELX
       IF (PGELAM(JLON,JGL) > RPI) THEN
         PGELAM(JLON,JGL)=PGELAM(JLON,JGL)-_TWO_*RPI
       ELSEIF (PGELAM(JLON,JGL) < RPI) THEN
         PGELAM(JLON,JGL)=PGELAM(JLON,JGL)+_TWO_*RPI
       ENDIF
       PGELAT(JLON,JGL) = ELAT1+REAL(JGL-NDGUNG,JPRB)*EDELY
     ENDDO
     ENDDO
     PGM (:,:)   = _ONE_
     PGNORX(:,:) = _ZERO_
     PGNORY(:,:) = _ONE_

  ENDIF

ELSE

  PGM(:,:)=_ONE_
  PGNORX(:,:)=_ZERO_
  PGNORY(:,:)=_ONE_
  PGELAM(:,:)=_ZERO_

  ! check if Coriolis parameter was supplied
  IF ( NINT(RCORI_ACAD) == -999999 ) THEN

    ! set latitude to default value
    IF ( NSMAX==0 .OR. NMSMAX==0 ) THEN

      ! 2D academic case => set latitude to 0 (no Coriolis)
      PGELAT(:,:)=_ZERO_

      IF ( LOUTPUT ) THEN
        WRITE(NULOUT,*)  &
        &  '2D acad, RCORI_ACAD not supplied => setting latitude to zero'
      ENDIF

    ELSE

      ! 3D academic case => set latitude to 45 degrees (constant Coriolis)
      PGELAT(:,:)=RPI/4._JPRB

      IF ( LOUTPUT ) THEN
        WRITE(NULOUT,*)  &
        &  '3D acad, RCORI_ACAD not supplied => setting latitude to +45 deg'
      ENDIF

    ENDIF

  ELSE

    ! determine latitude corresponding to supplied value
    ! of Coriolis parameter
    ZSINLAT=_HALF_*RCORI_ACAD/ROMEGA
    IF ( ZSINLAT > _ONE_ ) THEN
      PGELAT(:,:) = RPI/_TWO_
      IF ( LOUTPUT ) THEN
        WRITE(NULOUT,*)  &
        &  'RCORI_ACAD too big, setting latitude to +90 deg'
      ENDIF
    ELSEIF ( ZSINLAT < -_ONE_ ) THEN
      PGELAT(:,:) = -RPI/_TWO_
      IF ( LOUTPUT ) THEN
        WRITE(NULOUT,*)  &
        &  'RCORI_ACAD too small, setting latitude to -90 deg'
      ENDIF
    ELSE
      PGELAT(:,:)=ASIN(ZSINLAT)
    ENDIF

  ENDIF

ENDIF

ELX=REAL(NDLON,JPRB)*EDELX
ELY=REAL(NDGLG,JPRB)*EDELY
EXWN=_TWO_*RPI/ELX
EYWN=_TWO_*RPI/ELY

IF (LOUTPUT) THEN
  WRITE(NULOUT,'('' ELX   = '',E14.7,'' ELY   = '',E14.7)') ELX,ELY
  WRITE(NULOUT,'('' EXWN  = '',E14.7,'' EYWN  = '',E14.7)') EXWN,EYWN
  WRITE(NULOUT,'('' ELON1 = '',F15.8,'' ELAT1 = '',F15.8)')&
                                          &ELON1*ZRDTODG,ELAT1*ZRDTODG
  WRITE(NULOUT,'('' ELON2 = '',F15.8,'' ELAT2 = '',F15.8)')&
                                          &ELON2*ZRDTODG,ELAT2*ZRDTODG
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUEGEO1
