SUBROUTINE SUEFPG3(YDEGEO,YDDIM,KGP,PLA,PLO,PMASK)

!**** *SUEFPG3*  - INITIALIZE OUTPUT GEOMETRY (Full-POS) - special things for Aladin

!     PURPOSE.
!     --------
!        To select the output points that are inside the domain of the model

!**   INTERFACE.
!     ----------
!       *CALL* *SUEFPG3*

!        EXPLICIT ARGUMENTS
!        --------------------
!         INPUT :
!         KGP          : number of points on the complete output grid(s)
!         PLA, PLO,    : latitudes, longitudes,

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     ABOR1

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      Original : 98-10-01 from sufpg.F

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      JD. Gril 24-Nov-2004 Modifs for Mercator Rotated Tilted
!      R. El Khatib 25-Jul-2012 Prune bogussing
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YEMGEO   , ONLY : TEGEO
USE YOMCT0   , ONLY : LRPLANE
USE YOMCST   , ONLY : RPI      ,RA
USE YOMFPG   , ONLY : NFPTTYP
USE YOMPHY   , ONLY : YRPHY
USE EGGPACK  , ONLY : LOLA,PARAM_PROJ,XY,XY_STD_TO_NEW_ORIGIN,LATLON_TO_XY,&
                    & XY_TO_LATLON,ANGLE_DOMAIN,REF_DATAS,XY_NEW_TO_STD_ORIGIN
USE YOMFPC   , ONLY : LWIDER_DOM
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEGEO), INTENT(INOUT) :: YDEGEO
TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLA(KGP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLO(KGP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMASK(KGP)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ICOUNT ! counted number of output points inside the model area
LOGICAL :: LLFPIN(KGP)

INTEGER(KIND=JPIM) :: IERR, IERRMAX, INUM, IROW, IW, J, JI

REAL(KIND=JPRB) :: ZDIF1, ZDIF2, ZEGG, ZXMAX, ZXMIN, ZYMAX, ZYMIN, Z180SPI, ZEPS
REAL(KIND=JPRB) :: ZEPS2

TYPE (LOLA)                :: YL_TLKRES, YL_TLREFC, YL_NWORIG
TYPE (PARAM_PROJ)          :: YL_TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: YL_TLGRID_XY(:), YL_TLGRID_XY1(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEFPG3',0,ZHOOK_HANDLE)
ASSOCIATE(ELON1=>YDEGEO%ELON1, ELON0=>YDEGEO%ELON0, ELATC=>YDEGEO%ELATC, &
 & LMRT=>YDEGEO%LMRT, ELAT1=>YDEGEO%ELAT1, ELAT0=>YDEGEO%ELAT0, &
 & ELONC=>YDEGEO%ELONC, EDELY=>YDEGEO%EDELY, EDELX=>YDEGEO%EDELX, &
 & NDLUNG=>YDDIM%NDLUNG, NDGUNG=>YDDIM%NDGUNG, NDGUXG=>YDDIM%NDGUXG, &
 & NDLUXG=>YDDIM%NDLUXG, &
 & LBLVAR=>YRPHY%LBLVAR)

Z180SPI=180._JPRB/RPI
ZEPS=EPSILON(1.0_JPRB)*100.0_JPRB
ZEPS2=SQRT(ZEPS)

!     1. SELECT POINTS
!        -------------

IW=12
IF (NFPTTYP == 2) THEN
  IROW=-1
ELSE
  IF (IW == 4) THEN
    IROW=0
  ELSE
    IROW=1
  ENDIF
ENDIF

!OV
IROW=0
ZXMAX=REAL(NDLUXG-NDLUNG-IROW,JPRB)*EDELX+ZEPS2
ZYMAX=REAL(NDGUXG-NDGUNG-IROW,JPRB)*EDELY+ZEPS2
ZXMIN=REAL(NDLUNG-1+IROW,JPRB)*EDELX-ZEPS2
ZYMIN=REAL(NDGUNG-1+IROW,JPRB)*EDELY-ZEPS2
!OV end

ICOUNT=0
DO JI=1, KGP
  IF (PLA(JI) < ZYMIN.OR.PLA(JI) > ZYMAX.OR.&
     & PLO(JI) < ZXMIN.OR.PLO(JI) > ZXMAX    ) THEN  
    LLFPIN(JI)=.FALSE.
    PMASK(JI)=0.0_JPRB
  ELSE
    LLFPIN(JI)=.TRUE.
    ICOUNT=ICOUNT+1
  ENDIF
ENDDO

!     2. ARRAY TRANSFER OR ABORT
!        -----------------------

IF (ICOUNT /= KGP) THEN
! There are points out of the model area
  WRITE(NULOUT,*) ' X MIN = ', ZXMIN, ' X MAX = ', ZXMAX
  WRITE(NULOUT,*) ' Y MIN = ', ZYMIN, ' Y MAX = ', ZYMAX
  INUM=1
  IERRMAX=10
  DO JI=1, KGP
    IF (.NOT.LLFPIN(JI)) THEN
      WRITE(NULOUT,*) ' INDEX, X, Y = ', JI,PLO(JI),PLA(JI)
      INUM=INUM+1
      IF (INUM > IERRMAX) THEN
        WRITE(NULOUT,*) '  ETC ...'
        EXIT
      ENDIF
    ENDIF
  ENDDO
  WRITE(NULOUT,*) 'SUEFPG3 : THERE ARE POINTS OUT OF THE DOMAIN'
  WRITE(NULOUT,*) '        OR TOO NEAR OF THE DOMAIN BORDER'
  IF ((.NOT.LBLVAR) .AND. (.NOT.LWIDER_DOM)) THEN
    CALL ABOR1('SUEFPG3 : ABOR1 CALLED')
  ENDIF
ENDIF

!     3. TEST THE REVERSIBILITY BETWEEN XY_TO_LATLON AND LATLON_TO_XY
!        ------------------------------------------------------------

!  The case .NOT.LRPLANE is not tested since the transformation
!  is trivial (like in LMAP=.F.). In fact, the geometric routines cannot
!  be used in LRPLANE=.F. at all.

IF (LRPLANE) THEN
  IF (LMRT .AND. (ABS(ELAT0) >= ZEPS)) THEN
    WRITE(NULOUT,*) 'SUEFPG3: ELAT0=',ELAT0,&
    & ' MUST BE EQUAL ZERO IF LMRT IS TRUE!'
    CALL ABOR1('SUEFPG3: LMRT & ELAT0 INCONSISTENT')
  ENDIF 
  YL_TLKRES%LON=ELON0*Z180SPI
  YL_TLKRES%LAT=ELAT0*Z180SPI
  YL_TLKRES=ANGLE_DOMAIN(YL_TLKRES,RPI,'+-','D')
  YL_NWORIG%LON=ELON1*Z180SPI
  YL_NWORIG%LAT=ELAT1*Z180SPI
  YL_NWORIG=ANGLE_DOMAIN(YL_NWORIG,RPI,'+-','D')
  YL_TLREFC%LON=ELONC*Z180SPI
  YL_TLREFC%LAT=ELATC*Z180SPI
  YL_TLREFC=ANGLE_DOMAIN(YL_TLREFC,RPI,'+-','D')
  YL_TLMODDOM=REF_DATAS(YL_TLKRES,RA,YL_TLREFC,LMRT)
  ALLOCATE(YL_TLGRID_XY(KGP))
  ALLOCATE(YL_TLGRID_XY1(KGP))
  YL_TLGRID_XY(1:KGP)%X=PLO(1:KGP)
  YL_TLGRID_XY(1:KGP)%Y=PLA(1:KGP)

! translate TLGRID_XY to the system with the standard origin from the
! current system with the origin at [ELON1,ELAT1] (by XY_NEW_TO_STD_ORIGIN)
! then calculate lat-lon coordinates (by XY_TO_LATLON)
! then calculate back x-y coordinates with the standard origin (LATLON_TO_XY)
! and then move it back to the system with the origin at [ELON1,ELAT1]
!                                                   (by XY_STD_TO_NEW_ORIGIN)
  YL_TLGRID_XY1=XY_STD_TO_NEW_ORIGIN(&
   & YL_NWORIG,&
   & LATLON_TO_XY     (&
   & XY_TO_LATLON   (&
   & XY_NEW_TO_STD_ORIGIN(&
   & YL_NWORIG,&
   & YL_TLGRID_XY,&
   & YL_TLMODDOM,RPI     ),&
   & YL_TLMODDOM,RPI),&
   & YL_TLMODDOM,RPI),&
   & YL_TLMODDOM,RPI   )   

  ZEGG=1.E-8_JPRB    ! large tolerance  for EGGN !!
  IERR=0
  DO J=1,KGP
    ZDIF1 = ABS(YL_TLGRID_XY1(J)%X-PLO(J))
    ZDIF2 = ABS(YL_TLGRID_XY1(J)%Y-PLA(J))
    IF (ZDIF1 > ZEGG.OR.ZDIF2 > ZEGG) THEN
      WRITE(NULOUT,*) 'GRID POINT                  >> ', J, ' : X, Y = ',&
       & PLO(J),PLA(J)  
      WRITE(NULOUT,*) 'TO_XY(TO_LATLON(GRID POINT))>> ', J, ' : X, Y = ',&
       & YL_TLGRID_XY1(J)%X,YL_TLGRID_XY1(J)%Y  
      IERR=IERR+1
    ENDIF
  ENDDO
  DEALLOCATE(YL_TLGRID_XY)
  DEALLOCATE(YL_TLGRID_XY1)
ENDIF

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEFPG3',1,ZHOOK_HANDLE)
END SUBROUTINE SUEFPG3
