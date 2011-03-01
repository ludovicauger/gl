SUBROUTINE SUEFPG3(KGP,PLA,PLO,PGM,PNORX,PNORY,KNUMD,KFPRGPG)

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
!         OUTPUT :
!         KFPRGPG      : number of output points inside the model area
!         INPUT/OUTPUT :
!         PLA, PLO,    : latitudes, longitudes,
!         PGM,         : map factor,
!         PNORX, PNORY : compass ,
!         KNUMD        : subdomain index
!                        computed on the complete output grid(s), then only on the
!                        points inside the model area.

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        Original : 98-10-01 from sufpg.F
!        R. El Khatib : 98-12-17 Replace NFPLOC for aladin to arpege
!        R. El Khatib : 99-03-03 Move test on EGGDIR/EGGRVS from SUFPG2 ; KNUMD
!        R. El Khatib & Isabelle Soulan: 99-08-19 Case NFPTTYP=2 for translations
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        JD. Gril 24-Nov-2004 Modifs for Mercator Rotated Tilted
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG
USE YEMGEO   , ONLY : EDELX    ,EDELY    ,ELON0    ,ELAT0   ,ELON1   ,ELAT1   ,&
 & ELONC     ,ELATC   ,LMRT
USE YOMFPC   , ONLY : NFPINCR
USE YEMFPG   , ONLY : NFPLOC
USE YOMCT0   , ONLY : LALLOPR  ,LRPLANE
USE YOMCST   , ONLY : RPI      ,RA
USE YOMFPG   , ONLY : NFPTTYP
USE YOMPHY   , ONLY : LBLVAR
USE EGGPACK  , ONLY : LOLA,PARAM_PROJ,XY,XY_STD_TO_NEW_ORIGIN,LATLON_TO_XY,&
                    & XY_TO_LATLON,ANGLE_DOMAIN,REF_DATAS,XY_NEW_TO_STD_ORIGIN

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KGP 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLA(KGP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLO(KGP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGM(KGP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PNORX(KGP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PNORY(KGP) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KNUMD(KGP) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KFPRGPG 

!     ------------------------------------------------------------------

LOGICAL :: LLFPIN(KGP)

INTEGER(KIND=JPIM) :: IERR, IERRMAX, INUM, IP, IROW, IW, J, JI

REAL(KIND=JPRB) :: ZDIF1, ZDIF2, ZEGG, ZXMAX, ZXMIN, ZYMAX, ZYMIN, Z180SPI, ZEPS
REAL(KIND=JPRB) :: ZEPS2

TYPE (LOLA)                :: YL_TLKRES, YL_TLREFC, YL_NWORIG
TYPE (PARAM_PROJ)          :: YL_TLMODDOM
TYPE (XY)   , ALLOCATABLE  :: YL_TLGRID_XY(:), YL_TLGRID_XY1(:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEFPG3',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

Z180SPI=180._JPRB/RPI
ZEPS=EPSILON(1.0_JPRB)*100.0_JPRB
ZEPS2=SQRT(ZEPS)
!-----------------------------------------------------------------------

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
!OV begin
IROW=0
ZXMAX=REAL(NDLUXG-NDLUNG-IROW,JPRB)*EDELX+ZEPS2
ZYMAX=REAL(NDGUXG-NDGUNG-IROW,JPRB)*EDELY+ZEPS2
ZXMIN=REAL(NDLUNG-1+IROW,JPRB)*EDELX-ZEPS2
ZYMIN=REAL(NDGUNG-1+IROW,JPRB)*EDELY-ZEPS2
!OV end
KFPRGPG=0
DO JI=1, KGP
  IF (PLA(JI) < ZYMIN.OR.PLA(JI) > ZYMAX.OR.&
     & PLO(JI) < ZXMIN.OR.PLO(JI) > ZXMAX    ) THEN  
    LLFPIN(JI)=.FALSE.
  ELSE
    LLFPIN(JI)=.TRUE.
    KFPRGPG=KFPRGPG+1
  ENDIF
ENDDO

!     2. ARRAY TRANSFER OR ABORT
!        -----------------------

IF (NFPINCR == 1) THEN
  IF (KFPRGPG > 0) THEN
!         Select points and locate them
    ALLOCATE(NFPLOC(KFPRGPG))
    IF (LALLOPR) THEN
      WRITE(NULOUT,9990) 'NFPLOC',SIZE(NFPLOC),SHAPE(NFPLOC)
    ENDIF
    IP=0
    DO JI=1, KGP
      IF (LLFPIN(JI)) THEN
        IP=IP+1
        PLA(IP)  = PLA(JI)
        PLO(IP)  = PLO(JI)
        PGM(IP)  = PGM(JI)
        PNORX(IP)= PNORX(JI)
        PNORY(IP)= PNORY(JI)
        KNUMD(IP)= KNUMD(JI)
        NFPLOC(IP)=JI
      ENDIF
    ENDDO
  ELSE
    WRITE(NULOUT,*) 'NO POINTS INSIDE THE MODEL'
    CALL ABOR1('SUEFPG3 : ABOR1 CALLED')
  ENDIF
ELSE
  IF (KFPRGPG /= KGP) THEN
!         There are points out of the model area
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
     IF (.NOT. LBLVAR) THEN
       CALL ABOR1('SUEFPG3 : ABOR1 CALLED')
     ELSE
       KFPRGPG=KGP
     ENDIF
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
  ALLOCATE(YL_TLGRID_XY(KFPRGPG))
  ALLOCATE(YL_TLGRID_XY1(KFPRGPG))
  YL_TLGRID_XY(1:KFPRGPG)%X=PLO(1:KFPRGPG)
  YL_TLGRID_XY(1:KFPRGPG)%Y=PLA(1:KFPRGPG)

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
  DO J=1,KFPRGPG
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

IF (LHOOK) CALL DR_HOOK('SUEFPG3',1,ZHOOK_HANDLE)
END SUBROUTINE SUEFPG3
