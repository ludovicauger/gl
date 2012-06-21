SUBROUTINE SUEFPG3(KGP,PLA,PLO,PGM,PNORX,PNORY,KNUMD,KFPRGPG)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDLUNG   ,NDLUXG   ,NDGUNG   ,NDGUXG
USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMFPC   , ONLY : NFPINCR
USE YEMFPG   , ONLY : NFPLOC
USE YOMCT0   , ONLY : LALLOPR  ,LRPLANE
USE YOMCST   , ONLY : RPI      ,RA
USE YOMFPG   , ONLY : NFPTTYP

#ifdef DOC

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KGP
REAL_B, INTENT(INOUT) :: PLA(KGP), PLO(KGP), PGM(KGP)
REAL_B, INTENT(INOUT) :: PNORX(KGP), PNORY(KGP)

INTEGER_M, INTENT(INOUT) :: KNUMD(KGP)

INTEGER_M, INTENT(OUT) :: KFPRGPG

!     ZX, ZY : reverse computation of x/y coordinate by EGGDIR
!     ZWORK, ZFPNX1, ZFPNY1 : dummy arrays for EGGRVS

LOGICAL LLFPIN(KGP)
REAL_B, ALLOCATABLE :: ZY(:), ZX(:)
REAL_B, ALLOCATABLE :: ZFPNX1(:), ZFPNY1(:), ZWORK(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IERRMAX, INUM, IP, IROW, IW, J, JI

!     LOCAL REAL SCALARS
REAL_B :: Z2PI, ZDIF1, ZDIF2, ZDIF3, ZEGG, ZXMAX, ZXMIN, ZYMAX, ZYMIN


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
ZXMAX=REAL(NDLUXG-NDLUNG-IROW,JPRB)*EDELX
ZYMAX=REAL(NDGUXG-NDGUNG-IROW,JPRB)*EDELY
ZXMIN=REAL(NDLUNG-1+IROW,JPRB)*EDELX
ZYMIN=REAL(NDGUNG-1+IROW,JPRB)*EDELY
KFPRGPG=0
DO JI=1, KGP
  IF (PLA(JI) < ZYMIN.OR.PLA(JI) > ZYMAX.OR.&
   &PLO(JI) < ZXMIN.OR.PLO(JI) > ZXMAX    ) THEN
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
    CALL ABOR1('SUEFPG3 : ABOR1 CALLED')
  ENDIF
ENDIF

!     3. TEST THE REVERSIBILITY BETWEEN EGGDIR AND EGGRVS
!        ------------------------------------------------

ALLOCATE(ZY(KFPRGPG))
ALLOCATE(ZX(KFPRGPG))
ALLOCATE(ZFPNX1(KFPRGPG))
ALLOCATE(ZFPNY1(KFPRGPG))
ALLOCATE(ZWORK(KFPRGPG))
ZX(1:KFPRGPG)=PLO(1:KFPRGPG)
ZY(1:KFPRGPG)=PLA(1:KFPRGPG)
Z2PI=_TWO_*RPI
ZEGG=1.E-8_JPRB    ! large tolerance  for EGGX !!
CALL EGGRVS(RPI,RA,EDELX,EDELY,KFPRGPG,1,KFPRGPG,NULOUT,&
 &ZX,ZY,ZWORK,ZFPNX1,ZFPNY1)
CALL EGGDIR(RPI,RA,EDELX,EDELY,KFPRGPG,1,KFPRGPG,NULOUT,ZX,ZY)
IF (.NOT.LRPLANE) THEN
  DO J=1,KFPRGPG
    ZX(J)=MOD(ZX(J)+Z2PI,Z2PI)&
     &*MAX(_ZERO_,SIGN(_ONE_,ABS(MOD(ZX(J)+Z2PI,Z2PI)-Z2PI)-ZEGG))
  ENDDO
ENDIF
IERR=0
DO J=1,KFPRGPG
  IF (LRPLANE) THEN
    ZDIF1 = ABS(ZX(J)-PLO(J))
    ZDIF2 = _ZERO_
  ELSE
    ZDIF1 = ABS(MOD(ZX(J)-PLO(J),Z2PI))
    ZDIF2 = ABS(ZDIF1 - Z2PI)
  ENDIF
  ZDIF3 = ABS(ZY(J)-PLA(J))
  IF ((ZDIF1 > ZEGG.AND.ZDIF2 > ZEGG).OR.ZDIF3 > ZEGG) THEN
    WRITE(NULOUT,*) 'EGGDIR                >> ', J, ' : X, Y = ',&
     &PLO(J),PLA(J)
    WRITE(NULOUT,*) 'EGGDIR(EGGRVS(EGGDIR))>> ', J, ' : X, Y = ',ZX(J),ZY(J)
    IERR=IERR+1
  ENDIF
ENDDO
IF (IERR /= 0) THEN
  WRITE(NULOUT,*) 'EGGRVS NOT REVERSE OF EGGDIR'
  CALL ABOR1('SUEFPG3 : ABOR1 CALLED')
ENDIF
DEALLOCATE(ZY)
DEALLOCATE(ZX)
DEALLOCATE(ZFPNX1)
DEALLOCATE(ZFPNY1)
DEALLOCATE(ZWORK)

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUEFPG3
