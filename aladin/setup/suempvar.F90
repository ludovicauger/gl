SUBROUTINE SUEMPVAR(YDDIM)
!
!**** *SUEMPVAR * - Routine to initialize parallel environment
!                   for distribution along (0:NSMAX) in 3D-VAR

!     Purpose.
!     --------
!           Initialize yemmpvar common block variables

!**   Interface.
!     ----------
!        *CALL* *SUEMPVAR *

!        Explicit arguments :  none
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        METEO-FRANCE Research Department documentation of the ALADIN

!     Author.
!     -------
!      Claude Fischer *Meteo-France*
!      Original : 99-06-10

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      B. Bochenek 15-04-2013 - Phasing cy40, coherence with modified modules
!      Y. Michel   15-12-2014 - Validation of cy41
!                             - Problem with ASSOCIATE statement and allocations
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIM   , ONLY : TDIM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : MYSETW    ,NPRTRW    ,LOUTPUT    ,NPRINTLEV
USE YEMMP    , ONLY : YREMP
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIM) , INTENT(INOUT) :: YDDIM
INTEGER(KIND=JPIM) :: IK, IL, IND, JA, JN, JNLOC, JJ, JSTAT
INTEGER(KIND=JPIM) :: IC(NPRTRW), IMYNS(YDDIM%NSMAX+1)

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEMPVAR',0,ZHOOK_HANDLE)

ASSOCIATE(NSMAX=>YDDIM%NSMAX)
!     ------------------------------------------------------------------

WRITE(NULOUT,*)'SUEMPVAR:: NSMAX=',NSMAX
!  Allocate pointer arrays used in this routine
ALLOCATE(YREMP%NUEMPP(NPRTRW),STAT = JSTAT)
WRITE(NULOUT,*)'SUEMPVAR:: ALLOCATE YREMP%NUEMPP, JSTAT=',JSTAT
WRITE(NULOUT,*) 'YREMP%NUEMPP  ',SIZE(YREMP%NUEMPP),SHAPE(YREMP%NUEMPP)
ALLOCATE(YREMP%NEPROCN(0:NSMAX),STAT = JSTAT)
WRITE(NULOUT,*)'SUEMPVAR:: ALLOCATE YREMP%NEPROCN, JSTAT=',JSTAT
WRITE(NULOUT,*) 'YREMP%NEPROCN ',SIZE(YREMP%NEPROCN),SHAPE(YREMP%NEPROCN)
ALLOCATE(YREMP%NEALLNS(NSMAX+1),STAT = JSTAT)
WRITE(NULOUT,*)'SUEMPVAR:: ALLOCATE YREMP%NEALLNS, JSTAT=',JSTAT
WRITE(NULOUT,*) 'YREMP%NEALLNS ',SIZE(YREMP%NEALLNS),SHAPE(YREMP%NEALLNS)
ALLOCATE(YREMP%NEPTRNS(NPRTRW),STAT = JSTAT)
WRITE(NULOUT,*)'SUEMPVAR:: ALLOCATE YREMP%NEPTRNS, JSTAT=',JSTAT
WRITE(NULOUT,*) 'YREMP%NEPTRNS ',SIZE(YREMP%NEPTRNS),SHAPE(YREMP%NEPTRNS)

!*       1.    Initialize partitioning of wave numbers to PEs
!              ----------------------------------------------

YREMP%NUEMPP(:) = 0
IC(:) = 0

IL = 1
IND = 1
IK  = 0
DO JN=0,NSMAX
  IK = IK + IND
  IF (IK > NPRTRW) THEN
    IK = NPRTRW
    IND = -1
  ELSEIF (IK < 1) THEN
    IK = 1
    IND = 1
  ENDIF
  YREMP%NEPROCN(JN) = IK
  YREMP%NUEMPP(IK) = YREMP%NUEMPP(IK)+1
  IF (IK == MYSETW) THEN
    IMYNS(IL) = JN
    IL = IL+1
  ENDIF
ENDDO
YREMP%NUEMP = YREMP%NUEMPP(MYSETW)
YREMP%NEPTRNS(1) = 1
DO JA=2,NPRTRW
  YREMP%NEPTRNS(JA) = YREMP%NEPTRNS(JA-1)+YREMP%NUEMPP(JA-1)
ENDDO

DO JN=0,NSMAX
  YREMP%NEALLNS(IC(YREMP%NEPROCN(JN))+YREMP%NEPTRNS(YREMP%NEPROCN(JN))) = JN
  IC(YREMP%NEPROCN(JN))=IC(YREMP%NEPROCN(JN))+1
ENDDO

ALLOCATE(YREMP%MYENS(YREMP%NUEMP))
YREMP%MYENS(:)=-999

DO JNLOC=1,YREMP%NUEMP
  YREMP%MYENS(JNLOC)=IMYNS(JNLOC)
ENDDO

!*       2. Printouts
!           ---------

LLP=LOUTPUT.AND.(NPRINTLEV>=0)
IF (LLP) THEN
  WRITE(NULOUT,'(/'' OUTPUT FROM ROUTINE SUEMPVAR :''/)')
  WRITE(NULOUT,9) 'YREMP%NEPROCN ',SIZE(YREMP%NEPROCN),SHAPE(YREMP%NEPROCN)
  WRITE(NULOUT,9) 'YREMP%NUEMPP  ',SIZE(YREMP%NUEMPP),SHAPE(YREMP%NUEMPP)
  WRITE(NULOUT,9) 'YREMP%NEALLNS ',SIZE(YREMP%NEALLNS),SHAPE(YREMP%NEALLNS)
  WRITE(NULOUT,9) 'YREMP%NEPTRNS ',SIZE(YREMP%NEPTRNS),SHAPE(YREMP%NEPTRNS)
  WRITE(NULOUT,9) 'YREMP%MYENS   ',SIZE(YREMP%MYENS),SHAPE(YREMP%MYENS)

  WRITE(NULOUT,'('' YREMP%NUEMP :'',1X,I4)') YREMP%NUEMP
  WRITE(NULOUT,'('' YREMP%NUEMPP '')')
  WRITE(NULOUT,'(20(1X,I4))')(YREMP%NUEMPP(JJ),JJ=1,NPRTRW)
  IF (NPRINTLEV >= 1) THEN
    WRITE(NULOUT,'('' YREMP%NEPROCN '')')
    WRITE(NULOUT,'(20(1X,I4))')(YREMP%NEPROCN(JJ),JJ=0,NSMAX)
    WRITE(NULOUT,'('' YREMP%NEALLNS '')')
    WRITE(NULOUT,'(30(1X,I3))')(YREMP%NEALLNS(JJ),JJ=1,NSMAX+1)
    WRITE(NULOUT,'('' YREMP%NEPTRNS '')')
    WRITE(NULOUT,'(20(1X,I4))')(YREMP%NEPTRNS(JJ),JJ=1,NPRTRW)
    WRITE(NULOUT,'('' YREMP%MYENS '')')
    WRITE(NULOUT,'(30(1X,I3))')(YREMP%MYENS(JJ),JJ=1,YREMP%NUEMP)
  ENDIF
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEMPVAR',1,ZHOOK_HANDLE)
END SUBROUTINE SUEMPVAR
