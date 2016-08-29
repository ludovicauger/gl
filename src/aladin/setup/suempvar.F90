SUBROUTINE SUEMPVAR(YDEMP,YDDIM)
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
USE YEMMP    , ONLY : TEMMP
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEMMP) , INTENT(INOUT) :: YDEMP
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
ALLOCATE(YDEMP%NUEMPP(NPRTRW),STAT = JSTAT)
WRITE(NULOUT,*)'SUEMPVAR:: ALLOCATE YDEMP%NUEMPP, JSTAT=',JSTAT
WRITE(NULOUT,*) 'YDEMP%NUEMPP  ',SIZE(YDEMP%NUEMPP),SHAPE(YDEMP%NUEMPP)
ALLOCATE(YDEMP%NEPROCN(0:NSMAX),STAT = JSTAT)
WRITE(NULOUT,*)'SUEMPVAR:: ALLOCATE YDEMP%NEPROCN, JSTAT=',JSTAT
WRITE(NULOUT,*) 'YDEMP%NEPROCN ',SIZE(YDEMP%NEPROCN),SHAPE(YDEMP%NEPROCN)
ALLOCATE(YDEMP%NEALLNS(NSMAX+1),STAT = JSTAT)
WRITE(NULOUT,*)'SUEMPVAR:: ALLOCATE YDEMP%NEALLNS, JSTAT=',JSTAT
WRITE(NULOUT,*) 'YDEMP%NEALLNS ',SIZE(YDEMP%NEALLNS),SHAPE(YDEMP%NEALLNS)
ALLOCATE(YDEMP%NEPTRNS(NPRTRW),STAT = JSTAT)
WRITE(NULOUT,*)'SUEMPVAR:: ALLOCATE YDEMP%NEPTRNS, JSTAT=',JSTAT
WRITE(NULOUT,*) 'YDEMP%NEPTRNS ',SIZE(YDEMP%NEPTRNS),SHAPE(YDEMP%NEPTRNS)

!*       1.    Initialize partitioning of wave numbers to PEs
!              ----------------------------------------------

YDEMP%NUEMPP(:) = 0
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
  YDEMP%NEPROCN(JN) = IK
  YDEMP%NUEMPP(IK) = YDEMP%NUEMPP(IK)+1
  IF (IK == MYSETW) THEN
    IMYNS(IL) = JN
    IL = IL+1
  ENDIF
ENDDO
YDEMP%NUEMP = YDEMP%NUEMPP(MYSETW)
YDEMP%NEPTRNS(1) = 1
DO JA=2,NPRTRW
  YDEMP%NEPTRNS(JA) = YDEMP%NEPTRNS(JA-1)+YDEMP%NUEMPP(JA-1)
ENDDO

DO JN=0,NSMAX
  YDEMP%NEALLNS(IC(YDEMP%NEPROCN(JN))+YDEMP%NEPTRNS(YDEMP%NEPROCN(JN))) = JN
  IC(YDEMP%NEPROCN(JN))=IC(YDEMP%NEPROCN(JN))+1
ENDDO

ALLOCATE(YDEMP%MYENS(YDEMP%NUEMP))
YDEMP%MYENS(:)=-999

DO JNLOC=1,YDEMP%NUEMP
  YDEMP%MYENS(JNLOC)=IMYNS(JNLOC)
ENDDO

!*       2. Printouts
!           ---------

LLP=LOUTPUT.AND.(NPRINTLEV>=0)
IF (LLP) THEN
  WRITE(NULOUT,'(/'' OUTPUT FROM ROUTINE SUEMPVAR :''/)')
  WRITE(NULOUT,9) 'YDEMP%NEPROCN ',SIZE(YDEMP%NEPROCN),SHAPE(YDEMP%NEPROCN)
  WRITE(NULOUT,9) 'YDEMP%NUEMPP  ',SIZE(YDEMP%NUEMPP),SHAPE(YDEMP%NUEMPP)
  WRITE(NULOUT,9) 'YDEMP%NEALLNS ',SIZE(YDEMP%NEALLNS),SHAPE(YDEMP%NEALLNS)
  WRITE(NULOUT,9) 'YDEMP%NEPTRNS ',SIZE(YDEMP%NEPTRNS),SHAPE(YDEMP%NEPTRNS)
  WRITE(NULOUT,9) 'YDEMP%MYENS   ',SIZE(YDEMP%MYENS),SHAPE(YDEMP%MYENS)

  WRITE(NULOUT,'('' YDEMP%NUEMP :'',1X,I4)') YDEMP%NUEMP
  WRITE(NULOUT,'('' YDEMP%NUEMPP '')')
  WRITE(NULOUT,'(20(1X,I4))')(YDEMP%NUEMPP(JJ),JJ=1,NPRTRW)
  IF (NPRINTLEV >= 1) THEN
    WRITE(NULOUT,'('' YDEMP%NEPROCN '')')
    WRITE(NULOUT,'(20(1X,I4))')(YDEMP%NEPROCN(JJ),JJ=0,NSMAX)
    WRITE(NULOUT,'('' YDEMP%NEALLNS '')')
    WRITE(NULOUT,'(30(1X,I3))')(YDEMP%NEALLNS(JJ),JJ=1,NSMAX+1)
    WRITE(NULOUT,'('' YDEMP%NEPTRNS '')')
    WRITE(NULOUT,'(20(1X,I4))')(YDEMP%NEPTRNS(JJ),JJ=1,NPRTRW)
    WRITE(NULOUT,'('' YDEMP%MYENS '')')
    WRITE(NULOUT,'(30(1X,I3))')(YDEMP%MYENS(JJ),JJ=1,YDEMP%NUEMP)
  ENDIF
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEMPVAR',1,ZHOOK_HANDLE)
END SUBROUTINE SUEMPVAR
