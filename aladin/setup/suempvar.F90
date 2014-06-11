SUBROUTINE SUEMPVAR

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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : MYSETW    ,NPRTRW    ,LOUTPUT
USE YOMDIM   , ONLY : YRDIM
USE YOMCT0   , ONLY : NPRINTLEV
USE YEMMP    , ONLY : YREMP
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IK, IL, IND, JA, JN, JNLOC, JJ
INTEGER(KIND=JPIM) :: IC(NPRTRW), IMYNS(YRDIM%NSMAX+1)

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

ASSOCIATE( &
 & NEPROCN=>YREMP%NEPROCN, NUEMP=>YREMP%NUEMP, MYENS=>YREMP%MYENS, &
 & NUEMPP=>YREMP%NUEMPP, NEALLNS=>YREMP%NEALLNS, NEPTRNS=>YREMP%NEPTRNS, &
 & NSMAX=>YRDIM%NSMAX)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEMPVAR',0,ZHOOK_HANDLE)

!  Allocate pointer arrays used in this routine
ALLOCATE(YREMP%NUEMPP(NPRTRW))
ALLOCATE(YREMP%NEPROCN(0:NSMAX))
ALLOCATE(YREMP%NEALLNS(NSMAX+1))
ALLOCATE(YREMP%NEPTRNS(NPRTRW))

!*       1.    Initialize partitioning of wave numbers to PEs
!              ----------------------------------------------

NUEMPP(:) = 0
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
  NEPROCN(JN) = IK
  NUEMPP(IK) = NUEMPP(IK)+1
  IF (IK == MYSETW) THEN
    IMYNS(IL) = JN
    IL = IL+1
  ENDIF
ENDDO
NUEMP = NUEMPP(MYSETW)
NEPTRNS(1) = 1
DO JA=2,NPRTRW
  NEPTRNS(JA) = NEPTRNS(JA-1)+NUEMPP(JA-1)
ENDDO

DO JN=0,NSMAX
  NEALLNS(IC(NEPROCN(JN))+NEPTRNS(NEPROCN(JN))) = JN
  IC(NEPROCN(JN))=IC(NEPROCN(JN))+1
ENDDO

ALLOCATE(YREMP%MYENS(NUEMP))
MYENS(:)=-999

DO JNLOC=1,NUEMP
  MYENS(JNLOC)=IMYNS(JNLOC)
ENDDO

!*       2. Printouts
!           ---------

LLP=LOUTPUT.AND.(NPRINTLEV>=0)
IF (LLP) THEN
  WRITE(NULOUT,'(/'' OUTPUT FROM ROUTINE SUEMPVAR :''/)')
  WRITE(NULOUT,9) 'NEPROCN ',SIZE(NEPROCN),SHAPE(NEPROCN)
  WRITE(NULOUT,9) 'NUEMPP  ',SIZE(NUEMPP),SHAPE(NUEMPP)
  WRITE(NULOUT,9) 'NEALLNS ',SIZE(NEALLNS),SHAPE(NEALLNS)
  WRITE(NULOUT,9) 'NEPTRNS ',SIZE(NEPTRNS),SHAPE(NEPTRNS)
  WRITE(NULOUT,9) 'MYENS   ',SIZE(MYENS),SHAPE(MYENS)

  WRITE(NULOUT,'('' NUEMP :'',1X,I4)') NUEMP
  WRITE(NULOUT,'('' NUEMPP '')')
  WRITE(NULOUT,'(20(1X,I4))')(NUEMPP(JJ),JJ=1,NPRTRW)
  IF (NPRINTLEV >= 1) THEN
    WRITE(NULOUT,'('' NEPROCN '')')
    WRITE(NULOUT,'(20(1X,I4))')(NEPROCN(JJ),JJ=0,NSMAX)
    WRITE(NULOUT,'('' NEALLNS '')')
    WRITE(NULOUT,'(30(1X,I3))')(NEALLNS(JJ),JJ=1,NSMAX+1)
    WRITE(NULOUT,'('' NEPTRNS '')')
    WRITE(NULOUT,'(20(1X,I4))')(NEPTRNS(JJ),JJ=1,NPRTRW)
    WRITE(NULOUT,'('' MYENS '')')
    WRITE(NULOUT,'(30(1X,I3))')(MYENS(JJ),JJ=1,NUEMP)
  ENDIF
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEMPVAR',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUEMPVAR
