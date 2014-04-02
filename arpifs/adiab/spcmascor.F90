SUBROUTINE SPCMASCOR( YDLAP )

!**** *SPCMASCOR* - MASS CORRECTION IN SPECTRAL SPACE.
!                   "MASCOR" cheap formulation of mass corrector.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SPCMASCOR(..)

!        Explicit arguments :
!        -------------------- 

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. Yessad (after old part 0.5 of SPCSI, with cleanings)

!     Modifications.
!     --------------
!        Original : 09-Dec-2004
!        simplify : Nils Wedi + Mats Hamrud 2008-02-08
!        K. Yessad (Sep 2008): update comments + cleanings.
!        K. Yessad (Feb 2012): tests in the caller.
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NPRINTLEV
USE YOMCT3   , ONLY : NSTEP
USE YOMMASS  , ONLY : GMASSINC, GMASSI, GMASS0
USE YOMSP    , ONLY : SPSP
USE YOMLAP   , ONLY : TLAP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TLAP)    ,INTENT(IN)    :: YDLAP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SPCMASCOR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.    GLOBAL MASS CORRECTION.
!              -----------------------

IF (NPRINTLEV >= 1 ) THEN
  WRITE(NULERR,*) ' '
  WRITE(NULERR,*) '*** SPCMASCOR at step ',NSTEP,' *** START ***'
  WRITE(NULERR,*) '   Initial mass = ',GMASSI
  WRITE(NULERR,*) '   Current mass = ',GMASS0
  WRITE(NULERR,*) '   Increment    = ',GMASSINC
  WRITE(NULERR,*) '   Uncorrected value:'
  WRITE(NULERR,*) '   ln(ps) (m=0,n=0) = ',SPSP(YDLAP%NASM0(0))
  WRITE(NULERR,*) '   Equiv.  mass = ',EXP(SPSP(YDLAP%NASM0(0)))
ENDIF

! * apply mass correction.
SPSP(YDLAP%NASM0(0))=SPSP(YDLAP%NASM0(0))-GMASSINC

IF ( NPRINTLEV >= 1 ) THEN
  WRITE(NULERR,*) '   Corrected value:'
  WRITE(NULERR,*) '   ln(ps) (m=0,n=0) = ',SPSP(YDLAP%NASM0(0))
  WRITE(NULERR,*) '   Equiv.  mass = ',EXP(SPSP(YDLAP%NASM0(0)))
  WRITE(NULERR,*)'*** SPCMASCOR at step ',NSTEP,' ***  END  ***'
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPCMASCOR',1,ZHOOK_HANDLE)
END SUBROUTINE SPCMASCOR
