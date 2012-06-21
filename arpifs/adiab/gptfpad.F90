SUBROUTINE GPTFPAD(KSTART,KPROF,PGP9,PGP0,PGP1)

!**** *GPTFPAD* - Adjoint timefilter for surface fields

!     Purpose.
!     --------
!           Performs the time-filtering for physics fields

!**   Interface.
!     ----------
!        *CALL* *GPTFPAD(...)

!        Explicit arguments :
!        --------------------
!                              KSTART -  start of work
!                              KPROF  -  depth of work
!                              PGP9 - timestep t-dt
!                              PGP0 - timestep t
!                              PGP1 - timestep t+dt

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        J.F. Mahfouf  *ECMWF*

!     Modifications.
!     --------------
!      Original : 96-01-08 (from GPTFP)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA
USE YOMDPHY  , ONLY : NGPP
USE YOMDYN   , ONLY : REPSP1

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP9(NPROMA,NGPP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP0(NPROMA,NGPP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP1(NPROMA,NGPP) 
INTEGER(KIND=JPIM) :: JFLD, JROF

REAL(KIND=JPRB) :: ZZPHY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1. PERFORM TIME FILTER
!           -------------------

IF (LHOOK) CALL DR_HOOK('GPTFPAD',0,ZHOOK_HANDLE)
ZZPHY=1.0_JPRB-REPSP1
DO JFLD=1,NGPP
  DO JROF=KSTART,KPROF
    PGP1(JROF,JFLD) = PGP1(JROF,JFLD)+PGP0(JROF,JFLD)
    PGP0(JROF,JFLD) = 0.0_JPRB
    PGP1(JROF,JFLD) = PGP1(JROF,JFLD)+REPSP1*PGP9(JROF,JFLD)
    PGP0(JROF,JFLD) = PGP0(JROF,JFLD)+ ZZPHY*PGP9(JROF,JFLD)
    PGP9(JROF,JFLD) = 0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPTFPAD',1,ZHOOK_HANDLE)
END SUBROUTINE GPTFPAD
