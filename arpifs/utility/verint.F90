SUBROUTINE VERINT(KPROMA,KSTART,KPROF,KFLEV,PIN,POUT,KTYPE)

!**** *VERINT*   Vertical integral

!     Purpose.
!     --------
!          This subroutine computes the vertical integral (with respect
!          to eta) of a function given at full model
!          levels using a general scheme
!          The integral is given either from the top (KTYPE=0) down
!          (or from the bottom (KTYPE=1) up) to each full model level

!**   Interface.
!     ----------
!        *CALL* *VERINT(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of model layers.
!          PIN     - Input field
!          KTYPE   - starting point of the integral (0=top, 1=bottom)

!        OUTPUT:
!                    eta
!                     _
!                    |
!          POUT :    | PIN deta   at each half model level
!                   _|
!                 KTYPE

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none

!     Reference.

!     Author.
!     -------
!        M. Hortal (ECMWF)
!        Original : MAY 2000

!     Modifications.
!     --------------
!        D.SALMOND : APRIL 2002 FORTRAN Matrix multiply replace by BLAS routine
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Seity : MAY 2009 bf for B-Level parallelisation
!        J.Hague : OCT 2012: Parallelise call to DGEMM if not in parallel region
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVER  , ONLY : LVERTFE
USE YOMVERT  , ONLY : YRVFE
USE YOMLUN   , ONLY : NULERR
USE OML_MOD  , ONLY : OML_IN_PARALLEL, OML_MAX_THREADS

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZOUT(KPROMA,KFLEV+1)

INTEGER(KIND=JPIM) ::  JLEV, JROF, IDB
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_HANDLE_DGEMM_1
REAL(KIND=JPRB) :: ZHOOK_HANDLE_DGEMM_2

INTEGER(KIND=JPIM) :: JT,JCHUNK,JLEN,ICHUNK
!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VERINT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------


IF(.NOT.LVERTFE) CALL ABOR1(' ! LVERTFE=.F. IN VERINT !!!')
IF(KTYPE /= 0.AND.KTYPE /= 1) THEN
  WRITE(NULERR,*) ' INVALID KTYPE IN VERINT =',KTYPE
  CALL ABOR1(' VERINT: ABOR1 CALLED')
ENDIF

! ALTERNATE FORTRAN CODE FOR DGEMM  - Please Don't delete
!DO JLEV=1,KFLEV+1
!  DO JROF=KSTART,KPROF
!    ZOUT(JROF,JLEV)=0.0_JPRB
!  ENDDO
!ENDDO
!DO IDB=1,KFLEV
!  DO JLEV=1,KFLEV+1
!    DO JROF=KSTART,KPROF
!      ZOUT(JROF,JLEV)=ZOUT(JROF,JLEV)+YRVFE%RINTE(JLEV,IDB)*PIN(JROF,IDB)
!    ENDDO
!  ENDDO
!ENDDO


IDB=SIZE(YRVFE%RINTE,DIM=1)

IF(OML_IN_PARALLEL()) THEN

  IF (KPROF >= KSTART) THEN 
    IF (LHOOK) CALL DR_HOOK('VERINT_DGEMM_1',0,ZHOOK_HANDLE_DGEMM_1)
    CALL DGEMM('N','T',KPROF-KSTART+1,KFLEV+1,KFLEV, &
     & 1.0_JPRB,PIN,KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,ZOUT,KPROMA)  
    IF (LHOOK) CALL DR_HOOK('VERINT_DGEMM_1',1,ZHOOK_HANDLE_DGEMM_1)
  ENDIF

ELSEIF (KPROF >= KSTART) THEN ! Not in Parallel Region

  ICHUNK=1  ! Set = 0,1, or 2 to force type of call to DGEMM
  JT=OML_MAX_THREADS()

  IF(ICHUNK==0) THEN  ! No chunking
    CALL DGEMM('N','T',KPROF-KSTART+1,KFLEV+1,KFLEV, &
     & 1.0_JPRB,PIN,KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,ZOUT,KPROMA)  
  ENDIF

  IF (LHOOK) CALL DR_HOOK('VERINT_DGEMM_2',0,ZHOOK_HANDLE_DGEMM_2)
  IF(ICHUNK==1) THEN  ! Chunkng across NPROMA
    JCHUNK=(KPROF-KSTART)/JT+1
!$OMP PARALLEL DO PRIVATE(JROF,JLEN)
    DO JROF=KSTART,KPROF,JCHUNK
      JLEN=MIN(JCHUNK,KPROF-JROF+1)
      CALL DGEMM('N','T',JLEN,KFLEV+1,KFLEV, &
       & 1.0_JPRB,PIN(JROf,1),KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,ZOUT(JROF,1),KPROMA)
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

  IF(ICHUNK==2) THEN  ! Chunkng across KFLEV
    JCHUNK=(KFLEV)/JT+1
!$OMP PARALLEL DO PRIVATE(JLEV,JLEN)
    DO JLEV=1,KFLEV+1,JCHUNK
      JLEN=MIN(JCHUNK,KFLEV+1-JLEV+1)
      CALL DGEMM('N','T',KPROF-KSTART+1,jlen,KFLEV, &
       & 1.0_JPRB,PIN,KPROMA,YRVFE%RINTE(JLEV,1),IDB,0.0_JPRB,ZOUT(1,JLEV),KPROMA)
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
  IF (LHOOK) CALL DR_HOOK('VERINT_DGEMM_2',1,ZHOOK_HANDLE_DGEMM_2)

ENDIF

IF(.NOT.OML_IN_PARALLEL()) THEN
  IF(KTYPE == 1) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JROF)
    DO JLEV=1,KFLEV+1
      DO JROF=KSTART,KPROF
        POUT(JROF,JLEV)=ZOUT(JROF,JLEV)-ZOUT(JROF,KFLEV+1)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ELSE
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JROF)
    DO JLEV=1,KFLEV+1
      DO JROF=KSTART,KPROF
        POUT(JROF,JLEV)=ZOUT(JROF,JLEV)
      ENDDO
    ENDDO
!$OMP END PARALLEL DO
  ENDIF
ELSE
  IF(KTYPE == 1) THEN
    DO JLEV=1,KFLEV+1
      DO JROF=KSTART,KPROF
        POUT(JROF,JLEV)=ZOUT(JROF,JLEV)-ZOUT(JROF,KFLEV+1)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,KFLEV+1
      DO JROF=KSTART,KPROF
        POUT(JROF,JLEV)=ZOUT(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VERINT',1,ZHOOK_HANDLE)
END SUBROUTINE VERINT
