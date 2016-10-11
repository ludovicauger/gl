SUBROUTINE VERINTAD(KPROMA,KSTART,KPROF,KFLEV,PIN,POUT,KTYPE)

!**** *VERINTAD*   Adjoint of Vertical Integral

!     Purpose.
!     --------
!          This subroutine computes the adjoint of the vertical integral 
!          (with respect to eta) of a function given at full model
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
!          POUT :    | PIN deta   at each full model level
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
!           Called by

!     Reference.

!     Author.
!     -------
!        A. Untch (ECMWF)
!        Original : Dec. 2000

!     Modifications.
!     --------------
!        D.SALMOND : APRIL 2002 FORTRAN Matrix multiply replace by BLAS routine
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!        P. Marguinaud (Oct 2016) : Port to single precision
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCVER  , ONLY : LVERTFE
USE YOMVERT  , ONLY : YRVFE !! TVFE !! TEMPORARY OLIVIER
USE YOMLUN   , ONLY : NULERR
USE OML_MOD  , ONLY : OML_MAX_THREADS, OML_IN_PARALLEL

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PIN(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POUT(KPROMA,KFLEV+1) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) ::  JLEV, JROF, IDB
INTEGER(KIND=JPIM) :: JT,JCHUNK,JLEN,ICHUNK

LOGICAL, PARAMETER :: LLDOUBLE = JPRD == JPRB

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_HANDLE_DGEMM_1
REAL(KIND=JPRB) :: ZHOOK_HANDLE_DGEMM_2

!!TYPE(TVFE)  :: YRVFE  !! OLIVIER temporary addition just to compile

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VERINTAD',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF(.NOT.LVERTFE) CALL ABOR1(' ! LVERTFE=.F. IN VERINTAD !!!')
IF(KTYPE /= 0.AND.KTYPE /= 1) THEN
  WRITE(NULERR,*) ' INVALID KTYPE IN VERINTAD =',KTYPE
  CALL ABOR1(' VERINTAD: ABOR1 CALLED')
ENDIF

IF(KTYPE == 1) THEN
  POUT(:,KFLEV+1)=0.0_JPRB
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      POUT(JROF,KFLEV+1)=POUT(JROF,KFLEV+1)-POUT(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IDB=SIZE(YRVFE%RINTE,DIM=1)

IF(OML_IN_PARALLEL()) THEN

  IF (KPROF >= KSTART) THEN 
    IF (LHOOK) CALL DR_HOOK('VERINTAD_DGEMM_1',0,ZHOOK_HANDLE_DGEMM_1)
    IF (LLDOUBLE) THEN
      CALL DGEMM('N','N',KPROF-KSTART+1,KFLEV,KFLEV+1, &
       & 1.0_JPRB,POUT,KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,PIN,KPROMA)  
    ELSE
      CALL SGEMM('N','N',KPROF-KSTART+1,KFLEV,KFLEV+1, &
       & 1.0_JPRB,POUT,KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,PIN,KPROMA)  
    ENDIF
    IF (LHOOK) CALL DR_HOOK('VERINTAD_DGEMM_1',1,ZHOOK_HANDLE_DGEMM_1)
  ENDIF

ELSE  ! Not in Parallel Region

  ICHUNK=1  ! Set = 0,1, or 2 to force type of call to DGEMM
  JT=OML_MAX_THREADS()

  IF(ICHUNK==0) THEN  ! No chunking
    IF (LLDOUBLE) THEN
      CALL DGEMM('N','N',KPROF-KSTART+1,KFLEV,KFLEV+1, &
       & 1.0_JPRB,POUT,KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,PIN,KPROMA)  
    ELSE
      CALL SGEMM('N','N',KPROF-KSTART+1,KFLEV,KFLEV+1, &
       & 1.0_JPRB,POUT,KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,PIN,KPROMA)  
    ENDIF
  ENDIF

  IF (LHOOK) CALL DR_HOOK('VERINTAD_DGEMM_2',0,ZHOOK_HANDLE_DGEMM_2)

  IF(ICHUNK==1) THEN  ! Chunkng across NPROMA
    JCHUNK=(KPROF-KSTART)/JT+1
!$OMP PARALLEL DO PRIVATE(JROF,JLEN)
    DO JROF=KSTART,KPROF,JCHUNK
      JLEN=MIN(JCHUNK,KPROF-JROF+1)
      IF (LLDOUBLE) THEN
        CALL DGEMM('N','N',JLEN,KFLEV,KFLEV+1, &
         & 1.0_JPRB,POUT(JROF,1),KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,PIN(JROF,1),KPROMA)
      ELSE
        CALL SGEMM('N','N',JLEN,KFLEV,KFLEV+1, &
         & 1.0_JPRB,POUT(JROF,1),KPROMA,YRVFE%RINTE,IDB,0.0_JPRB,PIN(JROF,1),KPROMA)
      ENDIF
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

  IF(ICHUNK==2) THEN  ! Chunkng across KFLEV
    JCHUNK=(KFLEV-1)/JT+1
!$OMP PARALLEL DO PRIVATE(JLEV,JLEN)
    DO JLEV=1,KFLEV+1,JCHUNK
      JLEN=MIN(JCHUNK,KFLEV+1-JLEV+1)
      IF (LLDOUBLE) THEN
        CALL DGEMM('N','N',KPROF-KSTART+1,JLEN,KFLEV+1, &
         & 1.0_JPRB,POUT,KPROMA,YRVFE%RINTE(1,JLEV),IDB,0.0_JPRB,PIN(1,JLEV),KPROMA)
      ELSE
        CALL SGEMM('N','N',KPROF-KSTART+1,JLEN,KFLEV+1, &
         & 1.0_JPRB,POUT,KPROMA,YRVFE%RINTE(1,JLEV),IDB,0.0_JPRB,PIN(1,JLEV),KPROMA)
      ENDIF
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

  IF (LHOOK) CALL DR_HOOK('VERINTAD_DGEMM_2',1,ZHOOK_HANDLE_DGEMM_2)

ENDIF

POUT(:,:)=0.0_JPRB

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VERINTAD',1,ZHOOK_HANDLE)
END SUBROUTINE VERINTAD
