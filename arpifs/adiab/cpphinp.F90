SUBROUTINE CPPHINP(KST,KEND &
                  &,PGEMU,PGELAM &
                  &,PUT0,PVT0,PQT0,PQT0L,PQT0M,PRDELP0,PEVEL0 &
                  &,PMU0,PMU0LU,PMU0M,PCVGQ)

#include "tsmbkind.h"

USE YOMCVER  , ONLY : LVERTFE
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMM
USE YOMPHY   , ONLY : LMPHYS   ,LRAYFM   ,LRAYFM15, LRAYLU
USE YOEPHY   , ONLY : LEPHYS
USE YOMRIP   , ONLY : RCODEC   ,RSIDEC   ,RCOVSR   ,RSIVSR &
                   & ,RCODECLU ,RSIDECLU ,RCOVSRLU ,RSIVSRLU
USE YOERIP   , ONLY : RCODECM  ,RSIDECM  ,RCOVSRM  ,RSIVSRM
USE YOMRIP15 , ONLY : RCODECM15,RSIDECM15,RCOVSRM15,RSIVSRM15

#ifdef DOC

!**** *CPPHINP*  - ComPute PHysical INPut.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CPPHINP*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------

!     Modifications.
!     --------------
!        1999-04, J.M. Piriou: Moon radiation.
!        2002-05, K. YESSAD: consistency with finite element scheme.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN) :: KEND
INTEGER_M,INTENT(IN) :: KST
REAL_B,INTENT(IN)    :: PGEMU  (NPROMA )
REAL_B,INTENT(IN)    :: PGELAM (NPROMA )
REAL_B,INTENT(IN)    :: PUT0   (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PVT0   (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PQT0   (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PQT0L  (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PQT0M  (NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PRDELP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)    :: PEVEL0 (NPROMA,0:NFLEVG)
! * OUTPUT:
REAL_B,INTENT(OUT)   :: PMU0   (NPROMA)
REAL_B,INTENT(OUT)   :: PMU0LU (NPROMA)
REAL_B,INTENT(OUT)   :: PMU0M  (NPROMA)
REAL_B,INTENT(OUT)   :: PCVGQ  (NPROMM,NFLEVG)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZED

!     ------------------------------------------------------------------

!*       1.1   Astronomy.

DO JROF=KST,KEND
  PMU0(JROF)=MAX( RSIDEC*PGEMU(JROF)&
   &-RCODEC*RCOVSR*SQRT(_ONE_-PGEMU(JROF)**2)*COS(PGELAM(JROF))&
   &+RCODEC*RSIVSR*SQRT(_ONE_-PGEMU(JROF)**2)*SIN(PGELAM(JROF))&
   &,_ZERO_)
ENDDO

!*       Lunar astronomy.

IF(LRAYLU) THEN
  DO JROF=KST,KEND
    PMU0LU(JROF)=MAX( RSIDECLU*PGEMU(JROF)&
     &-RCODECLU*RCOVSRLU*SQRT(_ONE_-PGEMU(JROF)**2)*COS(PGELAM(JROF))&
     &+RCODECLU*RSIVSRLU*SQRT(_ONE_-PGEMU(JROF)**2)*SIN(PGELAM(JROF))&
     &,_ZERO_)
  ENDDO
ENDIF

IF (LEPHYS.OR.(LMPHYS.AND.LRAYFM)) THEN
  DO JROF=KST,KEND
    PMU0M(JROF)=MAX( RSIDECM*PGEMU(JROF)&
     &-RCODECM*RCOVSRM*SQRT(_ONE_-PGEMU(JROF)**2)*COS(PGELAM(JROF))&
     &+RCODECM*RSIVSRM*SQRT(_ONE_-PGEMU(JROF)**2)*SIN(PGELAM(JROF))&
     &,_ZERO_)
  ENDDO

ELSEIF (LMPHYS.AND.LRAYFM15) THEN
  DO JROF=KST,KEND
    PMU0M(JROF)=MAX( RSIDECM15*PGEMU(JROF)&
     &-RCODECM15*RCOVSRM15*SQRT(_ONE_-PGEMU(JROF)**2)*COS(PGELAM(JROF))&
     &+RCODECM15*RSIVSRM15*SQRT(_ONE_-PGEMU(JROF)**2)*SIN(PGELAM(JROF))&
     &,_ZERO_)
  ENDDO

ELSE
  DO JROF=KST,KEND
    PMU0M(JROF)=_ZERO_
  ENDDO
ENDIF



!*    1.2   Convergence of humidity and physical wind components.

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PCVGQ(JROF,JLEV)=&
     &-PQT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
     &-PQT0M(JROF,JLEV)*PVT0(JROF,JLEV)
  ENDDO
ENDDO

IF (LVERTFE) THEN

  ! * "pevel0" contains full-layer "etadot (d prehyd / d eta)"
  !   The current discretisation of the vertical advection of a variable X
  !   which is proposed is:
  !   [etadot d X/d eta](l) =
  !    0.5 * [1 / Delta eta](l) * [etadot d prehyd/d eta](l) * (X(l+1)-X(l-1))
  !   Some modifications may occur in the future.

  ! * Layer 1:

  DO JROF=KST,KEND
    PCVGQ(JROF,1  )=PCVGQ(JROF,1  )+&
     &(PQT0(JROF,1)-PQT0  (JROF,2))&
     &*PEVEL0(JROF,1)*PRDELP0(JROF,1  )
  ENDDO

  ! * Layers 2 to L-1:

  DO JLEV=2,NFLEVG-1
    DO JROF=KST,KEND
      ZED=_HALF_*PEVEL0(JROF,JLEV)

      PCVGQ(JROF,JLEV  )=PCVGQ(JROF,JLEV  )+&
       &(PQT0(JROF,JLEV-1)-PQT0  (JROF,JLEV+1))&
       &*ZED*PRDELP0(JROF,JLEV  )
    ENDDO
  ENDDO

  ! * Layer L:

  DO JROF=KST,KEND
    PCVGQ(JROF,NFLEVG  )=PCVGQ(JROF,NFLEVG  )+&
     &(PQT0(JROF,NFLEVG-1)-PQT0  (JROF,NFLEVG))&
     &*PEVEL0(JROF,NFLEVG)*PRDELP0(JROF,NFLEVG  )
  ENDDO

ELSE

  ! * "pevel0" contains half-layer "etadot (d prehyd / d eta)":
  !   The discretisation of the vertical advection of a variable X writes:
  !   [etadot d X/d eta](l) =
  !    0.5 * [1 / Delta eta](l) *
  !    { [etadot d prehyd/d eta](lbar) * (X(l+1)-X(l))
  !    + [etadot d prehyd/d eta](lbar-1) * (X(l)-X(l-1)) }

  DO JLEV=1,NFLEVG-1
    DO JROF=KST,KEND
      ZED=_HALF_*PEVEL0(JROF,JLEV)

      PCVGQ(JROF,JLEV  )=PCVGQ(JROF,JLEV  )+&
       &(PQT0(JROF,JLEV  )-PQT0  (JROF,JLEV+1))&
       &*ZED*PRDELP0(JROF,JLEV  )

      PCVGQ(JROF,JLEV+1)=PCVGQ(JROF,JLEV+1)+&
       &(PQT0(JROF,JLEV  )-PQT0  (JROF,JLEV+1))&
       &*ZED*PRDELP0(JROF,JLEV+1)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPPHINP
