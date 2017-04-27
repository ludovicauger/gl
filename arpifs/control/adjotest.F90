SUBROUTINE ADJOTEST(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,YDGOM,YDGOM5,YDODB)

!     Purpose.
!     --------
!        Adjoint test accounting for observation operators.

!     Author.
!     -------
!        Yannick Tremolet

!     Modifications.
!     --------------
!        Original : 12-Feb-2009
!        M.Fisher : 15-Feb-2013 Introduce SCALP_STRUCT
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object

! ------------------------------------------------------------------

USE TYPE_MODEL    , ONLY : MODEL
USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE PARKIND1      , ONLY : JPIM     ,JPRB
USE YOMHOOK       , ONLY : LHOOK,   DR_HOOK
USE YOMVAR        , ONLY : LJCDFI, NSIM4D
USE YOMCOSJO      , ONLY : FJOADJ
USE YOMCVA        , ONLY : SCALP_STRUCT
USE YOMLUN        , ONLY : NULOUT
USE YOMJG         , ONLY : JB_STRUCT
USE YOMCT0        , ONLY : LGUESS
USE YOMDIMO       , ONLY : NOBTOT
USE TESTVAR_MIX   , ONLY : LTESTADJH
USE MPL_MODULE    , ONLY : MPL_ALLREDUCE
USE VARBC_CLASS   , ONLY : CLASS_VARBC
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD     , ONLY : DBASE
USE CONTROL_VECTORS

! ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to SIM4D
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM5
CLASS(DBASE)        ,INTENT(INOUT) :: YDODB

TYPE(CONTROL_VECTOR) :: YLVAZX, YLVAZY
INTEGER(KIND=JPIM) :: IDUM,ISIM4D,ISIM4D_SAVE,ISEED
LOGICAL :: LLA,LLB,LLC,LL1
REAL(KIND=JPRB) :: ZX,ZY,ZZ,ZF,ZP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sim4d.intfb.h"
#include "setran.intfb.h"
#include "random_ctlvec.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADJOTEST',0,ZHOOK_HANDLE)

CALL ALLOCATE_CTLVEC(YLVAZX)
CALL ALLOCATE_CTLVEC(YLVAZY)
ALLOCATE(FJOADJ(NOBTOT))

LLA=JB_STRUCT%JB_DATA%LSUBBG
LLB=LGUESS
LLC=LJCDFI
JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
LGUESS=.FALSE.
LJCDFI=.FALSE.

! ------------------------------------------------------------------

LL1=.TRUE.
CALL SETRAN(97531,KOUTSEED=ISEED)
CALL RANDOM_CTLVEC(YDGEOMETRY,YLVAZX,LL1,LL1,LL1,LL1,LL1,LL1,ISEED)

! Apply H and H^T
! ---------------
ISIM4D=2 ! to keep sim4d quiet
ISIM4D_SAVE=NSIM4D
NSIM4D=2
ZF=0.0_JPRB
LTESTADJH=.TRUE.
FJOADJ(:)=0.0_JPRB

CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,IDUM,IDUM,YLVAZX,ZF,YLVAZY,ISIM4D,YDVARBC,YDGOM,YDGOM5,YDODB)
NSIM4D=ISIM4D_SAVE
LTESTADJH=.FALSE.

! Scalar product in control space
! -------------------------------
ZX=DOT_PRODUCT(YLVAZX,YLVAZY,SCALP_STRUCT%YSCALP)

! Scalar product in obs space
! ---------------------------
IF (SIZE(FJOADJ)>0) THEN  ! For single obs case
  ZY = SUM(FJOADJ)
ELSE
  ZY = 0.0_JPRB
ENDIF
CALL MPL_ALLREDUCE(ZY,'SUM',LDREPROD=.TRUE.,CDSTRING='ADJOTEST:')

! Print results
! -------------
WRITE(NULOUT,'(A)')'Adjoint test obs. operator    1.234567890123456789'
WRITE(NULOUT,'(A,ES25.18)')'Adjoint test H: <H.dx,dy>  = ',ZY
WRITE(NULOUT,'(A,ES25.18)')'Adjoint test H: <dx,H^T.dy>= ',ZX
IF ( ABS(ZX) > SQRT(TINY(ZZ)) ) THEN
  ZZ=ABS((ZY-ZX)/ZX)
  WRITE(NULOUT,'(A,ES25.18)')'Adjoint test H: rel. error = ',ZZ
ELSE
  ZZ=ABS(ZY-ZX)
  WRITE(NULOUT,'(A,ES25.18)')'Adjoint test H: abs. error = ',ZZ
ENDIF
ZP=ZZ/EPSILON(ZZ)
WRITE(NULOUT,'(A,F8.1,A)')'Adjoint test H: the difference is ',&
 & ZP,' times machine precision.'

! ------------------------------------------------------------------

JB_STRUCT%JB_DATA%LSUBBG=LLA
LGUESS=LLB
LJCDFI=LLC

DEALLOCATE(FJOADJ)
CALL DEALLOCATE_CTLVEC(YLVAZX)
CALL DEALLOCATE_CTLVEC(YLVAZY)

IF (LHOOK) CALL DR_HOOK('ADJOTEST',1,ZHOOK_HANDLE)
END SUBROUTINE ADJOTEST
