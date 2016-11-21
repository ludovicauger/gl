SUBROUTINE ONEDVAR_SIMUL&
 & (YDVAB,YDDIMV,KSAT, K1D_X, K1D_Y, K1D_Z, K_MAX, KNUMB, KSTGLO,&
 & PXN                ,&
 & P1D_X_FG           ,&
 & P1D_X_XT           ,&
 & P1D_B_EVEC         ,&
 & P1D_B_EVAL         ,&
 & P1D_X_SIGB         ,&
 & P1D_Y              ,&
 & P1D_R_INV          ,&
 & K_ITER             ,&
 & PXJ_O              ,&
 & PXJ_B              ,&
 & PDJ                ,&
 &  KFAIL)
    
!**** Interface between M1QN3 minimizer and observation operator for 
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Change of control variable chi -> x
!     2. Change of control variable x = rh' -> q
!     3. Observation operator calculates TB
!     4. Cost-function Jo, Jb, gradient
!     5. Change of gradient dJ/dq -> dJ/drh'
!     6. Change of gradient dJ/drh'= dJ/dx -> dJ/dchi
!     7. Norm of gradient in x

!     ONEDVAR_SIMUL is called from ONEDVAR_RAINTB, M1QN3A_1DV, MLIS0_1DV

!     Modifications:

!     A. Geer     4-Apr-2006   Retrieve surface wind; New bitwise failure
!                              codes (kfail)
!     C. O'Dell   17-Oct-2006  Added ksat calling parameter
    
!**** MODULES      

!* KIND     
USE YOMVERT   , ONLY: TVAB
USE YOMDIMV   , ONLY: TDIMV
USE PARKIND1  , ONLY: JPIM, JPRB
USE YOMHOOK   , ONLY: LHOOK, DR_HOOK
USE PARONEDVAR, ONLY: RT_MIN, RT_MAX, RQ_MIN, RQ_MAX
USE YOMONEDVAR, ONLY: IFAIL_MINIM_INC, IFAIL_MINIM_WIND, IFAIL_MINIM_T,&
 & IFAIL_MINIM_Q

IMPLICIT NONE
    
!**** VARIABLES
!* IN/OUTPUT
TYPE(TVAB)         , INTENT (   IN)                          :: YDVAB
TYPE(TDIMV)        , INTENT (   IN)                          :: YDDIMV
INTEGER (KIND=JPIM), INTENT (   IN)                          :: KSAT, K1D_X, K1D_Y, K1D_Z, K_MAX, K_ITER
INTEGER (KIND=JPIM), INTENT (   IN)                          :: KNUMB, KSTGLO
REAL    (KIND=JPRB), INTENT (   IN), DIMENSION (K1D_X,K1D_X) :: P1D_B_EVEC
REAL    (KIND=JPRB), INTENT (   IN), DIMENSION (K1D_X)       :: PXN, P1D_X_FG, P1D_B_EVAL, P1D_X_SIGB
REAL    (KIND=JPRB), INTENT (INOUT), DIMENSION (K1D_Z)       :: P1D_X_XT
REAL    (KIND=JPRB), INTENT (   IN), DIMENSION (K1D_Y)       :: P1D_Y   
REAL    (KIND=JPRB), INTENT (   IN), DIMENSION (K1D_Y,K1D_Y) :: P1D_R_INV  
REAL    (KIND=JPRB), INTENT (INOUT), DIMENSION (0:K_MAX)     :: PXJ_O, PXJ_B
REAL    (KIND=JPRB), INTENT (  OUT), DIMENSION (K1D_X)       :: PDJ
INTEGER (KIND=JPIM), INTENT (INOUT)                          :: KFAIL

!* OTHER
REAL    (KIND=JPRB), DIMENSION (KNUMB,K1D_X) ::Z1D_X, Z1D_DJ_OX
REAL    (KIND=JPRB), DIMENSION (KNUMB,K1D_Z) ::Z1D_X_XT
REAL    (KIND=JPRB), DIMENSION (KNUMB,K1D_Y) ::Z1D_Y, Z1D_DJ_O

REAL    (KIND=JPRB), DIMENSION (K1D_X)   :: ZX, ZDX, ZDJ_OX, ZDJ_OXN, ZDJ_B, ZDJ_X
REAL    (KIND=JPRB), DIMENSION (K1D_Y)   :: ZY, ZDJ_O
REAL    (KIND=JPRB), DIMENSION (0:K_MAX) :: ZDJ_N
INTEGER (KIND=JPIM)                      :: IX, JX, INUMB
REAL    (KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=1) :: CLD_CONF
                     
!* INTERFACES
#include "onedvar_obsop.intfb.h"
#include "onedvar_obsop_gr.intfb.h"
#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('ONEDVAR_SIMUL',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
IF (K_ITER > K_MAX) CALL ABOR1 ('ONEDVAR_SIMUL: Too many iterations')

!* Initialize
Z1D_X     (:,:) = 0.0_JPRB
Z1D_Y     (:,:) = 0.0_JPRB
Z1D_X_XT  (:,:) = 0.0_JPRB
Z1D_DJ_O  (:,:) = 0.0_JPRB
Z1D_DJ_OX (:,:) = 0.0_JPRB

ZX      (:) = 0.0_JPRB
ZDX     (:) = 0.0_JPRB
ZY      (:) = 0.0_JPRB
ZDJ_O   (:) = 0.0_JPRB
ZDJ_O   (:) = 0.0_JPRB
ZDJ_OX  (:) = 0.0_JPRB
ZDJ_OXN (:) = 0.0_JPRB
ZDJ_B   (:) = 0.0_JPRB
PDJ     (:) = 0.0_JPRB
ZDJ_X   (:) = 0.0_JPRB
    
ZDJ_N (K_ITER) = 0.0_JPRB
PXJ_O (K_ITER) = 0.0_JPRB
PXJ_B (K_ITER) = 0.0_JPRB
    
CLD_CONF = 'G'
INUMB    = KNUMB

!* xn -> x 
DO IX = 1, K1D_X
   DO JX = 1, K1D_X
      ZDX (IX) = ZDX (IX) + P1D_B_EVEC (IX,JX) * PXN (JX) * SQRT (P1D_B_EVAL(JX))
   ENDDO
ENDDO

ZX (:) = P1D_X_FG (:) + ZDX (:) 

! Check increments etc.
DO IX = 1, K1D_X

   IF (ABS (ZDX (IX)) > P1D_X_SIGB (IX) * 10.0_JPRB) THEN
      ! Too large increments (larger than 10*sigma_b): failure
      KFAIL = IBSET(KFAIL, IFAIL_MINIM_INC)
   ENDIF

   IF (IX > NFLEVG*2 .AND. IX <= (NFLEVG*2+2) .AND. (ABS (ZDX (IX)) > P1D_X_SIGB (IX) * 3.0_JPRB)) THEN
      ! Excessive 10m wind increments (3*sigma_b threshold): failure
      KFAIL = IBSET(KFAIL, IFAIL_MINIM_WIND)
   ENDIF 
     
   IF (IX <= NFLEVG .AND. (ZX (IX) < RT_MIN .OR. ZX (IX) > RT_MAX)) THEN
      ! Unrealistic temperatures: failure
      KFAIL = IBSET(KFAIL, IFAIL_MINIM_T)
   ENDIF

   ! Examine q part of vector   
   IF (IX >  NFLEVG .AND. IX <= NFLEVG*2 ) THEN
   
      IF  (ZX (IX) > RQ_MAX) THEN
         ! Unrealistically high humidities: failure
         KFAIL = IBSET(KFAIL, IFAIL_MINIM_Q)
      ENDIF    
              
      IF  (ZX (IX) < RQ_MIN) THEN
         ! Excessively small or negative humidities: reset to small positive number
         ZX (IX) = RQ_MIN
      ENDIF
      
   ENDIF
ENDDO

IF (KFAIL /= 0) THEN
   IF (LHOOK) CALL DR_HOOK ('ONEDVAR_SIMUL',1,ZHOOK_HANDLE)
   RETURN
ENDIF  

!* new y(x), trajectory
Z1D_X_XT (INUMB,:) = P1D_X_XT (:)
Z1D_X    (INUMB,:) = ZX (:)

CALL ONEDVAR_OBSOP(YDVAB,YDDIMV,KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z, Z1D_X, Z1D_X_XT, Z1D_Y)

ZY (:) = Z1D_Y (INUMB,:)

!* J_o
ZDJ_O (:) = MATMUL (P1D_R_INV (:,:), ZY (:) - P1D_Y (:)) 

    
PXJ_O (K_ITER) = 0.5_JPRB * DOT_PRODUCT (ZDJ_O (:), ZY (:) - P1D_Y (:)) 
    
!* J_b
ZDJ_B (:) = PXN (:)
PXJ_B (K_ITER) = 0.5_JPRB * DOT_PRODUCT (PXN (:), PXN (:)) 

!* dJ_o in x-space
Z1D_X_XT (INUMB,:) = P1D_X_XT (:)
Z1D_X    (INUMB,:) = ZX       (:)
Z1D_DJ_O (INUMB,:) = ZDJ_O    (:)

CALL ONEDVAR_OBSOP_GR(YDVAB,YDDIMV,KSAT, KNUMB, K1D_X, K1D_Y, K1D_Z,&
                      &  Z1D_X, Z1D_X_XT, Z1D_Y, Z1D_DJ_O, Z1D_DJ_OX)

ZY     (:) = Z1D_Y     (INUMB,:)
ZDJ_OX (:) = Z1D_DJ_OX (INUMB,:)                    
    
!* zdj_o, dJ in xn-space    
ZDJ_OXN (:) = SQRT (P1D_B_EVAL (:)) * MATMUL (TRANSPOSE (P1D_B_EVEC (:,:)), ZDJ_OX (:))
     
PDJ (:) = ZDJ_B (:) + ZDJ_OXN (:)

        
!* norm of dJ in x-space
DO IX = 1, K1D_X
   DO JX = 1, K1D_X
      ZDJ_X (IX) = ZDJ_X (IX) + P1D_B_EVEC (IX,JX) * PDJ (JX) / SQRT (P1D_B_EVAL (JX))
   ENDDO
ENDDO

ZDJ_N (K_ITER) = DOT_PRODUCT (ZDJ_X (:), ZDJ_X (:)) 
   
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ONEDVAR_SIMUL',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_SIMUL
