! AJGDB
SUBROUTINE ONEDVAR_ADJOINT_TEST(YDVAB,YDDIMV, KSAT, K1D_X, K1D_Y, K1D_Z,&
 & P1D_X, P1D_XT, P1D_X_TL, P1D_XT_TL)

!**** Adjoint test of observation operator for 
!     1D-Var in clouds/precipitation for microwave radiances over land or ocean

!     C. O'Dell ECMWF  December 2006

!     OENDVAR_ADJOINT_TEST is called from ONEDVAR_RAINTB (ifs/onedvar/)

!     Modifications:

!**** MODULES      

!* KIND     
USE YOMVERT , ONLY : TVAB
USE YOMDIMV , ONLY : TDIMV
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMLUN,  ONLY : NULERR 

IMPLICIT NONE
         
!* Common variables
TYPE(TVAB)        , INTENT(IN)                   :: YDVAB
TYPE(TDIMV)       , INTENT(IN)                   :: YDDIMV
INTEGER(KIND=JPIM), INTENT(IN)                   :: KSAT, K1D_X, K1D_Y, K1D_Z ! in: dimensions
REAL(KIND=JPRB)   , INTENT(IN), DIMENSION(K1D_X) :: P1D_X  ! Input control vector
REAL(KIND=JPRB)   , INTENT(IN), DIMENSION(K1D_Z) :: P1D_XT ! Extra stuff vector
REAL(KIND=JPRB)   , INTENT(IN), DIMENSION(K1D_X) :: P1D_X_TL ! perturbations to control vector
REAL(KIND=JPRB)   , INTENT(IN), DIMENSION(K1D_Z) :: P1D_XT_TL ! perturbations to extra vector

!* Local variables
REAL(KIND=JPRB), DIMENSION(1,K1D_X) :: Z1D_X, Z1D_X_TL, ZZ1D_X_TL, Z1D_X_AD
REAL(KIND=JPRB), DIMENSION(1,K1D_Z) :: Z1D_XT, Z1D_XT_TL, ZZ1D_XT_TL, Z1D_XT_AD
REAL(KIND=JPRB), DIMENSION(1,K1D_Y) :: Z1D_Y2, Z1D_Y3, Z1D_Y_TL, Z1D_Y_AD
             
REAL(KIND=JPRB) :: ZIP_TL, ZIP_AD, ZZ
INTEGER(KIND=JPIM) :: IY, IX, IZ
INTEGER(KIND=JPIM), PARAMETER :: JPKS = KIND (ZZ)
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "onedvar_obsop_tl.intfb.h"
#include "onedvar_obsop_gr.intfb.h"

IF (LHOOK) CALL DR_HOOK ('ONEDVAR_ADJOINT_TEST',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
Z1D_X(1,:) = P1D_X(:)
Z1D_XT(1,:) = P1D_XT(:)
Z1D_X_TL(1,:) = 0.0_JPRB
Z1D_XT_TL(1,:) = 0.0_JPRB
Z1D_Y_TL(1,:) = 0.0_JPRB

! control vector perturbations
Z1D_X_TL(1,:) = P1D_X_TL(:) ! perturb T & q

! extra vector perturbations (these really should be zero)
Z1D_XT_TL(1,1:2*NFLEVG) = P1D_XT_TL(1:2*NFLEVG) ! perturb Tten and qten
Z1D_XT_TL(1,7*NFLEVG+1:7*NFLEVG+10) = P1D_XT_TL(7*NFLEVG+1:7*NFLEVG+10) ! perturb surface parameters

!* Save for use in 2nd scalar product
ZZ1D_X_TL(:,:) = Z1D_X_TL(:,:) 
ZZ1D_XT_TL(:,:) = Z1D_XT_TL(:,:)

CALL ONEDVAR_OBSOP_TL(YDVAB,YDDIMV,KSAT, 1_JPIM, K1D_X, K1D_Y, K1D_Z,&
  & Z1D_X, Z1D_XT, Z1D_Y2, Z1D_X_TL, Z1D_XT_TL, Z1D_Y_TL)

! remove any possible changes to input parameters
Z1D_X(1,:) = P1D_X(:)
Z1D_XT(1,:) = P1D_XT(:)

!* Initialise perturbations
Z1D_X_AD(1,:) = 0.0_JPRB
Z1D_XT_AD(1,:) = 0.0_JPRB
Z1D_Y_AD(1,:) = 0.0_JPRB

!* Produce RTTOVSCATT_AD input: TB's, tendencies and surface precip
Z1D_Y_AD(1,:) = Z1D_Y_TL(1,:)

! Call adjoint.  Currently we only get perturbations wrt CONTROL VECTOR PARAMETERS!
! can only accept adjoint perturbations to y
CALL ONEDVAR_OBSOP_GR(YDVAB,YDDIMV,KSAT, 1_JPIM, K1D_X, K1D_Y, K1D_Z,&
    &   Z1D_X, Z1D_XT, Z1D_Y3, Z1D_Y_AD, Z1D_X_AD)

ZIP_TL = 0.0_JPRB
ZIP_AD = 0.0_JPRB

!* 1st scalar product: operator output
DO IY = 1, K1D_Y
   ZIP_TL = ZIP_TL + Z1D_Y_TL(1,IY) * Z1D_Y_TL(1,IY)
ENDDO

!* 2nd scalar product: operator input  
DO IX = 1, K1D_X 
   ZIP_AD = ZIP_AD + Z1D_X_AD(1,IX) * ZZ1D_X_TL(1,IX)
ENDDO

DO IZ = 1, K1D_Z
   ZIP_AD = ZIP_AD + Z1D_XT_AD(1,IZ) * ZZ1D_XT_TL(1,IZ)
ENDDO

!* Evaluate vs. machine precision
IF (ZIP_TL == 0.0_JPRB) THEN
   ZZ = 1.0_JPRB
ELSE
   ZZ = ZIP_TL
ENDIF

WRITE (NULERR,"('ONEDVAR_OBSOP_ADTEST AD: ', 2e22.12, f20.2)") ZIP_TL, ZIP_AD,&
& ABS(REAL(REAL(ZIP_TL,JPKS)-REAL(ZIP_AD,JPKS),JPKS)/EPSILON(ZZ)/ZZ)  

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('ONEDVAR_ADJOINT_TEST',1,ZHOOK_HANDLE) 

END SUBROUTINE ONEDVAR_ADJOINT_TEST

