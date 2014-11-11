SUBROUTINE ECHNORM(YD_PVIN,YD_PVOUT)

!**** *ECHNORM*  - CHange-NORM Tangent (linear operator) for conf 601 (SVs)

!     Purpose.
!     --------
!           Re-define the norm at initial time when computing SVs
!**   Interface.
!     ----------
!        *CALL* *ECHNORM

!        Explicit arguments :
!        --------------------
!        Input: PVIN weighted by YSCALP (see SUESCALP)
!        Output:PVOUT weighted by ZNEWSCALP

!        Implicit arguments :
!        --------------------
!        Array SCALP in YOMCVA

!     Method.
!     -------
!        See documentation

!     Externals.    CAININ - inverse of the Canonical injection
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        CNRM/GMAP technical notes on SV computation in Aladin

!     Author.
!     -------
!      Claude Fischer                     *Meteo-France*
!      based on SUESCAL and CHNORMTL
!      Original : 98-04-30

!     Modifications.
!     --------------
!      Modified : 02-03-13 C. Fischer merge ecain* into cain*
!      Modified : 03-03-26 C. Fischer Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMV  , ONLY : NFLEVG
USE YOMDIM   , ONLY : NUMP
USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RCPD
USE YOMLAP   , ONLY : YRLAP 
USE YEMLAP   , ONLY : YRLEP
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
 & SPT      ,SPQ      ,SPSP     ,SPUB     ,SPVB
USE YOMCVA   , ONLY : SCALP_STRUCT 
USE YOMLCZ   , ONLY : NEWNORMT0
USE CONTROL_VECTORS ,ONLY : CONTROL_VECTOR, INVERSE,           &
     &                      ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC

!     ------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PVIN
TYPE(CONTROL_VECTOR),INTENT(OUT)   :: YD_PVOUT

!     ------------------------------------------------------------

TYPE(control_vector) :: YL_ZNEWSCALP

INTEGER(KIND=JPIM) :: IM, IN, INM, JLEV, JMLOC, JN

REAL(KIND=JPRB) :: ZMFACT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------

#include "abor1.intfb.h"
#include "cainin.intfb.h"

!     ------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECHNORM',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------

!*    1. Initialize spectral array (used as work space).
!     --------------------------------------------------

!*    1.0  Default values.

SPA3(:,:,:) = 1.0_JPRB
SPA2(:,:)   = 1.0_JPRB
SPUB(:)=1.0_JPRB
SPVB(:)=1.0_JPRB

!     - if NEWNORMT0=1 norm=total energy with q-term
!     - if NEWNORMT0=2 norm=kinetic energy
!     - if NEWNORMT0=3 norm=squared vorticity

!*       1.1  SCALAR PRODUCT ENERGY 3D

DO JMLOC=1,NUMP
  IM=YRLAP%MYMS(JMLOC)
  DO JN=0,YRLEP%NCPL4M(IM)-1
    INM=YRLEP%NESM0(IM)+JN
    IN=INT(JN/4)
    ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
    DO JLEV=1,NFLEVG
      IF(NEWNORMT0 == 1 .OR. NEWNORMT0 == 2)THEN
        SPVOR(JLEV,INM)=-ZMFACT*(YRLEP%RLEPINM(YRLEP%NPME(IM)+JN/4)*SIDELP(JLEV)/2.0_JPRB)
        SPDIV(JLEV,INM)=-ZMFACT*(YRLEP%RLEPINM(YRLEP%NPME(IM)+JN/4)*SIDELP(JLEV)/2.0_JPRB)
      ELSEIF(NEWNORMT0 == 3)THEN
        SPVOR(JLEV,INM)=ZMFACT*SIDELP(JLEV)/2.0_JPRB
        SPDIV(JLEV,INM)=0.0_JPRB
      ENDIF
      IF(NEWNORMT0 == 1) THEN
        SPT(JLEV,INM)=ZMFACT*RCPD*SIDELP(JLEV)/SITR/2.0_JPRB
      ELSEIF(NEWNORMT0 == 2 .OR. NEWNORMT0 == 3) THEN
        SPT(JLEV,INM)=0.0_JPRB
      ENDIF
      SPQ(JLEV,INM)=0.0_JPRB

    ENDDO
  ENDDO
ENDDO
DO JMLOC=1,NUMP
  IM=YRLAP%MYMS(JMLOC)
  DO JN=0,YRLEP%NCPL4M(IM)-1
    INM=YRLEP%NESM0(IM)+JN
    IN=INT(JN/4)
    ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
    IF(NEWNORMT0 == 1) THEN
      SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
    ELSEIF(NEWNORMT0 == 2 .OR. NEWNORMT0 == 3) THEN
      SPSP(INM)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

IF(NEWNORMT0 == 1 .OR. NEWNORMT0 == 2)THEN
  DO JLEV=1,NFLEVG
    SPUB(JLEV)=SIDELP(JLEV)/2.0_JPRB
    SPVB(JLEV)=SIDELP(JLEV)/2.0_JPRB
  ENDDO
ELSEIF(NEWNORMT0 == 3)THEN
  SPUB(:)=0.0_JPRB
  SPVB(:)=0.0_JPRB
ENDIF

!     ------------------------------------------------------------

!*    2. Initialize scalar product array.
!     -----------------------------------

CALL ALLOCATE_CTLVEC(YL_ZNEWSCALP)
CALL CAININ(YL_ZNEWSCALP)

!*    2.1 Check positivness.

IF (MINVAL(SCALP_STRUCT%YSCALP%data)<0.0_JPRB) THEN
  WRITE(UNIT=NULOUT,FMT='('' YSCALP NEGATIVE '')')
  CALL ABOR1('ECHNORM')
ENDIF
!     ------------------------------------------------------------

!*    3. Apply the operator to the input vector:
!            PVOUT=E_NEW(-1/2)*E(1/2)*PVIN
!        where E represents the SCALP weights.

YL_ZNEWSCALP%data = SQRT(ABS(YL_ZNEWSCALP%data))
CALL INVERSE(YL_ZNEWSCALP)

YD_PVOUT%data = SQRT(SCALP_STRUCT%YSCALP%data) * YL_ZNEWSCALP%data *YD_PVIN%data

CALL DEALLOCATE_CTLVEC(YL_ZNEWSCALP)
!     ------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECHNORM',1,ZHOOK_HANDLE)
END SUBROUTINE ECHNORM
