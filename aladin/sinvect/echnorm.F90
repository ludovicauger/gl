SUBROUTINE ECHNORM(YDGEOMETRY,YDFIELDS,YDML_GCONF,YDDYN,YD_PVIN,YD_PVOUT)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN   , ONLY : TDYN
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RCPD
USE YOMCVA   , ONLY : SCALP_STRUCT 
USE YOMLCZ   , ONLY : NEWNORMT0
USE CONTROL_VECTORS_MOD

!     ------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(TDYN)     ,INTENT(INOUT) :: YDDYN
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PVIN 
TYPE(CONTROL_VECTOR),INTENT(OUT)   :: YD_PVOUT 
!     ------------------------------------------------------------
TYPE(CONTROL_VECTOR) :: YL_ZNEWSCALP

INTEGER(KIND=JPIM) :: IM, IN, INM, JLEV, JMLOC, JN

REAL(KIND=JPRB) :: ZMFACT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------

#include "abor1.intfb.h"
#include "cainin.intfb.h"

!     ------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ECHNORM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YRLAP=>YDGEOMETRY%YRLAP, YRLEP=>YDGEOMETRY%YRELAP, YDSP=>YDFIELDS%YRSPEC)
ASSOCIATE( &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NUMP=>YDDIM%NUMP, &
 & SIDELP=>YDDYN%SIDELP, SITR=>YDDYN%SITR, SIRPRG=>YDDYN%SIRPRG, &
 & SIRPRN=>YDDYN%SIRPRN)
!     ------------------------------------------------------------

!*    1. Initialize spectral array (used as work space).
!     --------------------------------------------------

!*    1.0  Default values.

YDSP%SP3D(:,:,:) = 1.0_JPRB
YDSP%SP2D(:,:)   = 1.0_JPRB
YDSP%UB(:)=1.0_JPRB
YDSP%VB(:)=1.0_JPRB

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
        YDSP%VOR(JLEV,INM)=-ZMFACT*(YRLEP%RLEPINM(YRLEP%NPME(IM)+JN/4)*SIDELP(JLEV)/2.0_JPRB)
        YDSP%DIV(JLEV,INM)=-ZMFACT*(YRLEP%RLEPINM(YRLEP%NPME(IM)+JN/4)*SIDELP(JLEV)/2.0_JPRB)
      ELSEIF(NEWNORMT0 == 3)THEN
        YDSP%VOR(JLEV,INM)=ZMFACT*SIDELP(JLEV)/2.0_JPRB
        YDSP%DIV(JLEV,INM)=0.0_JPRB
      ENDIF
      IF(NEWNORMT0 == 1) THEN
        YDSP%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(JLEV)/SITR/2.0_JPRB
      ELSEIF(NEWNORMT0 == 2 .OR. NEWNORMT0 == 3) THEN
        YDSP%T(JLEV,INM)=0.0_JPRB
      ENDIF
      YDSP%Q(JLEV,INM)=0.0_JPRB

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
      YDSP%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
    ELSEIF(NEWNORMT0 == 2 .OR. NEWNORMT0 == 3) THEN
      YDSP%SP(INM)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

IF(NEWNORMT0 == 1 .OR. NEWNORMT0 == 2)THEN
  DO JLEV=1,NFLEVG
    YDSP%UB(JLEV)=SIDELP(JLEV)/2.0_JPRB
    YDSP%VB(JLEV)=SIDELP(JLEV)/2.0_JPRB
  ENDDO
ELSEIF(NEWNORMT0 == 3)THEN
  YDSP%UB(:)=0.0_JPRB
  YDSP%VB(:)=0.0_JPRB
ENDIF

!     ------------------------------------------------------------

!*    2. Initialize scalar product array.
!     -----------------------------------

CALL ALLOCATE_CTLVEC(YL_ZNEWSCALP)
CALL CAININ(YDGEOMETRY,YDFIELDS,YDML_GCONF,YL_ZNEWSCALP)

!*    2.1 Check positivness.

IF (MINVAL(SCALP_STRUCT%YSCALP%DATA)<0.0_JPRB) THEN
  WRITE(UNIT=NULOUT,FMT='('' YSCALP NEGATIVE '')')
  CALL ABOR1('ECHNORM')
ENDIF
!     ------------------------------------------------------------

!*    3. Apply the operator to the input vector:
!            PVOUT=E_NEW(-1/2)*E(1/2)*PVIN
!        where E represents the SCALP weights.

YL_ZNEWSCALP%DATA = SQRT(ABS(YL_ZNEWSCALP%DATA))
CALL INVERSE(YL_ZNEWSCALP)

YD_PVOUT%DATA = SQRT(SCALP_STRUCT%YSCALP%DATA) * YL_ZNEWSCALP%DATA *YD_PVIN%DATA

CALL DEALLOCATE_CTLVEC(YL_ZNEWSCALP)
!     ------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ECHNORM',1,ZHOOK_HANDLE)
END SUBROUTINE ECHNORM
