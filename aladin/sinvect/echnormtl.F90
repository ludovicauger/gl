SUBROUTINE ECHNORMTL(PVIN,PVOUT)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG    ,NUMP
USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RCPD     ,RLVTT
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M   ,RLEPINM  ,NESM0    ,NPME
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
            &SPT      ,SPQ      ,SPSP     ,SPOR
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT
USE YOMLCZ   , ONLY : NEWNORMT0
USE YOMCAIN  , ONLY : CAININ

#ifdef DOC

!**** *ECHNORMTL*  - CHange-NORM Tangent Linear operator for conf 601 (SVs)

!     Purpose.
!     --------
!           Re-define the norm at initial time when computing SVs
!**   Interface.
!     ----------
!        *CALL* *ECHNORMTL

!        Explicit arguments :
!        --------------------
!        Input: PVIN weighted by SCALP (see SUESCALP)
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
!        Claude Fischer                     *Meteo-France*
!        based on SUESCAL and CHNORMTL

!     Modifications.
!     --------------
!        Original : 98-04-30
!        Modified : 99-10-18 C. Fischer newnorm=3 (enstrophy)
!        Modified : 02-03-13 C. Fischer merge ecain* into cain*
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISMIN


!     ------------------------------------------------------------
REAL_B :: PVIN(NVADIM), PVOUT(NVADIM), ZNEWSCALP(NVADIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IM, IN, INM, IS, JLEV, JMLOC, JN

!     LOCAL REAL SCALARS
REAL_B :: ZFACT, ZMFACT


!     ------------------------------------------------------------

!*    1. Initialize spectral array (used as work space).
!     --------------------------------------------------

!*    1.0  Default values.

SPA3(:,:,:) = _ONE_
SPA2(:,:)   = _ONE_
SPUB(:)=_ONE_
SPVB(:)=_ONE_

!     - if NEWNORMT0=1 norm=total energy with q-term
!     - if NEWNORMT0=2 norm=kinetic energy
!     - if NEWNORMT0=3 norm=squared vorticity

!*       1.1  SCALAR PRODUCT ENERGY 3D

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JN=0,NCPL4M(IM)-1
    INM=NESM0(IM)+JN
    IN=INT(JN/4)
    ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
    DO JLEV=1,NFLEVG
      IF(NEWNORMT0 == 1 .OR. NEWNORMT0 == 2)THEN
        SPVOR(JLEV,INM)=-ZMFACT*(RLEPINM(NPME(IM)+JN/4)*SIDELP(JLEV)/_TWO_)
        SPDIV(JLEV,INM)=-ZMFACT*(RLEPINM(NPME(IM)+JN/4)*SIDELP(JLEV)/_TWO_)
      ELSEIF(NEWNORMT0 == 3)THEN
        SPVOR(JLEV,INM)=ZMFACT*SIDELP(JLEV)/_TWO_
        SPDIV(JLEV,INM)=_ZERO_
      ENDIF
      IF(NEWNORMT0 == 1) THEN
        SPT(JLEV,INM)=ZMFACT*RCPD*SIDELP(JLEV)/SITR/_TWO_
      ELSEIF(NEWNORMT0 == 2 .OR. NEWNORMT0 == 3) THEN
        SPT(JLEV,INM)=_ZERO_
      ENDIF
      SPQ(JLEV,INM)=_ZERO_

    ENDDO
  ENDDO
ENDDO
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  DO JN=0,NCPL4M(IM)-1
    INM=NESM0(IM)+JN
    IN=INT(JN/4)
    ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
    IF(NEWNORMT0 == 1) THEN
      SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/_TWO_
    ELSEIF(NEWNORMT0 == 2 .OR. NEWNORMT0 == 3) THEN
      SPSP(INM)=_ZERO_
    ENDIF
  ENDDO
ENDDO


IF(NEWNORMT0 == 1 .OR. NEWNORMT0 == 2)THEN
  DO JLEV=1,NFLEVG
    SPUB(JLEV)=SIDELP(JLEV)/_TWO_
    SPVB(JLEV)=SIDELP(JLEV)/_TWO_
  ENDDO
ELSEIF(NEWNORMT0 == 3)THEN
  SPUB(:)=_ZERO_
  SPVB(:)=_ZERO_
ENDIF

!     ------------------------------------------------------------

!*    2. Initialize scalar product array.
!     -----------------------------------


CALL CAININ(ZNEWSCALP)

!*    2.1 Check positivness.

IF(NVADIM > _ZERO_) THEN
  IS = ISMIN(NVADIM,ZNEWSCALP,1)
  IF(ZNEWSCALP(IS) < _ZERO_)THEN
    WRITE(UNIT=NULOUT,FMT='('' NEWSCALP NEGATIVE '')')
    CALL ABOR1('ECHNORMTL')
  ENDIF
ENDIF
!     ------------------------------------------------------------

!*    3. Apply the operator to the input vector:
!            PVOUT=E_NEW(-1/2)*E(1/2)*PVIN
!        where E represents the SCALP weights.

DO JN=1,NVADIM
  IF( (ZNEWSCALP(JN) == _ZERO_).OR.(SCALP(JN) == _ZERO_) ) THEN
    ZFACT=_ZERO_
  ELSE
    ZFACT=SCALPSQRT(JN) / SQRT( ABS( ZNEWSCALP(JN) ) )
  ENDIF
  PVOUT(JN)=ZFACT*PVIN(JN)
ENDDO
!     ------------------------------------------------------------
RETURN
END SUBROUTINE ECHNORMTL
