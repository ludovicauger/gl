SUBROUTINE CHNORMTL (PVIN,PVOUT)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NUMP
USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RCPD     ,RLVTT
USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
            &SPT      ,SPQ      ,SPSP
USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT
USE YOMLCZ   , ONLY : NEWNORMT0,COENEWQTERM
USE YOMMP    , ONLY : MYLEVS
USE YOMCAIN  , ONLY : CAININ

#ifdef DOC

!**** *CHNORMTL*  - CHange-NORM Tangent Linear operator for conf 601 (SVs)

!     Purpose.
!     --------
!           Re-define the norm at initial time when computing SVs
!**   Interface.
!     ----------
!        *CALL* *CHNORMTL

!        Explicit arguments :
!        --------------------
!        None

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

!     Author.
!     -------
!        Roberto Buizza                     *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-07
!        L. Isaksen 96-05-05  Adapted for Message Passing
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISMIN


!     ------------------------------------------------------------
REAL_B :: PVIN(NVADIM), PVOUT(NVADIM), ZNEWSCALP(NVADIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, IM, INM, IS, JIR, JLEV, JMLOC, JN

!     LOCAL REAL SCALARS
REAL_B :: ZFACT, ZMFACT

!     ------------------------------------------------------------

!*    1. Initialize spectral array (used as work space).
!     --------------------------------------------------

!*    1.0  Default values.

SPA3(:,:,:) = _ONE_
SPA2(:,:)   = _ONE_

!     - if NEWNORMT0=1 norm=total energy with q-term
!     - if NEWNORMT0=2 norm=kinetic energy
!     - if NEWNORMT0=3 norm=squared vorticity
!     - if NEWNORMT0=4 norm=squared stream-function
!     - if NEWNORMT0=5 norm=rotational kinetic energy
!     - if NEWNORMT0=6 norm=analytical function (to be coded)

!*    1.1  Define new weights

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      INM=NASM0(IM)+(JN-IM)*2+JIR
      DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
        IF(NEWNORMT0 == 1) THEN
          SPVOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
          SPDIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
          SPT(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/_TWO_
          SPQ(JLEV,INM)=COENEWQTERM*ZMFACT &
           &*( (RLVTT**2)/(RCPD*SITR) )&
           &*SIDELP(ILEV)/_TWO_
        ELSEIF(NEWNORMT0 == 2) THEN
          SPVOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
          SPDIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
          SPT(JLEV,INM)=_ZERO_
          SPQ(JLEV,INM)=_ZERO_
        ELSEIF(NEWNORMT0 == 3) THEN
          SPVOR(JLEV,INM)=-ZMFACT*SIDELP(ILEV)/_TWO_
          SPDIV(JLEV,INM)=_ZERO_
          SPT(JLEV,INM)=_ZERO_
          SPQ(JLEV,INM)=_ZERO_
        ELSEIF(NEWNORMT0 == 4) THEN
          SPVOR(JLEV,INM)=+ZMFACT*(RLAPIN(JN)**2)*SIDELP(ILEV)/_TWO_
          SPDIV(JLEV,INM)=_ZERO_
          SPT(JLEV,INM)=_ZERO_
          SPQ(JLEV,INM)=_ZERO_
        ELSEIF(NEWNORMT0 == 5) THEN
          SPVOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/_TWO_
          SPDIV(JLEV,INM)=_ZERO_
          SPT(JLEV,INM)=_ZERO_
          SPQ(JLEV,INM)=_ZERO_
        ELSEIF(NEWNORMT0 == 6) THEN
          SPVOR(JLEV,INM)=_ONE_
          SPDIV(JLEV,INM)=_ONE_
          SPT(JLEV,INM)=_ONE_
          SPQ(JLEV,INM)=_ONE_
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDDO

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZMFACT=_ONE_+REAL(MIN(1,IM),JPRB)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      INM=NASM0(IM)+(JN-IM)*2+JIR
      IF(NEWNORMT0 == 1) THEN
        SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/_TWO_
      ELSEIF(NEWNORMT0 > 1.AND.NEWNORMT0 <= 5) THEN
        SPSP(INM)=_ZERO_
      ELSEIF(NEWNORMT0 == 6) THEN
        SPSP(INM)=_ONE_
      ENDIF
    ENDDO
  ENDDO
ENDDO
!     ------------------------------------------------------------

!*    2. Initialize scalar product array.
!     -----------------------------------


CALL CAININ (ZNEWSCALP)

!*    2.1 Check positivness.

IF(NVADIM > _ZERO_) THEN
  IS = ISMIN(NVADIM,SCALP,1)
  IF(SCALP(IS) < _ZERO_)THEN
    WRITE(UNIT=NULOUT,FMT='('' NEWSCALP NEGATIVE '')')
    CALL ABOR1('CHNORMTL')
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
END SUBROUTINE CHNORMTL
