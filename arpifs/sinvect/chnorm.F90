SUBROUTINE CHNORM(YDGEOMETRY,YDFIELDS,YDML_GCONF,YDDYN,YD_PVIN,YD_PVOUT)

!**** *CHNORM*  - CHange-NORM Tangent (linear operator) for conf 601 (SVs)

!     Purpose.
!     --------
!           Re-define the norm at initial time when computing SVs
!**   Interface.
!     ----------
!        *CALL* *CHNORM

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
!      Roberto Buizza                     *ECMWF*
!      Original : 96-03-07

!     Modifications.
!     --------------
!      Y.Tremolet 02-08-09  Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher 15-Feb-2013 SCALP stuff is now in SCALP_STRUCT
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden    August 2016 Replaced YDGFL by YDFIELDS for call to cainin

!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : TDYN
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMLCZ   , ONLY : NEWNORMT0, COENEWQTERM
USE CONTROL_VECTORS_MOD
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

!     ------------------------------------------------------------
TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(TDYN)          ,INTENT(INOUT) :: YDDYN
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PVIN 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVOUT 


TYPE(CONTROL_VECTOR) :: YL_ZNEWSCALP

INTEGER(KIND=JPIM) :: ILEV, IM, INM, JIR, JLEV, JMLOC, JN

REAL(KIND=JPRB) :: ZMFACT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cainin.intfb.h"

!     ------------------------------------------------------------

!*    1. Initialize spectral array (used as work space).
!     --------------------------------------------------

!*    1.0  Default values.

IF (LHOOK) CALL DR_HOOK('CHNORM',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
 & YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, YDGFL=>YDFIELDS%YRGFL)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NUMP=>YDDIM%NUMP, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & SIDELP=>YDDYN%SIDELP, SIRPRG=>YDDYN%SIRPRG, SIRPRN=>YDDYN%SIRPRN, &
 & SITR=>YDDYN%SITR, &
 & MYMS=>YDLAP%MYMS, NASM0=>YDLAP%NASM0, RLAPIN=>YDLAP%RLAPIN, &
 & MYLEVS=>YDMP%MYLEVS)
YDFIELDS%YRSPEC%SP3D(:,:,:) = 1.0_JPRB
YDFIELDS%YRSPEC%SP2D(:,:)   = 1.0_JPRB

!     - if NEWNORMT0=1 norm=total energy with q-term
!     - if NEWNORMT0=2 norm=kinetic energy
!     - if NEWNORMT0=3 norm=squared vorticity
!     - if NEWNORMT0=4 norm=squared stream-function
!     - if NEWNORMT0=5 norm=rotational kinetic energy
!     - if NEWNORMT0=6 norm=analytical function (to be coded)

!*    1.1  Define new weights

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      INM=NASM0(IM)+(JN-IM)*2+JIR
      DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
        IF(NEWNORMT0 == 1) THEN
          YDFIELDS%YRSPEC%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
          YDFIELDS%YRSPEC%DIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
          YDFIELDS%YRSPEC%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
          YDFIELDS%YRSPEC%Q(JLEV,INM)=COENEWQTERM*ZMFACT&
           & *( (RLVTT**2)/(RCPD*SITR) )&
           & *SIDELP(ILEV)/2.0_JPRB  
        ELSEIF(NEWNORMT0 == 2) THEN
          YDFIELDS%YRSPEC%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
          YDFIELDS%YRSPEC%DIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
          YDFIELDS%YRSPEC%T(JLEV,INM)=0.0_JPRB
          YDFIELDS%YRSPEC%Q(JLEV,INM)=0.0_JPRB
        ELSEIF(NEWNORMT0 == 3) THEN
          YDFIELDS%YRSPEC%VOR(JLEV,INM)=-ZMFACT*SIDELP(ILEV)/2.0_JPRB
          YDFIELDS%YRSPEC%DIV(JLEV,INM)=0.0_JPRB
          YDFIELDS%YRSPEC%T(JLEV,INM)=0.0_JPRB
          YDFIELDS%YRSPEC%Q(JLEV,INM)=0.0_JPRB
        ELSEIF(NEWNORMT0 == 4) THEN
          YDFIELDS%YRSPEC%VOR(JLEV,INM)=+ZMFACT*(RLAPIN(JN)**2)*SIDELP(ILEV)/2.0_JPRB
          YDFIELDS%YRSPEC%DIV(JLEV,INM)=0.0_JPRB
          YDFIELDS%YRSPEC%T(JLEV,INM)=0.0_JPRB
          YDFIELDS%YRSPEC%Q(JLEV,INM)=0.0_JPRB
        ELSEIF(NEWNORMT0 == 5) THEN
          YDFIELDS%YRSPEC%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
          YDFIELDS%YRSPEC%DIV(JLEV,INM)=0.0_JPRB
          YDFIELDS%YRSPEC%T(JLEV,INM)=0.0_JPRB
          YDFIELDS%YRSPEC%Q(JLEV,INM)=0.0_JPRB
        ELSEIF(NEWNORMT0 == 6) THEN
          YDFIELDS%YRSPEC%VOR(JLEV,INM)=1.0_JPRB
          YDFIELDS%YRSPEC%DIV(JLEV,INM)=1.0_JPRB
          YDFIELDS%YRSPEC%T(JLEV,INM)=1.0_JPRB
          YDFIELDS%YRSPEC%Q(JLEV,INM)=1.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDDO

DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
  ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
  DO JIR=0,MIN(1,IM)
    DO JN=IM,NSMAX
      INM=NASM0(IM)+(JN-IM)*2+JIR
      IF(NEWNORMT0 == 1) THEN
        YDFIELDS%YRSPEC%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
      ELSEIF(NEWNORMT0 > 1.AND.NEWNORMT0 <= 5) THEN
        YDFIELDS%YRSPEC%SP(INM)=0.0_JPRB
      ELSEIF(NEWNORMT0 == 6) THEN
        YDFIELDS%YRSPEC%SP(INM)=1.0_JPRB
      ENDIF
    ENDDO
  ENDDO
ENDDO
!     ------------------------------------------------------------

!*    2. Initialize scalar product array.
!     -----------------------------------

CALL ALLOCATE_CTLVEC(YL_ZNEWSCALP)
CALL CAININ(YDGEOMETRY,YDFIELDS,YDML_GCONF,YL_ZNEWSCALP)

!*    2.1 Check positivness.

IF (MINVAL(SCALP_STRUCT%YSCALP%DATA)<0.0_JPRB) THEN
  WRITE(UNIT=NULOUT,FMT='('' YSCALP NEGATIVE '')')
  CALL ABOR1('CHNORM')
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
IF (LHOOK) CALL DR_HOOK('CHNORM',1,ZHOOK_HANDLE)
END SUBROUTINE CHNORM
