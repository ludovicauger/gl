SUBROUTINE TESTLIEVOL

!**** *TESTLIEVOL*  - Computation of the direct model/tangent 
!                     linear model
 
!     PURPOSE.
!     --------
!           Computation of evolution of the perturbation using
!           two nonlinear integrations (direct model) from different
!           initial states and the tangent linear integration with
!           initial state equal to analysis increment

!**   INTERFACE.
!     ----------
!        *CALL* *TESTLIEVOL*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        NONE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.   SU2YOM - INITIALIZE LEVEL 2 COMMONS
!     ----------   SUALLT - ALLOCATE SPACE FOR TRAJECTORY
!                  CNT3   - CONTROLS DIRECT INTEGRATION
!                  SUPERT - INITIALIZE PERTURBATION
!                  CAIN   - CANONICAL INJECTION
!                  CNT3TL - CONTROLS TANGENT LINEAR INTEGRATION
!                  CAININ - INVERSE OF THE CANONICAL INJECTION
!                  SCAAS  - SCALAR PRODUCT
!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        M. Janiskova  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2000-06-01 - based on testli.F90
!        Y.Tremolet : 02-10-01 Use control_vectors.
!
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   , NFLEVG  , LSPO3, &
             &NFGPUA ,LGPL     ,LGPI     ,LGPA, &
             &LGPQ   ,LSPQ     ,LGPUA    ,LCLDPIN
USE YOMCT0   , ONLY : LELAM
USE YOMCT1   , ONLY : N1HIS
USE YOMCVA   , ONLY : VAZX
USE YOMCAIN  , ONLY : CAIN     ,CAININ
USE YOMVAR   , ONLY : NSIM4D
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3     ,SPW      ,SPS      ,SPSPD    ,SPSVD    ,&
            &SPSV     ,SPSP     ,SPOR
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOEPHY   , ONLY : LEPCLD
USE YOPHNC   , ONLY : LERADSW2
USE YOERAD   , ONLY : NSW      ,NTSW
USE YOMAUX   , ONLY : SPVDAUX
USE CONTROL_VECTORS

IMPLICIT NONE

TYPE(control_vector) :: ZVATRA(8)

INTERFACE
#include "suspec.h"
#include "sugridf.h"
END INTERFACE

!     LOCAL INTEGER SCALARS
INTEGER_M :: INMAS, IPARA, JJ, JLAMDA, JNME
INTEGER_M :: INFGPUA, ISW

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLINOR, LLSPOR, LLPCLD, LLSWR2

!     LOCAL REAL SCALARS
REAL_B :: ZVALU


!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ----------------
 
LLPCLD=.FALSE.
LLSWR2=.FALSE.

DO JJ=1,8
  CALL ALLOCATE_CTLVEC(ZVATRA(JJ))
ENDDO

!*       1.1   INITIALIZE YOMCT2

CALL SU2YOM

!*       1.2   ALLOCATE EXTRA SPACE FOR TRAJECTORY.

CALL SUALLT
IF (LELAM) CALL SUELLT

!*       1.3   INITIALIZATION OF THE BASIC PERTURBATION

ZVALU=_ONE_
CALL SUPERT(VAZX,ZVALU)

!*       1.4   STORAGE OF THE BASIC STATE

CALL CAININ(ZVATRA(5))

!*       1.5   COMPUTATION OF THE TRAJECTORY

CALL CAIN(ZVATRA(5))

N1HIS=1
NSIM4D=10
WRITE (NULOUT,*) 'NORM BEFORE CNT3 - FIRST GUESS'
CALL SPNORM(0)
 
IF (LEPCLD) THEN
  CALL SUGRIDU(0)
ENDIF

CALL CNT3
CALL CAININ(ZVATRA(1))


!*       1.6   COMPUTATION OF THE PERTURBATION

LLINOR=.FALSE.
LLSPOR=.FALSE.
CALL SUSPEC(LLFIRST,2,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,&
     &SPSPD,SPSVD,SPVDAUX,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,&
     &LLSPOR)

WRITE (NULOUT,*) 'NORM AFTER SUSPEC - ANALYSIS'
WRITE(0,*) 'NORM AFTER SUSPEC - ANALYSIS -mj'
CALL SPNORM(0)
CALL CAININ(VAZX)
ZVATRA(2)%data = VAZX%data - ZVATRA(5)%data

!     ------------------------------------------------------------------

!*       2.  TANGENT-LINEAR EVOLUTION
!            ------------------------

!*       2.1  CHANGE OF CLOUD SCHEME

! Switch-off prognostic cloud scheme

IF (LEPCLD) THEN
  LEPCLD=.FALSE.
  LLPCLD=.TRUE.

  LGPL=.FALSE.
  LGPI=.FALSE.
  LGPA=.FALSE.
  LGPUA=.FALSE.
  LCLDPIN=.FALSE.
  INFGPUA=NFGPUA
  NFGPUA=0
ENDIF

! Change to just 2 spectral intervals for shortwave radiation

IF (LERADSW2 .AND. NSW > 2) THEN
  LLSWR2=.TRUE.
  
  ISW=NSW
  NSW=2
  CALL SUSWN   (NTSW,NSW)
  CALL SUCLOPN (NTSW,NSW,NFLEVG)
  CALL SUAERSN (NTSW,NSW)
ENDIF

!*       2.2  COMPUTATION OF CNT3TL * PERT

CALL CAIN(ZVATRA(2))

N1HIS=0
NSIM4D=40
WRITE (NULOUT,*) 'NORM BEFORE CNT3TL- PERTURB'
WRITE(0,*) 'NORM BEFORE CNT3TL- PERTURB -mj'
CALL SPNORM(0)
CALL CNT3TL
N1HIS=1
CALL CAININ(ZVATRA(3))

!     ------------------------------------------------------------------

!*       3.    LOOP OVER LAMBDA ( PERT. = LAMBDA * BASIC PERT. )
!              -------------------------------------------------

!*       3.1  CHANGE OF CLOUD SCHEME

! Switch-on prognostic cloud scheme

IF (LLPCLD) THEN
  LEPCLD=.TRUE.
  LGPQ=.FALSE.
  LSPQ=.TRUE.

  LGPL=.TRUE.
  LGPI=.TRUE.
  LGPA=.TRUE.
  LCLDPIN=.TRUE.
  LGPUA=.TRUE.
  NFGPUA=INFGPUA
ENDIF

! Change back to original number of spectral intervals for sw

IF (LLSWR2) THEN
  NSW=ISW
  CALL SUSWN   (NTSW,NSW)
  CALL SUCLOPN (NTSW,NSW,NFLEVG)
  CALL SUAERSN (NTSW,NSW)
ENDIF


!     DO JLAMDA=10,0,-1
JLAMDA=0

!*       3.2   COMPUTATION OF ( STATE + PERT )

IF (LEPCLD) THEN
  CALL SUGRIDU(0)
ENDIF

ZVATRA(4)%data = ZVATRA(5)%data + ZVATRA(2)%data * 10._JPRB**(-JLAMDA)

!*       3.3   COMPUTATION OF CNT3 ( STATE + PERT )

CALL CAIN(ZVATRA(4))

N1HIS=0
NSIM4D=20+JLAMDA
WRITE (NULOUT,*) 'NORM BEFORE CNT3 FOR JLAMDA=',JLAMDA
CALL SPNORM(0)
CALL SUGRIDF(LLFIRST,1,SPOR,LLINOR,LLSPOR)
CALL CNT3
N1HIS=1
CALL CAININ(ZVATRA(6))

DO JJ=1,8
  CALL DEALLOCATE_CTLVEC(ZVATRA(JJ))
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE TESTLIEVOL
