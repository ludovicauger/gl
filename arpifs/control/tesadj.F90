SUBROUTINE TESADJ

!**** *TESADJ*  - Routine which test the adjoint


!     Purpose.
!     --------
!           Verify the adjoint of the tangent linear model

!**   Interface.
!     ----------
!        *CALL* *TESADJ

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.   SU2YOM - initialize level 2 commons
!     ----------   SUALLT - allocate space for trajectory
!                  CNT3   - controls direct integration
!                  SUPERT - initialize perturbation
!                  CAIN   - canonical injection
!                  CNT3TL - controls tangent linear integration
!                  CAININ - inverse of the Canonical injection
!                  SCAAS  - scalar product
!                  CAININAD - adjoint of inverse Canonical injection
!                  CNT3AD - controls adjoint integration
!                  CAINAD - adjoint of Canonical injection
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified by D. Vasiljevic : 90-11-23
!        Modified by P. Courtier   : 91-11-03
!        Modified by R Buizza      ; 93-10-25
!        Modified by A. Horanyi    : 95-08-07 for ALADIN
!        Modified by L. Isaksen    : 96-02-20 Change VATRA to ZVATRA
!        Modified by M.Hamrud      : 98-01-10 Minimisation parallelized
!        Modified by M.Janiskova   : 99-03-02 additional call for CNT3 to
!                                    compute rad.coef. for MF simpl.physics
!        Modified by R. El Khatib  : 01-05-09 reset yomct2 after changing NSTOP
!     ----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM    ,NSTOP
USE YOMCT1   , ONLY : N1HIS
USE YOMCVA   , ONLY : NVADIM   ,VAZX     ,VAZG
USE YOMLCZ   , ONLY : LOCNORM
USE YOMCAIN  , ONLY : CAIN     ,CAINAD   ,CAININ
USE YEMECAIN , ONLY : ECAIN    ,ECAINAD  ,ECAININ
USE YOMSIMPHL, ONLY : LSIMPH   ,LRAYSP   ,LTRAJPS
USE YOMPHY   , ONLY : LMPHYS
USE YOMRCOEF , ONLY : LRCOEF   ,LTLADDIA
USE YOM_DISTRIBUTED_VECTORS
USE SUB_SCAAS


IMPLICIT NONE


TYPE (DISTRIBUTED_VECTOR) ZVATRA
REAL_B :: Z, ZWORK(NVADIM)

INTEGER_M, PARAMETER :: JPKS=KIND(Z)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISTOP

!     LOCAL REAL SCALARS
REAL_B :: ZPS01, ZPS02


!     ------------------------------------------------------------------

!*       1.    Initializations.
!              ----------------

CALL ALLOCATE_VECTOR(ZVATRA,NVADIM)

!*       1.1   Initialize YOMCT2

CALL SU2YOM

IF(LOCNORM) CALL SULCZ


!*       1.2   ALLOCATE EXTRA SPACE FOR TRAJECTORY.

CALL SUALLT
IF (LELAM) CALL SUELLT

!*       1.3   INITIALIZATION OF THE TWO PERTURBATIONS

CALL SUPERT(0,ZWORK,_ONE_)
VAZX=ZWORK(:)
CALL SUPERT(1,ZWORK,_ONE_)
VAZG=ZWORK(:)

!*       1.4   COMPUTATION OF THE TRAJECTORY

!*       1.4.1 Computation of the radiation coefficients

IF (LTLADDIA) THEN
  IF (LRCOEF.AND.LRAYSP) THEN

!         Storage of the basic state

    IF (LELAM) THEN
      CALL ECAININ(ZVATRA)
    ELSE
      CALL CAININ(ZVATRA)
    ENDIF

    ISTOP=NSTOP
    LSIMPH=.FALSE.
    NSTOP=2
    CALL SU2YOM
    LTRAJPS=.FALSE.

    N1HIS=1
    CALL CNT3

    LTRAJPS=.TRUE.
    LMPHYS=.FALSE.
    LSIMPH=.TRUE.
    NSTOP=ISTOP
    CALL SU2YOM

!         Re-covering the initial state

    IF (LELAM) THEN
      CALL ECAIN(ZVATRA)
    ELSE
      CALL CAIN(ZVATRA)
    ENDIF

  ENDIF
ENDIF

N1HIS=1
CALL CNT3
!     ------------------------------------------------------------------

!*       2.    CALCULATION OF < CNT3TL.VAZX , VAZG >.
!              --------------------------------------

IF (LELAM) THEN
  CALL ECAIN(VAZX)
ELSE
  CALL CAIN (VAZX)
ENDIF
N1HIS=0
CALL CNT3TL
N1HIS=1

!     - Call operator to localize the output field into a defined area
!       in gg space

IF(LOCNORM) CALL LCNORTL

IF (LELAM) THEN
  ZVATRA%LOCAL(:)=_ZERO_
  CALL ECAINAD(ZVATRA)
ELSE
  ZVATRA%LOCAL(:)=_ZERO_
  CALL CAINAD (ZVATRA)
ENDIF
CALL SCAAS(NVADIM,ZVATRA,VAZG,ZPS01)
!     ------------------------------------------------------------------

!*       3.    CALCULATION OF < VAZX , CNT3AD.VAZG >.
!              --------------------------------------

IF (LELAM) THEN
  CALL ECAIN(VAZG)
ELSE
  CALL CAIN (VAZG)
ENDIF

!     - Adj of localization operator

IF(LOCNORM) CALL LCNORAD

N1HIS=0
CALL CNT3AD
N1HIS=1
IF (LELAM) THEN
  ZVATRA%LOCAL(:)=_ZERO_
  CALL ECAINAD(ZVATRA)
ELSE
  ZVATRA%LOCAL(:)=_ZERO_
  CALL CAINAD (ZVATRA)
ENDIF
CALL SCAAS(NVADIM,ZVATRA,VAZX,ZPS02)

!     ------------------------------------------------------------------

!*       4.    PRINT OF THE TWO SCALAR PRODUCTS.
!              ---------------------------------

WRITE(UNIT=NULOUT,FMT='('' TEST OF THE ADJOINT '')')
WRITE(UNIT=NULOUT,FMT='(''                 '',''  12345678901234567890'')')
WRITE(UNIT=NULOUT,FMT='('' < F(X) , Y >  = '',E26.20)') ZPS01
WRITE(UNIT=NULOUT,FMT='('' < X , F*(Y) > = '',E26.20)') ZPS02
IF(ZPS01 == _ZERO_)THEN
  Z=_ONE_
ELSE
  Z=ZPS01
ENDIF
WRITE(UNIT=NULOUT,FMT='('' THE DIFFERENCE IS '',F9.3,&
 &'' TIMES THE ZERO OF THE MACHINE '')')&
 &ABS(REAL(REAL(ZPS01,JPKS)-REAL(ZPS02,JPKS),JPKS)/EPSILON(Z)/Z)

CALL DEALLOCATE_VECTOR(ZVATRA)
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE TESADJ
