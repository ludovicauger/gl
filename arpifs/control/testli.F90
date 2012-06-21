SUBROUTINE TESTLI

!**** *TESTLI*  - Verify the tangent linear model / direct model

!     PURPOSE.
!     --------
!           Verify the tangent linear model / direct model.

!**   INTERFACE.
!     ----------
!        *CALL* *TESTLI*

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
!        Patrick Moll  *DMN*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-04-01
!        J.N Thepaut:91-09-18 . physically sound perturbations (to takeover
!        the mistakes dawned by Patrick's intrinsic alcoholism.
!        A. Horanyi: 95-07-30 for ALADIN
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!        L. Isaksen : 96-02-20 Change VATRA to ZVATRA
!        M.Hamrud   : 98-01-10 Minimisation parallelized
!        M.Janiskova: 99-03-02 additional call for CNT3 when simplified
!                              radiation of Meteo-France
!        E.Holm     : 98-04-26 Ozone included
!        C.Temperton: 99-06-18 Code change to avoid compiler problem on SGI
!        C.Fischer  : 00-01-11 Add nonhydrostatic option and correct DM
!        Modified by R. El Khatib  : 01-05-09 reset yomct2 after changing NSTOP
!        Y.Tremolet : 02-08-08 Use control_vectors.
!        C. Soci/C. Fischer:03-05-21 Reorder fields for prints + lam mean wind
!        C. Fischer : 03-09-30 remove call to suellt
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2G  ,NSEFRE
USE YOMCT0   , ONLY : LELAM    ,NSTOP    ,NCONF   ,N2DINI,&
            &LNHDYN  ,NPROC
USE YOMCT1   , ONLY : N1HIS
USE YOMCVA   , ONLY : VAZX
USE YOMSP    , ONLY : SPOR
USE YOMSIMPHL, ONLY : LSIMPH   ,LRAYSP   ,LTRAJPS
USE YOMPHY   , ONLY : LMPHYS
USE YOMRCOEF , ONLY : LRCOEF   ,LTLADDIA
USE YOEPHLI  , ONLY : LPHYLIN
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS
USE YOM_YGFL , ONLY : YO3
!     ------------------------------------------------------------------

IMPLICIT NONE

! * LOCAL TYPE "control_vector" VARIABLES:
TYPE(control_vector) :: ZVATRA(8)

! * LOCAL REAL ARRAYS:
REAL_B, ALLOCATABLE :: ZVATRA_ND(:,:)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: INMAS, IPARA, ISTOP, JJ, JLAMDA, JNME, IPST, IPEND

! * LOCAL REAL SCALARS:
REAL_B :: ZVALU

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLFIRST, LLINOR, LLSPOR, LLSHW, LLVEQ, LL2D

!     ------------------------------------------------------------------

INTERFACE
#include "sugridf.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       0.    Set-up LL2D (2D model switch).
!              ------------------------------

LLSHW=NCONF == 201.OR.NCONF == 421.OR.NCONF == 521
LLVEQ=NCONF == 202.OR.NCONF == 422.OR.NCONF == 522
LL2D=LLSHW.OR.LLVEQ

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ----------------
LLFIRST=.FALSE.
LLINOR=.FALSE.
LLSPOR=.FALSE.

DO JJ=1,8
  CALL ALLOCATE_CTLVEC(ZVATRA(JJ))
ENDDO
ALLOCATE(ZVATRA_ND(VAZX%NSIZEG,8))

!*       1.1   INITIALIZE YOMCT2

CALL SU2YOM

!*       1.2   ALLOCATE EXTRA SPACE FOR TRAJECTORY.

CALL SUALLT

!*       1.3   INITIALIZATION OF THE BASIC PERTURBATION

ZVALU=_ONE_
CALL SUPERT(VAZX,ZVALU)

!*       1.4   STORAGE OF THE BASIC STATE

CALL CAININ(ZVATRA(5))

!*       1.5   COMPUTATION OF THE TRAJECTORY

CALL CAIN(ZVATRA(5))
N1HIS=1

!*       1.5.1 Computation of the radiation coefficients

IF (LTLADDIA) THEN
  IF (LRCOEF.AND.LRAYSP) THEN
    ISTOP=NSTOP
    LSIMPH=.FALSE.
    NSTOP=2
    CALL SU2YOM
    LTRAJPS=.FALSE.

    CALL CNT3
    CALL CAIN(ZVATRA(5))

    LTRAJPS=.TRUE.
    LMPHYS=.FALSE.
    LSIMPH=.TRUE.
    NSTOP=ISTOP
    CALL SU2YOM
  ENDIF
ENDIF

CALL CNT3
CALL CAININ (ZVATRA(1))

!*       1.6   COMPUTATION OF THE PERTURBATION

ZVATRA(2)=VAZX

!*       1.7   COMPUTATION OF CNT3TL * PERT

CALL CAIN(ZVATRA(2))
N1HIS=0
CALL CNT3TL
N1HIS=1
CALL CAININ(ZVATRA(3))

!     ------------------------------------------------------------------

!*       2.    LOOP OVER LAMBDA ( PERT. = LAMBDA * BASIC PERT. )
!              -------------------------------------------------

IF(LNHDYN) THEN
  IPST=11
  IPEND=1
ELSE
  IPST=10
  IPEND=0
ENDIF

DO JLAMDA=IPST,IPEND,-1

!*       2.1   COMPUTATION OF ( STATE + PERT )

  ZVATRA(4)%data = ZVATRA(5)%data + ZVATRA(2)%data * 10._JPRB**(-JLAMDA)

!*       2.2   COMPUTATION OF CNT3 ( STATE + PERT )

  CALL CAIN(ZVATRA(4))
  N1HIS=0

  IF (.NOT.LELAM .AND. LPHYLIN .AND. .NOT.((N2DINI == 1) .AND. LL2D)) THEN
    CALL SUGRIDF(LLFIRST,1,SPOR,LLINOR,LLSPOR)
  ENDIF 

  CALL CNT3
  N1HIS=1
  CALL CAININ(ZVATRA(6))

!*     2.3   COMPUTATION OF CNT3(STATE+PERT)-CNT3(STATE) /CNT3TL(PERT)


  ZVATRA(7)%data = ZVATRA(6)%data - ZVATRA(1)%data

  DO JJ=1,ZVATRA(3)%nsizel
    IF (ZVATRA(3)%data(JJ) == _ZERO_) THEN
      ZVATRA(8)%data(JJ)=-5555555555._JPRB
    ELSE
      ZVATRA(8)%data(JJ)=ZVATRA(7)%data(JJ)/&
       &(ZVATRA(3)%data(JJ)*10._JPRB**(-JLAMDA))
    ENDIF
  ENDDO

!*       2.4   PRINT OF THE RESULTS

  DO JJ=1,8
    CALL ALLGATHER_CTLVEC(ZVATRA(JJ), ZVATRA_ND(:,JJ))
  ENDDO

  WRITE(UNIT=NULOUT,FMT='('' TEST OF THE TANGENT LINEAR '')')
  WRITE(UNIT=NULOUT,FMT='('' LAMBDA =  '',I3)') -JLAMDA
  INMAS=VAZX%NSIZEG/50
  IPARA=NFLSUR*NSPEC2G
  DO JNME=1,VAZX%NSIZEG,INMAS
    IF(JNME <= NSEFRE) THEN
      WRITE(UNIT=NULOUT,FMT='('' PRES.  I = '',I7,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= (IPARA+NSEFRE)) THEN
      WRITE(UNIT=NULOUT,FMT='('' VORT.  I = '',I7,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= (2*IPARA+NSEFRE)) THEN
      WRITE(UNIT=NULOUT,FMT='('' DIVE.  I = '',I7,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= (3*IPARA+NSEFRE)) THEN
      WRITE(UNIT=NULOUT,FMT='('' TEMP.  I = '',I7,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= (4*IPARA+NSEFRE)) THEN
      WRITE(UNIT=NULOUT,FMT='('' HUMI.  I = '',I7,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= 5*IPARA+NSEFRE .AND. YO3%LSP) THEN
      WRITE(UNIT=NULOUT,FMT='('' OZONE  I = '',I7,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= (5*IPARA+NSEFRE) .AND. LNHDYN) THEN
      WRITE(UNIT=NULOUT,FMT='('' PRES. DEP.  I = '',I7,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= (6*IPARA+NSEFRE) .AND. LNHDYN) THEN
      WRITE(UNIT=NULOUT,FMT='('' VERT. DIV.  I = '',I7,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ENDIF
  ENDDO
  IF (LELAM) THEN
    INMAS=VAZX%NSIZEG-(2*NFLSUR)+1
    IPARA=NFLSUR/5
    DO JNME=INMAS,VAZX%NSIZEG,IPARA
      IF(JNME <= INMAS+NFLSUR) THEN
        WRITE(UNIT=NULOUT,FMT='('' MEAN WIND U: I = '',I7,'' RAT = '',&
         &E22.16,2X,&
         &7(E11.5,1X))')&
         &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
         &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
         &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
         &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
      ELSE
        WRITE(UNIT=NULOUT,FMT='('' MEAN WIND V: I = '',I7,'' RAT = '',&
         &E22.16,2X,&
         &7(E11.5,1X))')&
         &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
         &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
         &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
         &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
      ENDIF
    ENDDO
  ENDIF

ENDDO

IF (ALLOCATED(ZVATRA_ND)) DEALLOCATE(ZVATRA_ND)
DO JJ=1,8
  CALL DEALLOCATE_CTLVEC(ZVATRA(JJ))
ENDDO

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE TESTLI
