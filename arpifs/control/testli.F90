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
!	 Modified by R. El Khatib  : 01-05-09 reset yomct2 after changing NSTOP
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,LSPO3
USE YOMCT0   , ONLY : LELAM    ,NSTOP    ,NCONF   ,N2DINI,&
            &LNHDYN  ,NPROC
USE YOMCT1   , ONLY : N1HIS
USE YOMCVA   , ONLY : NVADIM   ,VAZX
USE YOMCAIN  , ONLY : CAIN     ,CAININ
USE YEMECAIN , ONLY : ECAIN    ,ECAININ
USE YOMSP    , ONLY : SPOR
USE YOMSIMPHL, ONLY : LSIMPH   ,LRAYSP   ,LTRAJPS
USE YOMPHY   , ONLY : LMPHYS
USE YOMRCOEF , ONLY : LRCOEF   ,LTLADDIA
USE YOEPHLI  , ONLY : LPHYLIN
USE YOM_DISTRIBUTED_VECTORS

IMPLICIT NONE

TYPE (DISTRIBUTED_VECTOR) ZVATRA(8)
REAL_B :: ZVATRA_ND(NVADIM,8)
REAL_B :: ZVAZX(NVADIM)

      INTERFACE
#include "sugridf.h"
      END INTERFACE

!     LOCAL INTEGER SCALARS
INTEGER_M :: INMAS, IPARA, ISTOP, JJ, JLAMDA, JNME, IPST, IPEND

!     LOCAL REAL SCALARS
REAL_B :: ZVALU

LOGICAL LLFIRST, LLINOR, LLSPOR, LLSHW, LLVEQ, LLGRW,LL2D

!     ------------------------------------------------------------------

!*       0.    Set-up LL2D (2D model switch).
!              ------------------------------

LLSHW=NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
 &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
 &NCONF == 821
LLVEQ=NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
 &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622
LLGRW=NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
 &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623
LL2D=LLSHW.OR.LLVEQ.OR.LLGRW

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ----------------
LLFIRST=.FALSE.
LLINOR=.FALSE.
LLSPOR=.FALSE.

DO JJ=1,8
  CALL ALLOCATE_VECTOR(ZVATRA(JJ),NVADIM)
ENDDO

!*       1.1   INITIALIZE YOMCT2

CALL SU2YOM

!*       1.2   ALLOCATE EXTRA SPACE FOR TRAJECTORY.

CALL SUALLT
IF (LELAM) CALL SUELLT

!*       1.3   INITIALIZATION OF THE BASIC PERTURBATION

ZVALU=_ONE_
CALL SUPERT(0,ZVAZX,ZVALU)
VAZX=ZVAZX(:)

!*       1.4   STORAGE OF THE BASIC STATE

IF (LELAM) THEN
  CALL ECAININ(ZVATRA(5))
ELSE
  CALL CAININ(ZVATRA(5))
ENDIF

!*       1.5   COMPUTATION OF THE TRAJECTORY

IF (LELAM) THEN
  CALL ECAIN(ZVATRA(5))
ELSE
  CALL CAIN(ZVATRA(5))
ENDIF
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
    IF (LELAM) THEN
      CALL ECAIN(ZVATRA(5))
    ELSE
      CALL CAIN(ZVATRA(5))
    ENDIF

    LTRAJPS=.TRUE.
    LMPHYS=.FALSE.
    LSIMPH=.TRUE.
    NSTOP=ISTOP
    CALL SU2YOM
  ENDIF
ENDIF

CALL CNT3
IF (LELAM) THEN
  CALL ECAININ(ZVATRA(1))
ELSE
  CALL CAININ (ZVATRA(1))
ENDIF

!*       1.6   COMPUTATION OF THE PERTURBATION

ZVATRA(2)%LOCAL(:)=VAZX%LOCAL(:)

!*       1.7   COMPUTATION OF CNT3TL * PERT

IF (LELAM) THEN
  CALL ECAIN(ZVATRA(2))
ELSE
  CALL CAIN(ZVATRA(2))
ENDIF
N1HIS=0
CALL CNT3TL
N1HIS=1
IF (LELAM) THEN
  CALL ECAININ(ZVATRA(3))
ELSE
  CALL CAININ(ZVATRA(3))
ENDIF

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

  ZVATRA(4)%LOCAL(:)=ZVATRA(5)%LOCAL(:)+&
   &ZVATRA(2)%LOCAL(:)*10._JPRB**(-JLAMDA)

!*       2.2   COMPUTATION OF CNT3 ( STATE + PERT )

  IF (LELAM) THEN
    CALL ECAIN(ZVATRA(4))
  ELSE
    CALL CAIN(ZVATRA(4))
  ENDIF
  N1HIS=0

  IF (.NOT.LELAM .AND. LPHYLIN .AND. .NOT.((N2DINI == 1) .AND. LL2D)) THEN
    CALL SUGRIDF(LLFIRST,1,SPOR,LLINOR,LLSPOR)
  ENDIF 

  CALL CNT3
  N1HIS=1
  IF (LELAM) THEN
    CALL ECAININ(ZVATRA(6))
  ELSE
    CALL CAININ(ZVATRA(6))
  ENDIF

!*     2.3   COMPUTATION OF CNT3(STATE+PERT)-CNT3(STATE) /CNT3TL(PERT)


  ZVATRA(7)%LOCAL(:)=ZVATRA(6)%LOCAL(:)-ZVATRA(1)%LOCAL(:)

! *** The following code compiled incorrectly on the SGI:
! WHERE(ZVATRA(3)%LOCAL(:) /= _ZERO_)
!   ZVATRA(8)%LOCAL(:)=ZVATRA(7)%LOCAL(:)/&
!    &(ZVATRA(3)%LOCAL(:)*10._JPRB**(-JLAMDA))
! ELSEWHERE
!   ZVATRA(8)%LOCAL(:)=-5555555555._JPRB
! END WHERE
! *** ... so I replaced it by the following:  (C.T.)

  DO JJ=ZVATRA(3)%LOCAL_START,ZVATRA(3)%LOCAL_END
    IF (ZVATRA(3)%LOCAL(JJ) == _ZERO_) THEN
      ZVATRA(8)%LOCAL(JJ)=-5555555555._JPRB
    ELSE
      ZVATRA(8)%LOCAL(JJ)=ZVATRA(7)%LOCAL(JJ)/&
       &(ZVATRA(3)%LOCAL(JJ)*10._JPRB**(-JLAMDA))
    ENDIF
  ENDDO


!*       2.4   PRINT OF THE RESULTS

  DO JJ=1,8
    ZVATRA_ND(:,JJ)=ZVATRA(JJ)
  ENDDO

  WRITE(UNIT=NULOUT,FMT='('' TEST OF THE TANGENT LINEAR '')')
  WRITE(UNIT=NULOUT,FMT='('' LAMBDA =  '',I3)') -JLAMDA
  INMAS=NVADIM/50
  IPARA=NFLSUR*NSEFRE
  DO JNME=1,NVADIM,INMAS
    IF(JNME <= IPARA) THEN
      WRITE(UNIT=NULOUT,FMT='('' VORT.  I = '',I6,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= 2*IPARA) THEN
      WRITE(UNIT=NULOUT,FMT='('' DIVE.  I = '',I6,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= 3*IPARA) THEN
      WRITE(UNIT=NULOUT,FMT='('' TEMP.  I = '',I6,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= 4*IPARA) THEN
      WRITE(UNIT=NULOUT,FMT='('' HUMI.  I = '',I6,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= 5*IPARA .AND. LSPO3) THEN
      WRITE(UNIT=NULOUT,FMT='('' OZONE  I = '',I6,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= 5*IPARA .AND. LNHDYN) THEN
      WRITE(UNIT=NULOUT,FMT='('' PRES. DEP.  I = '',I6,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSEIF(JNME <= 6*IPARA .AND. LNHDYN) THEN
      WRITE(UNIT=NULOUT,FMT='('' VERT. DIV.  I = '',I6,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ELSE
      WRITE(UNIT=NULOUT,FMT='('' PRES.  I = '',I6,'' RAT = '',&
       &E22.16,2X,&
       &7(E11.5,1X))')&
       &JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),&
       &ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),&
       &ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),&
       &ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
    ENDIF
  ENDDO

ENDDO

DO JJ=1,8
  CALL DEALLOCATE_VECTOR(ZVATRA(JJ))
ENDDO

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE TESTLI
