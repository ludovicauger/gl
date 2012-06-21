SUBROUTINE NNMI3AD


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NCPEC    ,&
            &NCPEC2   ,NTMAX    ,NTPEC2
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
USE YOMLAP   , ONLY : NASM0    ,NSTREL
USE YOMDYN   , ONLY : TSTEP    ,TDT
USE YOMNMIA  , ONLY : NLEX     ,NITNMI   ,NVMODM   ,NVMOD    ,&
            &NVMODPP  ,LRPIMP   ,LSPNDG   ,LRSPSL   ,LEULNMI
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NSTART   ,LSLAG    ,LTWOTL
USE YOMCT1   , ONLY : N1SDI
USE YOMCT3   , ONLY : NSTEP
USE YOMMP    , ONLY : MYSETW   ,NPROCM   ,NUMVMO   ,NPSP
USE YOMSP    , ONLY : SP5A3, SP5A2
USE YOMVAR   , ONLY : LTRREF
USE TRAJECTORY, ONLY: LTRAJGP, GET_TRAJ_SPEC

#ifdef DOC

!**** *NNMI3AD* - NON-LINEAR NORMAL MODE INITIALIZATION FOR 3-D P.E.M.
!                 ADJOINT.

!     PURPOSE.   TO PERFORM THE NON-LINEAR NORMAL MODE INITIALIZATION
!     --------   FOR A 3-D P. E. MODEL.( ADJOINT ).

!**   INTERFACE.
!     ----------
!        *CALL* *NNMI3AD

!        EXPLICIT ARGUMENTS :  NONE
!        --------------------

!        IMPLICIT ARGUMENTS :  THE SPECTRAL ARRAYS OF THE MODEL
!        --------------------

!     METHOD.   THE TENDENCIES ARE COMPUTED BY AN APPROPIATE CALL TO STEPO.
!     -------   THE TENDENCIES ARE THEN CHANGED INTO NORMAL MODE SPACE
!               AND PROJECTED ONTO THE GRAVITY MODES DIVIDED BY THE
!               FREQUENCIES. WE GO BACK INTO SPECTRAL SPACE AND DEDUCT THE
!               PROJECTED FIELDS FROM THE STATE VARIABLES. THE PROCESS IS
!               REPEATED NITNMI TIMES.

!     EXTERNALS.  STEPOAD  - COMPUTE THE TENDENCIES
!     ----------  MO3DPRJAD- PROJECT ON MODES
!                 SPNORM   - COMPUTE NORMS IN SPECTRAL SPACE FOR ALL LEVELS
!                 MVTENDAD - COPYING TENDENCIES TO ARGUMENTS OF MO3DPRJ
!                 SUALLTT  - ALLOCATE SPACE FOR SPECTRAL TENDENCIES
!                 SUUNLTT  - DESALLOCATE SPACE FOR SPECTRAL TENDENCIES
!                 RDPINMI  - READ HELP ARRAYS FOR IMPLICIT NMI
!                 USER_CLOCK- timing

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Jean-Noel THEPAUT *METEO FRANCE EERM/CRMD*
!        - BASED ON THE ROUTINE NNMI2A WRITTEN BY
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-03-15
!        D. GIARD : 92-11-09 : additionnal NNMI step to test convergence
!        D. GIARD : 92-11-26 : LRSPSL to restore Ps, final form
!        D. GIARD : 93-04-05 : NNMI with stretching, NTMAX
!        D. GIARD : 93-05-24 : cleaning
!        J.N. Thepaut   : 94-02-21 : tidying up of initialization of ps
!        L. Isaksen : 95-06-06 : Reordering of spectral arrays
!        M.Hamrud   : 95-10-30 : Changed CLCONF def.
!        D.Dent     : 97-10-03 : Changed SECOND to USER_CLOCK
!        C.Temperton: 98-04-06 : Correction of (benign?) bug  
!        C.Temperton: 01-01-24 : Add LEULNMI to adjoint code  
!	 G. Desroziers : 02-09-16 also treat Aladin mean wind trajectory
!***************************************************************************
#endif

IMPLICIT NONE

!     DUMMY REAL
REAL_B :: ZDUM(1,1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, IMODE, IMODES, ISPACE, J, JITER, JK

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLRSPSL, LLSLAGX, LLTWOTLX

!     LOCAL REAL SCALARS
REAL_B :: ZT1, ZT2


INTERFACE
#include "user_clock.h"
END INTERFACE

!*******************************************************
!**  ARRAYS ON THE T"NSMAX" OF THE TRANSFORMED SPHERE **
!*******************************************************
REAL_B :: ZVOR(NFLEVL,NSPEC2),ZDIV(NFLEVL,NSPEC2),ZT(NFLEVL,NSPEC2)
REAL_B :: ZSP(NSPEC2),ZQ(NFLEVL,NSPEC2)
!*******************************************************
!**  ARRAYS ON THE T"NTMAX" OF THE TRANSFORMED SPHERE **
!*******************************************************
REAL_B :: ZVORDI(NFLEVL,NTPEC2),ZDIVDI(NFLEVL,NTPEC2)
REAL_B :: ZTDI(NFLEVL,NTPEC2),ZSPDI(NTPEC2)
!***********************************************************
!**  ARRAYS ON THE T"NCMAX" OF THE REAL GEOGRAPHIC SPHERE **
!***********************************************************
REAL_B :: ZC(NCPEC2,NVMODM),ZDIAG(NCPEC2,NVMODM)
REAL_B :: ZFP(NCPEC),ZFQ(NCPEC),ZB(NCPEC2),ZLOW(NCPEC2),ZUP(NCPEC2)

CHARACTER*9 CLCONF,CLCONA
CHARACTER*39 CLMARK,CLTIME
CHARACTER*10 CLTIMEOD

!     ------------------------------------------------------------------

!*       0.    PREAMBLE.
!              ---------

!*       0.1   SET UP CONFIGURATION FOR STEPO AND STEPOAD.

CLCONA(1:9)='0AAE00A?0'
IF (NTMAX == NSMAX) THEN
  CLCONA(8:8)='A'
ELSE
  CLCONA(8:8)='T'
ENDIF

!*    0.2    DIAGNOSTICS.

WRITE(NULOUT,'('' NON LINEAR 3-D NORMAL MODE INITIALIZATION'')')
IF (LRPIMP) THEN
  IF (NLEX == 0) THEN
    WRITE(NULOUT,'('' PURE IMPLICIT SCHEME  '')')
  ELSE
    WRITE(NULOUT,'('' MIXED (EXPL.-IMPL.) SCHEME  '')')
  ENDIF
ELSE
  WRITE(NULOUT,'('' PURE EXPLICIT SCHEME  '')')
ENDIF
IF (N1SDI == 1.AND.LSPNDG) THEN
  WRITE(NULOUT,'('' SPECTRUM DIAGNOSTICS BEFORE NMI ITERATIONS'')')
  CALL SPNORM(0)
ENDIF

!*    0.3    READ OF HELP ARRAYS FOR IMPLICIT NMI SCHEME

IF (LRPIMP) THEN
  IMODES = NVMOD
  CALL RDPINMI(IMODES,ZFP,ZFQ,ZB,ZLOW,ZUP,ZC,ZDIAG)
ENDIF

!*    0.4    SET LOCAL VARIABLES TO ZERO.

ZVOR(:,:)= _ZERO_
ZDIV(:,:)= _ZERO_
ZT  (:,:)= _ZERO_
ZQ  (:,:)= _ZERO_
IF (NPSP == 1) ZSP(:) = _ZERO_

ZVORDI(:,:)= _ZERO_
ZDIVDI(:,:)= _ZERO_
ZTDI  (:,:)= _ZERO_
IF (NPSP == 1) ZSPDI(:)= _ZERO_

!*    0.5    RESET SEMI-LAGRANGIAN SWITCH.

! Convert to Eulerian model for computation of tendencies,
! having first saved the value of the semi-Lagrangian switch.

IF (LEULNMI) THEN
  LLSLAGX  = LSLAG
  LSLAG  = .FALSE.
  LLTWOTLX = LTWOTL
  LTWOTL = .FALSE.
ENDIF

!     ------------------------------------------------------------------
!     *******************************
!     ** MAIN LOOP OVER ITERATIONS **
!     *******************************

ITERATION_LOOP: DO JITER=NITNMI,1,-1

  CALL USER_CLOCK(PTOTAL_CP=ZT1)

!       If LLRSPSL=.TRUE., Ps is not updated
!       LLRSPSL must be .FALSE. at the last iteration

  LLRSPSL=LRSPSL
  IF (JITER == NITNMI) LLRSPSL=.FALSE.

!     ------------------------------------------------------------------

!*       5.    COMPUTE TRAJECTORY.

  NSTEP=NSTART-NITNMI-1+JITER
  CALL UPDTIM(0,_ONE_,_ONE_,.FALSE.)

  IF (.NOT.LTRAJGP) THEN
    IF (LTRREF) THEN
      CLCONF(1:9) = 'BE0000000'
    ELSE
      CALL GSTATS(15,0)
      CALL get_traj_spec(SP5A3,SP5A2,ZDUM,nstep)
      CALL GSTATS(15,1)
      CLCONF(1:9)='0E0000000'
    ENDIF
    CALL STEPO(CLCONF)
  ENDIF

!     ------------------------------------------------------------------

!*       4.    UPDATE STATE VARIABLES.
!              -----------------------

  IF (MYSETW == NPROCM(0)) THEN
    SPVOR(1:NFLEVL,NASM0(0))= _ZERO_
    SPDIV(1:NFLEVL,NASM0(0))= _ZERO_
  ENDIF

  IF (NSMAX < NTMAX) THEN
    IF (NPSP == 1) THEN
      IF (LLRSPSL) THEN
        ZSP(:) = ZSP(:) + SPSP(:)
      ELSE
        DO J=1,NSPEC2
          I= NSTREL(J)
          ZSP(J)  = ZSP(J)   + SPSP(J)
          ZSPDI(I)= ZSPDI(I) - SPSP(J)
        ENDDO
      ENDIF
    ENDIF
    DO JK=1,NFLEVL
      DO J=1,NSPEC2
        I= NSTREL(J)
        ZVOR(JK,J)= ZVOR(JK,J) + SPVOR(JK,J)
        ZDIV(JK,J)= ZDIV(JK,J) + SPDIV(JK,J)
        ZT  (JK,J)= ZT  (JK,J) + SPT  (JK,J)
        ZQ  (JK,J)= ZQ  (JK,J) + SPQ  (JK,J)
        ZVORDI(JK,I)= ZVORDI(JK,I) - SPVOR(JK,J)
        ZDIVDI(JK,I)= ZDIVDI(JK,I) - SPDIV(JK,J)
        ZTDI  (JK,I)= ZTDI  (JK,I) - SPT  (JK,J)
      ENDDO
    ENDDO

  ELSE
    IF (NPSP == 1) THEN
      IF (LLRSPSL) THEN
        ZSP(:) = ZSP(:) + SPSP(:)
      ELSE
        ZSP(:)  = ZSP(:)   + SPSP(:)
        ZSPDI(:)= ZSPDI(:) - SPSP(:)
      ENDIF
    ENDIF
    ZVOR(1:NFLEVL,:)= ZVOR(1:NFLEVL,:) + SPVOR(1:NFLEVL,:)
    ZDIV(1:NFLEVL,:)= ZDIV(1:NFLEVL,:) + SPDIV(1:NFLEVL,:)
    ZT  (1:NFLEVL,:)= ZT  (1:NFLEVL,:) + SPT  (1:NFLEVL,:)
    ZQ  (1:NFLEVL,:)= ZQ  (1:NFLEVL,:) + SPQ  (1:NFLEVL,:)
    ZVORDI(1:NFLEVL,:)= ZVORDI(1:NFLEVL,:) - SPVOR(1:NFLEVL,:)
    ZDIVDI(1:NFLEVL,:)= ZDIVDI(1:NFLEVL,:) - SPDIV(1:NFLEVL,:)
    ZTDI  (1:NFLEVL,:)= ZTDI  (1:NFLEVL,:) - SPT  (1:NFLEVL,:)
  ENDIF
  SPSP(:) = _ZERO_
  SPVOR(1:NFLEVL,:)= _ZERO_
  SPDIV(1:NFLEVL,:)= _ZERO_
  SPT  (1:NFLEVL,:)= _ZERO_
  SPQ  (1:NFLEVL,:)= _ZERO_

!     ------------------------------------------------------------------

!*       3.    PROJECT TENDENCIES ON GRAVITY MODES.
!              -------------------------------------

! IMODE=3: projection on grav. waves and division by freq.
! ISPACE=1: working space = spectral space

  IMODE=3
  ISPACE=1
  CALL MO3DPRJAD(IMODE,ISPACE,NVMOD,NVMODPP,NUMVMO,ZVORDI,ZDIVDI,&
   &ZTDI,ZSPDI,ZC,ZB,ZUP,ZDIAG,ZLOW,ZFQ,ZFP)

!     ------------------------------------------------------------------

!*       2.    COMPUTE TENDENCIES.
!              -------------------

  IF (NTMAX == NSMAX) THEN
    IF (NPSP == 1) THEN
      SPSP(:) = SPSP(:) + ZSPDI(:)
      ZSPDI(:)= _ZERO_
    ENDIF
    SPVOR(1:NFLEVL,:)= SPVOR(1:NFLEVL,:) + ZVORDI(1:NFLEVL,:)
    SPDIV(1:NFLEVL,:)= SPDIV(1:NFLEVL,:) + ZDIVDI(1:NFLEVL,:)
    SPT  (1:NFLEVL,:)= SPT  (1:NFLEVL,:) + ZTDI  (1:NFLEVL,:)
    ZVORDI(1:NFLEVL,:)= _ZERO_
    ZDIVDI(1:NFLEVL,:)= _ZERO_
    ZTDI  (1:NFLEVL,:)= _ZERO_

    IF (MYSETW == NPROCM(0)) THEN
      SPVOR(1:NFLEVL,NASM0(0))= _ZERO_
      SPDIV(1:NFLEVL,NASM0(0))= _ZERO_
    ENDIF
  ELSE
    CALL SUALLTT
    CALL MVTENDAD(ZVORDI,ZDIVDI,ZTDI,ZSPDI)
  ENDIF

  CALL STEPOAD(CLCONA)
  IF (NTMAX /= NSMAX) CALL SUUNLTT

!     ------------------------------------------------------------------

!*       1.    SAVE STATE VARIBLES.
!              ---------

  IF (NPSP == 1) THEN
    SPSP(:)= SPSP(:)+ZSP(:)
    ZSP(:) = _ZERO_
  ENDIF
  SPVOR(1:NFLEVL,:)= SPVOR(1:NFLEVL,:) +ZVOR(1:NFLEVL,:)
  SPDIV(1:NFLEVL,:)= SPDIV(1:NFLEVL,:) +ZDIV(1:NFLEVL,:)
  SPT  (1:NFLEVL,:)= SPT  (1:NFLEVL,:) +ZT  (1:NFLEVL,:)
  SPQ  (1:NFLEVL,:)= SPQ  (1:NFLEVL,:) +ZQ  (1:NFLEVL,:)
  ZVOR(1:NFLEVL,:)= _ZERO_
  ZDIV(1:NFLEVL,:)= _ZERO_
  ZT  (1:NFLEVL,:)= _ZERO_
  ZQ  (1:NFLEVL,:)= _ZERO_

  IF (MYSETW == NPROCM(0)) THEN
    SPVOR(1:NFLEVL,NASM0(0))= _ZERO_
    SPDIV(1:NFLEVL,NASM0(0))= _ZERO_
  ENDIF

  WRITE(NULOUT,'('' NON-LINEAR NMI (ADJ), ITERATION='',I2)') JITER
  IF (N1SDI == 1.AND.LSPNDG) THEN
    WRITE(NULOUT,FMT=&
     &'('' SPECTRUM DIAGNOSTICS AFTER'',I2,'' NMI ITERATION(S)'')')&
     &JITER
    CALL SPNORM(0)
  ENDIF
  CALL USER_CLOCK(PTOTAL_CP=ZT2)
  CALL DATE_AND_TIME(TIME=CLTIMEOD)
  WRITE (UNIT=CLTIME,FMT=997)&
   &CLTIMEOD(1:2),CLTIMEOD(3:4),CLTIMEOD(5:6),ZT2-ZT1
  WRITE (UNIT=CLMARK,FMT=998) JITER,NITNMI
  WRITE(NULOUT,*) CLTIME
  WRITE(NULOUT,*) CLMARK

!     ** END OF MAIN LOOP OVER ITERATIONS **

ENDDO ITERATION_LOOP

CALL UPDTIM(0,TDT,TSTEP,.FALSE.)

!*    5.1   RESET SEMI-LAGRANGIAN SWITCH.

IF (LEULNMI) THEN
  LSLAG  = LLSLAGX
  LTWOTL = LLTWOTLX
ENDIF

997 FORMAT (1X,A,'':'',A,'':'',A,1X,F11.5,' CPU S IN ITERATION')
998 FORMAT (' INITIAL. , 3D NNMI : ITERATION ',I2,' / ',I2)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE NNMI3AD
