      SUBROUTINE NNMI2(KTYPE)


      USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NCMAX    ,NCPEC    ,
     &            NCPEC2   ,NTMAX    ,NTPEC2   ,NUMCP    ,NUMTP
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPSP
      USE YOMLAP   , ONLY : NASM0    ,NACM0    ,NATM0    ,NCVALUE  ,
     &            NTVALUE  ,NSTREL   ,MYMS     ,RCAPDI   ,RCAPIN   ,
     &            RTAPDI   ,RTAPIN
      USE YOMDYN   , ONLY : TSTEP    ,TDT
      USE YOMNMIA  , ONLY : NLEX     ,NITNMI   ,NVMOD    ,NVMODPP  ,
     &            LNMI     ,LTIDEDG  ,LRPIMP   ,LTRANS   ,LSPNDG   ,
     &            LRGENE   ,LEULNMI
      USE YOMLUN   , ONLY : NULOUT   ,NULDILA  ,NULCONT  ,NULROTC
      USE YOMGEM   , ONLY : NSTTYP   ,RLOCEN
      USE YOMCT0   , ONLY : NCONF    ,NSTART   ,NPROC    ,LSLAG    ,
     &            LMESSP   ,LTWOTL
      USE YOMCT1   , ONLY : N1SDI
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMLFI   , ONLY : LOPDIL   ,LOPROT
      USE YOMMUL   , ONLY : N
      USE YOMMP    , ONLY : MYPROC   ,NUMVMO

#ifdef DOC

!**** *NNMI2* - Linear or non-linear 2D normal mode initialization for S.W.M.

!     Purpose.   To perform the linear or non-linear normal mode
!     --------   initialisation for a shallow water model.

!**   Interface.
!     ----------
!        *CALL* *NNMI2(KTYPE)

!        Explicit arguments :  KTYPE=1 : a 2D linear NMI is required
!        --------------------           (one step with only MOPRJ(..,KMO=1,..))
!                              KTYPE=2 : a 2D non-linear NMI is required
!                                       (NITNMI step of NNMI sheme)

!        Implicit arguments :  The spectral arrays of the model (YOMSP)
!        --------------------  SIVP(1)=REFGEO                   (YOMDYN)
!                              NAxM0,RxAPDI,RxAPIN,....,        (YOMLAP)


!     Method.   The tendencies are computed by an appropiate call to STEPO.
!     -------   The tendencies are then changed into normal mode space
!               and projected onto the gravity modes divided by the
!               frequencies. We go back into spectral space and deduct the
!               projected fields from the state variables.

!     Externals.  STEPO  - compute the tendencies
!     ----------  MOPRJM - project on gravity modes
!                 TRAGEO - transformation between the two spheres
!                          (real to transformed, or reverse path)
!                 SPNORM - compute norms in spectral space (one level)
!                 MVTEND - COPYING TENDENCIES TO ARGUMENTS OF MO3DPRJ
!                 SUALLTT- ALLOCATE SPACE FOR SPECTRAL TENDENCIES
!                 SUUNLTT- DESALLOCATE SPACE FOR SPECTRAL TENDENCIES
!                 RDPINMI- READ HELP ARRAYS FOR IMPLICIT NMI
!                 USER_CLOCK- timing

! (Subroutines TRAGEO and MOPRJ are 3D routines which are used in this part
!  as degenerated 2D subroutines, provided REFGEO is put in SIVP(1) in the
!  comdeck YOMDYN. This is done in SUDYN.)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 88-05-25
!        P. MARQUET : 91-07-07 : SCMPRJ --> MOPRJ, and the new option KTYPE.
!        D. GIARD   : 92-09-03 : calls to REMARK2
!        D. GIARD   : 93-04-05 : NNMI with stretching (see NNMI3, MO3DPRJ)
!        D. GIARD   : 93-04-08 : ISPORTS=NSTTYP-1
!        D. GIARD   : 94-03-01 : semi-lag. with LEULNMI
!        D. GIARD   : 94-11-24 : previous opening of matrixes or not
!        M.Hamrud/L.Isaksen : 94-12-19 : new interface to MOPRJ
!        L.Isaksen  : 95-06-06 : Reordering of spectral arrays
!        D. Giard   : 95-09-06 : corrections
!        M.Hamrud   : 95-10-30 : Changed CLCONF def.
!        D.Dent     : 97-10-03 : Changed SECOND to USER_CLOCK
!        L.Isaksen  : 98-01-19 : Bugfix
!***************************************************************************
#endif
      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

!*******************************************************
!**  ARRAYS ON THE T"NSMAX" OF THE TRANSFORMED SPHERE **
!*******************************************************
      REAL ZVOR(1,NSPEC2),ZDIV(1,NSPEC2),ZSP(NSPEC2)
!*******************************************************
!**  ARRAYS ON THE T"NTMAX" OF THE TRANSFORMED SPHERE **
!*******************************************************
      REAL ZVORDI(1,NTPEC2),ZDIVDI(1,NTPEC2),ZSPDI(NTPEC2)
      REAL ZVDTT(NTPEC2,1,3)
!***********************************************************
!**  ARRAYS ON THE T"NCMAX" OF THE REAL GEOGRAPHIC SPHERE **
!***********************************************************
      REAL ZVDTR(NCPEC2,1,3)
      REAL ZC(NCPEC2),ZDIAG(NCPEC2),ZFP(NCPEC),ZFQ(NCPEC)
      REAL ZB(NCPEC2),ZLOW(NCPEC2),ZUP(NCPEC2)
      REAL ZENER(1),ZENERS(NUMCP)

      CHARACTER*9 CLCONF
      CHARACTER*39 CLMARK,CLTIME
      CHARACTER*10 CLTIMEOD

!     ------------------------------------------------------------------

!*    0.    PREAMBLE.
!           ---------
      IOMASTER=MIN(NPROC,1)
      LLPRINT=MYPROC.EQ.IOMASTER

!*      0.0    SET VERTICAL MODE INDEX
      IK= 1

!*      0.1    WRITE THE KIND OF JOB REQUESTED

      IF (LLPRINT) THEN
        IF (KTYPE.EQ.1) THEN
          WRITE(NULOUT,'(/,'' LINEAR 2D NORMAL MODE INITIALIZATION'')')
        ELSEIF (KTYPE.EQ.2) THEN
          WRITE(NULOUT,
     &          '(/,'' NONLINEAR 2D NORMAL MODE INITIALIZATION'')')
        ELSE
          WRITE(NULOUT,'('' KTYPE MUST BE 1 OR 2.  KTYPE ='',I5)') KTYPE
          CALL ABOR1(' WRONG VALUE FOR KTYPE IN NNMI2 ')
        ENDIF
        IF (LRPIMP) THEN
          IF (NLEX.EQ.0) THEN
            WRITE(NULOUT,'('' PURE IMPLICIT SCHEME  '')')
          ELSE
            WRITE(NULOUT,'('' MIXED (EXPL.-IMPL.) SCHEME  '')')
          ENDIF
        ELSE
          WRITE(NULOUT,'('' PURE EXPLICIT SCHEME  '')')
        ENDIF
      ENDIF

!*      0.2   SET UP CONFIGURATION FOR STEPO

      IF (KTYPE.EQ.2) THEN
! Compute the tendencies with CLCONF(4:4)='E' (see CPG) :
! - an adiabatic time step of 1 second for dynamics (ZDT =1)
! - variables at T+DT are all set up to 0 at the begining of CPG (due to ZTE=0),
! therefore CPG computes the tendencies (increments with a time step of 1s)
        CLCONF(1:9)='?AAE00A?0'
        ICONF=NCONF/100
        IF(ICONF.EQ.1.OR.ICONF.EQ.3.OR.ICONF.EQ.4.OR.
     &    ICONF.EQ.5.OR.ICONF.EQ.6) THEN
          CLCONF(1:1)='T'
        ELSE
          CLCONF(1:1)='0'
        ENDIF
        IF (NTMAX.EQ.NSMAX) THEN
          CLCONF(8:8)='A'
        ELSE
          CLCONF(8:8)='T'
        ENDIF
        IF (LEULNMI) THEN
          LLSLAGX= LSLAG
          LSLAG= .FALSE.
          LLTWOTLX= LTWOTL
          LTWOTL= .FALSE.
        ENDIF
      ENDIF

!*      0.3    SPECTRAL DIAGNOSTICS

      IF ((N1SDI.EQ.1) .AND. LSPNDG) THEN
        IF (KTYPE.EQ.1) THEN
          WRITE(NULOUT,'('' SPECTRUM BEFORE LINEAR NMI'')')
        ELSEIF (KTYPE.EQ.2) THEN
          WRITE(NULOUT,'('' SPECTRUM BEFORE NNMI ITERATION'')')
        ENDIF
        CALL SPNORM(0)
      ENDIF

!*      0.4    READ OF HELP ARRAYS FOR IMPLICIT NMI SCHEME

      IF (LRPIMP) THEN
        IMODES= 1
        CALL RDPINMI(IMODES,ZFP,ZFQ,ZB,ZLOW,ZUP,ZC,ZDIAG)
      ENDIF

!*      0.5    INITIALIZE LOGICAL SWITCH FOR HORIZONTAL TRANSFORMATIONS
!                       BETWEEN THE TWO SPHERES

! NMI is required on the transformed sphere if LTRANS=.TRUE.
! The subroutine TRAGEO is likely to be used if LLTRAGEO=.TRUE.
      LLTRAGEO = (NSMAX.NE.NCMAX) .OR. (NSTTYP.NE.1)

!*      0.6    INITIALIZE THE REAL NUMBER OF ITERATIONS

      IF (KTYPE.EQ.1) ITERMAX= 1
      IF (KTYPE.EQ.2) ITERMAX= NITNMI

!     ------------------------------------------------------------------

!     *******************************
!     ** MAIN LOOP OVER ITERATIONS **
!     **                           **

      ITERATION_LOOP: DO JITER=1,ITERMAX

!     ------------------------------------------------------------------

!*    1.    GOTO THE CORRECT SPHERE.
!           ------------------------

        IF (KTYPE.EQ.2) THEN
          CALL USER_CLOCK(PTOTAL_CP=ZT1)

!*        1.1   SAVE STATE VARIABLES. (SPxx --> Zxx)

          SPVOR(IK,NASM0(0))= 0.
          SPDIV(IK,NASM0(0))= 0.
          DO J=1,NSPEC2
            ZVOR(IK,J)= SPVOR(IK,J)
            ZDIV(IK,J)= SPDIV(IK,J)
            ZSP (J)   = SPSP (J)
          ENDDO

!*        1.2   COMPUTE TENDENCIES.

          NSTEP= NSTART-ITERMAX-1+JITER
          NSPLI= 1
          CALL UPDTIM(0,1.,1.,.FALSE.)
          IF (NTMAX.GT.NSMAX) CALL SUALLTT
          CALL STEPO(CLCONF)

!*        1.3   COPY TENDENCIES (non-linear NMI). (SPxx --> ZxxDI)

          IF (NTMAX.EQ.NSMAX) THEN
            SPVOR(IK,NASM0(0))= 0.
            SPDIV(IK,NASM0(0))= 0.
            DO J=1,NSPEC2
              ZVORDI(IK,J)= SPVOR(IK,J)
              ZDIVDI(IK,J)= SPDIV(IK,J)
              ZSPDI (J)   = SPSP (J)
            ENDDO
          ELSE
            CALL MVTEND(ZVORDI,ZDIVDI,ZSPDI,ZSPDI)
            CALL SUUNLTT
          ENDIF

        ENDIF

!*      1.4   COPY STATE VARIABLES (linear NMI). (SPxx --> ZxxDI)

        IF (KTYPE.EQ.1) THEN
          IF (NTMAX.GT.NSMAX) THEN
            DO J=1,NTPEC2
              ZVORDI(IK,:)= 0.
              ZDIVDI(IK,:)= 0.
              ZSPDI (:)   = 0.
            ENDDO
            DO J=1,NSPEC2
              I= NSTREL(J)
              ZVORDI(IK,I)= SPVOR(IK,J)
              ZDIVDI(IK,I)= SPDIV(IK,J)
              ZSPDI (I)   = SPSP (J)
            ENDDO
          ELSE
            ZVORDI(IK,:)= SPVOR(IK,:)
            ZDIVDI(IK,:)= SPDIV(IK,:)
            ZSPDI (:)   = SPSP (:)
          ENDIF
        ENDIF

!*      1.5   TRANSFORM OF VARIABLES (KTYPE=1) OR TENDENCIES (KTYPE=2),
!*            ON THE CURRENT SPHERE: ZxxDI --> ZVDTR 

        IF (LTRANS .OR. .NOT.LLTRAGEO) THEN
! We are on on the real geographic sphere (NSMAX=NTMAX=NCMAX) or
! we want to remain on the transformed sphere (NTMAX=NCMAX>NSMAX)
          DO J=1,NTPEC2
            ZVDTR(J,IK,1)= ZVORDI(IK,J)
            ZVDTR(J,IK,2)= ZDIVDI(IK,J)
            ZVDTR(J,IK,3)= ZSPDI (J)
          ENDDO

!*      1.6   FROM "TRANSFORMED" TO "GEOGRAPHIC" SPHERE:
!*            ZxxDI --> ZVDTT --> ZVDTR

        ELSE

! Goto the real geographic sphere : ZxxDI --> ZVDTT --> ZVDTR

          WRITE(NULOUT,'('' GOTO THE REAL GEOGRAPHIC SPHERE :'' )')

! Vorticity and divergence (transformed sphere) are first transformed into
! stream function and velocity potential : ZxxDI --> ZVDTT
          WRITE(NULOUT,'(''   COMPUTE STREAM FUNCTION AND VELOCITY'',
     &                   '' POTENTIAL ON THE TRANSFORMED SPHERE'' )')
          DO J=1,NTPEC2
            ZVDTT(J,IK,1)= RTAPIN(NTVALUE(J))* ZVORDI(IK,J)
            ZVDTT(J,IK,2)= RTAPIN(NTVALUE(J))* ZDIVDI(IK,J)
            ZVDTT(J,IK,3)=                     ZSPDI (J)
          ENDDO

! Goto the real geographic sphere : ZVDTT --> ZVDTR

          IFIELD  = 3
          IFLDSUR = 3
          ISPORTS = NSTTYP-1
          ITYPFLD = 2
          IDIRTR  = 1
          WRITE(NULOUT,'(''   CALL TO TRAGEO, IDIR = +1 '' )')

          CALL TRAGEO(NULROTC,LOPROT,NULDILA,LOPDIL,NULOUT,LMESSP,
     &                IFIELD,IFLDSUR,NTMAX,NATM0,NTPEC2,NUMTP,NCMAX,
     &                NACM0,NCPEC2,NUMCP,MYMS,ISPORTS,ITYPFLD,IDIRTR,
     &                RLOCEN,0.,ZVDTT,ZVDTR)

! Vorticity and divergence on the real sphere are obtained using the
! stream function and the velocity potential : ZVDTR --> ZVDTR

          WRITE(NULOUT,'(''   COMPUTE VORTICITY AND DIVERGENCE'',
     &                   '' ON THE REAL SPHERE'' )')
          DO J=1,NCPEC2
            ZVDTR(J,IK,1)= RCAPDI(NCVALUE(J))* ZVDTR(J,IK,1)
            ZVDTR(J,IK,2)= RCAPDI(NCVALUE(J))* ZVDTR(J,IK,2)
          ENDDO

        ENDIF

!     ------------------------------------------------------------------

!*    2.    PROJECT TENDENCIES OR STATE VARIABLES (ZVDTR(..,1 to 3))
!*          ONTO REQUESTED MODES (ACCORDING TO KTYPE).
!*          (we are on the correct sphere with a truncation NCMAX)
!           -------------------------------------------------------


!*      2.1   DIAGNOSTICS : IF LRGENE (ENERGY OF GRAVITY MODE TENDENCIES)

        IF (LRGENE) THEN
          IF (LLPRINT) THEN
            WRITE(NULOUT,'(
     &          '' ***** COMPUTE THE ENERGY IN GRAVITY MODES *****'')')
            IF (KTYPE.EQ.1) WRITE(NULOUT,'(14X,''(STATE VARIABLES)'')')
            IF (KTYPE.EQ.2) WRITE(NULOUT,'(14X,''  (TENDENCIES)'')')
          ENDIF

          N = -1
          IFLAG = 1
          ISPACE = 1
          LTIDEDG = .FALSE.
          ZENER(IK)= 0.
          ZENERS(:)= 0.
          CALL MOPRJM(ZVDTR,ZC,ZB,ZUP,ZDIAG,ZLOW,ZFQ,ZFP,ZENERS,
     &                NVMOD,NVMODPP,2,ISPACE,IFLAG)

!   Gather vertical mode energy in a reproducible manner

          CALL VMODEENERGY(IOMASTER,NVMOD,NVMODPP,NCMAX,NUMCP,
     &                     NUMVMO,ZENERS,ZENER)

        ENDIF

!*      2.2   PROJECT TENDENCIES ONTO ROSSBY SUBSPACE (KTYPE=1).
!*            COMPUTE THE MACHENHAUER INCREMENTS      (KTYPE=2).

        IF (KTYPE.EQ.2) THEN
          IMO = 3
          IF (LLPRINT) WRITE(NULOUT,
     &          '('' *****   COMPUTE NNMI INCREMENTS    *****'')')
        ELSEIF (KTYPE.EQ.1) THEN
          IMO = 1
          IF (LLPRINT) WRITE(NULOUT,
     &          '('' ***** PROJECTION ONTO ROSSBY MODES *****'')')
        ENDIF

        N = -1
        IFLAG = 2
        ISPACE = 1
        LTIDEDG = .FALSE.
        CALL MOPRJM(ZVDTR,ZC,ZB,ZUP,ZDIAG,ZLOW,ZFQ,ZFP,ZENERS,
     &              NVMOD,NVMODPP,IMO,ISPACE,IFLAG)

!     ------------------------------------------------------------------

!*    3.    COME BACK TO THE CORRECT SPHERE.
!           --------------------------------

!*      3.1   TRANSFORM OF VARIABLES (KTYPE=1) OR INCREMENTS (KTYPE=2),
!*            ON THE CURRENT SPHERE: ZVDTR --> ZxxDI 

        IF (LTRANS .OR. .NOT.LLTRAGEO) THEN

! We remain on the real geographic or on the transformed sphere

          DO J=1,NTPEC2
            ZVORDI(IK,J)= ZVDTR(J,IK,1)
            ZDIVDI(IK,J)= ZVDTR(J,IK,2)
            ZSPDI (J)   = ZVDTR(J,IK,3)
          ENDDO

!*      3.2   FROM "GEOGRAPHIC" TO "TRANSFORMED" SPHERE:
!*            ZVDTR --> ZVDTT --> ZxxDI

        ELSE

! Goto the transformed sphere : ZVDTR --> ZVDTT --> ZxxDI

          WRITE(NULOUT,'('' COME BACK TO THE TRANSFORMED SPHERE :'' )')

! Vorticity and divergence on the real sphere are transformed into
! stream function and velocity potential : ZVDTR --> ZVDTR

          WRITE(NULOUT,'(''   COMPUTE STREAM FUNCTION AND VELOCITY'',
     &                   '' POTENTIAL ON THE REAL SPHERE'' )')
          DO J=1,NCPEC2
            ZVDTR(J,IK,1)= RCAPIN(NCVALUE(J))* ZVDTR(J,IK,1)
            ZVDTR(J,IK,2)= RCAPIN(NCVALUE(J))* ZVDTR(J,IK,2)
          ENDDO

! Goto the transformed sphere : ZVDTR --> ZVDTT

          WRITE(NULOUT,'(''   CALL TO TRAGEO, DIR = -1 '' )')
          IDIRTR = -1
          CALL TRAGEO(NULROTC,LOPROT,NULCONT,LOPDIL,NULOUT,LMESSP,
     &                IFIELD,IFLDSUR,NTMAX,NATM0,NTPEC2,NUMTP,NCMAX,
     &                NACM0,NCPEC2,NUMCP,MYMS,ISPORTS,ITYPFLD,IDIRTR,
     &                RLOCEN,0.,ZVDTT,ZVDTR)

! Vorticity and divergence (transformed sphere) are obtained using the
! stream function and the velocity potential :  ZVDTT --> ZxxDI

          WRITE(NULOUT,'(''   COMPUTE VORTICITY AND DIVERGENCE'',
     &                   '' ON THE TRANSFORMED SPHERE'' )')
          DO J=1,NTPEC2
            ZVORDI(IK,J)= RTAPDI(NTVALUE(J))* ZVDTT(J,IK,1)
            ZDIVDI(IK,J)= RTAPDI(NTVALUE(J))* ZVDTT(J,IK,2)
            ZSPDI (J)   =                     ZVDTT(J,IK,3)
          ENDDO

        ENDIF

!     ------------------------------------------------------------------

!*    4.    UPDATE STATE VARIABLES.
!           -----------------------

!*      4.1   STATE VARIABLES ARE UPTATED WITH THE NNMI INCREMENTS:
!*            Zxx - ZxxDI --> SPxx

        IF (KTYPE.EQ.2) THEN
          IF (NSMAX.LT.NTMAX) THEN
            DO J=1,NSPEC2
              I= NSTREL(J)
              SPVOR(IK,J)= ZVOR(IK,J) - ZVORDI(IK,I)
              SPDIV(IK,J)= ZDIV(IK,J) - ZDIVDI(IK,I)
              SPSP (J)   = ZSP (J)    - ZSPDI (I)
            ENDDO
          ELSE
            SPVOR(IK,:)= ZVOR(IK,:) - ZVORDI(IK,:)
            SPDIV(IK,:)= ZDIV(IK,:) - ZDIVDI(IK,:)
            SPSP (:)   = ZSP (:)    - ZSPDI (:)
          ENDIF
        ENDIF

!*      4.2   STATE VARIABLES ARE UPDATED WITH THE LNMI VALUES:
!*            ZxxDI --> SPxx

        IF (KTYPE.EQ.1) THEN
          IF (NSMAX.LT.NTMAX) THEN
            DO J=1,NSPEC2
              I= NSTREL(J)
              SPVOR(IK,J)= ZVORDI(IK,I)
              SPDIV(IK,J)= ZDIVDI(IK,I)
              SPSP (J)   = ZSPDI (I)
            ENDDO
          ELSE
            SPVOR(IK,:)= ZVORDI(IK,:)
            SPDIV(IK,:)= ZDIVDI(IK,:)
            SPSP (:)   = ZSPDI (:)
          ENDIF
        ENDIF

        SPVOR(IK,NASM0(0))= 0.
        SPDIV(IK,NASM0(0))= 0.

!*      4.3   WRITE THE ENERGY OF GRAVITY COMPONENTS

        IF (MYPROC.EQ.IOMASTER) THEN
          IF (KTYPE.EQ.1) THEN
            WRITE(NULOUT,'('' 2D LINEAR NMI'')')
            IF (LRGENE) WRITE(NULOUT,
     &        '('' ENERGY IN GRAVITY COMPONENTS ='',E25.18)') ZENER(IK)
          ELSEIF (KTYPE.EQ.2) THEN
            WRITE(NULOUT,'('' 2D NON-LINEAR NMI, ITERATION='',I2)')JITER
            IF (LRGENE) WRITE(NULOUT,
     &        '('' ENERGY IN PROJECTED TENDENCIES ='',E25.18)')ZENER(IK)
          ENDIF
        ENDIF

!*      4.4   SPECTRAL DIAGNOSTICS , TIME SPENT

        IF ((N1SDI.EQ.1) .AND. LSPNDG) THEN
          IF (KTYPE.EQ.1) THEN
            WRITE(NULOUT,'('' SPECTRUM DIAGNOSTICS AFTER LINEAR NMI'')')
          ELSEIF (KTYPE.EQ.2) THEN
            WRITE(NULOUT,'('' SPECTRUM DIAGNOSTICS AFTER ITERATION'')')
          ENDIF
          CALL SPNORM(0)
        ENDIF

!     ------------------------------------------------------------------

      ENDDO ITERATION_LOOP

!     **                                  **
!     ** END OF MAIN LOOP OVER ITERATIONS **
!     **************************************

      CALL UPDTIM(0,TDT,TSTEP,.FALSE.)
      IF (KTYPE.EQ.2 .AND. LEULNMI) THEN
        LSLAG= LLSLAGX
        LTWOTL= LLTWOTLX
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE NNMI2
