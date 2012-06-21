      SUBROUTINE SATEMAD(KSET,PFJO)
!****-------------------------------------------------------------------
!**** *SATEMAD* : ADJOINT OPERATOR ROUTINE FOR SATEM OBSERVATIONS.
!**** Author    : Erik Andersson *ECMWF* 22/06/92
!****-------------------------------------------------------------------
!**   PURPOSE
!     -------
!     TREATS ONE SET OF SATEM OBSERVATIONS, PERFORMING THE FOLLOWING TASKS :
!         1. PREPARE FOR INTERPOLATION IN VERTICAL
!         2. EXTRACT OBSERVED PRESSURES (TOP AND BOTTOM LEVELS)
!         3. PERFORM POST-PROCESSING FOR THE REQUIRED PARAMETERS AT
!            OBSERVED PRESSURES
!         4. FIND OUT OBS. DEPARTURES
!         6. FIND OUT GRAD. OF J0 WITH RESPECT TO POST-PROCESSED VALUES
!         7. CALCULATE CONTRIBUTION TO THE GRAD. WITH RESPECT TO MODEL
!            VARIABLES (ADJOINT OF THE POST-PROCESSING)
!         8. ADJOINT CALCULATION OF THE ITERPOLATION PREPARATION

!**   INTERFACE : *CALL* *SATEM(KSET,PFJO)
!     ---------
!     WHERE KSET  = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED (INPUT)
!           PFJO  = TABLE TO STORE THE COST FUNCTIONS OF ONE PARTICULAR
!                   TASK (INPUT/OUTPUT).

!        ALSO THE CONTENTS OF YOMMVO, YOMOBA, YOMOBSET ARE AN IMPLICIT
!     INPUTS. THE TABLES OF YOMMVO ARE ALSO USED TO STORE THE GRADS,
!     THEY ARE AN IMPLICIT OUTPUTS.

!        SATEMAD IS CALLED FROM TASKOB

!**   EXTERNALS
!     ---------
!        PREINT  - PREPARE INTERPOLATION
!        PPOBSA  - ANALOGUES OF OBSERVED VALUES
!        GETDEP  - OBS. DEPARTURES
!        JOCOST  - COST FUNCTION ASSIGMENT
!        PPOBSAAD- ADJOINT OF PPOBSA
!        PREINTAD- ADJOINT OF PREINT

!**   MODIFICATIONS
!     -------------

!     Mike Fisher 03/04/95     : Split Adjoint from direct routine
!     HEIKKI JARVINEN 20/09/95 : NEW CMA- FILE FORMAT
!     Erik Andersson  12/12/95 : Introduce VarQC, Not yet to SATEM data
!                                Remove St.lables, Indentation
!     L. Isaksen      20/02/96 : NFLEV --> NFLEVG
!     Erik Andersson  21/10/96 : Manage TOVS data usage through blacklist
!     Erik Andersson  17/11/97 : GOM-variables more flexible
!     Elias Holm      08/05/98 : Introduce ozone thickness data
!     F. Veerse       10/11/97 : correction bug ISOBT1

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN   ,NDZLAY
      USE YOMCMA   , ONLY : NMXNVO   ,NMXVAR   ,NMXOTP
      USE YOMCST   , ONLY : R
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMOBS   , ONLY : LOBCLN
      USE YOMMVO   , ONLY :
     &            GSMU     ,GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,
     &            GSSP     ,GSSUL    ,GSSVL    ,
     &            GSMCLW   ,GSMCIW   ,GSMCC    ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3   ,
     &            LGSMCLW  ,LGSMCIW  ,LGSMCC
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB
      USE YOMTVRAD , ONLY : MNDZL    ,MDZLNH   ,MDZLNL   ,MNPWCL   ,
     &            MPWCLNH  ,MPWCLNL  ,TOVSCVX
      USE YOMCOSJO , ONLY : NVAR
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMOCH   ,NCDTBP   ,NCDTOC   ,NRETTBP  ,
     &            NRETTOC  ,NARETBP  ,NARETOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCOCTP , ONLY : NSATEM   ,NSSMI
      USE YOMVAR   , ONLY : LTOVSCV

      IMPLICIT NONE

      REAL PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)
!                   LOCAL ARRAYS
!                   ------------
!   ZPRESH5 :   HALF LEVEL PRESSURE VALUES AT OBS POINTS OF SET KSET
!   ZPRESF5 :   FULL ...............................................
!   ZGEOPH5 :   HALF LEVEL GEOPOTENTIAL VALUES AT OBS POINTS OF SET KSET
!   ZGEOPF5 :   FULL ...............................................
!   ZPXP5   :   INTERMEDIATE VARIABLES (SEE PPINIT)
!   ZPXPD5  :   ...................................
!   ZPXZ5   :   INTERMEDIATE VARIABLES (SEE PPINITZ)
!   ZPXZD5  :   ...................................
!   ZALPH5  :   COEFFICIENTS OF THE HYDROSTATICS (SEE GPXYB)
!   ZLNPR5  :   LOG. OF THE RATIO OF PRESSURE (SEE GPXYB)
!   ZDELP5  :   PRESSURE DIFF. ACROSS LAYERS (SEE GPXYB) - NEEDED ONLY
!               DUE TO THE CALLING OF GPXYB
!   ZRDELP5 :   INVERSE OF THE ABOVE
!   ZRTGR5  :   FOR PRESS. GRAD. TERM AND ENE. CONV. (SEE GPXYB) -
!               NEEDED ONLY DUE TO THE CALLING OF GPXYB
!   ZRPRE5  :   INVERSE OF PRESSURE
!   ZRPP5   :   INVERSE OF P(j)*P(j+1)
!   ZOROG   :   MODEL OROGRAPHY AT OBS POINTS
!   ZTSTAR5 :   SURFACE TEMPERATURE (SEE CTSTAR)
!   ZT05    :   ................................

      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZPRESH5,ZGEOPH5
     &     ,ZPRESH ,ZGEOPH
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZPRESF5,ZGEOPF5
     &     ,ZPRESF ,ZGEOPF
      REAL, DIMENSION(NMXLEN,0:NFLEVG,NPPM) ::
     &      ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5
     &     ,ZPXP ,ZPXPD ,ZPXZ ,ZPXZD
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5
     &     ,ZALPH ,ZLNPR ,ZDELP ,ZRDELP ,ZRTGR ,ZRPRE ,ZRPP
      REAL, DIMENSION(NMXLEN) ::
     &      ZT05,ZTSTAR5,ZOROG
     &     ,ZT0 ,ZTSTAR

!   MODEL U/V/T/Q/O3 at observation points, model levels
      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5
      REAL, DIMENSION(NMXLEN,  NFLEVG) ::
     &      ZUF ,ZVF ,ZTF ,ZQF ,ZO3F

!   ZCP5    :   Cp
!   ZRF5    :   R
!   ZKAP5   :   Kappa

      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZCP5,ZRF5,ZKAP5
     &     ,ZCP ,ZRF ,ZKAP

!   ZHPPH  :   RH/PWC HIGH LEVEL.......Contains gradient,later on.....
!   ZHPPL  :   RH/PWC LOW LEVEL.............     - " -      ..........
!   ZZPPH  :   Z HIGH LEVEL.................     - " -      ..........
!   ZZPPL  :   Z LOW LEVEL..................     - " -      ..........
!   ZO3PPH :   O3 HIGH LEVEL................     - " -      ..........
!   ZO3PPL :   O3 LOW LEVEL.................     - " -      ..........

      REAL, DIMENSION(NMXLEN,NDZLAY) ::
     &      ZHPPH,ZZPPH,ZO3PPH,ZHPPL,ZZPPL,ZO3PPL

!   ZPHOH  :  RH/PWC HIGH LEVEL PRESSURE.............................
!   ZPZOH  :  Z HIGH LEVEL PRESSURE..................................
!   ZPO3OH :  O3 HIGH LEVEL PRESSURE.................................
!   ZPHOL  :  RH/PWC LOW LEVEL PRESSURE..............................
!   ZPZOL  :  Z LOW LEVEL PRESSURE...................................
!   ZPO3OL :  O3 LOW LEVEL PRESSURE..................................

      REAL, DIMENSION(NMXLEN,NDZLAY) ::
     &      ZPHOH,ZPZOH,ZPO3OH,ZPHOL,ZPZOL,ZPO3OL

!   IPOSH :  RH/PWC POSITION IN CMA..................................
!   IPOSZ :  Z POSITION IN CMA.......................................
!   IPOSO3:  O3 POSITION IN CMA......................................

      INTEGER, DIMENSION(NMXLEN,NDZLAY) ::
     &         IPOSZ,IPOSH,IPOSO3

!   ICOUNTH :  RH/PWC NUMBER OF DATA IN OBS..........................
!   ICOUNTZ :  Z NUMBER OF DATA IN OBS...............................
!   ICOUNTO3:  O3 NUMBER OF DATA IN OBS..............................

      INTEGER, DIMENSION(NMXLEN) ::
     &         ICOUNTH,ICOUNTZ,ICOUNTO3

!   ZDEP    : (OBS-MODEL) FOR A GIVEN OBSERVATION....................
!   ZSTDEV  : OBSERVATION ERROR STANDARD DEVIATION FOR A GIVEN OBS...
!   ZOM1DEPQC : INVERSE OF O-MATRIX TIMES ZDEP

      REAL, DIMENSION(NDZLAY) ::
     &      ZDEP,ZSTDEV,ZOM1DEPQC

!   CLHUM : CHARACTER STRING FOR HUMIDITY VARIABLE. 'H' OR 'PWC'.
      CHARACTER*8 CLHUM

      INTEGER, INTENT(IN) :: KSET
      INTEGER ILGSET,IABNOB1,ICURPO1,ICMOCH,IAREA1,ISOBT1,ICDTYPE
     &       ,INDZL,INPWCL,INO3L,IDZVAR,IPWCVAR,IO3VAR,IABNOB,ICURPO
     &       ,ICMRLN,ICMHLN,ICMBLN,IAREA,ISOBT,ICHZ,ICHH,ICHO3,IVNM
     &       ,ICOUNT,ILOCPN,IPOSM,ICMBFL,ICMBRIL
      INTEGER JL,JOBS,JLEV,J01,J02,JWAG,J
      REAL ZBID
      LOGICAL LLOK

#include "fcobs.h"

!*    ------------------------------------------------------------------
!*
!*       1.       INITIALIZE
!*                ----------

!*          1.2   SIZE OF SET: ILGSET (ACTUAL NUMBER IN SET),
!*                AND NMXLEN (DIMENSION OF SET)

      ILGSET = MLNSET(KSET)

!*          1.3   AREA, SUB-TYPE AND CODE TYPE

      IABNOB1= MABNOB(1,KSET)
      ICURPO1= MOBPNT(IABNOB1)
      ICMOCH = INTREA(ROBSAR(ICURPO1+NCMOCH))
      IAREA1 = IBITS(ICMOCH,NARETBP,NARETOC)
      ISOBT1 = IBITS(ICMOCH,NRETTBP,NRETTOC)
      ICDTYPE= IBITS(ICMOCH, NCDTBP,NCDTOC )

!*          1.4   NUMBER OF PWC, DZ, AND O3 LAYERS

      IF(ICDTYPE.EQ.NSSMI) THEN
        INDZL=0
        INPWCL=1
        IPWCVAR=NVAR(23)
      ELSE
        INDZL=MNDZL(ISOBT1,IAREA1)
        INPWCL=MNPWCL(ISOBT1,IAREA1)
        IPWCVAR=NVAR(11)
      ENDIF
      IDZVAR=NVAR(9)
      INO3L=1
      IO3VAR=NVAR(24)

!*          1.6   INTERPOLATION PREPARATION

      CALL PREINT(NMXLEN,KSET,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &            ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &            ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &            ZTSTAR5,ZT05,
     &            ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &            ZRPRE5,ZRPP5)
!*    ------------------------------------------------------------------
!*       2.       POST-PROCESSING PREPARATION
!*                ---------------------------

!*          2.1   PRESET VARIOUS COUNTERS AND ARRAYS

      DO J01 =1,ILGSET
        ICOUNTZ(J01)=0
        ICOUNTH(J01)=0
        ICOUNTO3(J01)=0
      ENDDO

      DO J02 =1,NDZLAY
        DO J01 =1,ILGSET
          ZPZOH (J01,J02)=50000.
          ZPZOL (J01,J02)=50000.
          ZPHOH (J01,J02)=50000.
          ZPHOL (J01,J02)=50000.
          ZPO3OH(J01,J02)=50000.
          ZPO3OL(J01,J02)=50000.
        ENDDO
      ENDDO

!*          2.3   EXTRACT OBSERVED PRESSURES

      OBS_LOOP1: DO JOBS = 1,ILGSET
        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)
        ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
        ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
        ISOBT  = IBITS(ICMOCH,NRETTBP,NRETTOC)
        ICHZ   = INT(PFJO(2,NSATEM,ISOBT,IDZVAR,IAREA))
        ICHH   = INT(PFJO(2,NSATEM,ISOBT,IPWCVAR,IAREA))
        ICHO3=INT(PFJO(2,NSATEM,ISOBT,IO3VAR,IAREA))
        ICMBFL  = INTREA(ROBSAR(ICURPO+NCMBFL))
        ICMBRIL = INTREA(ROBSAR(ICURPO+NCMBRIL))

!*          2.3.1   LOOP OVER THE REPORT BODY

        REP_LOOP: DO JWAG=ICURPO+ICMHLN,ICURPO+ICMRLN-1,ICMBLN

          IF(LOBCLN)THEN
            CALL FLGOBA(JWAG,LLOK)
            IF(.NOT.LLOK)CYCLE REP_LOOP
          ENDIF

          IVNM = INTREA(ROBSAR(JWAG+NCMVNM))

!*          2.3.3   THICKNESS 3D-VAR

          IF(IVNM.EQ.NVNUMB(4)) THEN
            IF(ICHZ.NE.-1) THEN
              DO JL=1,INDZL
                IF(NINT(ROBSAR(JWAG+NCMPPP)).EQ.
     &             MDZLNH(JL,ISOBT1,IAREA1) .AND.
     &             NINT(ROBSAR(JWAG+NCMPRL)).EQ.
     &             MDZLNL(JL,ISOBT1,IAREA1)      ) THEN
                  ICOUNTZ(JOBS)=ICOUNTZ(JOBS)+1
                  IPOSZ(JOBS,ICOUNTZ(JOBS)) = JWAG
                  ZPZOH(JOBS,ICOUNTZ(JOBS)) = ROBSAR(JWAG+NCMPPP)
                  ZPZOL(JOBS,ICOUNTZ(JOBS)) = ROBSAR(JWAG+NCMPRL)
                ENDIF
              ENDDO
            ENDIF

!*          2.3.5   TOTAL PWC, 3D-VAR

          ELSEIF(IVNM.EQ.NVNUMB(6) .AND. ICDTYPE.EQ.NSSMI) THEN
            IF(ICHH.NE.-1) THEN
              ICOUNTH(JOBS)=ICOUNTH(JOBS)+1
              IPOSH(JOBS,ICOUNTH(JOBS)) = JWAG
              ZPHOH(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPPP)
              ZPHOL(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPRL)
            ENDIF

!*          2.3.6   PWC, 3D-VAR

          ELSEIF(IVNM.EQ.NVNUMB(6)) THEN
            IF(ICHH.NE.-1) THEN
              DO JL=1,INPWCL
                IF(NINT(ROBSAR(JWAG+NCMPPP)).EQ.
     &             MPWCLNH(JL,ISOBT1,IAREA1) .AND.
     &             NINT(ROBSAR(JWAG+NCMPRL)).EQ.
     &             MPWCLNL(JL,ISOBT1,IAREA1)      ) THEN
                  ICOUNTH(JOBS)=ICOUNTH(JOBS)+1
                  IPOSH(JOBS,ICOUNTH(JOBS)) = JWAG
                  ZPHOH(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPPP)
                  ZPHOL(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPRL)
                ENDIF
              ENDDO
            ENDIF

!*          2.3.7   OZONE THICKNESS, 3D-VAR

          ELSEIF(IVNM.EQ.NVNUMB(68)) THEN
            IF(ICHO3.NE.-1) THEN
              DO JL=1,INO3L
CEH Temporarily only treat total ozone, should change so that pressure
CEH uppe/lower level comes from CMA together with ozone data.
CEH                IF(NINT(ROBSAR(JWAG+NCMPPP)).EQ.
CEH     &             MO3LNH(JL,ISOBT1,IAREA1) .AND.
CEH     &             NINT(ROBSAR(JWAG+NCMPRL)).EQ.
CEH     &             MO3LNL(JL,ISOBT1,IAREA1)      ) THEN
                  ICOUNTO3(JOBS)=ICOUNTO3(JOBS)+1
                  IPOSO3(JOBS,ICOUNTO3(JOBS)) = JWAG
                  ZPO3OH(JOBS,ICOUNTO3(JOBS)) = ROBSAR(JWAG+NCMPPP)
                  ZPO3OL(JOBS,ICOUNTO3(JOBS)) = ROBSAR(JWAG+NCMPRL)
CEH                ENDIF
              ENDDO
            ENDIF
          ENDIF


!*          2.3.9 END OF LOOP OVER OBSERVATIONS

        ENDDO REP_LOOP
      ENDDO OBS_LOOP1

!*    ------------------------------------------------------------------
!*       4.       COMPUTATION OF THE DEPARTURES (OBS-MODEL), THE COST
!*                FUNCTION AND GRADIENTS WITH RESPECT TO THE POST-
!*                -PROCESSED QUANTITIES
!*                ---------------------------------------------------

!*          4.1   ZERO THE PP-ARRAYS, TO CONTAIN GRADIENTS

      DO J=1,NDZLAY
        DO JOBS=1,ILGSET
          ZHPPH(JOBS,J) =0.
          ZHPPL(JOBS,J) =0.
          ZZPPH(JOBS,J) =0.
          ZZPPL(JOBS,J) =0.
          ZO3PPH(JOBS,J)=0.
          ZO3PPL(JOBS,J)=0.
        ENDDO
      ENDDO

!*          4.2   LOOP OVER OBSERVATIONS

      OBS_LOOP2: DO JOBS = 1,ILGSET
        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
        ISOBT  = IBITS(ICMOCH,NRETTBP,NRETTOC)
        ICHZ =INT(PFJO(2,NSATEM,ISOBT,IDZVAR,IAREA))
        ICHH =INT(PFJO(2,NSATEM,ISOBT,IPWCVAR,IAREA))
        ICHO3=INT(PFJO(2,NSATEM,ISOBT,IO3VAR,IAREA))

!*          4.2.1 DZ DEPARTURE AND GRADIENT

        ICOUNT=0
        CALL GETDEP(NMXLEN,NDZLAY,NDZLAY,ICHZ,JOBS,KSET,ICOUNT
     &             ,ICOUNTZ,IPOSZ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPZOH)
        ILOCPN=0
        CALL PPGRAD(NMXLEN,NDZLAY,NDZLAY
     &             ,JOBS,ICOUNTZ,ILOCPN,ZZPPH,ZOM1DEPQC,ZSTDEV)
        ZZPPL(JOBS,1:ICOUNT)=-ZZPPH(JOBS,1:ICOUNT)

!*          4.2.2 RH/PWC/TPW DEPARTURE AND GRADIENT

        ICOUNT=0
        CALL GETDEP(NMXLEN,NDZLAY,NDZLAY,ICHH,JOBS,KSET,ICOUNT
     &             ,ICOUNTH,IPOSH,ZDEP,ZOM1DEPQC,ZSTDEV,ZPHOH)
        ILOCPN=0
        CALL PPGRAD(NMXLEN,NDZLAY,NDZLAY
     &             ,JOBS,ICOUNTH,ILOCPN,ZHPPL,ZOM1DEPQC,ZSTDEV)
        ZHPPH(JOBS,1:ICOUNT)=-ZHPPL(JOBS,1:ICOUNT)

!*          4.2.3 O3 DEPARTURE AND GRADIENT

        ICOUNT=0
        CALL GETDEP(NMXLEN,NDZLAY,NDZLAY,ICHO3,JOBS,KSET,ICOUNT
     &             ,ICOUNTO3,IPOSO3,ZDEP,ZOM1DEPQC,ZSTDEV,ZPO3OH)
        ILOCPN=0
        CALL PPGRAD(NMXLEN,NDZLAY,NDZLAY
     &             ,JOBS,ICOUNTO3,ILOCPN,ZO3PPL,ZOM1DEPQC,ZSTDEV)
        ZO3PPH(JOBS,1:ICOUNT)=-ZO3PPL(JOBS,1:ICOUNT)

!*          4.2.9 CLOSE THE OBS. SET LOOP

      ENDDO OBS_LOOP2

!*    ------------------------------------------------------------------
!*       5.       ADJOINT OF THE SECTION 3 (POST-PROCESSING), USING
!*                THE ADJOINT PP ROUTINES TO COMPUTE THE GRADIENT
!*                -------------------------------------------------

!*          5.1   INITIALISE THE ACCUMULATION GRAD TABLES TO 0.

      DO  JOBS=1,ILGSET
        ZPRESH  (JOBS,0)=0.
        ZGEOPH  (JOBS,0)=0.
        ZTSTAR  (JOBS  )=0.
        ZT0     (JOBS  )=0.
      ENDDO

      DO JLEV=1,NFLEVG
        DO JOBS=1,ILGSET
          ZUF     (JOBS,JLEV)=0.
          ZVF     (JOBS,JLEV)=0.
          ZTF     (JOBS,JLEV)=0.
          ZQF     (JOBS,JLEV)=0.
          ZO3F    (JOBS,JLEV)=0.
          ZPRESH  (JOBS,JLEV)=0.
          ZPRESF  (JOBS,JLEV)=0.
          ZGEOPH  (JOBS,JLEV)=0.
          ZGEOPF  (JOBS,JLEV)=0.
          ZALPH   (JOBS,JLEV)=0.
          ZLNPR   (JOBS,JLEV)=0.
          ZDELP   (JOBS,JLEV)=0.
          ZRDELP  (JOBS,JLEV)=0.
          ZRTGR   (JOBS,JLEV)=0.
          ZRPRE   (JOBS,JLEV)=0.
          ZRPP    (JOBS,JLEV)=0.
          ZCP     (JOBS,JLEV)=0.
          ZRF     (JOBS,JLEV)=0.
          ZKAP    (JOBS,JLEV)=0.
        ENDDO
      ENDDO

      DO J=1,NPPM
        DO JLEV=0,NFLEVG
          DO JOBS=1,ILGSET
            ZPXP (JOBS,JLEV,J)=0.
            ZPXPD(JOBS,JLEV,J)=0.
            ZPXZ (JOBS,JLEV,J)=0.
            ZPXZD(JOBS,JLEV,J)=0.
          ENDDO
        ENDDO
      ENDDO

!*          5.2   RH/PWC CONTRIBUTION

      CLHUM='PWC'
      CALL PPOBSAAD(NMXLEN,CLHUM,KSET,ICOUNTH,ZPHOH,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZTF,ZQF,ZBID,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZBID,ZHPPH,ZBID,ZBID,ZBID,ZBID,
     &           ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,ZBID,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      CALL PPOBSAAD(NMXLEN,CLHUM,KSET,ICOUNTH,ZPHOL,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZTF,ZQF,ZBID,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZBID,ZHPPL,ZBID,ZBID,ZBID,ZBID,
     &           ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,ZBID,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)

!*          5.3   DZ CONTRIBUTION

      CALL PPOBSAAD(NMXLEN,'Z',KSET,ICOUNTZ,ZPZOH,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZTF,ZQF,ZBID,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZZPPH,ZBID,ZBID,
     &           ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,ZBID,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      CALL PPOBSAAD(NMXLEN,'Z',KSET,ICOUNTZ,ZPZOL,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZTF,ZQF,ZBID,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZZPPL,ZBID,ZBID,
     &           ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,ZBID,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)

!*          5.4   O3 CONTRIBUTION

      CALL PPOBSAAD(NMXLEN,'TO3',KSET,ICOUNTO3,ZPO3OH,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZBID,ZBID,ZO3F,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZO3PPH,
     &           ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZBID,ZBID,ZO3F5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      CALL PPOBSAAD(NMXLEN,'TO3',KSET,ICOUNTO3,ZPO3OL,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZBID,ZBID,ZO3F,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZO3PPL,
     &           ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZBID,ZBID,ZO3F5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
!*    ------------------------------------------------------------------
!*       6.       FINAL GRAD
!*                FIRST SET GS.. TO ZERO, AND TOVSCVX
!*                -----------------------------------
      DO JOBS = 1,ILGSET
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM = MAPOMM(IABNOB)
        GSSP(IPOSM) = 0.
        IF(LTOVSCV) TOVSCVX(IPOSM,1)=0.
        IF(.NOT.LGSMU) GSSUL(IPOSM) = 0.
        IF(.NOT.LGSMV) GSSVL(IPOSM) = 0.
        DO JLEV = 1,NFLEVG
          IF(LGSMU) GSMU(JLEV,IPOSM) = 0.
          IF(LGSMV) GSMV(JLEV,IPOSM) = 0.
          IF(LGSMT) GSMT(JLEV,IPOSM) = 0.
          IF(LGSMQ) GSMQ(JLEV,IPOSM) = 0.
          IF(LGSMO3) GSMO3(JLEV,IPOSM) = 0.
          IF(LGSMCLW) GSMCLW(JLEV,IPOSM) = 0.
          IF(LGSMCIW) GSMCIW(JLEV,IPOSM) = 0.
          IF(LGSMCC) GSMCC(JLEV,IPOSM) = 0.
        ENDDO
      ENDDO

      CALL PREINTAD(NMXLEN,KSET,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZGEOPH,ZGEOPF,
     &              ZPXP,ZPXPD,ZPXZ,ZPXZD,ZCP,ZRF,ZKAP,
     &              ZUF,ZVF,ZTF,ZQF,ZO3F,
     &              ZTSTAR,ZT0,
     &              ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,
     &              ZRPRE,ZRPP,
     &              ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &              ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &              ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &              ZTSTAR5,ZT05,
     &              ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &              ZRPRE5,ZRPP5)
!*    ------------------------------------------------------------------
!*       8. RETURN
!*          ------
      RETURN
      END SUBROUTINE SATEMAD
