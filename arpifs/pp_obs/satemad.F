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
!     F. Veerse       10/11/97 : ZUL,ZVL,ZUL5,ZVL5 dimensions
!                                + correction bug ISOBT1

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN   ,NDZLAY
      USE YOMCMA   , ONLY : NMXNVO   ,NMXVAR   ,NMXOTP
      USE YOMCST   , ONLY : R
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMOBS   , ONLY : LOBCLN
      USE YOMMVO   , ONLY : GSMT     ,GSMQ     ,GSSP     ,GSSUL    ,
     &            GSSVL
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB
      USE YOMTVRAD , ONLY : MNDZL    ,MDZLNH   ,MDZLNL   ,MNPWCL   ,
     &            MPWCLNH  ,MPWCLNL
      USE YOMCOSJO , ONLY : NVAR
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMOCH   ,NCDTBP   ,NCDTOC   ,NRETTBP  ,
     &            NRETTOC  ,NARETBP  ,NARETOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCOCTP , ONLY : NSATEM   ,NSSMI

      IMPLICIT LOGICAL(L)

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

      REAL
     & ZPRESH5 (NMXLEN,0:NFLEVG     ),ZPRESF5 (NMXLEN,  NFLEVG     )
     & ,ZGEOPH5 (NMXLEN,0:NFLEVG     ),ZGEOPF5 (NMXLEN,  NFLEVG     )
     & ,ZPXP5   (NMXLEN,0:NFLEVG,NPPM),ZPXPD5  (NMXLEN,0:NFLEVG,NPPM)
     & ,ZPXZ5   (NMXLEN,0:NFLEVG,NPPM),ZPXZD5  (NMXLEN,0:NFLEVG,NPPM)
     & ,ZALPH5  (NMXLEN,  NFLEVG     ),ZLNPR5  (NMXLEN,  NFLEVG     )
     & ,ZDELP5  (NMXLEN,  NFLEVG     ),ZRDELP5 (NMXLEN,  NFLEVG     )
     & ,ZRTGR5  (NMXLEN,  NFLEVG     )
     & ,ZRPRE5  (NMXLEN,  NFLEVG     ),ZRPP5   (NMXLEN,  NFLEVG     )
     & ,ZT05    (NMXLEN              ),ZTSTAR5 (NMXLEN              )
     & ,ZOROG   (NMXLEN              )
     & ,ZUL5    (NMXLEN,0:NFLEVG     ),ZVL5    (NMXLEN,0:NFLEVG     )

      REAL
     & ZPRESH  (NMXLEN,0:NFLEVG     ),ZPRESF  (NMXLEN,  NFLEVG     )
     & ,ZGEOPH  (NMXLEN,0:NFLEVG     ),ZGEOPF  (NMXLEN,  NFLEVG     )
     & ,ZPXP    (NMXLEN,0:NFLEVG,NPPM),ZPXPD   (NMXLEN,0:NFLEVG,NPPM)
     & ,ZPXZ    (NMXLEN,0:NFLEVG,NPPM),ZPXZD   (NMXLEN,0:NFLEVG,NPPM)
     & ,ZALPH   (NMXLEN,  NFLEVG     ),ZLNPR   (NMXLEN,  NFLEVG     )
     & ,ZDELP   (NMXLEN,  NFLEVG     ),ZRDELP  (NMXLEN,  NFLEVG     )
     & ,ZRTGR   (NMXLEN,  NFLEVG     )
     & ,ZRPRE   (NMXLEN,  NFLEVG     ),ZRPP    (NMXLEN,  NFLEVG     )
     & ,ZT0     (NMXLEN              ),ZTSTAR  (NMXLEN              )
     & ,ZUL     (NMXLEN,0:NFLEVG     ),ZVL     (NMXLEN,0:NFLEVG     )

!   ZTF5   :   MODEL T .............................
!   ZQF5   :   MODEL Q..............................

      REAL
     & ZTF5(NMXLEN,0:NFLEVG),ZQF5(NMXLEN,0:NFLEVG)
      REAL
     & ZTF   (NMXLEN,  NFLEVG),ZQF   (NMXLEN,  NFLEVG)

!   ZCP5    :   Cp
!   ZRF5    :   R
!   ZKAP5   :

      REAL
     & ZCP5     (NMXLEN,NFLEVG  ),ZRF5     (NMXLEN,NFLEVG  )
     & ,ZKAP5    (NMXLEN,NFLEVG  )

!   ZCP     :      "            TO ZCP5
!   ZRF     :      "            TO ZRF5
!   ZKAP    :                   TO ZKAP5

      REAL
     & ZCP     (NMXLEN,NFLEVG),ZRF     (NMXLEN,NFLEVG)
     & ,ZKAP    (NMXLEN,NFLEVG)

!   ZHPPH  :   RH/PWC HIGH LEVEL.......Contains gradient,later on.....
!   ZHPPL  :   RH/PWC LOW LEVEL.............     - " -      ..........
!   ZZPPH  :   Z HIGH LEVEL.................     - " -      ..........
!   ZZPPL  :   Z LOW LEVEL..................     - " -      ..........

      REAL
     & ZHPPH(NMXLEN,NDZLAY),ZZPPH(NMXLEN,NDZLAY)
     & ,ZHPPL(NMXLEN,NDZLAY),ZZPPL(NMXLEN,NDZLAY)

!   ZPHOH  :  RH/PWC HIGH LEVEL PRESSURE.............................
!   ZPZOH  :  Z HIGH LEVEL PRESSURE..................................
!   ZPHOL  :  RH/PWC LOW LEVEL PRESSURE..............................
!   ZPZOL  :  Z LOW LEVEL PRESSURE...................................

      REAL
     & ZPHOH(NMXLEN,NDZLAY),ZPZOH(NMXLEN,NDZLAY)
     & ,ZPHOL(NMXLEN,NDZLAY),ZPZOL(NMXLEN,NDZLAY)

!   IPOSH :  RH/PWC POSITION IN CMA..................................
!   IPOSZ :  Z POSITION IN CMA.......................................

      INTEGER
     & IPOSZ(NMXLEN,NDZLAY),IPOSH(NMXLEN,NDZLAY)
     & ,IPOSZRD(NMXLEN,NMXNVO),IPOSHRD(NMXLEN,NMXNVO)

!   ICOUNTH :  RH/PWC NUMBER OF DATA IN OBS..........................
!   ICOUNTZ :  Z NUMBER OF DATA IN OBS...............................

      INTEGER
     & ICOUNTH(NMXLEN),ICOUNTZ(NMXLEN)

!   ZDEP    : (OBS-MODEL) FOR A GIVEN OBSERVATION....................
!   ZSTDEV  : OBSERVATION ERROR STANDARD DEVIATION FOR A GIVEN OBS...
!   ZOM1DEPQC : INVERSE OF O-MATRIX TIMES ZDEP

      REAL
     & ZDEP(NDZLAY),ZSTDEV(NDZLAY),ZOM1DEPQC(NDZLAY)

!   CLHUM : CHARACTER STRING FOR HUMIDITY VARIABLE. 'H' OR 'PWC'.
      CHARACTER*8 CLHUM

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
      ISOBT1 = 1
      ICDTYPE= IBITS(ICMOCH, NCDTBP,NCDTOC )

!*          1.4   NUMBER OF PWC LAYERS AND NUMBER OF DZ LAYERS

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

!*          1.6   INTERPOLATION PREPARATION

      CALL PREINT(KSET,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &            ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &            ZUL5,ZVL5,ZTF5,ZQF5,
     &            ZTSTAR5,ZT05,
     &            ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &            ZRPRE5,ZRPP5)
!*    ------------------------------------------------------------------
!*       2.       POST-PROCESSING PREPARATION
!*                ---------------------------

!*          2.1   PRESET VARIOUS COUNTERS AND ARRAYS

      DO J01 =1,NMXLEN
        ICOUNTZ(J01)=0
        ICOUNTH(J01)=0
      ENDDO

      DO J02 =1,NDZLAY
        DO J01 =1,NMXLEN
          ZPZOH (J01,J02)=50000.
          ZPZOL (J01,J02)=50000.
          ZPHOH (J01,J02)=50000.
          ZPHOL (J01,J02)=50000.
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
                  IPOSZRD(JOBS,ICOUNTZ(JOBS)) = ICMBFL + ICMBRIL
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
              IPOSHRD(JOBS,ICOUNTH(JOBS)) = ICMBFL + ICMBRIL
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
                  IPOSHRD(JOBS,ICOUNTH(JOBS)) = ICMBFL + ICMBRIL
                  ZPHOH(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPPP)
                  ZPHOL(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPRL)
                ENDIF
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
          ZHPPH(JOBS,J)=0.
          ZHPPL(JOBS,J)=0.
          ZZPPH(JOBS,J)=0.
          ZZPPL(JOBS,J)=0.
        ENDDO
      ENDDO

!*          4.2   LOOP OVER OBSERVATIONS

      OBS_LOOP2: DO JOBS = 1,ILGSET
        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
        ISOBT  = IBITS(ICMOCH,NRETTBP,NRETTOC)
        ICHZ=INT(PFJO(2,NSATEM,ISOBT,IDZVAR,IAREA))
        ICHH=INT(PFJO(2,NSATEM,ISOBT,IPWCVAR,IAREA))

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
        ZUL     (JOBS,:)=0.
        ZVL     (JOBS,:)=0.
      ENDDO

      DO JLEV=1,NFLEVG
        DO JOBS=1,ILGSET
          ZTF     (JOBS,JLEV)=0.
          ZQF     (JOBS,JLEV)=0.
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

      DO J0=1,NPPM
        DO JLEV=0,NFLEVG
          DO JOBS=1,ILGSET
            ZPXP (JOBS,JLEV,J0)=0.
            ZPXPD(JOBS,JLEV,J0)=0.
            ZPXZ (JOBS,JLEV,J0)=0.
            ZPXZD(JOBS,JLEV,J0)=0.
          ENDDO
        ENDDO
      ENDDO

!*          5.2   RH/PWC CONTRIBUTION

      CLHUM='PWC'
      CALL PPOBSAAD(CLHUM,KSET,ICOUNTH,ZPHOH,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZTF,ZQF,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZHPPH,ZBID,ZBID,
     &              ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      CALL PPOBSAAD(CLHUM,KSET,ICOUNTH,ZPHOL,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZTF,ZQF,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZHPPL,ZBID,ZBID,
     &              ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)

!*          5.3   DZ CONTRIBUTION

      CALL PPOBSAAD('Z',KSET,ICOUNTZ,ZPZOH,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZTF,ZQF,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZBID,ZBID,ZZPPH,
     &              ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      CALL PPOBSAAD('Z',KSET,ICOUNTZ,ZPZOL,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZPXP,ZPXPD,ZBID,ZBID,ZTF,ZQF,
     &              ZTSTAR,ZT0,ZLNPR,ZALPH,
     &              ZBID,ZBID,ZBID,ZBID,ZBID,ZZPPL,
     &              ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
!*    ------------------------------------------------------------------
!*       6.       FINAL GRAD
!*                FIRST SET GS.. TO ZERO
!*                -----------------------
      DO JOBS = 1,ILGSET
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM = MAPOMM(IABNOB)
        GSSP(IPOSM) = 0.
        GSSUL(IPOSM) = 0.
        GSSVL(IPOSM) = 0.
!OCL NOALIAS
        DO JLEV = 1,NFLEVG
          GSMT(JLEV,IPOSM) = 0.
          GSMQ(JLEV,IPOSM) = 0.
        ENDDO
      ENDDO

      CALL PREINTAD(KSET,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZGEOPH,ZGEOPF,
     &              ZPXP,ZPXPD,ZPXZ,ZPXZD,ZCP,ZRF,ZKAP,
     &              ZUL,ZVL,ZTF,ZQF,
     &              ZTSTAR,ZT0,
     &              ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,
     &              ZRPRE,ZRPP,
     &              ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &              ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &              ZUL5,ZVL5,ZTF5,ZQF5,
     &              ZTSTAR5,ZT05,
     &              ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &              ZRPRE5,ZRPP5)
!*    ------------------------------------------------------------------
!*       8. RETURN
!*          ------
      RETURN
      END SUBROUTINE SATEMAD
