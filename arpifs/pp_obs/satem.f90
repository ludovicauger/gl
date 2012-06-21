      SUBROUTINE SATEM(KSET,PFJO)
!****-------------------------------------------------------------------
!****   SATEM : OPERATOR ROUTINE FOR SATEM OBSERVATIONS.
!****
!****  Author : P.MOLL EERM/CRMD 17/02/91  (Forward)
!****           E.ANDERSSON ECMWF          (Adjoint)
!****-------------------------------------------------------------------
!**   PURPOSE
!     -------
!     TREATS ONE SET OF SATEM OBSERVATIONS, PERFORMING THE FOLLOWING TASKS :
!         1. PREPARE FOR INTERPOLATION IN VERTICAL
!         2. EXTRACT OBSERVED PRESSURES (TOP AND BOTTOM LEVELS)
!         3. PERFORM POST-PROCESSING FOR THE REQUIRED PARAMETERS AT
!            OBSERVED PRESSURES
!         4. FIND OUT OBS. DEPARTURES
!         5. CALCULATE THE CONTRIBUTION TO THE COST FUNCTION

!**   INTERFACE : *CALL* *SATEM(KSET,PFJO)
!     ---------
!     WHERE KSET  = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED (INPUT)
!           PFJO  = TABLE TO STORE THE COST FUNCTIONS OF ONE PARTICULAR
!                   TASK (INPUT/OUTPUT).

!        ALSO THE CONTENTS OF YOMMVO, YOMOBA, YOMOBSET ARE AN IMPLICIT
!     INPUTS. THE TABLES OF YOMMVO ARE ALSO USED TO STORE THE GRADS,
!     THEY ARE AN IMPLICIT OUTPUTS.

!        SATEM IS CALLED FROM TASKOB

!**   EXTERNALS
!     ---------
!        PREINT  - PREPARE INTERPOLATION
!        THICKPWC- SUMUP/THINUP DZ AND PWC (Screening)
!        PPOBSA  - ANALOGUES OF OBSERVED VALUES
!        DEPART  - OBS. DEPARTURES
!        JOCOST  - COST FUNCTION ASSIGMENT
!        SETQCCMA- Set QC and O-1 info in CMA
!        PRTQC   - Print QC info

!**   MODIFICATIONS
!     -------------
!     Mike Fisher     04/04/95 : move adjoint to a separate routine
!     Heikki Jarvinen 20/09/95 : New CMA- file format
!     Erik Andersson  12/12/95 : Introduce VarQC, Not yet to SATEM data
!                                Remove St.lables, Indentation
!     L. Isaksen      20/02/96 : NFLEV --> NFLEVG
!     M. Fisher       09/05/96 : DEPARTST -> DEPART
!     E.Andersson     96/06/03 : Use SETQCCMA subroutine
!     Erik Andersson  28/06/96 : Introduce VarQC for SATEM data
!     Erik Andersson  21/10/96 : Manage TOVS data usage through blacklist
!     Ph. Caille      04/04/96 : new CMA/CMAFOC file format
!     Erik Andersson  17/11/97 : GOM-variables more flexible
!     Elias Holm      08/05/98 : Introduce ozone thickness data
!     Erik Andersson  09/10/98 : Compute screening dep's for all TOVS DZ
!-----------------------------------------------------------------------

      USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
      USE YOMOBS   , ONLY : LOBCLN   ,LMFSCREEN
      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN   ,NDZLAY
      USE YOMLUN   , ONLY : NULERR
      USE YOMCT0   , ONLY : LCANARI  ,LOBSREF  ,LSCREEN
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMSCC   , ONLY : LSUMUPTOVS
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD    ,RD
      USE YOMANCS  , ONLY : NMDI     ,RMDI
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMOBSET , ONLY : MLNSET   ,MABNOB
      USE YOMTVRAD , ONLY : MNDZL    ,MDZLNH   ,MDZLNL   ,VDZCOR   ,
     &            MNPWCL   ,MPWCLNH  ,MPWCLNL
      USE YOMCOSJO , ONLY : NVAR     ,NITERQC  ,LVARQCG  ,LVARQC
      USE YOMVAR   , ONLY : NITER    ,NITER4D
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOCH   ,
     &            NCMSID   ,NCDTBP   ,NCDTOC   ,NRETTBP  ,NRETTOC  ,
     &            NARETBP  ,NARETOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMVAR   ,
     &            NCMFGE   ,NCMRBOE  ,NCMFOE   ,NCMESQN
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCOCTP , ONLY : NSATEM   ,NSSMI    ,NGTHR1   ,NGTHR2
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU
      USE YOMNMEV  , ONLY : ND1EVENT

      IMPLICIT  NONE

      REAL PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)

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
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZPRESF5,ZGEOPF5
      REAL, DIMENSION(NMXLEN,0:NFLEVG,NPPM) ::
     &      ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5
      REAL, DIMENSION(NMXLEN) ::
     &      ZT05,ZTSTAR5,ZOROG

!   MODEL U/V/T/Q/O3/QS at observation points, model levels
      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZQSF5

!   ZCP5    :   Cp
!   ZRF5    :   R
!   ZKAP5   :   Kappa

      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZCP5,ZRF5,ZKAP5

!   ZHPPH  :   RH/PWC HIGH LEVEL
!   ZHPPL  :   RH/PWC LOW LEVEL
!   ZZPPH  :   Z HIGH LEVEL
!   ZZPPL  :   Z LOW LEVEL
!   ZO3PPH :   O3 HIGH LEVEL
!   ZO3PPL :   O3 LOW LEVEL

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
!   ISIMTY  :  ==> SIMULATION OBSERVATION TYPE,
!              0  = ANY OBSERVATION SIMULATION,, BUT
!              1  = DOPPLER WIND LIDAR OBSERVATION SIMULATION

      INTEGER, DIMENSION(NMXLEN) ::
     &         ICOUNTH,ICOUNTZ,ICOUNTO3,ISIMTY

!   ZDEP    : (OBS-MODEL) FOR A GIVEN OBSERVATION....................
!   ZSTDEV  : OBSERVATION ERROR STANDARD DEVIATION FOR A GIVEN OBS...
!   ZOM1DEP : INVERSE OF O-MATRIX TIMES ZDEP

      REAL, DIMENSION(NDZLAY) ::
     &      ZDEP,ZSTDEV,ZOM1DEP,ZOM1DEPQC,ZAQC,ZLQC,ZQCW

!   ZTOPDZS:   TOP PRESSURES OF SCREENING SATEM THICKNESS LAYERS
!   ZBOTDZS:   BOTTOM PRESSURES OF SCREENING SATEM THICKNESS LAYERS
!   ZTOPPWCS:   TOP PRESSURES OF SCREENING SATEM PWC LAYERS
!   ZBOTPWCS:   BOTTOM PRESSURES OF SCREENING SATEM PWC LAYERS
!   ZSPWC  :   SATURATED PWC
      REAL, DIMENSION(NDZLAY) ::
     &      ZTOPDZS,ZBOTDZS,ZTOPPWCS,ZBOTPWCS,ZSPWC

!   ZCORV : VERTICAL CORRELATION MATRIX
!   ZCORI : VERTICAL CORRELATION MATRIX INVERSE
      REAL,ALLOCATABLE :: ZCORV(:,:)
      REAL,ALLOCATABLE :: ZCORI(:,:)

!   ILAYX : INDEX OF FOUND LAYERS
      INTEGER ILAYX(NMXLEN,NDZLAY)

!   CLHUM : CHARACTER STRING FOR HUMIDITY VARIABLE. 'H' OR 'PWC'.
      CHARACTER*8 CLHUM,CLSID

      INTEGER, INTENT(IN) :: KSET
      INTEGER ILGSET,IABNOB1,ICURPO1,ICMOCH,IAREA1,ISOBT1,ICDTYPE
     &       ,INDZL,INPWCL,INO3L,IDZVAR,IPWCVAR,IO3VAR,IABNOB,ICURPO
     &       ,ICMRLN,ICMHLN,ICMBLN,IAREA,ISOBT,ICHZ,ICHH,ICHO3,IVNM
     &       ,ICOUCHE,ICOUNT,IADDZ,IADDP,IADDO3,INFO,ISQN,IL
      INTEGER JL,JOBS,JLEV,JWAG,J2,J1
      REAL ZESOP,ZBID,ZZ,ZTVE
      LOGICAL LLITERQC,LLVARQCDZ,LLVARQCPWC,LLVARQCO3
     &       ,LLOK,LLJO,LLVCORRDZ,LLVCORRPWC,LLVCORRO3
     &       ,LLSUMUPDZ,LLSUMUPPWC,LLFOUND

#include "fcobs.h"
#include "fcttrm.h"
#include "fcttre.h"

!*    ------------------------------------------------------------------
!*       1.       INITIALIZE
!*                ----------

!*          1.1   CANARI OR NOT CANARI

!*          1.2   SIZE OF SET: ILGSET (ACTUAL NUMBER IN SET),
!*                AND NMXLEN (DIMENSION OF SET)

      ILGSET=MLNSET(KSET)

!*          1.3   AREA, SUB-TYPE AND CODE TYPE

      IABNOB1=MABNOB(1,KSET)
      ICURPO1=MOBPNT(IABNOB1)
      IF (.NOT.LCANARI) THEN
        ICMOCH=INTREA(ROBSAR(ICURPO1+NCMOCH))
        IAREA1=IBITS(ICMOCH,NARETBP,NARETOC)
        ISOBT1=1
        ICDTYPE=IBITS(ICMOCH, NCDTBP,NCDTOC )
      ELSE
        IAREA1=1
        ISOBT1=1
        ICDTYPE=1
      ENDIF

!*          1.4   NUMBER OF PWC, DZ, AND O3 LAYERS

      IF (.NOT.LCANARI) THEN
        IF (ICDTYPE.EQ.NSSMI) THEN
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
      ELSE
        INDZL=0
        INPWCL=1
        IDZVAR=0
        IPWCVAR=0
        INO3L=0
        IO3VAR=0
      ENDIF

!*          1.5   VARQC ON OR OFF?

      LLITERQC = NITER4D.GE.NITERQC .AND. NITERQC.LE.NITER
     &           .AND. .NOT.LOBSREF .AND. LVARQCG
      LLVARQCDZ = LVARQC(IDZVAR ,NSATEM) .AND. LLITERQC
      LLVARQCPWC= LVARQC(IPWCVAR,NSATEM) .AND. LLITERQC
      LLVARQCO3 = LVARQC(IO3VAR ,NSATEM) .AND. LLITERQC

!*          1.6   INTERPOLATION PREPARATION

      CALL PREINT(NMXLEN,KSET,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &            ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &            ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &            ZTSTAR5,ZT05,
     &            ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &            ZRPRE5,ZRPP5)

!*          1.7   SCREENING AND/OR SUMUP

      IF(LECMWF .AND. (ICDTYPE.EQ.NGTHR1 .OR. ICDTYPE.EQ.NGTHR2)) THEN
        LLSUMUPDZ=LSUMUPTOVS
        LLSUMUPPWC=.TRUE.
      ELSEIF(ICDTYPE.EQ.NSSMI) THEN
        LLSUMUPDZ=.FALSE.
        LLSUMUPPWC=.FALSE.
      ELSE
        LLSUMUPDZ=.TRUE.
        LLSUMUPPWC=.TRUE.
      ENDIF

      IF(LSCREEN .AND. (LLSUMUPDZ.OR.LLSUMUPPWC)) THEN

!*          1.7.1 FIND PRESSURE BOUNDS

        DO JL=1,INDZL
          ZTOPDZS(JL)=REAL(MDZLNH(JL,ISOBT1,IAREA1))
          ZBOTDZS(JL)=REAL(MDZLNL(JL,ISOBT1,IAREA1))
        ENDDO
        DO JL=1,INPWCL
          ZTOPPWCS(JL)=REAL(MPWCLNH(JL,ISOBT1,IAREA1))
          ZBOTPWCS(JL)=REAL(MPWCLNL(JL,ISOBT1,IAREA1))
        ENDDO

!*          1.7.2 COMPUTE BACKGROUND SATURATED PWC

        IF(LLSUMUPPWC) THEN
          DO JOBS=1,ILGSET
            ICOUNTH(JOBS)=INPWCL
          ENDDO
          DO JL=1,INPWCL
            DO JOBS=1,ILGSET
              ZPHOH(JOBS,JL) = ZTOPPWCS(JL)
              ZPHOL(JOBS,JL) = ZBOTPWCS(JL)
            ENDDO
          ENDDO
          DO JLEV=1,NFLEVG
            DO JOBS=1,ILGSET
              ZESOP=(RETV+1.)*FOEEWM(ZTF5(JOBS,JLEV))/ZPRESH5(JOBS,JLEV)
              ZQSF5(JOBS,JLEV)=FOQS(ZESOP)
            ENDDO
          ENDDO
          CLHUM='PWC'
          CALL PPOBSA(NMXLEN,CLHUM,KSET,ICOUNTH,ZPHOH,
     &                ZOROG,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &                ZBID,ZBID,ZTF5,ZQSF5,ZBID,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &                ZBID,ZBID,ZBID,ZBID,ZHPPH,ZBID,ZBID,ZBID,ZBID)
          CALL PPOBSA(NMXLEN,CLHUM,KSET,ICOUNTH,ZPHOL,
     &                ZOROG,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &                ZBID,ZBID,ZTF5,ZQSF5,ZBID,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &                ZBID,ZBID,ZBID,ZBID,ZHPPL,ZBID,ZBID,ZBID,ZBID)
        ENDIF

!*          1.7.3 SUM UP THICKNESS AND PWC LAYERS

        IF ( .NOT.LMFSCREEN ) THEN
          DO JOBS = 1,ILGSET
            DO JL=1,INPWCL
              ZSPWC(JL)=ZHPPL(JOBS,JL)-ZHPPH(JOBS,JL)
            ENDDO
            IABNOB = MABNOB(JOBS,KSET)
            ICURPO = MOBPNT(IABNOB)
            ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
            IF(LLSUMUPDZ) CALL THICKPWC(ROBSAR(ICURPO+1),ICMRLN
     &                   ,NVNUMB(4),INDZL,ZTOPDZS,ZBOTDZS,ZSPWC)
            IF(LLSUMUPPWC) CALL THICKPWC(ROBSAR(ICURPO+1),ICMRLN
     &                   ,NVNUMB(6),INPWCL,ZTOPPWCS,ZBOTPWCS,ZSPWC)
          ENDDO
        ENDIF
      ENDIF

!*    ------------------------------------------------------------------
!*       2.       POST-PROCESSING PREPARATION
!*                ---------------------------

!*          2.1   PRESET VARIOUS COUNTERS AND ARRAYS

      DO JOBS =1,ILGSET
        ICOUNTZ(JOBS) =0
        ICOUNTH(JOBS) =0
        ICOUNTO3(JOBS)=0
      ENDDO
      DO JL =1,NDZLAY
        DO JOBS =1,ILGSET
          ZPZOH (JOBS,JL)=50000.
          ZPZOL (JOBS,JL)=50000.
          ZPHOH (JOBS,JL)=50000.
          ZPHOL (JOBS,JL)=50000.
          ZPO3OH(JOBS,JL)=50000.
          ZPO3OL(JOBS,JL)=50000.
        ENDDO
      ENDDO

!*          2.3   EXTRACT OBSERVED PRESSURES
 
      OBS_LOOP1: DO JOBS = 1,ILGSET
        IABNOB  = MABNOB(JOBS,KSET)
        ICURPO  = MOBPNT(IABNOB)
        ICMRLN  = INTREA(ROBSAR(ICURPO+NCMRLN))
        ICMHLN  = INTREA(ROBSAR(ICURPO+NCMHLN))
        ICMBLN  = INTREA(ROBSAR(ICURPO+NCMBLN))
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
        ISOBT  = IBITS(ICMOCH,NRETTBP,NRETTOC)
        IF(LCANARI.OR.LMFSCREEN) THEN
          ICHZ =0
          ICHH =0
          ICHO3=0
        ELSE
          ICHZ =INT(PFJO(2,NSATEM,ISOBT,IDZVAR,IAREA))
          ICHH =INT(PFJO(2,NSATEM,ISOBT,IPWCVAR,IAREA))
          ICHO3=INT(PFJO(2,NSATEM,ISOBT,IO3VAR,IAREA))
        ENDIF

!*          2.3.1   LOOP OVER THE REPORT BODY

        REP_LOOP: DO JWAG=ICURPO+ICMHLN,ICURPO+ICMRLN-1,ICMBLN
          IF(ROBSAR(JWAG+NCMVAR).EQ.RMDI) CYCLE REP_LOOP
          IF (LOBCLN) THEN
            CALL FLGOBA(JWAG,LLOK)
            IF(.NOT.LLOK) CYCLE REP_LOOP
          ENDIF
          IVNM=INTREA(ROBSAR(JWAG+NCMVNM))

!*          2.3.2   EPAISSEURS CANARI

          IF ( IVNM.EQ.NVNUMB(4) .AND. (LCANARI.OR.LMFSCREEN) ) THEN
            ICOUNTZ(JOBS)=ICOUNTZ(JOBS)+1
            IF (ICOUNTZ(JOBS).GT.NDZLAY) THEN
              WRITE(NULERR,'('' *** Error in SATEM/EXTPRES DZ'')')
              WRITE(NULERR,291) JOBS,IVNM,ICOUNTZ(JOBS),NDZLAY
              CALL ABOR1('SATEM: ABOR1 CALLED')
            ENDIF
            IPOSZ(JOBS,ICOUNTZ(JOBS))   = JWAG
            ZPZOH(JOBS,ICOUNTZ(JOBS)) = ROBSAR(JWAG+NCMPPP)
            IF ( LMFSCREEN ) THEN
              ZPZOL(JOBS,ICOUNTZ(JOBS)) = ROBSAR(JWAG+NCMPRL)
            ELSE
              ZPZOL(JOBS,ICOUNTZ(JOBS)) = EXP(ROBSAR(JWAG+NCMPRL))
            ENDIF


!*          2.3.3   THICKNESS 3D-VAR
!*          Check obs pressure against model top, or list of pressures.
 
          ELSEIF (IVNM.EQ.NVNUMB(4) .AND. .NOT.LCANARI) THEN
            IF (ICHZ.NE.-1) THEN
              LLFOUND=.FALSE.
              IF(ROBSAR(JWAG+NCMPPP).LT.ZPRESF5(JOBS,1)) CYCLE REP_LOOP
              IF(.NOT.LLSUMUPDZ) THEN
                LLFOUND=.TRUE.
                IL=1
!*          Set dummy observation error = 1.0 K layer mean virtual temp.
!*          For diagnostic use only. Reject (12=invalid obs error)
!*          as these data must not be used in analysis.
                IF(LSCREEN) THEN
                  ZTVE=1.
                  ROBSAR(JWAG+NCMFOE)=-ZTVE*RD
     &              *LOG(ROBSAR(JWAG+NCMPPP)/ROBSAR(JWAG+NCMPRL))
                  ISQN=INTREA(ROBSAR(JWAG+NCMESQN))
                  CALL CHDSTA(ROBSAR(ICURPO+1),ICMRLN,ISQN,'  REJECT')
                  CALL CHDEVE(ROBSAR(ICURPO+1),ICMRLN,ISQN,ND1EVENT(12))
                ENDIF
              ELSE
                LAYER_LOOP: DO JL=1,INDZL
                  IF (NINT(ROBSAR(JWAG+NCMPPP)).EQ.
     &                MDZLNH(JL,ISOBT1,IAREA1) .AND.
     &                NINT(ROBSAR(JWAG+NCMPRL)).EQ.
     &                MDZLNL(JL,ISOBT1,IAREA1)      ) THEN
                    LLFOUND=.TRUE.
                    EXIT LAYER_LOOP
                  ENDIF
                ENDDO LAYER_LOOP
                IL=JL
              ENDIF
              IF(LLFOUND) THEN
                ICOUNTZ(JOBS)=ICOUNTZ(JOBS)+1
                IPOSZ(JOBS,ICOUNTZ(JOBS)) = JWAG
                ZPZOH(JOBS,ICOUNTZ(JOBS)) = ROBSAR(JWAG+NCMPPP)
                ZPZOL(JOBS,ICOUNTZ(JOBS)) = ROBSAR(JWAG+NCMPRL)
                ILAYX(JOBS,ICOUNTZ(JOBS)) = IL
               ENDIF
            ENDIF

!*          2.3.4   REL. HUM CANARI

          ELSEIF (IVNM.EQ.NVNUMB(58) .AND.  (LCANARI.OR.LMFSCREEN)) THEN
            ICOUNTH(JOBS)=ICOUNTH(JOBS)+1
            IF (ICOUNTH(JOBS).GT.NDZLAY) THEN
              WRITE(NULERR,'('' *** Error in SATEM/EXTPRES RH'')')
              WRITE(NULERR,291) JOBS,IVNM,ICOUNTH(JOBS),NDZLAY
              CALL ABOR1('SATEM: ABOR1 CALLED')
            ENDIF
            IPOSH(JOBS,ICOUNTH(JOBS)) = JWAG
            ZPHOH(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPPP)
            IF ( LMFSCREEN ) THEN
              ZPHOL(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPRL)
            ELSE
              ZPHOL(JOBS,ICOUNTH(JOBS)) = EXP(ROBSAR(JWAG+NCMPRL))
            ENDIF

!*          2.3.5   TOTAL PWC, 3D-VAR

          ELSEIF (IVNM.EQ.NVNUMB(6) .AND. .NOT.LCANARI
     &            .AND. ICDTYPE.EQ.NSSMI) THEN
            IF (ICHH.NE.-1) THEN
              ICOUNTH(JOBS)=ICOUNTH(JOBS)+1
              IPOSH(JOBS,ICOUNTH(JOBS)) = JWAG
              ZPHOH(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPPP)
              ZPHOL(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPRL)
            ENDIF

!*          2.3.6   PWC, 3D-VAR

          ELSEIF (IVNM.EQ.NVNUMB(6) .AND..NOT.LCANARI) THEN
            IF (ICHH.NE.-1) THEN
              DO JL=1,INPWCL
                IF (NINT(ROBSAR(JWAG+NCMPPP)).EQ.
     &              MPWCLNH(JL,ISOBT1,IAREA1) .AND.
     &              NINT(ROBSAR(JWAG+NCMPRL)).EQ.
     &              MPWCLNL(JL,ISOBT1,IAREA1)      ) THEN
                  ICOUNTH(JOBS)=ICOUNTH(JOBS)+1
                  IPOSH(JOBS,ICOUNTH(JOBS)) = JWAG
                  ZPHOH(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPPP)
                  ZPHOL(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPRL)
                ENDIF
              ENDDO
            ENDIF

!*          2.3.7   OZONE THICKNESS, 3D-VAR

          ELSEIF(IVNM.EQ.NVNUMB(68) .AND..NOT.LCANARI) THEN
            IF(ICHO3.NE.-1) THEN
              DO JL=1,INO3L
CEH Temporarily only treat total ozone, should change so that pressure
CEH uppe/lower level comes from CMA together with ozone data.
CEH                IF(NINT(ROBSAR(JWAG+NCMPPP)).EQ.
CEH     &             MO3LNH(JL,ISOBT1,IAREA1) .AND.
CEH     &             NINT(ROBSAR(JWAG+NCMPRL)).EQ.
CEH     &             MO3LNL(JL,ISOBT1,IAREA1)      ) THEN
                  IF(LSCREEN) THEN
                    ROBSAR(JWAG+NCMPPP) = 0.
                    ROBSAR(JWAG+NCMPRL) = ZPRESH5(JOBS,NFLEVG)
                  ENDIF
                  ICOUNTO3(JOBS)=ICOUNTO3(JOBS)+1
                  IPOSO3(JOBS,ICOUNTO3(JOBS)) = JWAG
                  ZPO3OH(JOBS,ICOUNTO3(JOBS)) = ROBSAR(JWAG+NCMPPP)
                  ZPO3OL(JOBS,ICOUNTO3(JOBS)) = ROBSAR(JWAG+NCMPRL)
CEH                ENDIF
              ENDDO
            ENDIF
          ENDIF

!*          2.3.9 END OF LOOPS

        ENDDO REP_LOOP
      ENDDO OBS_LOOP1

!*          2.4   FORMATS

 291  FORMAT(' JOBS = ',I5,'   IVNM = ',I5,'   ICOUNTx(JOBS) = ',
     &       I5,'   NDZLAY = ',I5)

!*    ------------------------------------------------------------------
!*       3.       POSTPROCESSING OF THE MODEL VARIABLES Z.F5(.,.) TO
!*                OBTAIN THE EQUIVALENT OF OBSERVED QUANTITIES Z.O(.,.)
!*                -----------------------------------------------------

!*          3.1   HUMIDITY (RH, PWC OR TPWC)

      IF (LCANARI) THEN
        CLHUM='H'
      ELSE
        CLHUM='PWC'
      ENDIF
      CALL PPOBSA(NMXLEN,CLHUM,KSET,ICOUNTH,ZPHOH,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,ZBID,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &            ZBID,ZBID,ZBID,ZHPPH,ZHPPH,ZBID,ZBID,ZBID,ZBID)
      CALL PPOBSA(NMXLEN,CLHUM,KSET,ICOUNTH,ZPHOL,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,ZBID,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &            ZBID,ZBID,ZBID,ZHPPL,ZHPPL,ZBID,ZBID,ZBID,ZBID)

!*          3.2   GEOPOTENTIAL

      CALL PPOBSA(NMXLEN,'Z',KSET,ICOUNTZ,ZPZOH,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,ZBID,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &            ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZZPPH,ZBID,ZBID)
      CALL PPOBSA(NMXLEN,'Z',KSET,ICOUNTZ,ZPZOL,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZBID,ZBID,ZTF5,ZQF5,ZBID,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &            ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZZPPL,ZBID,ZBID)

!*          3.3   TOTAL OZONE

      CALL PPOBSA(NMXLEN,'TO3',KSET,ICOUNTO3,ZPO3OH,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &            ZBID,ZBID,ZBID,ZBID,ZO3F5,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &            ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZO3PPH)
      CALL PPOBSA(NMXLEN,'TO3',KSET,ICOUNTO3,ZPO3OL,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,
     &            ZBID,ZBID,ZBID,ZBID,ZO3F5,
     &            ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &            ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZBID,ZO3PPL)
!*    ------------------------------------------------------------------
!*       4.       COMPUTATION OF THE DEPARTURES (OBS-MODEL), THE COST
!*                FUNCTION AND GRADIENTS WITH RESPECT TO THE POST-
!*                -PROCESSED QUANTITIES
!*                ---------------------------------------------------

!*          4.1   OPTIONAL COMPUTATION OF THE MODEL ERRORS AT OBS POINTS
!                 (NOT IMPLEMENTED YET)

      IF ( LCANARI .OR. LMFSCREEN ) THEN
        ICOUCHE = 0
        CALL CALVER(KSET,IPOSZ,ZPZOH,ICOUNTZ,ZPRESF5,NCMFGE,ICOUCHE)
        CALL CALVER(KSET,IPOSH,ZPHOH,ICOUNTH,ZPRESF5,NCMFGE,ICOUCHE)
        ICOUCHE = 1
        CALL CALVER(KSET,IPOSZ,ZPZOL,ICOUNTZ,ZPRESF5,NCMRBOE,ICOUCHE)
        CALL CALVER(KSET,IPOSH,ZPHOL,ICOUNTH,ZPRESF5,NCMRBOE,ICOUCHE)
      ENDIF

!*          4.1.1 JO NOT DONE FOR CANARI

      LLJO=.NOT.(LCANARI.OR.LMFSCREEN)
      LLVCORRDZ=LLSUMUPDZ .AND. LLJO
      IF(LLJO) THEN
        ALLOCATE(ZCORV(NDZLAY,NDZLAY))
        ALLOCATE(ZCORI(NDZLAY,NDZLAY))
      ENDIF

!*          4.2   LOOP OVER OBSERVATIONS

      OBS_LOOP2: DO JOBS = 1,ILGSET
        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
        ISOBT  = IBITS(ICMOCH,NRETTBP,NRETTOC)
        IF ( LCANARI .OR. LMFSCREEN ) THEN
          ICHZ=0
          ICHH=0
          ICHO3=0
        ELSE
          ICHZ =INT(PFJO(2,NSATEM,ISOBT,IDZVAR,IAREA))
          ICHH =INT(PFJO(2,NSATEM,ISOBT,IPWCVAR,IAREA))
          ICHO3=INT(PFJO(2,NSATEM,ISOBT,IO3VAR,IAREA))
        ENDIF

!*          4.2.1 DZ DEPARTURE

        ICOUNT=0
        ISIMTY(JOBS)=NMDI
        CALL DEPART(NMXLEN,NDZLAY,NDZLAY,
     &              ICHZ,JOBS,KSET,ICOUNT,ICOUNTZ,IPOSZ,
     &              IDZVAR,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPZOH,ZPZOL,
     &              ZZPPH,ZZPPL,ZPRESH5,ISIMTY)

!*          4.2.2  DZ COST-FUNCTION COMPUTATION AND VARQC
!*                 IADDZ is retained to stay close to UPPERAIR code.

        IF (LLJO .AND. ICOUNT.NE.0) THEN
          IADDZ=1
          IF(LLVCORRDZ) THEN
!                  Contract vertical correlation matrix
            DO J2=1,ICOUNT
              DO J1=1,ICOUNT
                ZCORV(J1,J2)=VDZCOR(ILAYX(JOBS,J1),ILAYX(JOBS,J2)
     &                             ,ISOBT,IAREA)
                ZCORI(J1,J2)=ZCORV(J1,J2)
              ENDDO
              ZOM1DEP(IADDZ-1+J2)=ZDEP(IADDZ-1+J2)
            ENDDO
!                  Compute ZOM1DEP (NAG linear equation solver)
            INFO=0
            CALL F07FDF('L',ICOUNT,ZCORI,NDZLAY,INFO)
            IF(INFO.NE.0) CALL ABOR1('SATEM: CHOLESKI ERROR')
            CALL F07FEF('L',ICOUNT,1,ZCORI,NDZLAY,ZOM1DEP,NDZLAY,INFO)
            IF(INFO.NE.0) CALL ABOR1('SATEM: INVERSION ERROR')
          ELSE
            ZOM1DEP(1:ICOUNT)=ZDEP(1:ICOUNT)
          ENDIF
!                  JO and VarQC
          CALL JOCOST(0,NSATEM,IABNOB,
     &                ZDEP(IADDZ),ZOM1DEP(IADDZ),ICOUNTZ(JOBS),
     &                ZAQC(IADDZ),ZLQC(IADDZ),LLVARQCDZ,
     &                PFJO(1,NSATEM,ISOBT,IDZVAR,IAREA),
     &                PFJO(2,NSATEM,ISOBT,IDZVAR,IAREA),
     &                ZQCW(IADDZ),ZOM1DEPQC(IADDZ),LLVCORRDZ,
     &                ZCORV,NDZLAY)
          CALL SETQCCMA(NMXLEN,NDZLAY,NDZLAY,LLVARQCDZ
     &                 ,JOBS,ICURPO,ICOUNTZ,IPOSZ
     &                 ,ZOM1DEPQC(IADDZ),ZQCW(IADDZ))
          IF(LLVARQCDZ)
     &     CALL PRTQC(NMXLEN,NDZLAY,NDZLAY
     &               ,JOBS,ICURPO,ICOUNTZ,' DZ'
     &               ,ZDEP(IADDZ),ZOM1DEP(IADDZ),ZOM1DEPQC(IADDZ)
     &               ,ZSTDEV(IADDZ),ZPZOL,ZQCW(IADDZ))
        ENDIF

!*          4.2.3 RH/PWC DEPARTURE
 
        ICOUNT=0
        CALL DEPART(NMXLEN,NDZLAY,NDZLAY,
     &              ICHH,JOBS,KSET,ICOUNT,ICOUNTH,IPOSH,
     &              IPWCVAR,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPHOH,ZPHOL,
     &              ZHPPH,ZHPPL,ZPRESH5,ISIMTY)
 
!*          4.2.4  PWC COST-FUNCTION COMPUTATION AND VARQC

        IF (LLJO .AND. ICOUNT.NE.0) THEN
          ZOM1DEP(1:ICOUNT)=ZDEP(1:ICOUNT)
          IADDP=1
          LLVCORRPWC=.FALSE.

          CALL JOCOST(0,NSATEM,IABNOB,
     &                ZDEP(IADDP),ZOM1DEP(IADDP),ICOUNTH(JOBS),
     &                ZAQC(IADDP),ZLQC(IADDP),LLVARQCPWC,
     &                PFJO(1,NSATEM,ISOBT,IPWCVAR,IAREA),
     &                PFJO(2,NSATEM,ISOBT,IPWCVAR,IAREA),
     &                ZQCW(IADDP),ZOM1DEPQC(IADDP),LLVCORRPWC,ZZ,1)
          CALL SETQCCMA(NMXLEN,NDZLAY,NDZLAY,LLVARQCPWC
     &                 ,JOBS,ICURPO,ICOUNTH,IPOSH
     &                 ,ZOM1DEPQC(IADDP),ZQCW(IADDP))
          IF(LLVARQCPWC)
     &     CALL PRTQC(NMXLEN,NDZLAY,NDZLAY
     &               ,JOBS,ICURPO,ICOUNTH,'PWC'
     &               ,ZDEP(IADDP),ZOM1DEP(IADDP),ZOM1DEPQC(IADDP)
     &               ,ZSTDEV(IADDP),ZPHOL,ZQCW(IADDP))
        ENDIF

!*          4.2.5 O3 DEPARTURE

        ICOUNT=0
        CALL DEPART(NMXLEN,NDZLAY,NDZLAY,
     &   ICHO3,JOBS,KSET,ICOUNT,ICOUNTO3,IPOSO3,
     &   IO3VAR,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPO3OH,ZPO3OL,
     &   ZO3PPH,ZO3PPL,ZPRESH5,ISIMTY)

!*          4.2.6  O3 COST-FUNCTION COMPUTATION AND VARQC

        IF(LLJO .AND. ICOUNT.NE.0) THEN
          ZOM1DEP(1:ICOUNT)=ZDEP(1:ICOUNT)
          IADDO3=1
          LLVCORRO3=.FALSE.

          CALL JOCOST(0,NSATEM,IABNOB,
     &     ZDEP(IADDO3),ZOM1DEP(IADDO3),ICOUNTO3(JOBS),
     &     ZAQC(IADDP),ZLQC(IADDP),LLVARQCO3,
     &     PFJO(1,NSATEM,ISOBT,IO3VAR,IAREA),
     &     PFJO(2,NSATEM,ISOBT,IO3VAR,IAREA),
     &     ZQCW(IADDO3),ZOM1DEPQC(IADDO3),LLVCORRO3,ZZ,1)
          CALL SETQCCMA(NMXLEN,NDZLAY,NDZLAY,LLVARQCO3
     &     ,JOBS,ICURPO,ICOUNTO3,IPOSO3
     &     ,ZOM1DEPQC(IADDO3),ZQCW(IADDO3))
          IF(LLVARQCO3)
     &     CALL PRTQC(NMXLEN,NDZLAY,NDZLAY
     &     ,JOBS,ICURPO,ICOUNTO3,'TO3'
     &     ,ZDEP(IADDO3),ZOM1DEP(IADDO3),ZOM1DEPQC(IADDO3)
     &     ,ZSTDEV(IADDO3),ZPO3OL,ZQCW(IADDO3))
        ENDIF

!*          4.2.9 CLOSE THE OBS. SET LOOP

      ENDDO OBS_LOOP2
      IF (LLJO) THEN
        DEALLOCATE(ZCORV)
        DEALLOCATE(ZCORI)
      ENDIF

!*    ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SATEM
