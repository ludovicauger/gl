      SUBROUTINE UPPERAIR(KSET,PFJO)

!**** *UPPERAIR* - OPERATOR ROUTINE FOR UPPER AIR OBSERVATIONS.

!     D. VASILJEVIC           ECMWF          29/01/91

!     PURPOSE
!     -------

!        TREATS ONE SET OF UPPER AIR OBSERVATIONS, PERFORMING THE
!     FOLLOWING TASKS:
!         1. PREPARE FOR INTERPOLATION IN VERTICAL
!         2. EXTRACT OBSERVED PRESSURES
!         3. PERFORM POST-PROCESSING FOR THE REQUIRED PARAMETERS AT
!            OBSERVED PRESSURES
!         4. FIND OUT OBS. DEPARTURES
!         5. CALCULATE THE CONTRIBUTION TO THE COST FUNCTION
!            INCORPORATING VARIATIONAL QUALITY CONTROL

!     THIS ROUTINE CAN BE USED BY THE FRENCH O.I., THE FRENCH VAR.
!     AND THE ECMWF VAR.

!**   INTERFACE
!     ---------

!     *CALL* *UPPERAIR(KSET,PFJO)*
!     WHERE KSET  = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED (INPUT)
!           PFJO  = TABLE TO STORE THE COST FUNCTIONS OF ONE PARTICULAR
!                   TASK (INPUT/OUTPUT).

!        ALSO THE CONTENTS OF YOMMVO, YOMOBA, YOMOBSET ARE AN IMPLICIT
!     INPUTS. THE TABLES OF YOMMVO ARE ALSO USED TO STORE THE GRADS,
!     THEY ARE AN IMPLICIT OUTPUTS.

!        UPPERAIR IS CALLED FROM TASKOB

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        PREINT  - PREPARE INTERPOLATION
!        PREINTC - PREPARE CLOUD INTERPOLATION
!        PRETS   - PREPARE Ts
!        EXTPRES - EXTRACT OBSERVED PRESSURES
!        PPOBSA  - ANALOGUES OF OBSERVED VALUES
!        DEPART  - OBS. DEPARTURES
!        COMATP  - OBS. ERROR CORRELATION MATRIX INVERTION
!        JOCOST  - COST FUNCTION ASSIGMENT
!        PRTQC   - PRINT VarQC REJECTION INFORMATION

!**   MODIFICATIONS
!     -------------
!     Ad Stoffelen    10/08/93 ECMWF - Allow no simulated data for P > Ps
!     J-N Thepaut   ECMWF  - Allows for being called in the TL integration.
!     Mike Fisher   04/04/95 ECMWF - move adjoint to a separate routine
!     Heikki Jarvinen 15/09/95 ECMWF - New CMA- file format
!     Heikki Jarvinen 15/09/95 ECMWF - Evaluate first guess error for q
!     Heikki Jarvinen 15/09/95 ECMWF - Change vert.coordinate for PILOTs
!     Erik Andersson  07/12/95 ECMWF - Introducing Variational QC
!     Erik Andersson  11/12/95 ECMWF - Remove st.lables Reset indentation
!     L. Isaksen      20/02/96 ECMWF - NFLEV --> NFLEVG
!     M. Fisher       09/05/96 ECMWF - DEPARTST -> DEPART
!     R. El Khatib    30/06/97 Update APACHE interface

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEV    ,NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN
      USE YOMVAR   , ONLY : NITER    ,NSIM4D   ,NITER4D
      USE YOMCMA   , ONLY : NMXNVO   ,NMXVAR   ,NMXOTP
      USE YOMCT0   , ONLY : LCANARI  ,LOBSREF  ,LSCREEN
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCST   , ONLY : RG       ,RATM
      USE YOMSTA   , ONLY : RDTDZ1
      USE YOMPHY   , ONLY : LNEIGE
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMOCH   ,NCMALT   ,NCDTBP   ,NCDTOC   ,
     &            NARETBP  ,NARETOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMFGE   ,
     &            NCMRBOE
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMMVO   , ONLY : GOSTS
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMOBCLN , ONLY : RPREG
      USE YOMCOSJO , ONLY : NVAR     ,NITERQC  ,LVARQC
      USE YOMEROB  , ONLY : NFCOMA   ,NMXXENT  ,NMXYENT  ,NWINDE   ,
     &            NUENTR   ,NVENTR   ,NMASHE   ,NTENTR   ,NHENTR   ,
     &            NZENTR   ,NCLOUE   ,NCLWENTR ,NCCENTR  ,NPRESE   ,
     &            NSPEHE   ,NQENTR
      USE YOMCOCTP , ONLY : NAIREP   ,NSATOB   ,NTEMP    ,NPILOT
      USE YOMLUN   , ONLY : NULOUT
      USE QACTEX   , ONLY : LCAPACH
      USE YOMOBS   , ONLY : LOBCLN

      IMPLICIT LOGICAL(L)

      CHARACTER*8 CLTSUR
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
!   ZTS5    :   ................... (SEE PRETS)

      REAL
     & ZPRESH5 (NMXLEN,0:NFLEVG     ),ZPRESF5 (NMXLEN,  NFLEVG     )
     & ,ZGEOPH5 (NMXLEN,0:NFLEVG     ),ZGEOPF5 (NMXLEN,  NFLEVG     )
     & ,ZPXP5   (NMXLEN,0:NFLEVG,NPPM),ZPXPD5  (NMXLEN,0:NFLEVG,NPPM)
     & ,ZPXZ5   (NMXLEN,0:NFLEVG,NPPM),ZPXZD5  (NMXLEN,0:NFLEVG,NPPM)
     & ,ZALPH5  (NMXLEN,  NFLEVG     ),ZLNPR5  (NMXLEN,  NFLEVG     )
     & ,ZDELP5  (NMXLEN,  NFLEVG     ),ZRDELP5 (NMXLEN,  NFLEVG     )
     & ,ZRTGR5  (NMXLEN,  NFLEVG     )
     & ,ZRPRE5  (NMXLEN,  NFLEVG     ),ZRPP5   (NMXLEN,  NFLEVG     )
     & ,ZT05    (NMXLEN             ),ZTSTAR5 (NMXLEN             )
     & ,ZTS5    (NMXLEN             )
     & ,ZOROG   (NMXLEN             )

!   ZUF5   :   MODEL U AT OBS POINTS OF AN OBS. SET KSET
!   ZVF5   :   MODEL V .................................
!   ZTF5   :   MODEL T .............................
!   ZQF5   :   MODEL Q..............................
!   ZCLWF5 :   MODEL CLW............................
!   ZCCF5  :   MODEL CC.............................
!   ZXF5   :   DUMMY

      REAL
     & ZUF5  (NMXLEN,0:NFLEVG),ZVF5  (NMXLEN,0:NFLEVG)
     & ,ZTF5  (NMXLEN,0:NFLEVG),ZQF5  (NMXLEN,0:NFLEVG)
     & ,ZCLWF5(NMXLEN,0:NFLEVG),ZCCF5 (NMXLEN,0:NFLEVG)
      REAL ZXF5(NMXLEN,0:NFLEVG)

!   ZCP5    :   Cp
!   ZRF5    :   R
!   ZKAP5   :

      REAL
     & ZCP5     (NMXLEN,NFLEVG  ),ZRF5     (NMXLEN,NFLEVG  )
     & ,ZKAP5    (NMXLEN,NFLEVG  )

!   ZUPP   :   U POST-PROCESSED - ALSO USED TO STORE (OVERWRITE) GRAD.
!   ZVPP   :   V .....................................................
!   ZTPP   :   T .....................................................
!   ZHPP   :   RH ....................................................
!   ZQPP   :   Q  ....................................................
!   ZHPPH  :   RH ....................................................
!   ZHPPL  :   RH ....................................................
!   ZZPP   :   Z .....................................................
!   ZPPP   :   P .....................................................
!   ZCLWPP :   CLW.....................................................
!   ZCCPP  :   CC .....................................................
!   ZTCCPP :   TCC ....................................................
!   ZXPP   :   DUMMY
!   ZXPP2  :   DUMMY

      REAL
     & ZUPP  (NMXLEN,NMXNVO),ZVPP  (NMXLEN,NMXNVO)
     & ,ZTPP  (NMXLEN,NMXNVO),ZZPP  (NMXLEN,NMXNVO)
     & ,ZPPP  (NMXLEN,NMXNVO)
     & ,ZCLWPP(NMXLEN,NMXNVO),ZCCPP (NMXLEN,NMXNVO),ZTCCPP(NMXLEN,
     &  NMXNVO)
     & ,ZHPPH (NMXLEN,NMXNVO)
     & ,ZHPPL (NMXLEN,NMXNVO)
     & ,ZHPP  (NMXLEN,NMXNVO),ZQPP  (NMXLEN,NMXNVO)
      REAL ZXPP(NMXLEN,NMXNVO), ZXPP2(NMXLEN,NMXNVO,0:1)

!   ZPUO   :  U OBSERVED PRESSURE LEVELS
!   ZPVO   :  V ........................
!   ZPTO   :  T.........................
!   ZPHO   :  RH .......................
!   ZPQO   :  Q  .......................
!   ZPHOH  :  RH .......................
!   ZPHOL  :  RH .......................
!   ZPZO   :  Z ........................
!   ZPPO   :  P ........................
!   ZPCLWO :  CLW.......................
!   ZPCCO  :  CC........................
!   ZPRO   :  TOTAL.....................
!   ZPRO2  :  MODIFIED..................


      REAL
     & ZPUO  (NMXLEN,NMXNVO),ZPVO  (NMXLEN,NMXNVO)
     & ,ZPTO  (NMXLEN,NMXNVO),ZPZO  (NMXLEN,NMXNVO)
     & ,ZPPO  (NMXLEN,NMXNVO)
     & ,ZPCLWO(NMXLEN,NMXNVO),ZPCCO (NMXLEN,NMXNVO)
     & ,ZPHOH (NMXLEN,NMXNVO)
     & ,ZPHOL (NMXLEN,NMXNVO)
     & ,ZPHO  (NMXLEN,NMXNVO),ZPQO  (NMXLEN,NMXNVO)
     & ,ZPRO  (NMXLEN,NMXNVO)
     & ,ZPRO2 (NMXLEN,NMXNVO)

!   IPOSU  :  LOCATION OF A GIVEN U IN THE ARRAY R(M)OBSAR
!   IPOSV  :  ................... V ......................
!   IPOST  :  ................... T ......................
!   IPOSH  :  ................... RH .....................
!   IPOSQ  :  ................... Q  .....................
!   IPOSHH :  ................... RH .....................
!   IPOSZ  :  ................... Z ......................
!   IPOSP  :  ................... P ......................
!   IPOSCLW:  ...................CLW......................
!   IPOSCC :  ...................CC ......................

      INTEGER
     & IPOSU  (NMXLEN,NMXNVO),IPOSV  (NMXLEN,NMXNVO)
     & ,IPOST  (NMXLEN,NMXNVO),IPOSH  (NMXLEN,NMXNVO)
     & ,IPOSZ  (NMXLEN,NMXNVO),IPOSHH (NMXLEN,NMXNVO)
     & ,IPOSCLW(NMXLEN,NMXNVO),IPOSCC (NMXLEN,NMXNVO)
     & ,IPOSP  (NMXLEN,NMXNVO),IPOSQ  (NMXLEN,NMXNVO)

!   INJECU  :  LOCATION OF A GIVEN U IN THE ARRAY ZPRO
!   INJECV  :  ................... V .................
!   INJECT  :  ................... T .................
!   INJECH  :  ................... RH ................
!   INJECZ  :  ................... Z .................
!   INJECP  :  ................... P .................
!   INJECCLW:  ................... CLW.................
!   INJECCC :  ................... CC.................

      INTEGER
     & INJECU  (NMXLEN,NMXNVO),INJECV  (NMXLEN,NMXNVO)
     & ,INJECT  (NMXLEN,NMXNVO),INJECH  (NMXLEN,NMXNVO)
     & ,INJECZ  (NMXLEN,NMXNVO),INJECCLW(NMXLEN,NMXNVO)
     & ,INJECP  (NMXLEN,NMXNVO),INJECQ  (NMXLEN,NMXNVO)
     & ,INJECCC (NMXLEN,NMXNVO)

!   ICOUNTU :  NUMBER OF U'S TO TREAT IN A GIVEN SET
!   ICOUNTV :  ......... V'S .......................
!   ICOUNTT :  ......... T'S .......................
!   ICOUNTH :  ......... RH'S ......................
!   ICOUNTQ :  ......... Q'S .......................
!   ICOUNTHH:  ......... RH'S ......................
!   ICOUNTZ :  ......... Z'S .......................
!   ICOUNTP :  ......... P'S .......................
!   ICOUNTLW:  ......... CLW'S .....................
!   ICOUNTCC:  ......... CC'S ......................
!   ICOUNTR :  TOTAL NUMBER ........................

      INTEGER
     & ICOUNTU (NMXLEN),ICOUNTV (NMXLEN),ICOUNTT (NMXLEN)
     & ,ICOUNTH (NMXLEN),ICOUNTZ (NMXLEN),ICOUNTHH(NMXLEN)
     & ,ICOUNTR (NMXLEN),ICOUNTLW(NMXLEN),ICOUNTCC(NMXLEN)
     & ,ICOUNTP (NMXLEN),ICOUNTQ (NMXLEN)

!   ISOBTY  :  ==> SUB OBSERVATION TYPE (SEE DOC),
!   ISIMTY  :  ==> SIMULATION OBSERVATION TYPE,
!              0  = ANY OBSERVATION SIMULATION, BUT
!              1  = DOPPLER WIND LIDAR OBSERVATION SIMULATION
!   IAREA   :  GEOGRAFICAL LOCATION OF THE OBSERVATIONS (SEE DOC)

      INTEGER
     & ISOBTY(NMXLEN),ISIMTY(NMXLEN),IAREA(NMXLEN)

!   ZDEP    : CONTAINS (OBS-MODEL) FOR A GIVEN OBSERVATION
!   ZSTDEV  : OBSERVATION ERROR STANDARD DEVIATION FOR A GIVEN OBS.
!   ZAQC    : PROBABILITY FOR GROSS ERROR
!   ZLQC    : RANGE OF POSSIBLE VALUES (+/- ZL) EXPRESSED IN STANDARD DEV

      REAL
     & ZDEP  (NMXXENT*NMXNVO),ZSTDEV(NMXXENT*NMXNVO)
     & ,ZAQC  (NMXXENT*NMXNVO),ZLQC  (NMXXENT*NMXNVO)

!   ZOM1W   :  INVERSE OF THE OBS. ERROR CORRELATION MATRIX (WIND)
!   ZOM1THZ :  INVERSE OF THE OBS. ERROR CORRELATION MATRIX (T,H,Z)
!   ZOM1CL  :  INVERSE OF THE OBS. ERROR CORRELATION MATRIX (CLOUD)
!   ZOM1P   :  INVERSE OF THE OBS. ERROR CORRELATION MATRIX (PESSURE)
!   ZOZ     :  THE OBS. ERROR CORRELATION MATRIX (Z)

      REAL
     & ZOM1W  (NWINDE*NMXNVO,NWINDE*NMXNVO)
     & ,ZOM1THZ(NMASHE*NMXNVO,NMASHE*NMXNVO)
     & ,ZOM1CL (NCLOUE*NMXNVO,NCLOUE*NMXNVO)
     & ,ZOM1P  (NPRESE*NMXNVO,NPRESE*NMXNVO)
     & ,ZOM1Q  (NSPEHE*NMXNVO,NSPEHE*NMXNVO)
     & ,ZOZ    (NMASHE*NMXNVO,NMASHE*NMXNVO)

!   ZOM1DEP:   CONTAINS THE TERM O-1*(OBS-MODEL)
!   ZOM1DEPQC: CONTAINS THE TERM O-1*(OBS-MODEL) with VarQC
!   ZQCW   :   Var QC WEIGHT (between 0 and 1) - a diagnostic

      REAL
     & ZOM1DEP(NMXXENT*NMXNVO),ZOM1DEPQC(NMXXENT*NMXNVO)
     & ,ZQCW   (NMXXENT*NMXNVO)
      REAL
     & ZQZQ (NMXLEN,NMXNVO),ZEPS2(NMXLEN)  ,ZORO2(NMXLEN),ZTS1 (NMXLEN)
     & ,ZVAH2(0:NMXNVO)     ,ZVBH2(0:NMXNVO),ZTS2 (NMXLEN),ZTS00(NMXLEN)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------
!*
!        1.       COMPUTATIONS OF AUX. ARRAYS
!                 ---------------------------

      ICOUNT   = 0
      IOBSTYPE = MTYPOB(KSET)

!*          1.0   TEMPORARY PRESET

      LLFJO  =.TRUE.
      LLAPACH=.FALSE.
!     IF(LSIMOB) THEN
!  here we need a proper switch for simulating data in obs comparism mode !
!        LLFJO =.FALSE.
!     ENDIF
      IF(LCANARI) THEN
        LLVARIAT=.FALSE.
        LLFJO  =.FALSE.
        IF(LCAPACH.AND.(IOBSTYPE.EQ.NTEMP.OR.IOBSTYPE.EQ.NPILOT)) THEN
          LLAPACH=.TRUE.
        ENDIF
      ELSE
        LLVARIAT=.TRUE.
      ENDIF

!*          1.0.1 CHOICE BETWEEN Tstar AND Ts FOR HEIGHT
!                 OPERATOR (ECMWF USE)

      CLTSUR = 'TSTAR'
      IF(.NOT.LCANARI) THEN
        IF(NSIM4D.EQ.0.AND.KSET.EQ.1) THEN
          WRITE(NULOUT,'('' *** UPPERAIR:'')')

          WRITE(NULOUT,'(''     TEMPERATURE USED FOR'',
     &                   '' Z EXTRAPOLATION: '',A)') CLTSUR
        ENDIF
      ENDIF

!*          1.1   INTERPOLATION PREPARATION

!*          1.1.0 ZERO ARRAYS

!*          1.1.2 PREPARATION

      CALL PREINT(KSET,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &            ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &            ZUF5,ZVF5,ZTF5,ZQF5,
     &            ZTSTAR5,ZT05,
     &            ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &            ZRPRE5,ZRPP5)
      IF(.NOT.LCANARI) THEN
        CALL PREINTC(KSET,NMXLEN,ZCLWF5,ZCCF5)
        CALL PRETS  (KSET,ZTS5)
      ENDIF

!*          1.2   ASSIGN FIRST GUESS PRESSURE TO PILOT REPORTS

      IF(LSCREEN .AND. IOBSTYPE.EQ.NPILOT) THEN

!*             1.2.0   PRESET COUNTERS AND ARRAYS

        DO J1 = 1, NMXLEN
          ICOUNTP(J1) = 0
          DO J2 = 1, NMXNVO
            ZPPO(J1,J2) = 50000.
          ENDDO
        ENDDO

!*             1.2.1   LOOP OVER THE SET AND EXTRACT THE HEIGHT OF OBSERVATION

        DO JOBS = 1, MLNSET(KSET)
          CALL EXHEIZ2P('GET',NMXLEN,NMXNVO,JOBS,KSET,ICOUNTP
     &                 ,IPOSP,ZPPO)
        ENDDO

!*             1.2.4   POST-PROCESS THE HEIGHTS TO PRESSURES

        ISELE   = 1
        LLEXTLI = .FALSE.
        CALL PPOBSAZ('PS',KSET,ICOUNTP,ZPPO,
     &                ZOROG,ISELE,LLEXTLI,
     &                ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,
     &                ZTSTAR5,
     &                ZPPP)

!*             1.2.5   PRESET COUNTER

        DO J1 = 1, NMXLEN
          ICOUNTP(J1) = 0
        ENDDO

!*             1.2.6   LOOP OVER THE SET AND INSERT THE PRESSURE OF OBSERVATION

        DO JOBS = 1, MLNSET(KSET)
          CALL EXHEIZ2P('PUT',NMXLEN,NMXNVO,JOBS,KSET,ICOUNTP
     &                 ,IPOSP,ZPPP)
        ENDDO

      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       POST-PROCESSING PREPARATION
!                 ---------------------------

!*          2.0   PRESET VARIOUS COUNTERS AND ARRAYS

      DO J01 =1,NMXLEN
        ICOUNTU (J01)=0
        ICOUNTV (J01)=0
        ICOUNTZ (J01)=0
        ICOUNTP (J01)=0
        ICOUNTH (J01)=0
        ICOUNTQ (J01)=0
        ICOUNTLW(J01)=0
        ICOUNTCC(J01)=0
        ICOUNTHH(J01)=0
        ICOUNTT (J01)=0
        ICOUNTR (J01)=0
      ENDDO

      DO J02 =1,NMXNVO
        DO J01 =1,NMXLEN
          ZPUO  (J01,J02)=50000.
          ZPVO  (J01,J02)=50000.
          ZPZO  (J01,J02)=50000.
          ZPPO  (J01,J02)=50000.
          ZPCLWO(J01,J02)=50000.
          ZPCCO (J01,J02)=50000.
          ZPHO  (J01,J02)=50000.
          ZPQO  (J01,J02)=50000.
          ZPHOH (J01,J02)=50000.
          ZPHOL (J01,J02)=50000.
          ZPTO  (J01,J02)=50000.
          ZPRO  (J01,J02)=50000.
          ZPRO2 (J01,J02)=50000.

          INJECU  (J01,J02)=0
          INJECV  (J01,J02)=0
          INJECT  (J01,J02)=0
          INJECH  (J01,J02)=0
          INJECZ  (J01,J02)=0
          INJECP  (J01,J02)=0
          INJECCLW(J01,J02)=0
          INJECCC (J01,J02)=0

        ENDDO
      ENDDO

!*          2.1   LOOP OVER OBSERVATIONS

      OBS_LOOP1: DO JOBS = 1,MLNSET(KSET)

!*          2.2   FIND OUT OBSERVATION POINTER

        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)

!*          2.3   FIND OUT OBSERVATION AREA, CDTYPE, OBS OROGRAPHY AND TS
!                 IF SIMULATION THEN WHEN OROGRAPHY MISSING REPLACE BY MODEL'S

        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA(JOBS)= IBITS(ICMOCH,NARETBP,NARETOC)
        ICDTYP     = IBITS(ICMOCH,NCDTBP ,NCDTOC )
        IF(LCANARI.OR..NOT.LECMWF) IAREA(JOBS)=1
        ZORO2(JOBS)=ROBSAR(ICURPO+NCMALT)*RG
        IF(ABS(ZORO2(JOBS)).GT.88070.) THEN
          ZORO2(JOBS)=ZOROG(JOBS)
          ROBSAR(ICURPO+NCMALT) = ZOROG(JOBS)/RG
        ENDIF
        ZTS1(JOBS)=GOSTS(MAPOMM(IABNOB))

        IF( .NOT.LCANARI .AND. NSIM4D .EQ. 0 .AND. LOBCLN) THEN
          RPREG(KSET,JOBS) = ZPRESH5(JOBS,NFLEV)
        ENDIF

!*          2.4   FIND OUT SUB-OBSERVATION AND SIMULATION OBSERVATION
!                   TYPE FOR EACH OBSERVATION

!*          2.4.1 AIREP
!                 IF NORMAL AIREP   ---> ISOBTY=1
!                 IF ASDAR          ---> ISOBTY=2
!                 NOT IMPLEMENTED YET :  ISOBTY=1 FOR THE MOMENT
!                 ALL               ---> ISIMTY=0

        IF(IOBSTYPE.EQ.NAIREP) THEN
          ISOBTY(JOBS)=1
          ISIMTY(JOBS)=0
        ENDIF

!*          2.4.2 SATOB
!                 NOT IMPLEMENTED YET :  ISOBTY=1 FOR THE MOMENT
!                 ALL               ---> ISIMTY=0

        IF(IOBSTYPE.EQ.NSATOB) THEN
          ISOBTY(JOBS)=1
          ISIMTY(JOBS)=0
        ENDIF

!*          2.4.3 TEMP AND PILOT
!                 IF GOOD QUALITY   ---> ISOBTY=1
!                 IF MEDIUM QUALITY ---> ISOBTY=2
!                 IF POOR QUALITY   ---> ISOBTY=3
!                 NOT IMPLEMENTED YET :  ISOBTY=1 FOR THE MOMENT
!                 ALL               ---> ISIMTY=0 , BUT
!                 IF SIMULATED DWL  ---> ISIMTY=1

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT    ) THEN
          ISOBTY(JOBS)=1
          ISIMTY(JOBS)=0
          IF(IOBSTYPE.EQ.NTEMP .AND.
     &     (ICDTYP.EQ.183 .OR. ICDTYP.EQ.185) ) ISIMTY(JOBS)=1
        ENDIF

!*          2.5   EXTRACT OBSERVED PRESSURES

        IF(LCANARI) THEN
          ICHU  = 0
          ICHV  = 0
          ICHZ  = 0
          ICHT  = 0
          ICHH  = 0
          ICHQ  = 0
          ICHP  =-1
          ICHCLW=-1
          ICHCC =-1
        ELSE
          ICHU  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 1),
     &     IAREA(JOBS)))
          ICHV  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 2),
     &     IAREA(JOBS)))
          ICHZ  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 8),
     &     IAREA(JOBS)))
          ICHT  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 7),
     &     IAREA(JOBS)))
          ICHH  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(10),
     &     IAREA(JOBS)))
          ICHQ  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(19),
     &     IAREA(JOBS)))
          ICHP  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(16),
     &     IAREA(JOBS)))
          ICHCLW= INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(17),
     &     IAREA(JOBS)))
          ICHCC = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(18),
     &     IAREA(JOBS)))
        ENDIF
        IF(ICHU.NE.ICHV) THEN
          WRITE(NULOUT,'('' *** ERROR IN UPPERAIR/EXTPRES;'',
     &     '' U/V EXTRACTION NOT THE SAME'')')
          CALL ENDRUN
        ENDIF

!*          2.5.1 U COMPONENT PRESSURES

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          IF(ICHU.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(1),ICOUNTU
     &       ,IPOSU,ZPUO)
          ENDIF
        ENDIF

!*          2.5.2 V COMPONENT

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          IF(ICHV.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(2),ICOUNTV
     &       ,IPOSV,ZPVO)
          ENDIF
        ENDIF

!*          2.5.3 GEOPOTENTIAL

        IF(IOBSTYPE.EQ.NTEMP) THEN
          IF(ICHZ.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(3),ICOUNTZ
     &       ,IPOSZ,ZPZO)
          ENDIF
        ENDIF

!*          2.5.4 REL. HUMIDITY

        IF(IOBSTYPE.EQ.NTEMP) THEN
          IF(LCANARI) THEN
            IRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
            IHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
            IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
            DO JWAG=ICURPO+IHLN,ICURPO+IRLN-1,IBLN
              IVNM = INTREA(ROBSAR(JWAG+NCMVNM))
              IF(IVNM.EQ.NVNUMB(58)) THEN
                ICOUNTHH(JOBS)=ICOUNTHH(JOBS)+1
                IF(ICOUNTHH(JOBS).GT.NMXNVO) THEN
                  WRITE(NULOUT,'('' *** ERROR IN UPPERAIR/EXTPRES'')')
                  CALL ABOR1('UPPERAIR: ABOR1 CALLED')
                ENDIF
                IPOSHH(JOBS,ICOUNTHH(JOBS)) = JWAG
!-hj
!-hj To be sorted out
!-hj
!-hj          ZPHOH(JOBS,ICOUNTHH(JOBS)) = ROBSAR(JWAG+NCMPOB)
                ZPHOH(JOBS,ICOUNTHH(JOBS)) = ROBSAR(JWAG+NCMPPP)
                ZPHOL(JOBS,ICOUNTHH(JOBS)) = ROBSAR(JWAG+NCMPRL)
              ENDIF

            ENDDO

            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(5),ICOUNTH
     &       ,IPOSH,ZPHO)
          ELSE
            IF(ICHH.NE.-1) THEN
              CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(5),ICOUNTH
     &         ,IPOSH,ZPHO)
            ENDIF
          ENDIF
        ENDIF

!*          2.5.5 TEMPERATURE

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          IF(ICHT.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(8),ICOUNTT
     &       ,IPOST,ZPTO)
          ENDIF
        ENDIF

!*          2.5.6  CLOUD LIQUID WATER

        IF(.NOT.LCANARI) THEN
          IF(IOBSTYPE.EQ.NTEMP) THEN
            IF(ICHCLW.NE.-1) THEN
              CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(60),ICOUNTLW
     &         ,IPOSCLW,ZPCLWO)
            ENDIF
          ENDIF
        ENDIF

!*          2.5.7  CLOUD COVER

        IF(.NOT.LCANARI) THEN
          IF(IOBSTYPE.EQ.NTEMP) THEN
            IF(ICHCC.NE.-1) THEN
              CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(52),ICOUNTCC
     &         ,IPOSCC,ZPCCO)
            ENDIF
          ENDIF
        ENDIF

!*          2.5.8  Q

!      IF(.NOT.LCANARI) THEN
        IF(IOBSTYPE.EQ.NTEMP) THEN
          IF(ICHQ.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(63),ICOUNTQ
     &                  ,IPOSQ,ZPQO)
          ENDIF
        ENDIF
!      ENDIF


!*          2.5.9  COMBINE THE OBSERVED PRESSURE

        IF(LLAPACH) THEN
          CALL EXTPRESJ(JOBS,ZPUO,ICOUNTU,ZPRO,ICOUNTR,INJECU)
          CALL EXTPRESJ(JOBS,ZPVO,ICOUNTV,ZPRO,ICOUNTR,INJECV)
          CALL EXTPRESJ(JOBS,ZPZO,ICOUNTZ,ZPRO,ICOUNTR,INJECZ)
          CALL EXTPRESJ(JOBS,ZPHO,ICOUNTH,ZPRO,ICOUNTR,INJECH)
          CALL EXTPRESJ(JOBS,ZPTO,ICOUNTT,ZPRO,ICOUNTR,INJECT)
          CALL EXTPRESJ(JOBS,ZPQO,ICOUNTQ,ZPRO,ICOUNTR,INJECQ)
        ENDIF

!*          2.6   CLOSE THE LOOP OVER OBSERVATIONS

      ENDDO OBS_LOOP1
!*
!     ------------------------------------------------------------------

!        3.       POSTPROCESSING OF THE MODEL VARIABLES Z.F5(.,.) TO
!                 --------------------------------------------------
!                 OBTAIN THE EQUIVALENT OF OBSERVED QUANTITIES Z.O(.,.)
!                 -----------------------------------------------------

!*          3.0   PP IN CASE LLAPACH=True

      IF(LLAPACH) THEN
        LLNIVP=.TRUE.
        LLOBS=.TRUE.
        LLSPCH=.FALSE.
        LLNEIG1=LNEIGE
        LLNEIG2=LNEIGE
        ZDPBLC=17500.
        ZV00=RATM
        ZDTDZSG=-RDTDZ1/RG
        DO JOBS=1,MLNSET(KSET)
          ZTS2(JOBS)=ZTS1(JOBS)+
     &               RDTDZ1*(ZORO2(JOBS)-ZOROG(JOBS))/RG
          ZTS00(JOBS)=ZTS2(JOBS)
        ENDDO

        CALL APACHE(LLNIVP,NMXLEN,1,MLNSET(KSET),NFLEVG,NMXNVO,
     &   ZTF5,ZQF5,ZUF5,ZVF5,ZPRESH5(1,NFLEVG),ZOROG,VAH,VBH,
     &   ZXF5,ZXF5,ZXF5,ZXF5,ZXF5,.FALSE.,.FALSE.,.FALSE.,
     &   ZTPP,ZQZQ,ZUPP,ZVPP,ZEPS2,ZORO2,ZVAH2,ZVBH2,
     &   ZXPP,ZXPP,ZXPP,ZXPP,ZXPP2,ZXPP,
     &   ZZPP,ZHPP,ZPRO2,LLOBS,
     &   ZPRO,ZXPP2,ZTS1,ZTS2,ZTS00,ZDPBLC,ZV00,LLSPCH,
     &   LLNEIG1,LLNEIG2,ZDTDZSG)

        GOTO 400
      ENDIF


!*          3.1   U AND V COMPONENTS

      IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
        CALL PPOBSA('U',KSET,ICOUNTU,ZPUO,
     &              ZOROG,
     &              ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &              ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP)
      ENDIF

!*          3.3   TEMPERATURE

      IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
        CALL PPOBSA('T',KSET,ICOUNTT,ZPTO,
     &              ZOROG,
     &              ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &              ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &              ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP)
      ENDIF

!*          3.4   HUMIDITY

      IF(IOBSTYPE.EQ.NTEMP) THEN
        IF(LCANARI) THEN
          CALL PPOBSA('H',KSET,ICOUNTHH,ZPHOH,
     &                ZOROG,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &                ZUPP,ZVPP,ZTPP,ZHPPH,ZQPP,ZZPP)
          CALL PPOBSA('H',KSET,ICOUNTHH,ZPHOL,
     &                ZOROG,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &                ZUPP,ZVPP,ZTPP,ZHPPL,ZQPP,ZZPP)

          CALL PPOBSA('H',KSET,ICOUNTH,ZPHO,
     &                ZOROG,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &                ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP)

        ELSE
          CALL PPOBSA('H',KSET,ICOUNTH,ZPHO,
     &                ZOROG,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &                ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP)
        ENDIF
      ENDIF

!*          3.5   GEOPOTENTIAL

      IF(IOBSTYPE.EQ.NTEMP) THEN
        IF(LCANARI.OR.CLTSUR.EQ.'TSTAR') THEN
          CALL PPOBSA('Z',KSET,ICOUNTZ,ZPZO,
     &                ZOROG,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &                ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP)
        ELSE
          CALL PPOBSA('Z',KSET,ICOUNTZ,ZPZO,
     &                ZOROG,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTS5   ,ZT05,ZLNPR5,ZALPH5,
     &                ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP)
        ENDIF
      ENDIF

!*          3.6   CLOUD LIQUID WATER

      IF(.NOT.LCANARI) THEN
        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL PPOBSAA('CLW',KSET,NMXLEN,ICOUNTLW,ZPCLWO,
     &                 ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZCLWF5,ZCCF5,
     &                 ZCLWPP,ZCCPP,ZTCCPP)
        ENDIF
      ENDIF

!*          3.7   CLOUD COVER

      IF(.NOT.LCANARI) THEN
        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL PPOBSAA('CC',KSET,NMXLEN,ICOUNTCC,ZPCCO,
     &                 ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZCLWF5,ZCCF5,
     &                 ZCLWPP,ZCCPP,ZTCCPP)
        ENDIF
      ENDIF

!*          3.8   Q

!      IF(.NOT.LCANARI) THEN
      IF(IOBSTYPE.EQ.NTEMP) THEN
        CALL PPOBSA('Q',KSET,ICOUNTQ,ZPQO,
     &   ZOROG,
     &   ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &   ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &   ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP)
      ENDIF
!      ENDIF
!*
!     ------------------------------------------------------------------

!        4.       COMPUTATION OF THE DEPARTURES (OBS-MODEL) AND COST
!                 ---------------------------------------------------

!*          4.0   OPTIONAL COMPUTATION OF THE MODEL ERRORS AT OBS POINTS
!                 (NOT IMPLEMENTED YET)

 400  CONTINUE
      IF ( LCANARI ) THEN
        IRDB = 0
        CALL CALVER(KSET,IPOSU,ZPUO,ICOUNTU,ZPRESF5,NCMFGE,IRDB)
        CALL CALVER(KSET,IPOSV,ZPVO,ICOUNTV,ZPRESF5,NCMFGE,IRDB)

        IF ( IOBSTYPE.EQ.NTEMP ) THEN
          IRDB = 0
          CALL CALVER(KSET,IPOSHH,ZPHOH,ICOUNTHH,ZPRESF5,NCMFGE,IRDB)
          CALL CALVER(KSET,IPOSH,ZPHO,ICOUNTH,ZPRESF5,NCMFGE,IRDB)
          CALL CALVER(KSET,IPOSZ,ZPZO,ICOUNTZ,ZPRESF5,NCMFGE,IRDB)
          CALL CALVER(KSET,IPOST,ZPTO,ICOUNTT,ZPRESF5,NCMFGE,IRDB)
!           CALL CALVER(KSET,IPOSQ,ZPQO,ICOUNTQ,ZPRESF5,NCMFGE,IRDB)
          IRDB = 1
          CALL CALVER(KSET,IPOSHH,ZPHOL,ICOUNTHH,ZPRESF5,NCMRBOE,IRDB)
        ENDIF

        IF ( IOBSTYPE.EQ.NAIREP ) THEN
          IRDB = 0
          CALL CALVER(KSET,IPOST,ZPTO,ICOUNTT,ZPRESF5,NCMFGE,IRDB)
        ENDIF

      ENDIF

!*          4.1   PREPARATION OF THE OBSERVATION ERROR CORRELATION
!                 MATRIX INVERTION (THE OBSERVATION ERROR CORRELATION
!                 MATRIX IS SPECIFIED BY FILLING THE INFORMATION ARRAY
!                 NFCOMA. THE ORDER OF THE VARIABLES IS U, V, T, HU, Z)


!*          4.1.1 PRESET CORRELATION INFORMATION TABLE TO 0
!                 (TEMPORARY DONE HERE FOR CANARI)

      IF(LCANARI) THEN
        DO JABS=1,NMXXENT
          DO JORD=1,NMXYENT
            NFCOMA(JORD,JABS,IOBSTYPE)=0
          ENDDO
        ENDDO
      ENDIF

!*          4.1.2 SET CORRELATION'S INDICATOR

      IF (.NOT. LLFJO) GOTO 420
      IF(LCANARI) THEN
        NFCOMA(NUENTR,NUENTR,IOBSTYPE)=1
        NFCOMA(NVENTR,NVENTR,IOBSTYPE)=1
        NFCOMA(NTENTR,NTENTR,IOBSTYPE)=1
        NFCOMA(NHENTR,NHENTR,IOBSTYPE)=1
        NFCOMA(NZENTR,NZENTR,IOBSTYPE)=1
      ENDIF

!*          4.1.3 CHECK CORRELATION INFORMATION TABLE

      IF(NFCOMA(NUENTR,NUENTR,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NVENTR,NVENTR,IOBSTYPE).EQ.0     ) THEN
        DO JD1 = 1, NWINDE*NMXNVO
          DO JD2 = 1, NWINDE*NMXNVO
            ZOM1W  (JD1,JD2) = 0.
          ENDDO
        ENDDO
        DO JD1 = 1, NWINDE*NMXNVO
          ZOM1W  (JD1,JD1) = 1.
        ENDDO
      ENDIF

      IF(NFCOMA(NTENTR,NTENTR,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NHENTR,NHENTR,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NZENTR,NZENTR,IOBSTYPE).EQ.0     ) THEN
        DO JD1 = 1, NMASHE*NMXNVO
          DO JD2 = 1, NMASHE*NMXNVO
            ZOM1THZ(JD1,JD2) = 0.
          ENDDO
        ENDDO
        DO JD1 = 1, NMASHE*NMXNVO
          ZOM1THZ(JD1,JD1) = 1.
        ENDDO
      ENDIF

      IF(NFCOMA(NCLWENTR,NCLWENTR,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NCCENTR ,NCCENTR ,IOBSTYPE).EQ.0     ) THEN
        DO JD1 = 1, NCLOUE*NMXNVO
          DO JD2 = 1, NCLOUE*NMXNVO
            ZOM1CL (JD1,JD2) = 0.
          ENDDO
        ENDDO
        DO JD1 = 1, NCLOUE*NMXNVO
          ZOM1CL (JD1,JD1) = 1.
        ENDDO
      ENDIF

      IF(NFCOMA(NQENTR,NQENTR,IOBSTYPE).EQ.0) THEN
        DO JD1 = 1, NSPEHE*NMXNVO
          DO JD2 = 1, NSPEHE*NMXNVO
            ZOM1Q  (JD1,JD2) = 0.
          ENDDO
        ENDDO
        DO JD1 = 1, NSPEHE*NMXNVO
          ZOM1Q  (JD1,JD1) = 1.
        ENDDO
      ENDIF

!*          4.2   LOOP OVER OBSERVATIONS SET

 420  CONTINUE
      OBS_LOOP2: DO JOBS = 1,MLNSET(KSET)

        IABNOB  = MABNOB(JOBS,KSET)
        IADO    = MOBPNT(IABNOB)
        ICMBFL  = INTREA(ROBSAR(IADO+NCMBFL))
        ICMBRIL = INTREA(ROBSAR(IADO+NCMBRIL))

        IF(LCANARI) THEN

!  MOMENTARY SETTING OF ICH. IF LCANARI = TRUE

          ICHU  = 0
          ICHV  = 0
          ICHZ  = 0
          ICHT  = 0
          ICHH  = 0
          ICHQ  =-1
          ICHP  =-1
          ICHCLW=-1
          ICHCC =-1
        ELSE
          ICHU  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 1),
     &     IAREA(JOBS)))
          ICHV  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 2),
     &     IAREA(JOBS)))
          ICHZ  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 8),
     &     IAREA(JOBS)))
          ICHT  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 7),
     &     IAREA(JOBS)))
          ICHH  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(10),
     &     IAREA(JOBS)))
          ICHQ  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(19),
     &     IAREA(JOBS)))
          ICHP  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(16),
     &     IAREA(JOBS)))
          ICHCLW= INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(18),
     &     IAREA(JOBS)))
          ICHCC = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(17),
     &     IAREA(JOBS)))
        ENDIF

!*          4.2.2 FIND OUT IF THIS OBS SHOULD BE SUBJECTED TO VAR-QC
!*                VAR-QC IS DISABLED FOR CORR OBSERVATIONS OTHER THAN Z
!*                VAR-QC DOES NOT START UNTIL NITER4D=NITERQC

        LLITERQC=NITER4D.GE.NITERQC .AND. NITERQC.LE.NITER
     &   .AND. .NOT.LOBSREF
        LLVARQCU = LVARQC(NVAR( 1),IOBSTYPE) .AND. LLITERQC
     &   .AND. NFCOMA(NUENTR,NUENTR,IOBSTYPE).EQ.0
        LLVARQCV = LVARQC(NVAR( 2),IOBSTYPE) .AND. LLITERQC
     &   .AND. NFCOMA(NVENTR,NVENTR,IOBSTYPE).EQ.0
        LLVARQCZ = LVARQC(NVAR( 8),IOBSTYPE) .AND. LLITERQC
        LLVARQCT = LVARQC(NVAR( 7),IOBSTYPE) .AND. LLITERQC
     &   .AND. NFCOMA(NTENTR,NTENTR,IOBSTYPE).EQ.0
        LLVARQCH = LVARQC(NVAR(10),IOBSTYPE) .AND. LLITERQC
     &   .AND. NFCOMA(NHENTR,NHENTR,IOBSTYPE).EQ.0
        LLVARQCQ = LVARQC(NVAR(19),IOBSTYPE) .AND. LLITERQC
     &   .AND. NFCOMA(NQENTR,NQENTR,IOBSTYPE).EQ.0
        LLVARQCCLW=LVARQC(NVAR(18),IOBSTYPE) .AND. LLITERQC
     &   .AND. NFCOMA(NCLWENTR,NCLWENTR,IOBSTYPE).EQ.0
        LLVARQCCC= LVARQC(NVAR(17),IOBSTYPE) .AND. LLITERQC
     &   .AND. NFCOMA(NCCENTR,NCCENTR,IOBSTYPE).EQ.0

!*          4.3.0 DEPARTURES AND MODIFICATION OF THE OBSERVED PRESSURES (APACHE)

        IF(LLAPACH) THEN
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSU,ICOUNTU,INJECU,
     &     ZPUO,ICHU,KSET,LLVARIAT,ICOUNT,ZDEP,ZSTDEV,ZUPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSV,ICOUNTV,INJECV,
     &     ZPVO,ICHV,KSET,LLVARIAT,ICOUNT,ZDEP,ZSTDEV,ZVPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSZ,ICOUNTZ,INJECZ,
     &     ZPZO,ICHZ,KSET,LLVARIAT,ICOUNT,ZDEP,ZSTDEV,ZZPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSH,ICOUNTH,INJECH,
     &     ZPHO,ICHH,KSET,LLVARIAT,ICOUNT,ZDEP,ZSTDEV,ZHPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOST,ICOUNTT,INJECT,
     &     ZPTO,ICHT,KSET,LLVARIAT,ICOUNT,ZDEP,ZSTDEV,ZTPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSQ,ICOUNTQ,INJECQ,
     &     ZPQO,ICHQ,KSET,LLVARIAT,ICOUNT,ZDEP,ZSTDEV,ZQPP)
          GOTO 440
        ENDIF
        ICOUNT=0

!*          4.3.1 U DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &     ICHU,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTU,IPOSU,
     &     NVAR( 1),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPUO,ZPUO,
     &     ZUPP,ZUPP,ZPRESH5,ISIMTY)
        ENDIF

!*          4.3.2 V DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &     ICHV,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTV,IPOSV,
     &     NVAR( 2),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPVO,ZPVO,
     &     ZVPP,ZVPP,ZPRESH5,ISIMTY)
        ENDIF

!*          4.3.3 T DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &     ICHT,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTT,IPOST,
     &     NVAR( 7),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPTO,ZPTO,
     &     ZTPP,ZTPP,ZPRESH5,ISIMTY)
        ENDIF

!*          4.3.4 RH DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP) THEN
          IF(LCANARI) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHH,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTHH,IPOSHH,
     &       NVAR(10),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPHOH,ZPHOL,
     &       ZHPPH,ZHPPL,ZPRESH5,ISIMTY)
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHH,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTH,IPOSH,
     &       NVAR(10),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPHO,ZPHO,
     &       ZHPP,ZHPP,ZPRESH5,ISIMTY)
          ELSE
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHH,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTH,IPOSH,
     &       NVAR(10),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPHO,ZPHO,
     &       ZHPP,ZHPP,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.5 Z DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &     ICHZ,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTZ,IPOSZ,
     &     NVAR( 8),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPZO,ZPZO,
     &     ZZPP,ZZPP,ZPRESH5,ISIMTY)
        ENDIF

!*          4.3.6 CLOUD LIQUID WATER DEPARTURE

        IF(.NOT.LCANARI) THEN
          IF(IOBSTYPE.EQ.NTEMP) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHCC,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTLW,IPOSCLW,
     &       NVAR(18),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPCLWO,ZPCLWO,
     &       ZCLWPP,ZCLWPP,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.7 CLOUD COVER DEPARTURE

        IF(.NOT.LCANARI) THEN
          IF(IOBSTYPE.EQ.NTEMP) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHCC,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTCC,IPOSCC,
     &       NVAR(17),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPCCO,ZPCCO,
     &       ZCCPP,ZCCPP,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.8 Q DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP) THEN
!        IF(.NOT.LCANARI) THEN
          CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &                ICHQ,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTQ,IPOSQ,
     &                NVAR(19),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPQO,ZPQO,
     &                ZQPP,ZQPP,ZPRESH5,ISIMTY)
!        ENDIF
        ENDIF

!*          4.4   AN OPTIONAL END OF THE FRENCH OI

 440    CONTINUE
        IF(.NOT.LLFJO) CYCLE OBS_LOOP2

!*          4.5   ERROR CORRELATION MATRIX INVERTION (O-1)

        IF(.NOT.
     &   (NFCOMA(NUENTR  ,NUENTR  ,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NVENTR  ,NVENTR  ,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NTENTR  ,NTENTR  ,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NHENTR  ,NHENTR  ,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NZENTR  ,NZENTR  ,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NCLWENTR,NCLWENTR,IOBSTYPE).EQ.0.AND.
     &   NFCOMA(NCCENTR ,NCCENTR ,IOBSTYPE).EQ.0)    ) THEN

!*          4.5.1 USE COMATP TO DELIVER UN-INVERTED ZZ-CORRELATION
!*                MATRIX FOR USE IN THE QUALITY CONTROL

          IF(LLVARQCZ .AND. NFCOMA(NZENTR,NZENTR,IOBSTYPE).EQ.1) THEN
            CALL COMATP(.FALSE.,NFCOMA,NMXLEN,NMXNVO,1,IOBSTYPE,
     &       0,0,0,0,ICOUNTZ(JOBS),0,0,0,0,
     &       ZPUO,ZPVO,ZPTO,ZPHO,ZPZO(JOBS,1),
     &       ZPCLWO,ZPCCO,ZPPO,ZQPO,
     &       ZOM1W,ZOZ,ZOM1CL,ZOM1P,ZOM1Q)
          ENDIF

!*          4.5.2 COMPUTE O-1 MATRICES

          CALL COMATP(.TRUE.,NFCOMA,NMXLEN,NMXNVO,JOBS,IOBSTYPE,
     &     ICOUNTU,ICOUNTV,ICOUNTT,ICOUNTH,ICOUNTZ,ICOUNTLW,
     &     ICOUNTCC,ICOUNTP,ICOUNTQ,
     &     ZPUO,ZPVO,ZPTO,ZPHO,ZPZO,ZPCLWO,ZPCCO,ZPPO,ZQPO,
     &     ZOM1W,ZOM1THZ,ZOM1CL,ZOM1P,ZOM1Q)
        ENDIF

!*          4.6   COMPUTATION OF THE TERM O-1*(OBS-MODEL)
!                 (P IS NOT LOOKED AT)

        ISUBTY    = ISOBTY(JOBS)
        IAREAS    = IAREA(JOBS)
        IADDU     = 1
        IADDV     = IADDU  + ICOUNTU(JOBS)
        IADDT     = IADDV  + ICOUNTV (JOBS)
        IADDH     = IADDT  + ICOUNTT (JOBS)
        IADDZ     = IADDH  + ICOUNTH(JOBS)
        IADDCLW   = IADDZ  + ICOUNTZ (JOBS)
        IADDCC    = IADDCLW+ ICOUNTLW(JOBS)
        IADDQ     = IADDCC + ICOUNTCC(JOBS)

!*          4.6.1 WIND COMPONENTS
!*                U AND V ARE QUALITY CONTROLLED TOGETHER
!*                SO JO IS CALCULATED FOR BOTH IN ONE GO
!*                U- AND V- CONTRIBUTIONS TO JO CANNOT BE
!*                DISITINGUSHED IN THAT CASE   /Erik

        ICNTW=ICOUNTU(JOBS)+ICOUNTV(JOBS)
        IF(ICNTW.NE.0) THEN
          IF(NFCOMA(NUENTR,NUENTR,IOBSTYPE).EQ.0.AND.
     &     NFCOMA(NVENTR,NVENTR,IOBSTYPE).EQ.0     ) THEN
            DO JD1 = 1, ICNTW
              ZOM1DEP(JD1) = ZDEP(JD1)
            ENDDO
          ELSE
            CALL MXVA(ZOM1W,2*NMXNVO,1,ZDEP,1,ZOM1DEP,1,ICNTW,ICNTW)
!EA       ZOM1DEP(1:ICNTW)=MATMUL(ZOM1W(1:ICNTW,1:ICNTW),ZDEP(1:ICNTW))
          ENDIF

          IF(LLVARQCU .AND. LLVARQCV) THEN
            ZVAL=0.
            ZCOUNT=0.
            I2ND=ICOUNTU(JOBS)
            CALL JOCOST(I2ND,IOBSTYPE,IABNOB,
     &       ZDEP(IADDU),ZOM1DEP(IADDU),ICOUNTU(JOBS),
     &       ZAQC(IADDU),ZLQC(IADDU),LLVARQCU,
     &       ZVAL,ZCOUNT,ZQCW(IADDU),ZOM1DEPQC(IADDU),
     &       NFCOMA(NUENTR,NUENTR,IOBSTYPE),ZZ,1)
            PFJO(1,IOBSTYPE,ISUBTY,NVAR( 1),IAREAS)=
     &       PFJO(1,IOBSTYPE,ISUBTY,NVAR( 1),IAREAS) + ZVAL*0.5
            PFJO(1,IOBSTYPE,ISUBTY,NVAR( 2),IAREAS)=
     &       PFJO(1,IOBSTYPE,ISUBTY,NVAR( 2),IAREAS) + ZVAL*0.5
            PFJO(2,IOBSTYPE,ISUBTY,NVAR( 1),IAREAS)=
     &       PFJO(2,IOBSTYPE,ISUBTY,NVAR( 1),IAREAS) + ZCOUNT*0.5
            PFJO(2,IOBSTYPE,ISUBTY,NVAR( 2),IAREAS)=
     &       PFJO(2,IOBSTYPE,ISUBTY,NVAR( 2),IAREAS) + ZCOUNT*0.5
          ELSE
            CALL JOCOST(0,IOBSTYPE,IABNOB,
     &       ZDEP(IADDU),ZOM1DEP(IADDU),ICOUNTU(JOBS),
     &       ZAQC(IADDU),ZLQC(IADDU),LLVARQCU,
     &       PFJO(1,IOBSTYPE,ISUBTY,NVAR( 1),IAREAS),
     &       PFJO(2,IOBSTYPE,ISUBTY,NVAR( 1),IAREAS),
     &       ZQCW(IADDU),ZOM1DEPQC(IADDU),
     &       NFCOMA(NUENTR,NUENTR,IOBSTYPE),ZZ,1)

            CALL JOCOST(0,IOBSTYPE,IABNOB,
     &       ZDEP(IADDV),ZOM1DEP(IADDV),ICOUNTV(JOBS),
     &       ZAQC(IADDV),ZLQC(IADDV),LLVARQCV,
     &       PFJO(1,IOBSTYPE,ISUBTY,NVAR( 2),IAREAS),
     &       PFJO(2,IOBSTYPE,ISUBTY,NVAR( 2),IAREAS),
     &       ZQCW(IADDV),ZOM1DEPQC(IADDV),
     &       NFCOMA(NVENTR,NVENTR,IOBSTYPE),ZZ,1)
          ENDIF

!*          4.6.1b Save result of O-1 and QC in CMA for use in adjoint
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCU
     &     ,JOBS,KSET,ICOUNTU,IPOSU
     &     ,ZOM1DEPQC(IADDU),ZQCW(IADDU))
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCV
     &     ,JOBS,KSET,ICOUNTV,IPOSV
     &     ,ZOM1DEPQC(IADDV),ZQCW(IADDV))

!*          4.6.1c Diagnostic print-out of VarQC
          IF(LLVARQCU)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,KSET,ICOUNTU,IOBSTYPE,'U  '
     &     ,ZDEP(IADDU),ZOM1DEP(IADDU),ZOM1DEPQC(IADDU)
     &     ,ZSTDEV(IADDU),ZPUO,ZQCW(IADDU))
          IF(LLVARQCV)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,KSET,ICOUNTV,IOBSTYPE,'V  '
     &     ,ZDEP(IADDV),ZOM1DEP(IADDV),ZOM1DEPQC(IADDV)
     &     ,ZSTDEV(IADDV),ZPVO,ZQCW(IADDV))
        ENDIF

!*          4.6.2 T, RH AND Z

        ICNTTHZ=ICOUNTT(JOBS)+ICOUNTH(JOBS)+ICOUNTZ(JOBS)
        IF(ICNTTHZ.NE.0) THEN
          IF(NFCOMA(NTENTR ,NTENTR ,IOBSTYPE).EQ.0.AND.
     &     NFCOMA(NHENTR ,NHENTR ,IOBSTYPE).EQ.0.AND.
     &     NFCOMA(NZENTR ,NZENTR ,IOBSTYPE).EQ.0     ) THEN
            DO JD1 = ICNTW+1, ICNTW+ICNTTHZ
              ZOM1DEP(JD1) = ZDEP(JD1)
            ENDDO
          ELSE
            CALL MXVA(ZOM1THZ,3*NMXNVO,1,ZDEP(ICNTW+1),1,
     &       ZOM1DEP(ICNTW+1),1,ICNTTHZ,ICNTTHZ)
!EA       ZOM1DEP(ICNTW+1:ICNTW+ICNTTHZ)=
!EA  S     MATMUL(ZOM1THZ(1:ICNTTHZ,1:ICNTTHZ),
!EA  S            ZDEP(ICNTW+1:ICNTW+ICNTTHZ))
          ENDIF

          CALL JOCOST(0,IOBSTYPE,IABNOB,
     &     ZDEP(IADDT),ZOM1DEP(IADDT),ICOUNTT(JOBS),
     &     ZAQC(IADDT),ZLQC(IADDT),LLVARQCT,
     &     PFJO(1,IOBSTYPE,ISUBTY,NVAR( 7),IAREAS),
     &     PFJO(2,IOBSTYPE,ISUBTY,NVAR( 7),IAREAS),
     &     ZQCW(IADDT),ZOM1DEPQC(IADDT),
     &     NFCOMA(NTENTR,NTENTR,IOBSTYPE),ZZ,1)
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCT
     &     ,JOBS,KSET,ICOUNTT,IPOST
     &     ,ZOM1DEPQC(IADDT),ZQCW(IADDT))
          IF(LLVARQCT)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,KSET,ICOUNTT,IOBSTYPE,'T  '
     &     ,ZDEP(IADDT),ZOM1DEP(IADDT),ZOM1DEPQC(IADDT)
     &     ,ZSTDEV(IADDT),ZPTO,ZQCW(IADDT))

          CALL JOCOST(0,IOBSTYPE,IABNOB,
     &     ZDEP(IADDH),ZOM1DEP(IADDH),ICOUNTH(JOBS),
     &     ZAQC(IADDH),ZLQC(IADDH),LLVARQCH,
     &     PFJO(1,IOBSTYPE,ISUBTY,NVAR(10),IAREAS),
     &     PFJO(2,IOBSTYPE,ISUBTY,NVAR(10),IAREAS),
     &     ZQCW(IADDH),ZOM1DEPQC(IADDH),
     &     NFCOMA(NHENTR,NHENTR,IOBSTYPE),ZZ,1)
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCH
     &     ,JOBS,KSET,ICOUNTH,IPOSH
     &     ,ZOM1DEPQC(IADDH),ZQCW(IADDH))
          IF(LLVARQCH)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,KSET,ICOUNTH,IOBSTYPE,'RH '
     &     ,ZDEP(IADDH),ZOM1DEP(IADDH),ZOM1DEPQC(IADDH)
     &     ,ZSTDEV(IADDH),ZPHO,ZQCW(IADDH))

          CALL JOCOST(0,IOBSTYPE,IABNOB,
     &     ZDEP(IADDZ),ZOM1DEP(IADDZ),ICOUNTZ(JOBS),
     &     ZAQC(IADDZ),ZLQC(IADDZ),LLVARQCZ,
     &     PFJO(1,IOBSTYPE,ISUBTY,NVAR( 8),IAREAS),
     &     PFJO(2,IOBSTYPE,ISUBTY,NVAR( 8),IAREAS),
     &     ZQCW(IADDZ),ZOM1DEPQC(IADDZ),
     &     NFCOMA(NZENTR,NZENTR,IOBSTYPE),ZOZ,NMASHE*NMXNVO)
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCZ
     &     ,JOBS,KSET,ICOUNTZ,IPOSZ
     &     ,ZOM1DEPQC(IADDZ),ZQCW(IADDZ))
          IF(LLVARQCZ)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,KSET,ICOUNTZ,IOBSTYPE,'Z  '
     &     ,ZDEP(IADDZ),ZOM1DEP(IADDZ),ZOM1DEPQC(IADDZ)
     &     ,ZSTDEV(IADDZ),ZPZO,ZQCW(IADDZ))
        ENDIF

!*          4.6.3 CLOUDS

        ICNTCL=ICOUNTLW(JOBS)+ICOUNTCC(JOBS)
        IF(ICNTCL.NE.0) THEN
          IF(NFCOMA(NCLWENTR,NCLWENTR,IOBSTYPE).EQ.0.AND.
     &     NFCOMA(NCCENTR ,NCCENTR ,IOBSTYPE).EQ.0     ) THEN
            DO JD1 = ICNTW+ICNTTHZ+1, ICNTW+ICNTTHZ+ICNTCL
              ZOM1DEP(JD1) = ZDEP(JD1)
            ENDDO
          ELSE
            CALL MXVA(ZOM1CL,NMXNVO,1,ZDEP(ICNTW+ICNTTHZ+1),1,
     &       ZOM1DEP(ICNTW+ICNTTHZ+1),1,ICNTCL,ICNTCL)
!EA       ZOM1DEP(ICNTW+ICNTTHZ+1:ICNTW+ICNTTHZ+ICNTCL)=
!EA  S     MATMUL(ZOM1CL(1:ICNTCL,1:ICNTCL),
!EA  S            ZDEP(ICNTW+ICNTTHZ+1:ICNTW+ICNTTHZ+ICNTCL))
          ENDIF

          CALL JOCOST(0,IOBSTYPE,IABNOB,
     &     ZDEP(IADDCLW),ZOM1DEP(IADDCLW),ICOUNTLW(JOBS),
     &     ZAQC(IADDCLW),ZLQC(IADDCLW),LLVARQCCLW,
     &     PFJO(1,IOBSTYPE,ISUBTY,NVAR(18),IAREAS),
     &     PFJO(2,IOBSTYPE,ISUBTY,NVAR(18),IAREAS),
     &     ZQCW(IADDCLW),ZOM1DEPQC(IADDCLW),
     &     NFCOMA(NCLWENTR,NCLWENTR,IOBSTYPE),ZZ,1)
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCCLW
     &     ,JOBS,KSET,ICOUNTLW,IPOSCLW
     &     ,ZOM1DEPQC(IADDCLW),ZQCW(IADDCLW))
          IF(LLVARQCCLW)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,KSET,ICOUNTLW,IOBSTYPE,'CLW'
     &     ,ZDEP(IADDCLW),ZOM1DEP(IADDCLW),ZOM1DEPQC(IADDCLW)
     &     ,ZSTDEV(IADDCLW),ZPCLWO,ZQCW(IADDCLW))

          CALL JOCOST(0,IOBSTYPE,IABNOB,
     &     ZDEP(IADDCC),ZOM1DEP(IADDCC),ICOUNTCC(JOBS),
     &     ZAQC(IADDCC),ZLQC(IADDCC),LLVARQCCC,
     &     PFJO(1,IOBSTYPE,ISUBTY,NVAR(17),IAREAS),
     &     PFJO(2,IOBSTYPE,ISUBTY,NVAR(17),IAREAS),
     &     ZQCW(IADDCC),ZOM1DEPQC(IADDCC),
     &     NFCOMA(NCCENTR ,NCCENTR ,IOBSTYPE),ZZ,1)
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCCC
     &     ,JOBS,KSET,ICOUNTCC,IPOSCC
     &     ,ZOM1DEPQC(IADDCC),ZQCW(IADDCC))
          IF(LLVARQCCC)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,KSET,ICOUNTCC,IOBSTYPE,'CC '
     &     ,ZDEP(IADDCC),ZOM1DEP(IADDCC),ZOM1DEPQC(IADDCC)
     &     ,ZSTDEV(IADDCC),ZPCCO,ZQCW(IADDCC))
        ENDIF

!*          4.6.4 Q

        ICNTQ =ICOUNTQ(JOBS)
        IF(ICNTQ .NE.0) THEN
          I1 = ICNTW+ICNTTHZ+ICNTCL+1
          I2 = ICNTW+ICNTTHZ+ICNTCL+ICNTQ
          IF(NFCOMA(NQENTR,NQENTR,IOBSTYPE).EQ.0) THEN
            DO JD1 = I1 , I2
              ZOM1DEP(JD1) = ZDEP(JD1)
            ENDDO
          ELSE
            CALL MXVA(ZOM1Q,NMXNVO,1,ZDEP(I1),1,ZOM1DEP(I2),1,
     &       ICNTQ,ICNTQ)
!EA       ZOM1DEP(I1:I2)=MATMUL(ZOM1Q(1:ICNTQ,1:ICNTQ),ZDEP(I1:I2))
          ENDIF

          CALL JOCOST(0,IOBSTYPE,IABNOB,
     &     ZDEP(IADDQ),ZOM1DEP(IADDQ),ICOUNTQ(JOBS),
     &     ZAQC(IADDQ),ZLQC(IADDQ),LLVARQCQ,
     &     PFJO(1,IOBSTYPE,ISUBTY,NVAR(19),IAREAS),
     &     PFJO(2,IOBSTYPE,ISUBTY,NVAR(19),IAREAS),
     &     ZQCW(IADDQ),ZOM1DEPQC(IADDQ),
     &     NFCOMA(NQENTR,NQENTR,IOBSTYPE),ZZ,1)
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCQ
     &     ,JOBS,KSET,ICOUNTQ,IPOSQ
     &     ,ZOM1DEPQC(IADDQ),ZQCW(IADDQ))
          IF(LLVARQCQ)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,KSET,ICOUNTQ,IOBSTYPE,'Q  '
     &     ,ZDEP(IADDQ),ZOM1DEP(IADDQ),ZOM1DEPQC(IADDQ)
     &     ,ZSTDEV(IADDQ),ZPQO,ZQCW(IADDQ))
        ENDIF

!*          4.7   FINISH THE COMPUTATION OF THE COST FUNCTION

        IF(ICOUNT.NE.ICNTW+ICNTTHZ+ICNTCL+ICNTQ) THEN
          WRITE(NULOUT,'('' *** ERROR IN UPPERAIR'')')
          WRITE(NULOUT,'(''     ICOUNT ='',I10)') ICOUNT
          WRITE(NULOUT,'(''     ICNTW  ='',I10)') ICNTW
          WRITE(NULOUT,'(''     ICNTHZ ='',I10)') ICNTTHZ
          WRITE(NULOUT,'(''     ICNTCL ='',I10)') ICNTCL
          WRITE(NULOUT,'(''     ICNTQ  ='',I10)') ICNTQ
        ENDIF

!*          4.9   CLOSE THE OBS. SET LOOP

      ENDDO OBS_LOOP2

!*          4.11  SURFACE PART

      IF(.NOT.LCANARI) THEN
        IF (IOBSTYPE.EQ.NTEMP .OR. IOBSTYPE.EQ.NPILOT) THEN
          CALL SURFACEO(KSET,PFJO)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       9.       RETURN
!                 ------
      RETURN
      END SUBROUTINE UPPERAIR

