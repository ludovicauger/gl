      SUBROUTINE UPPERAAD(KSET,PFJO)

!**** *UPPERAAD* - OPERATOR ROUTINE FOR UPPER AIR OBSERV. - ADJOINT

!     D. VASILJEVIC *ECMWF*

!     PURPOSE
!     -------

!        TREATS ONE SET OF UPPER AIR OBSERVATIONS, PERFORMING THE
!     FOLLOWING TASKS:
!         1. PREPARE FOR INTERPOLATION IN VERTICAL
!         2. EXTRACT OBSERVED PRESSURES
!         6. FIND OUT GRAD. OF J0 WITH RESPECT TO POST-PROCESSED VALUES
!         7. CALCULATE CONTRIBUTION TO THE GRAD. WITH RESPECT TO MODEL
!            VARIABLES (ADJOINT OF THE POST-PROCESSING)
!         8. ADJOINT CALCULATION OF THE INTERPOLATION PREPARATION

!     THIS ROUTINE CAN BE USED BY THE FRENCH VAR. AND THE ECMWF VAR.

!**   INTERFACE
!     ---------

!     *CALL* *UPPERAAD(KSET,PFJO)*
!     WHERE KSET  = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED (INPUT)
!           PFJO  = TABLE TO STORE THE COST FUNCTIONS OF ONE PARTICULAR
!                   TASK (INPUT/OUTPUT).

!        ALSO THE CONTENTS OF YOMMVO, YOMOBA, YOMOBSET ARE AN IMPLICIT
!     INPUTS. THE TABLES OF YOMMVO ARE ALSO USED TO STORE THE GRADS,
!     THEY ARE AN IMPLICIT OUTPUTS.

!        UPPERAAD IS CALLED FROM TASKOB

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        PREINT  - PREPARE INTERPOLATION
!        PREINTC - PREPARE CLOUD INTERPOLATION
!        PRETS   - PREPARE Ts
!        EXTPRES - EXTRACT OBSERVED PRESSURES
!        GETDEP  - OBS. DEPARTURES
!        COMATP  - OBS. ERROR CORRELATION MATRIX INVERTION
!        PPGRAD  - GRADIENT WITH RESPECT TO POST-PROCESSED VALUES
!        PPOBSAAD- ADJOINT OF PPOBSA
!        PRETSAD - ADJOINT OF PRETS
!        PREINTCA- ADJOINT OF PREINTC
!        PREINTAD- ADJOINT OF PREINT

!**   MODIFICATIONS
!     -------------

!     M. FISHER *ECMWF* 31/3/95: Split Adjoint from Direct routine
!     HEIKKI JARVINEN 15/09/95 : NEW CMA- FILE FORMAT
!     Erik Andersson  07/12/95 : Introducing Variational QC
!     Erik Andersson  11/12/95 : Removing St.labels, Indent.
!     L. Isaksen      96/02/20 : NFLEV --> NFLEVG

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCMA   , ONLY : NMXNVO   ,NMXVAR   ,NMXOTP
      USE YOMCST   , ONLY : RG       ,R
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMBFL   ,NCMBRIL  ,NCMOCH   ,NCMALT   ,
     &            NCDTBP   ,NCDTOC   ,NARETBP  ,NARETOC
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMMVO   , ONLY : GOMU     ,GOMV     ,GOMT     ,GOMQ     ,
     &            GOMCLW   ,GOMCC    ,GOSP     ,GOSTS
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOSJO , ONLY : NVAR
      USE YOMEROB  , ONLY : NMXXENT
      USE YOMCOCTP , ONLY : NAIREP   ,NSATOB   ,NTEMP    ,NPILOT
      USE YOMLUN   , ONLY : NULOUT
      USE QACTEX   , ONLY : LCAPACH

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
     & ,ZT05    (NMXLEN              ),ZTSTAR5 (NMXLEN              )
     & ,ZTS5    (NMXLEN              )
     & ,ZOROG   (NMXLEN              )

!   ZPRESH  :   GRAD. WITH RESPECT TO ZPRESH5
!   ZPRESF  :   ..................... ZPRESF5
!   ZGEOPH  :   GRAD. WITH RESPECT TO ZGEOPH5
!   ZGEOPF  :   ..................... ZGEOPF5
!   ZPXP    :   ..................... ZPXP5
!   ZPXPD   :   ..................... ZPXPD5
!   ZPXZ    :   ..................... ZPXZ5
!   ZPXZD   :   ..................... ZPXZD5
!   ZALPH   :   ..................... ZALPH5
!   ZLNPR   :   ..................... ZLNPR5
!   ZDELP   :   ..................... ZDELP5
!   ZRDELP  :   ..................... ZRDELP5
!   ZRTGR   :   ..................... ZRTGR5
!   ZRPRE   :   ..................... ZRPRE5
!   ZRPP    :   ..................... ZRPP5
!   ZTSTAR  :   ..................... ZTSTAR5
!   ZT0     :   ..................... ZT05
!   ZTS     :   ..................... ZTS5

      REAL
     & ZPRESH  (NMXLEN,0:NFLEVG     ),ZPRESF  (NMXLEN,  NFLEVG     )
     & ,ZGEOPH  (NMXLEN,0:NFLEVG     ),ZGEOPF  (NMXLEN,  NFLEVG     )
     & ,ZPXP    (NMXLEN,0:NFLEVG,NPPM),ZPXPD   (NMXLEN,0:NFLEVG,NPPM)
     & ,ZPXZ    (NMXLEN,0:NFLEVG,NPPM),ZPXZD   (NMXLEN,0:NFLEVG,NPPM)
     & ,ZALPH   (NMXLEN,  NFLEVG     ),ZLNPR   (NMXLEN,  NFLEVG     )
     & ,ZDELP   (NMXLEN,  NFLEVG     ),ZRDELP  (NMXLEN,  NFLEVG     )
     & ,ZRTGR   (NMXLEN,  NFLEVG     )
     & ,ZRPRE   (NMXLEN,  NFLEVG     ),ZRPP    (NMXLEN,  NFLEVG     )
     & ,ZTSTAR  (NMXLEN              ),ZT0     (NMXLEN              )
     & ,ZTS     (NMXLEN              )

!   ZUF5   :   MODEL U AT OBS POINTS OF AN OBS. SET KSET
!   ZVF5   :   MODEL V .................................
!   ZTF5   :   MODEL T .............................
!   ZQF5   :   MODEL Q..............................
!   ZCLWF5 :   MODEL CLW............................
!   ZCCF5  :   MODEL CC.............................

      REAL
     & ZUF5  (NMXLEN,0:NFLEVG),ZVF5  (NMXLEN,0:NFLEVG)
     & ,ZTF5  (NMXLEN,0:NFLEVG),ZQF5  (NMXLEN,0:NFLEVG)
     & ,ZCLWF5(NMXLEN,0:NFLEVG),ZCCF5 (NMXLEN,0:NFLEVG)

!   ZUF    :   GRAD. WITH RESPECT TO ZUF5
!   ZVF    :   ..................... ZVF5
!   ZTF    :   ..................... ZTF5
!   ZQF    :   ..................... ZQF5
!   ZCLWF  :   ..................... ZCLWF5
!   ZCCF   :   ..................... ZCCF5

      REAL
     & ZUF   (NMXLEN,  NFLEVG),ZVF   (NMXLEN,  NFLEVG)
     & ,ZTF   (NMXLEN,  NFLEVG),ZQF   (NMXLEN,  NFLEVG)
     & ,ZCLWF (NMXLEN,  NFLEVG),ZCCF  (NMXLEN,  NFLEVG)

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

!   ZUPP   :   U POST-PROCESSED - ALSO USED TO STORE (OVERWRITE) GRAD.
!   ZVPP   :   V .....................................................
!   ZTPP   :   T .....................................................
!   ZHPP   :   RH ....................................................
!   ZQPP   :   Q  ....................................................
!   ZZPP   :   Z .....................................................
!   ZPPP   :   P .....................................................
!   ZCLWPP :   CLW.....................................................
!   ZCCPP  :   CC .....................................................
!   ZTCCPP :   TCC ....................................................

      REAL
     & ZUPP  (NMXLEN,NMXNVO),ZVPP  (NMXLEN,NMXNVO)
     & ,ZTPP  (NMXLEN,NMXNVO),ZZPP  (NMXLEN,NMXNVO)
     & ,ZPPP  (NMXLEN,NMXNVO)
     & ,ZCLWPP(NMXLEN,NMXNVO),ZCCPP (NMXLEN,NMXNVO),ZTCCPP(NMXLEN,
     &  NMXNVO)
     & ,ZHPP  (NMXLEN,NMXNVO),ZQPP  (NMXLEN,NMXNVO)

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
!   IPOSZ  :  ................... Z ......................
!   IPOSCLW:  ...................CLW......................
!   IPOSCC :  ...................CC ......................

      INTEGER
     & IPOSU  (NMXLEN,NMXNVO),IPOSV  (NMXLEN,NMXNVO)
     & ,IPOST  (NMXLEN,NMXNVO),IPOSH  (NMXLEN,NMXNVO)
     & ,IPOSZ  (NMXLEN,NMXNVO)
     & ,IPOSCLW(NMXLEN,NMXNVO),IPOSCC (NMXLEN,NMXNVO)
     & ,IPOSQ  (NMXLEN,NMXNVO)

!   INJECU  :  LOCATION OF A GIVEN U IN THE ARRAY ZPRO
!   INJECV  :  ................... V .................
!   INJECT  :  ................... T .................
!   INJECH  :  ................... RH ................
!   INJECZ  :  ................... Z .................

      INTEGER
     & INJECU  (NMXLEN,NMXNVO),INJECV  (NMXLEN,NMXNVO)
     & ,INJECT  (NMXLEN,NMXNVO),INJECH  (NMXLEN,NMXNVO)
     & ,INJECZ  (NMXLEN,NMXNVO)

!   ICOUNTU :  NUMBER OF U'S TO TREAT IN A GIVEN SET
!   ICOUNTV :  ......... V'S .......................
!   ICOUNTT :  ......... T'S .......................
!   ICOUNTH :  ......... RH'S ......................
!   ICOUNTQ :  ......... Q'S .......................
!   ICOUNTZ :  ......... Z'S .......................
!   ICOUNTP :  ......... P'S .......................
!   ICOUNTLW:  ......... CLW'S .....................
!   ICOUNTCC:  ......... CC'S ......................
!   ICOUNTR :  TOTAL NUMBER ........................

      INTEGER
     & ICOUNTU (NMXLEN),ICOUNTV (NMXLEN),ICOUNTT (NMXLEN)
     & ,ICOUNTH (NMXLEN),ICOUNTZ (NMXLEN)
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
!   ZOM1DEP:   CONTAINS THE TERM O-1*(OBS-MODEL)

      REAL
     & ZDEP  (NMXXENT*NMXNVO),ZSTDEV(NMXXENT*NMXNVO)
     & ,ZOM1DEPQC(NMXXENT*NMXNVO)

      REAL
     & ZORO2(NMXLEN),ZTS1 (NMXLEN)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------
!*
!        1.       COMPUTATIONS OF AUX. ARRAYS
!                 ---------------------------

      IOBSTYPE = MTYPOB(KSET)

!*          1.0   TEMPORARY PRESET

      LLAPACH=LCAPACH.AND.(IOBSTYPE.EQ.NTEMP.OR.IOBSTYPE.EQ.NPILOT)

!*          1.0.1 CHOICE BETWEEN Tstar AND Ts FOR HEIGHT
!                 OPERATOR (ECMWF USE)

      CLTSUR = 'TSTAR'
      IF(NSIM4D.EQ.0.AND.KSET.EQ.1) THEN
        WRITE(NULOUT,'('' *** UPPERAAD:'')')
        WRITE(NULOUT,'(''     TEMPERATURE USED FOR'',
     &                     '' Z EXTRAPOLATION: '',A)') CLTSUR
      ENDIF

!*          1.1   INTERPOLATION PREPARATION

      CALL PREINT(KSET,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &            ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &            ZUF5,ZVF5,ZTF5,ZQF5,
     &            ZTSTAR5,ZT05,
     &            ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &            ZRPRE5,ZRPP5)
      CALL PREINTC(KSET,NMXLEN,ZCLWF5,ZCCF5)
      CALL PRETS(KSET,ZTS5)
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
        ENDDO
      ENDDO

!*          2.1   LOOP OVER OBSERVATIONS

      OBS_LOOP1: DO JOBS = 1,MLNSET(KSET)

!*          2.2   FIND OUT OBSERVATION POINTER

        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)

!*          2.3   FIND OUT OBSERVATION AREA, CDTYPE, OBS OROGRAPHY AND TS
!                   IF SIMULATION THEN WHEN OROGRAPHY MISSING REPLACE BY MODEL'S

        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IAREA(JOBS)= IBITS(ICMOCH,NARETBP,NARETOC)
        ICDTYP     = IBITS(ICMOCH,NCDTBP ,NCDTOC )
        IF(.NOT.LECMWF) IAREA(JOBS)=1
        ZORO2(JOBS)=ROBSAR(ICURPO+NCMALT)*RG
        IF(ABS(ZORO2(JOBS)).GT.88070.) THEN
          ZORO2(JOBS)=ZOROG(JOBS)
        ENDIF
        ZTS1(JOBS)=GOSTS(MAPOMM(IABNOB))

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
          IF( IOBSTYPE.EQ.NTEMP .AND.
     &     (ICDTYP.EQ.183 .OR. ICDTYP.EQ.185) ) ISIMTY(JOBS)=1
        ENDIF

!*          2.5   EXTRACT OBSERVED PRESSURES

        ICHU  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 1),IAREA(JOBS)))
        ICHV  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 2),IAREA(JOBS)))
        ICHZ  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 8),IAREA(JOBS)))
        ICHT  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 7),IAREA(JOBS)))
        ICHH  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(10),IAREA(JOBS)))
        ICHQ  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(19),IAREA(JOBS)))
        ICHP  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(16),IAREA(JOBS)))
        ICHCLW= INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(17),IAREA(JOBS)))
        ICHCC = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(18),IAREA(JOBS)))
        IF(ICHU.NE.ICHV) THEN
          WRITE(NULOUT,'('' *** ERROR IN UPPERAAD/EXTPRES;'',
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
          IF(ICHH.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(5),ICOUNTH
     &       ,IPOSH,ZPHO)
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

        IF(IOBSTYPE.EQ.NTEMP) THEN
          IF(ICHCLW.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(60),ICOUNTLW
     &       ,IPOSCLW,ZPCLWO)
          ENDIF
        ENDIF

!*          2.5.7  CLOUD COVER

        IF(IOBSTYPE.EQ.NTEMP) THEN
          IF(ICHCC.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(52),ICOUNTCC
     &       ,IPOSCC,ZPCCO)
          ENDIF
        ENDIF

!*          2.5.8  Q

        IF(IOBSTYPE.EQ.NTEMP) THEN
          IF(ICHQ.NE.-1) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(63),ICOUNTQ
     &       ,IPOSQ,ZPQO)
          ENDIF
        ENDIF


!*          2.5.9  COMBINE THE OBSERVED PRESSURE

        IF(LLAPACH)THEN
          CALL EXTPRESJ(JOBS,ZPUO,ICOUNTU,ZPRO,ICOUNTR,INJECU)
          CALL EXTPRESJ(JOBS,ZPVO,ICOUNTV,ZPRO,ICOUNTR,INJECV)
          CALL EXTPRESJ(JOBS,ZPZO,ICOUNTZ,ZPRO,ICOUNTR,INJECZ)
          CALL EXTPRESJ(JOBS,ZPHO,ICOUNTH,ZPRO,ICOUNTR,INJECH)
          CALL EXTPRESJ(JOBS,ZPTO,ICOUNTT,ZPRO,ICOUNTR,INJECT)
        ENDIF

!*          2.6   CLOSE THE LOOP OVER OBSERVATIONS

      ENDDO OBS_LOOP1
!*
!     ------------------------------------------------------------------

!        4.       COMPUTATION OF THE DEPARTURES (OBS-MODEL), THE COST
!                 ---------------------------------------------------
!                 FUNCTION AND GRADIENTS WITH RESPECT TO THE POST-
!                 ------------------------------------------------
!                 -PROCESSED QUANTITIES
!                 ---------------------

!*          4.2   LOOP OVER OBSERVATIONS SET

      OBS_LOOP2: DO JOBS = 1,MLNSET(KSET)

        IABNOB  = MABNOB(JOBS,KSET)
        IADO    = MOBPNT(IABNOB)
        ICMBFL  = INTREA(ROBSAR(IADO+NCMBFL))
        ICMBRIL = INTREA(ROBSAR(IADO+NCMBRIL))

        ICHU  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 1),IAREA(JOBS)))
        ICHV  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 2),IAREA(JOBS)))
        ICHZ  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 8),IAREA(JOBS)))
        ICHT  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR( 7),IAREA(JOBS)))
        ICHH  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(10),IAREA(JOBS)))
        ICHQ  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(19),IAREA(JOBS)))
        ICHP  = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(16),IAREA(JOBS)))
        ICHCLW= INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(18),IAREA(JOBS)))
        ICHCC = INT(PFJO(2,IOBSTYPE,ISOBTY(JOBS),NVAR(17),IAREA(JOBS)))

!*          4.3.0 DEPARTURES AND MODIFICATION OF THE OBSERVED PRESSURES (APACHE)

        IF(LLAPACH)THEN
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSU,ICOUNTU,INJECU,
     &     ZPUO,ICHU,KSET,.TRUE.,ICOUNT,ZDEP,ZSTDEV,ZUPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSV,ICOUNTV,INJECV,
     &     ZPVO,ICHV,KSET,.TRUE.,ICOUNT,ZDEP,ZSTDEV,ZVPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSZ,ICOUNTZ,INJECZ,
     &     ZPZO,ICHZ,KSET,.TRUE.,ICOUNT,ZDEP,ZSTDEV,ZZPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOSH,ICOUNTH,INJECH,
     &     ZPHO,ICHH,KSET,.TRUE.,ICOUNT,ZDEP,ZSTDEV,ZHPP)
          CALL MOPRCLS(JOBS,ICMBFL,ICMBRIL,ZPRO2,IPOST,ICOUNTT,INJECT,
     &     ZPTO,ICHT,KSET,.TRUE.,ICOUNT,ZDEP,ZSTDEV,ZTPP)
          GOTO 480
        ENDIF
        ICOUNT=0

!*          4.3.1 U DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHU,JOBS,KSET,ICOUNT,ICOUNTU,IPOSU
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPUO)
        ENDIF

!*          4.3.2 V DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHV,JOBS,KSET,ICOUNT,ICOUNTV,IPOSV
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPVO)
        ENDIF

!*          4.3.3 T DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHT,JOBS,KSET,ICOUNT,ICOUNTT,IPOST
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPTO)
        ENDIF

!*          4.3.4 RH DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHH,JOBS,KSET,ICOUNT,ICOUNTH,IPOSH
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPHO)
        ENDIF

!*          4.3.5 Z DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHZ,JOBS,KSET,ICOUNT,ICOUNTZ,IPOSZ
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPZO)
        ENDIF

!*          4.3.6 CLOUD LIQUID WATER DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHCC,JOBS,KSET,ICOUNT,ICOUNTLW,IPOSCLW
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPCLWO)
        ENDIF

!*          4.3.7 CLOUD COVER DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHCC,JOBS,KSET,ICOUNT,ICOUNTCC,IPOSCC
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPCCO)
        ENDIF

!*          4.3.8 Q DEPARTURE

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHQ,JOBS,KSET,ICOUNT,ICOUNTQ,IPOSQ
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPQO)
        ENDIF

!*          4.8   COMPUTATION OF THE GRADIENTS, USING Z.PP ARRAYS TO
!                 STORE THE VALUES OVERWRITING THE DIRECT POST-
!                 PROCESSING VALUES

 480    CONTINUE
        ILOCPN=0

!*          4.8.1 ZERO THE ARRAYS

        DO JJJ=1,NMXNVO
          ZUPP  (JOBS,JJJ)=0.
          ZVPP  (JOBS,JJJ)=0.
          ZTPP  (JOBS,JJJ)=0.
          ZHPP  (JOBS,JJJ)=0.
          ZQPP  (JOBS,JJJ)=0.
          ZZPP  (JOBS,JJJ)=0.
          ZPPP  (JOBS,JJJ)=0.
          ZCLWPP(JOBS,JJJ)=0.
          ZCCPP (JOBS,JJJ)=0.
          ZTCCPP(JOBS,JJJ)=0.
        ENDDO

!*          4.8.2 U AND V CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTU,ILOCPN,ZUPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN=ILOCPN+ICOUNTU(JOBS)
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTV,ILOCPN,ZVPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN=ILOCPN+ICOUNTV(JOBS)
        ENDIF

!*          4.8.4 T CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTT,ILOCPN,ZTPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN=ILOCPN+ICOUNTT(JOBS)
        ENDIF

!*          4.8.5 RH CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTH,ILOCPN,ZHPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN=ILOCPN+ICOUNTH(JOBS)
        ENDIF

!*          4.8.6 Z CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTZ,ILOCPN,ZZPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN=ILOCPN+ICOUNTZ(JOBS)
        ENDIF

!*          4.8.7 CLOUD LIQUID WATER

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTLW,ILOCPN,ZCLWPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN=ILOCPN+ICOUNTLW(JOBS)
        ENDIF

!*          4.8.8 CLOUD COVER CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTCC,ILOCPN,ZCCPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN=ILOCPN+ICOUNTCC(JOBS)
        ENDIF

!*          4.8.9 Q CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NTEMP) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTQ,ILOCPN,ZQPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN=ILOCPN+ICOUNTQ(JOBS)
        ENDIF

!*          4.9   CLOSE THE OBS. SET LOOP

      ENDDO OBS_LOOP2
!*
!     ------------------------------------------------------------------

!        5.       ADJOINT OF THE SECTION 3 (POST-PROCESSING), USING
!                 -------------------------------------------------
!                 THE ADJOINT PP ROUTINES TO COMPUTE THE GRADIENT
!                 -----------------------------------------------

!*          5.1   INITIALISE THE ACCUMULATION GRAD TABLES TO 0.

      DO JOBS=1,NMXLEN
        ZPRESH  (JOBS,    0)=0.
        ZGEOPH  (JOBS,    0)=0.
        ZTSTAR  (JOBS      )=0.
        ZT0     (JOBS      )=0.
        ZTS     (JOBS      )=0.
      ENDDO

      DO JLEV=1,NFLEVG
        DO JOBS=1,NMXLEN
          ZUF     (JOBS,JLEV)=0.
          ZVF     (JOBS,JLEV)=0.
          ZTF     (JOBS,JLEV)=0.
          ZQF     (JOBS,JLEV)=0.
          ZCLWF   (JOBS,JLEV)=0.
          ZCCF    (JOBS,JLEV)=0.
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

!*          5.2   INITIALIZE ADJOINT ARRAYS TO 0

      DO J0=1,NPPM
        DO JLEV=0,NFLEVG
          DO JOBS=1,NMXLEN
            ZPXP (JOBS,JLEV,J0)=0.
            ZPXPD(JOBS,JLEV,J0)=0.
            ZPXZ (JOBS,JLEV,J0)=0.
            ZPXZD(JOBS,JLEV,J0)=0.
          ENDDO
        ENDDO
      ENDDO

!*          5.3   U AND V CONTRIBUTIONS

      IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT.OR.
     &   IOBSTYPE.EQ.NSATOB.OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
        CALL PPOBSAAD('U',KSET,ICOUNTU,ZPUO,
     &                ZOROG,
     &                ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,
     &                ZTSTAR,ZT0,ZLNPR,ZALPH,
     &                ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      ENDIF

!*          5.5   T CONTRIBUTION

      IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NAIREP    ) THEN
        CALL PPOBSAAD('T',KSET,ICOUNTT,ZPTO,
     &                ZOROG,
     &                ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,
     &                ZTSTAR,ZT0,ZLNPR,ZALPH,
     &                ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      ENDIF

!*          5.6   RH CONTRIBUTION

      IF(IOBSTYPE.EQ.NTEMP) THEN
        CALL PPOBSAAD('H',KSET,ICOUNTH,ZPHO,
     &                ZOROG,
     &                ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,
     &                ZTSTAR,ZT0,ZLNPR,ZALPH,
     &                ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      ENDIF

!*          5.7   Z CONTRIBUTION

      IF(IOBSTYPE.EQ.NTEMP) THEN
        IF(CLTSUR.EQ.'TSTAR') THEN
          CALL PPOBSAAD('Z',KSET,ICOUNTZ,ZPZO,
     &                 ZOROG,
     &                 ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,
     &                 ZTSTAR,ZT0,ZLNPR,ZALPH,
     &                 ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP,
     &                 ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
        ELSE
          CALL PPOBSAAD('Z',KSET,ICOUNTZ,ZPZO,
     &                 ZOROG,
     &                 ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,
     &                 ZTS   ,ZT0,ZLNPR,ZALPH,
     &                 ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP,
     &                 ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZTS5   ,ZT05,ZLNPR5,ZALPH5)
        ENDIF
      ENDIF

!*          5.8   CLOUD LIQUID WATER CONTRIBUTION

      IF(IOBSTYPE.EQ.NTEMP) THEN
        CALL PPOBSAAA('CLW',KSET,NMXLEN,ICOUNTLW,ZPCLWO,
     &                ZPRESH,ZPRESF,ZPXP,ZPXPD,ZCLWF,ZCCF,
     &                ZCLWPP,ZCCPP,ZTCCPP,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZCLWF5,ZCCF5)
      ENDIF

!*          5.9   CLOUD COVER CONTRIBUTION

      IF(IOBSTYPE.EQ.NTEMP) THEN
        CALL PPOBSAAA('CC',KSET,NMXLEN,ICOUNTCC,ZPCCO,
     &                ZPRESH,ZPRESF,ZPXP,ZPXPD,ZCLWF,ZCCF,
     &                ZCLWPP,ZCCPP,ZTCCPP,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZCLWF5,ZCCF5)
      ENDIF

!*          5.10  Q CONTRIBUTION

      IF(IOBSTYPE.EQ.NTEMP) THEN
        CALL PPOBSAAD('Q',KSET,ICOUNTQ,ZPQO,
     &                ZOROG,
     &                ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,
     &                ZTSTAR,ZT0,ZLNPR,ZALPH,
     &                ZUPP,ZVPP,ZTPP,ZHPP,ZQPP,ZZPP,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
      ENDIF
!*
!     ------------------------------------------------------------------

!        6.       FINAL GRAD
!                 ----------

!*          6.1   SURFACE PART

      IF(IOBSTYPE.EQ.NTEMP .OR.
     &   IOBSTYPE.EQ.NPILOT    ) THEN
        CALL SURFACAD(KSET,PFJO)

!*          6.2   UPERRAIR PART

      ELSE

!*          6.2.1 SET G.... TABLES TO 0

        DO JOBS = 1,MLNSET(KSET)
          IABNOB = MABNOB(JOBS,KSET)
          IPOSM  = MAPOMM(IABNOB)

!OCL NOALIAS
          DO JLEV = 1,NFLEVG
            GOMU  (JLEV,IPOSM) = 0.
            GOMV  (JLEV,IPOSM) = 0.
            GOMT  (JLEV,IPOSM) = 0.
            GOMQ  (JLEV,IPOSM) = 0.
            GOMCLW(JLEV,IPOSM) = 0.
            GOMCC (JLEV,IPOSM) = 0.
          ENDDO

          GOSP(IPOSM) = 0.
        ENDDO
      ENDIF

!*          6.2.2 STORE GRAD.

      CALL PRETSAD(KSET,ZTS,ZTS5)
      CALL PREINTCA(KSET,NMXLEN,ZCLWF,ZCCF,ZCLWF5,ZCCF5)
      CALL PREINTAD(KSET,
     &              ZOROG,
     &              ZPRESH,ZPRESF,ZGEOPH,ZGEOPF,
     &              ZPXP,ZPXPD,ZPXZ,ZPXZD,ZCP,ZRF,ZKAP,
     &              ZUF,ZVF,ZTF,ZQF,
     &              ZTSTAR,ZT0,
     &              ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,
     &              ZRPRE,ZRPP,
     &              ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &              ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &              ZUF5,ZVF5,ZTF5,ZQF5,
     &              ZTSTAR5,ZT05,
     &              ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &              ZRPRE5,ZRPP5)
!*
!     ------------------------------------------------------------------

!        9.       RETURN
!                 ------

      RETURN
      END SUBROUTINE UPPERAAD

