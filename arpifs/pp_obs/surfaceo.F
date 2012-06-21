      SUBROUTINE SURFACEO(KSET,PFJO)
!****-------------------------------------------------------------------
!**** *SURFACEO* - OPERATOR ROUTINE FOR SURFACE OBSERVATIONS.
!****
!**** D. VASILJEVIC           ECMWF          29/01/91
!****-------------------------------------------------------------------
!***  PURPOSE : TREATS ONE SET OF SURFACE OBSERVATIONS, PERFORMING THE
!***  -------   FOLLOWING TASKS
!         1. PREPARE FOR INTERPOLATION IN VERTICAL
!         2. EXTRACT OBSERVED PRESSURES
!         3. PERFORM POST-PROCESSING FOR THE REQUIRED PARAMETERS AT
!            OBSERVED PRESSURES
!         4. FIND OUT OBS. DEPARTURES
!         5. CALCULATE THE CONTRIBUTION TO THE COST FUNCTION
!            INCLUDING VARIATIONAL QC.

!     THIS ROUTINE CAN BE USED BY THE FRENCH O.I. AND THE VAR.

!**   INTERFACE
!     ---------
!     *CALL* *SURFACEO(KSET,PFJO)*
!     WHERE KSET  = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED (INPUT)
!           PFJO  = TABLE TO STORE THE COST FUNCTIONS OF ONE PARTICULAR
!                   TASK (INPUT/OUTPUT).

!        ALSO THE CONTENTS OF YOMMVO, YOMOBA, YOMOBSET ARE AN IMPLICIT
!     INPUTS. THE TABLES OF YOMMVO ARE ALSO USED TO STORE THE GRADS,
!     THEY ARE AN IMPLICIT OUTPUTS.

!        SURFACEO IS CALLED FROM TASKOB

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!        PREINT   - PREPARE INTERPOLATION
!        PREINTS  - PREPARE INTERPOLATION SURFACE VALUES
!        EXTPRES  - EXTRACT OBSERVED PRESSURES
!        EXTPRESS - EXTRACT OBSERVED PRESSURES (SURFACE OBS.)
!        EXHEIGHT - EXTRACT OBSERVED HEIGHT
!        PPOBSA   - ANALOGUES OF OBSERVED VALUES
!        PPOBSAS  - ANALOGUES OF OBSERVED VALUES AT THE SURFACE
!        PPOBSAC  - ANALOGUES OF OBSERVED VALUES AT THE SURFACE FOR CANARI
!        PPOBSAZ  - ANALOGUES OF OBSERVED VALUES (IN Z COORD.)
!        DEPART   - OBS. DEPARTURES
!        JOCOST   - COST FUNCTION ASSIGMENT
!        PRTQC    - PRINT VARQC INFORMATION
!        PRETC    - TIME CORRELATION OR NOT?

!**   MODIFICATIONS
!     -------------
!     Mike Fisher     95/03/31 : Move adjoint to a separate routine
!     Heikki Jarvinen 95/09/15 : New CMA-file format
!     Erik Andersson  95/12/07 : Introducing Variational QC
!     Erik Andersson  96/02/01 : Incorporating Scat in SURFACEO
!     L. Isaksen      96/02/20 : NFLEV --> NFLEVG
!     Mike Fisher     96/03/26 : Code for the case LQSCATT=.TRUE.
!     M. Fisher       09/05/96 : DEPARTST -> DEPART
!     Erik Andersson  96/10/15 : Pass ICOUNTx() to PPOBSAS
!     Philippe Caille 96/04/03 : New CMA/CMAFOC file format
!     Erik Andersson  02/10/97 : Time correlation
!     Erik Andersson  17/11/97 : GOM-variables more flexible
!     ------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN
      USE YOMCT0   , ONLY : LCANARI  ,LOBSREF  ,LSCREEN
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMANCS  , ONLY : NMDI
      USE YOMDYN   , ONLY : NLOSP
      USE YOMCMA   , ONLY : NMXNVO   ,NMXVAR   ,NMXOTP
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMOCH   ,NCMALT   ,NARETBP  ,NARETOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPPP   ,NCMPRL   ,NCMVAR   ,
     &            NCMFGE   ,NCMIFC1  ,NCMRBPIO
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMOBS   , ONLY : LSCASUR  ,LMFSCRE  ,LMFSCREEN
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOSJO , ONLY : NVAR     ,NITERQC  ,LVARQCG  ,LVARQC   ,
     &            LQSCATT  ,LTC
      USE YOMCOCTP , ONLY : NSYNOP   ,NDRIBU   ,NTEMP    ,NPILOT   ,
     &            NPAOB    ,NSCATT
      USE YOMEROB  , ONLY : NMXXENT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVAR   , ONLY : NITER    ,NSIM4D   ,NUPTRA   ,NITER4D

      IMPLICIT NONE

      CHARACTER*8 CLTSUR
      CHARACTER*3 CLUV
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
!   ZORO2   :   ALTITUDE OF OBS POINTS
!   ZTSTAR5 :   SURFACE TEMPERATURE (SEE CTSTAR)
!   ZT05    :   SURFACE TEMPERATURE (SEE CTSTAR)
!   ZTS5    :   SURFACE TEMPERATURE (SEE SURBOUND)
!   ZWSF5   :   SOIL WETNESS
!   ZVEGF5  :   VEGETATION
!   ZWLF5   :   SKIN RESERVOIR
!   ZSN5    :   SNOW DEPTH
!   ZSLMF5  :   SEA/LAND MASK
!   ZZ0F5   :   ROUGHNESS LENGTH

      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZPRESH5,ZGEOPH5
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZPRESF5,ZGEOPF5
      REAL, DIMENSION(NMXLEN,0:NFLEVG,NPPM) ::
     &      ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZALPH5,ZLNPR5,ZDELP5,ZRDELP5,ZRTGR5,ZRPRE5,ZRPP5
      REAL, DIMENSION(NMXLEN) ::
     &      ZT05,ZTSTAR5,ZTS5,ZOROG,ZORO2
     &     ,ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05

!   ZWSSCAT :   Obs scat wind speed
!   ZZ0SCAT :   Z0 computed from obs scat wind speed
      REAL, DIMENSION(NMXLEN) ::
     &      ZZ0SCAT,ZWSSCAT

!   MODEL U/V/T/Q/O3 at observation points, model levels
      REAL, DIMENSION(NMXLEN,0:NFLEVG) ::
     &      ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZQN5

!   ZCP5    :   Cp
!   ZRF5    :   R
!   ZKAP5   :   Kappa
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZCP5,ZRF5,ZKAP5

!   ZCPTGZ5 :   STATIC ENERGY
!   ZWET5   :   WETNESS
!   ZQS5    :   SATURATION HUMIDITY
!   ZCPTS5  :   STATIC ENERGY AT THE SURFACE
!   ZAPHI5  :   GEOPOTENTIAL
!   ZRI5    :   RICHARDSON'S NO.
!   ZBN5    :   STABILITY FUNCTION (NEUTRAL CASE)
!   ZBM5    :   DRAG COEFFICENT FOR MOMENTUM
!   ZBH5    :   DRAG COEFFICENT FOR HEAT
!   ZQN5    :   ZQF5 WITHOUT NEGATIVE VALUES

      REAL, DIMENSION(NMXLEN) ::
     &      ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5
     &     ,ZBN5,ZBM5,ZBH5
      REAL, DIMENSION(NMXLEN,2) ::
     &      ZES5
      REAL, DIMENSION(NMXLEN,NFLEVG) ::
     &      ZAPHI5

!   ZU10M  :   U10 POST-PROCESSED - ALSO USED TO STORE (OVERWRITE) GRAD.
!   ZV10M  :   V10 ...................................................
!   ZT2M   :   T .....................................................
!   ZUPP   :   U .....................................................
!   ZVPP   :   V .....................................................
!   ZRH2M  :   RH AT 2M...............................................
!   ZHPP2  :   RH AT 2M...............................................
!   ZHPPH  :   RH ....................................................
!   ZHPPL  :   RH ....................................................
!   ZZPP   :   Z .....................................................
!   ZQPP   :   Q .....................................................
!   ZPPP   :   P .....................................................
!   ZTSPP  :   SURFACE TEMPERATURE....................................
!   ZSNPP  :   NEIGE..................................................
!   ZRRPP  :   PRECIPITATIONS NEIGEUSES...............................
!   ZRNPP  :   PRECIPITATIONS NON NEIGEUSES...........................

      REAL, DIMENSION(NMXLEN,NMXNVO) ::
     &      ZUPP,ZVPP,ZTPP,ZZPP,ZPPP,ZQPP,ZU10M,ZV10M,ZRH2M,ZT2M
     &     ,ZHPPH,ZHPP2,ZHPPL,ZSNPP,ZRRPP,ZRNPP,ZTSPP

!   ZPUO   :  U OBSERVED PRESSURE LEVELS
!   ZPVO   :  V ........................
!   ZPTO   :  T.........................
!   ZPQO   :  Q.........................
!   ZPHO2  :  RH 2M.....................
!   ZPHOH  :  RH .......................
!   ZPHOL  :  RH .......................
!   ZPZO   :  Z ........................
!   ZPPO   :  P ........................
!   ZPCLWO :  CLW.......................
!   ZPCCO  :  CC........................
!   ZPTSO  :  SURFACE TEMPERATURE.......
!   ZPSNO  :  NEIGE.....................
!   ZPRRO  :  PRECIPITAIONS.............

      REAL, DIMENSION(NMXLEN,NMXNVO) ::
     &      ZPUO,ZPVO,ZPTO,ZPZO,ZPPO,ZPQO,ZPCLWO,ZPCCO
     &     ,ZPHOH,ZPHO2,ZPHOL,ZPSNO,ZPRRO,ZPTSO

!   IPOSU  :  LOCATION OF A GIVEN U IN THE ARRAY R(M)OBSAR
!   IPOSV  :  ................... V ......................
!   IPOST  :  ................... T ......................
!   IPOSH  :  ................... RH .....................
!   IPOSH2 :  ................... RH 2M...................
!   IPOSZ  :  ................... Z ......................
!   IPOSP  :  ................... P ......................
!   IPOSTS :  ................... TS......................
!   IPOSSN :  ................... NEIGE...................
!   IPOSRR :  ................... PRECIPITAIONS...........

      INTEGER, DIMENSION(NMXLEN,NMXNVO) ::
     &         IPOSU,IPOSV,IPOST,IPOSH,IPOSH2,IPOSZ,IPOSP
     &        ,IPOSSN,IPOSRR,IPOSTS

!   ICOUNTU :  NUMBER OF U'S TO TREAT IN A GIVEN SET
!   ICOUNTV :  ......... V'S .......................
!   ICOUNTT :  ......... T'S .......................
!   ICOUNTQ :  ......... Q'S .......................
!   ICOUNTH :  ......... RH'S ......................
!   ICOUNTH2:  ......... RH'S 2M....................
!   ICOUNTZ :  ......... Z'S .......................
!   ICOUNTP :  ......... P'S .......................
!   ICOUNTLW:  ......... CLW'S ......................
!   ICOUNTCC:  ......... CC'S ......................
!   ICOUNTTS:  ......... TS.........................
!   ICOUNTSN:  ......... NEIGE'S ...................
!   ICOUNTRR:  ......... PRECIPITATION'S ...................

      INTEGER, DIMENSION(NMXLEN) ::
     &         ICOUNTU,ICOUNTV,ICOUNTT,ICOUNTH,ICOUNTZ
     &        ,ICOUNTP,ICOUNTH2,ICOUNTLW,ICOUNTCC
     &        ,ICOUNTSN,ICOUNTRR,ICOUNTQ,ICOUNTTS

!   ISOBTY  :  SUB OBSERVATION TYPE (SEE DOC)
!   ISIMTY  :  ==> SIMULATION OBSERVATION TYPE,
!              0  = ANY OBSERVATION SIMULATION, BUT
!              1  = DOPPLER WIND LIDAR OBSERVATION SIMULATION
!   IAREA   :  GEOGRAFICAL LOCATION OF THE OBSERVATIONS (SEE DOC)

      INTEGER, DIMENSION(NMXLEN) ::
     &         ISOBTY,ISIMTY,IAREA

!   ZDEP    : CONTAINS (OBS-MODEL) FOR A GIVEN OBSERVATION
!   ZSTDEV  : OBSERVATION ERROR STANDARD DEVIATION FOR A GIVEN OBS.
!   ZAQC    : PROBABILITY FOR GROSS ERROR
!   ZLQC    : RANGE OF POSSIBLE VALUES (+/- ZL) EXPRESSED IN STANDARD DEV
!   ZOM1DEP:   CONTAINS THE TERM O-1*(OBS-MODEL)
!   ZOM1DEPQC: CONTAINS THE TERM O-1*(OBS-MODEL) incl. VarQC

      REAL, DIMENSION(NMXXENT*NMXNVO) ::
     &      ZDEP,ZSTDEV,ZOM1DEP,ZOM1DEPQC,ZAQC,ZLQC,ZQCW

      INTEGER, INTENT(IN) :: KSET
      INTEGER ILGSET,IOBSTYPE,IAUXENT,ISLCT,ISELE,IABNOB,ICURPO
     &       ,ICMBFL,ICMBRIL,ICMOCH,IRLN,ICMHLN,ICMBLN
     &       ,IVARU,IVARV,ICHU,ICHV,ICHZ,ICHT,ICHH,ICHP,ICHSN,ICHRR
     &       ,IFC1,ICMBRL,IVNM,IRDB,ICOUNT,ISUBTY,IAREAS
     &       ,IADDU,IADDV,IADDT,IADDH,IADDZ,IADDP,ICNTW,I2ND,ICNTO
      INTEGER JOBS,J2,JLEV,JWAG,JNOB
      REAL ZPSOL,ZPSOLPPP,ZBID,ZVAL,ZCOUNT,ZZ
     &    ,ZDEPBU1,ZDEPBU2,ZDEPBV1,ZDEPBV2,ZDISTB1,ZDISTB2
      LOGICAL LLTC,LLVARIAT,LLFJO,LLEXTLI
     &       ,LLITERQC,LLVCORR
     &       ,LLVARQCU,LLVARQCV,LLVARQCT,LLVARQCH,LLVARQCZ,LLVARQCP

#include "fcobs.h"
!     ------------------------------------------------------------------
!*    1.       COMPUTATIONS OF AUX. ARRAYS
!              ---------------------------

      ILGSET=MLNSET(KSET)
      IOBSTYPE = MTYPOB(KSET)
      IF(IOBSTYPE.EQ.NTEMP .OR. IOBSTYPE.EQ.NPILOT) THEN
        IAUXENT = NSYNOP
      ELSE
        IAUXENT = IOBSTYPE
      ENDIF

!*          1.0   TEMPORARY PRESET

      IF ( LCANARI ) THEN
        LLVARIAT = .FALSE.
        LLFJO    = .FALSE.
      ELSE
        LLVARIAT = .TRUE.
        LLFJO   = .TRUE.
      ENDIF

!*          1.0.1 CHOICES (ECMWF USE):
!                 1. BETWEEN Tstar AND Ts FOR HEIGHT/PRESSURE
!                 2. HALF/FULL LEVEL USE FOR Ps (ISLCT=1/2)
!                 3. LINEAR/PHYSICAL EXTRAPOLATION BELOW MODEL'S SURFACE

      CLTSUR  = 'TSTAR'
      LLEXTLI = .FALSE.
      ISLCT   = 1
      IF(.NOT.LCANARI) THEN
        IF(NSIM4D.EQ.0.AND.KSET.EQ.1) THEN
          WRITE(NULOUT,'('' *** SURFACEO:'')')
          WRITE(NULOUT,'(''     TEMPERATURE USED FOR'',
     &                     '' Z/Ps EXTRAPOLATION: '',A)') CLTSUR
          IF(ISLCT.EQ.1) THEN
            WRITE(NULOUT,'('' HALF LEVELS ARE IN USE'')')
          ELSE
            WRITE(NULOUT,'('' FULL LEVELS ARE IN USE'')')
          ENDIF
          IF(LLEXTLI) THEN
            WRITE(NULOUT,'('' LINEAR EXTRAPOLATION OF'',
     &                      '' P BELOW MODEL SURFACE'')')
          ELSE
            WRITE(NULOUT,'('' PHYSICAL EXTRAPOLATION OF'',
     &                     '' P BELOW MODEL SURFACE'')')
          ENDIF
        ENDIF
      ENDIF

!*          1.1   INTERPOLATION PREPARATION

!*          1.1.2 PREPARATION

      CALL PREINT(KSET,
     &            ZOROG,
     &            ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,
     &            ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,
     &            ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &            ZTSTAR5,ZT05,
     &            ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,
     &            ZRPRE5,ZRPP5)
      IF(.NOT.LCANARI) THEN
        CALL PREINTS(KSET,
     &               ZPRESH5,ZPRESF5,
     &               ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,
     &               ZTS5,
     &               ZCP5,ZRF5,ZKAP5,
     &               ZWS5,ZVEG5,ZWL5,
     &               ZSN5,ZSLM5,ZZ05,
     &               ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,
     &               ZRI5,ZBN5,ZBM5,ZBH5,
     &               ZLNPR5,ZALPH5)
      ENDIF

!*          1.2   ASSIGN FIRST GUESS PRESSURE TO SYNOP/DRIBU/PAOB

      IF(LSCREEN) THEN
        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NPAOB) THEN

!*             1.2.0   PRESET COUNTERS AND ARRAYS

          DO JOBS = 1, ILGSET
            ICOUNTP(JOBS) = 0
          ENDDO
          DO J2 = 1, NMXNVO
            DO JOBS = 1, ILGSET
              ZPPO(JOBS,J2) = 50000.
            ENDDO
          ENDDO

!*             1.2.1   LOOP OVER THE SET AND EXTRACT THE HEIGHT OF OBSERVATION

          DO JOBS = 1, ILGSET
            CALL EXHEIZ2P('GET',NMXLEN,NMXNVO,JOBS,KSET,ICOUNTP
     &                    ,IPOSP,ZPPO)
          ENDDO

!*             1.2.2   POST-PROCESS THE HEIGHTS TO PRESSURES

          ISELE   = 1
          LLEXTLI = .FALSE.
          CALL PPOBSAZ('PS',KSET,ICOUNTP,ZPPO,
     &                 ZOROG,ISELE,LLEXTLI,
     &                 ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,
     &                 ZTSTAR5,
     &                 ZPPP)

!*             1.2.3   PRESET COUNTER

          DO JOBS = 1, ILGSET
            ICOUNTP(JOBS) = 0
          ENDDO

!*             1.2.4   LOOP OVER THE SET AND INSERT THE PRESSURE OF OBSERVATION

          DO JOBS = 1, ILGSET
            CALL EXHEIZ2P('PUT',NMXLEN,NMXNVO,JOBS,KSET,ICOUNTP
     &                   ,IPOSP,ZPPP)
          ENDDO

        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*    2.       POST-PROCESSING PREPARATION
!              ---------------------------

!*          2.0   PRESET VARIOUS COUNTERS AND ARRAYS

      DO JOBS  = 1,ILGSET
        ICOUNTU (JOBS) = 0
        ICOUNTV (JOBS) = 0
        ICOUNTZ (JOBS) = 0
        ICOUNTP (JOBS) = 0
        ICOUNTQ (JOBS) = 0
        ICOUNTH (JOBS) = 0
        ICOUNTH2(JOBS) = 0
        ICOUNTT (JOBS) = 0
        ICOUNTTS(JOBS) = 0
        ICOUNTLW(JOBS) = 0
        ICOUNTCC(JOBS) = 0
        ICOUNTSN(JOBS) = 0
        ICOUNTRR(JOBS) = 0
      ENDDO

      DO JLEV  = 1,NMXNVO
        DO JOBS  = 1,ILGSET
          ZPUO  (JOBS,JLEV) = 50000.
          ZPVO  (JOBS,JLEV) = 50000.
          ZPZO  (JOBS,JLEV) = 50000.
          ZPPO  (JOBS,JLEV) = 50000.
          ZPQO  (JOBS,JLEV) = 50000.
          ZPHOH (JOBS,JLEV) = 50000.
          ZPHOL (JOBS,JLEV) = 50000.
          ZPHO2 (JOBS,JLEV) = 50000.
          ZPTO  (JOBS,JLEV) = 50000.
          ZPCLWO(JOBS,JLEV) = 50000.
          ZPTSO (JOBS,JLEV) = 50000.
          ZPCCO (JOBS,JLEV) = 50000.
          ZPSNO (JOBS,JLEV) = 50000.
          ZPRRO (JOBS,JLEV) = 50000.
        ENDDO
      ENDDO

!*          2.1   LOOP OVER OBSERVATIONS

      OBS_LOOP1: DO JOBS = 1,ILGSET

!*          2.2   FIND OUT OBSERVATION POINTER

        IABNOB  = MABNOB(JOBS,KSET)
        ICURPO  = MOBPNT(IABNOB)
        ICMBFL  = INTREA(ROBSAR(ICURPO+NCMBFL))
        ICMBRIL = INTREA(ROBSAR(ICURPO+NCMBRIL))

!*          2.3   FIND OUT OBSERVATION AREA

        IF ( LMFSCRE(NSYNOP) .OR. LMFSCRE(NDRIBU) .OR. 
     &       LMFSCRE(NSCATT) .OR. LMFSCRE(NPAOB ) .OR.
     &       LMFSCRE(NTEMP ) .OR. LMFSCRE(NPILOT)      ) THEN
          IAREA(JOBS) = 1
        ELSE
          ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
          IAREA(JOBS)=IBITS(ICMOCH,NARETBP,NARETOC)
        ENDIF

!*          2.3.1 CHECK MODEL HEIGHT AGAINST OBS. HEIGHT

        IF ( LMFSCRE(NSYNOP) .OR. LMFSCRE(NDRIBU) .OR. 
     &       LMFSCRE(NPAOB ) .OR. LMFSCRE(NSCATT)      ) THEN
          ZORO2(JOBS) = ROBSAR(ICURPO+NCMALT)
          ZPSOL    = LOG(ZPRESH5(JOBS,NFLEVG))
          ZPSOLPPP = ZPRESH5(JOBS,NFLEVG)

          IRLN    = INTREA(ROBSAR(ICURPO+NCMRLN))
          ICMHLN  = INTREA(ROBSAR(ICURPO+NCMHLN))
          ICMBLN  = INTREA(ROBSAR(ICURPO+NCMBLN))
          ICMBFL  = INTREA(ROBSAR(ICURPO+NCMBFL))
          ICMBRIL = INTREA(ROBSAR(ICURPO+NCMBRIL))

          DO JWAG = ICURPO+ICMHLN,ICURPO+IRLN-1,ICMBLN
            ROBSAR(JWAG+ICMBFL+ICMBRIL+NCMRBPIO) = ZPSOL
            IF (ROBSAR(JWAG+NCMPPP).LE.1. )
     &       ROBSAR(JWAG+NCMPPP) = ZPSOLPPP
          ENDDO

        ELSE IF ( IOBSTYPE.NE.NSCATT ) THEN
          CALL TADJUST(JOBS,KSET,ZOROG(JOBS),1)
        ENDIF

!*          2.4   FIND OUT SUB-OBSERVATION TYPE FOR EACH OBSERVATION
!                 NOT IMPLEMENTED YET :  ISOBTY = 1 FOR THE MOMENT
        ISOBTY(JOBS) = 1

!*          2.5   EXTRACT OBSERVED PRESSURES

!*          2.5.0 FIND CHECK PARAMETERS

        IF(IOBSTYPE.EQ.NSCATT) THEN
          IVARU=NVAR(20)
          IVARV=NVAR(20)
        ELSE
          IVARU=NVAR( 1)
          IVARV=NVAR( 2)
        ENDIF
        ICHU = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),IVARU   ,IAREA(JOBS)))
        ICHV = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),IVARV   ,IAREA(JOBS)))
        ICHZ = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR( 8),IAREA(JOBS)))
        ICHT = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR( 7),IAREA(JOBS)))
        ICHH = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR(10),IAREA(JOBS)))
        ICHP = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR(16),IAREA(JOBS)))
        IF(LCANARI) THEN
          ICHSN = 0
          ICHRR = 0
          ICHP=0
        ENDIF
        IF(ICHU.NE.ICHV) THEN
          WRITE(NULOUT,'('' *** ERROR IN SURFACEO/EXTPRESS;'',
     &     '' U/V EXTRACTION NOT THE SAME'')')
          CALL ENDRUN
        ENDIF

!*          2.5.1 10M U AND V COMPONENT PRESSURES

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(56),ICOUNTU
     &       ,IPOSU,ZPUO)
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(57),ICOUNTV
     &       ,IPOSV,ZPVO)
          ENDIF
        ELSE
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT    ) THEN
            IF(ICHU.NE.-1) THEN
              CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(56),ICOUNTU
     &         ,IPOSU,ZPUO,ZOROG(JOBS),ZSLM5(JOBS))
              CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(57),ICOUNTV
     &         ,IPOSV,ZPVO,ZOROG(JOBS),ZSLM5(JOBS))
            ENDIF
          ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
            IF(ICHU.NE.-1) THEN
              CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(62),ICOUNTU
     &         ,IPOSU,ZPUO,ZOROG(JOBS),ZSLM5(JOBS))
              CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(61),ICOUNTV
     &         ,IPOSV,ZPVO,ZOROG(JOBS),ZSLM5(JOBS))

!*          2.5.2 IF LQSCATT THEN CHOOSE WHICH WIND TO USE

              IF (LQSCATT .AND. ICOUNTU(JOBS).EQ.2 .AND.
     &         ICOUNTV(JOBS).EQ.2) THEN
                IFC1=ICMBFL+ICMBRIL+NCMIFC1(NUPTRA+1)
                ZDEPBU1 = ROBSAR(IPOSU(JOBS,1)+IFC1)
                ZDEPBU2 = ROBSAR(IPOSU(JOBS,2)+IFC1)
                ZDEPBV1 = ROBSAR(IPOSV(JOBS,1)+IFC1)
                ZDEPBV2 = ROBSAR(IPOSV(JOBS,2)+IFC1)
                ZDISTB1 = ZDEPBU1*ZDEPBU1 + ZDEPBV1*ZDEPBV1
                ZDISTB2 = ZDEPBU2*ZDEPBU2 + ZDEPBV2*ZDEPBV2
                IF (ZDISTB1.GT.ZDISTB2) THEN
                  IPOSU(JOBS,1) = IPOSU(JOBS,2)
                  IPOSV(JOBS,1) = IPOSV(JOBS,2)
                ENDIF
                ICOUNTU(JOBS) = 1
                ICOUNTV(JOBS) = 1
              ENDIF
            ENDIF
          ENDIF
        ENDIF

!*          2.5.3 GEOPOTENTIAL

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NPAOB) THEN
          IF ( LCANARI .OR. LMFSCREEN ) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(3),ICOUNTZ
     &       ,IPOSZ,ZPZO)
          ELSE
            IF(ICHZ.NE.-1) THEN
              CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(3),ICOUNTZ
     &         ,IPOSZ,ZPZO,ZOROG(JOBS),ZSLM5(JOBS))
            ENDIF
          ENDIF
        ENDIF

!*          2.5.4 Ps AND MSLP

        IF ( .NOT.LCANARI .AND. .NOT.LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NPAOB) THEN
            IF(ICHP.NE.-1) THEN
              CALL EXHEIGHT(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(47),ICOUNTP
     &         ,IPOSP,ZPPO,ZOROG(JOBS))
            ENDIF
          ENDIF
        ENDIF

!*          2.5.5 REL. HUMIDITY

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(7),ICOUNTH2
     &       ,IPOSH2,ZPHO2)
            IRLN    = INTREA(ROBSAR(ICURPO+NCMRLN))
            ICMHLN  = INTREA(ROBSAR(ICURPO+NCMHLN))
            ICMBLN  = INTREA(ROBSAR(ICURPO+NCMBLN))
            ICMBFL  = INTREA(ROBSAR(ICURPO+NCMBFL))
            ICMBRIL = INTREA(ROBSAR(ICURPO+NCMBRIL))
            ICMBRL  = ICMBFL + ICMBRIL
            DO JWAG=ICURPO+ICMHLN,ICURPO+IRLN-1,ICMBLN
              IVNM = INTREA(ROBSAR(JWAG+NCMVNM))
              IF(IVNM.EQ.NVNUMB(58)) THEN
                ICOUNTH(JOBS) = ICOUNTH(JOBS)+1
                IF(ICOUNTH(JOBS).GT.NMXNVO) THEN
                  WRITE(NULOUT,'('' *** ERROR IN SURFACEO/EXTPRES'')')
                  CALL ABOR1('SURFACEO: ABOR1 CALLED')
                ENDIF
                IPOSH(JOBS,ICOUNTH(JOBS)) = JWAG
                ZPHOH(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+ICMBRL+NCMRBPIO)
                ZPHOL(JOBS,ICOUNTH(JOBS)) = ROBSAR(JWAG+NCMPRL)
              ENDIF
            ENDDO
          ENDIF
        ELSE
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NTEMP) THEN
            IF (ICHH.NE.-1) THEN
              CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(7),ICOUNTH2
     &         ,IPOSH2,ZPHO2,ZOROG(JOBS),ZSLM5(JOBS))
            ENDIF
          ENDIF
        ENDIF

!*          2.5.6 2M TEMPERATURE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(10),ICOUNTT
     &       ,IPOST,ZPTO)
          ENDIF
        ELSE
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NTEMP) THEN
            IF(ICHT.NE.-1) THEN
              CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(10),ICOUNTT
     &         ,IPOST,ZPTO,ZOROG(JOBS),ZSLM5(JOBS))
            ENDIF
          ENDIF
        ENDIF

!*          2.5.7 NEIGE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(34),ICOUNTRR
     &       ,IPOSRR,ZPRRO)
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(46),ICOUNTSN
     &       ,IPOSSN,ZPSNO)
          ENDIF
        ENDIF

!*          2.5.8 SURFACE TEMPERATURE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            CALL EXTPRES(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(12),ICOUNTTS
     &       ,IPOSTS,ZPTSO)
          ENDIF
        ENDIF

!*          2.6   CLOSE THE LOOP OVER OBSERVATIONS

      ENDDO OBS_LOOP1

!     ------------------------------------------------------------------
!*       3.       POSTPROCESSING OF THE MODEL VARIABLES Z.F5(.,.) TO
!                 --------------------------------------------------
!*                OBTAIN THE EQUIVALENT OF OBSERVED QUANTITIES Z.O(.,.)
!                 -----------------------------------------------------

!*          3.1   10M U AND V COMPONENTS

      IF ( LCANARI .OR. LMFSCREEN ) THEN
        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
          CALL PPOBSAC('U10',KSET,ZORO2,ZOROG,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZUPP,ZVPP,ZTPP,ZHPPL,ZTSPP)
          CALL PPOBSAC('V10',KSET,ZORO2,ZOROG,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZUPP,ZVPP,ZTPP,ZHPPL,ZTSPP)
        ENDIF
      ELSE
        IF(IOBSTYPE.EQ.NSCATT .AND. .NOT.LSCASUR) THEN
          CLUV='AUV'
          DO JOBS=1,ILGSET
            IF (LQSCATT .AND. ICOUNTU(JOBS).EQ.1 .AND.
     &                        ICOUNTV(JOBS).EQ.1) THEN
              ZWSSCAT(JOBS)=SQRT( ROBSAR(IPOSU(JOBS,1)+NCMVAR)**2
     &                           +ROBSAR(IPOSV(JOBS,1)+NCMVAR)**2)
            ELSEIF(ICOUNTU(JOBS).EQ.2 .AND. ICOUNTV(JOBS).EQ.2) THEN
              ZWSSCAT(JOBS)=(SQRT( ROBSAR(IPOSU(JOBS,1)+NCMVAR)**2
     &                            +ROBSAR(IPOSV(JOBS,1)+NCMVAR)**2)
     &                      +SQRT( ROBSAR(IPOSU(JOBS,2)+NCMVAR)**2
     &                            +ROBSAR(IPOSV(JOBS,2)+NCMVAR)**2))/2.
            ELSE
              ZWSSCAT(JOBS)=0.
            ENDIF
          ENDDO
          CALL Z0SIMPLE(ILGSET,ZWSSCAT,ZZ0SCAT)
        ELSE
          CLUV='U10'
        ENDIF
        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT .OR.
     &     IOBSTYPE.EQ.NSCATT) THEN
          CALL PPOBSAS(CLUV,KSET,ICOUNTU,ZZ0SCAT,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &                 ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,
     &                 ZRI5,ZBN5,ZBM5,ZBH5,
     &                 ZRH2M,ZU10M,ZV10M,ZT2M)
        ENDIF
      ENDIF

!*          3.3   2M TEMPERATURE

      IF ( LCANARI .OR. LMFSCREEN ) THEN
        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
          CALL PPOBSAC('T2',KSET,ZORO2,ZOROG,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZUPP,ZVPP,ZTPP,ZHPPL,ZTSPP)
        ENDIF
      ELSE
        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NTEMP) THEN
          CALL PPOBSAS('T2',KSET,ICOUNTT,ZZ0SCAT,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &                 ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,
     &                 ZRI5,ZBN5,ZBM5,ZBH5,
     &                 ZRH2M,ZU10M,ZV10M,ZT2M)
        ENDIF
      ENDIF

!*          3.4   REL. HUMIDITY

      IF ( LCANARI .OR. LMFSCREEN ) THEN
        IF(IOBSTYPE.EQ.NSYNOP) THEN
          CALL PPOBSAC('H2',KSET,ZORO2,ZOROG,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZUPP,ZVPP,ZTPP,ZHPP2,ZTSPP)
          CALL PPOBSA ('H',KSET,ICOUNTH,ZPHOH,
     &           ZOROG,
     &           ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &           ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &           ZUPP,ZVPP,ZTPP,ZHPPH,ZQPP,ZZPP,ZBID)
          CALL PPOBSA ('H',KSET,ICOUNTH,ZPHOL,
     &           ZOROG,
     &           ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &           ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &           ZUPP,ZVPP,ZTPP,ZHPPL,ZQPP,ZZPP,ZBID)
        ENDIF
      ELSE
        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NTEMP) THEN
          CALL PPOBSAS('H2',KSET,ICOUNTH2,ZZ0SCAT,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &                 ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,
     &                 ZRI5,ZBN5,ZBM5,ZBH5,
     &                 ZRH2M,ZU10M,ZV10M,ZT2M)
        ENDIF
      ENDIF

!*          3.5   GEOPOTENTIAL

      IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NPAOB) THEN
        IF ( LCANARI .OR. CLTSUR.EQ.'TSTAR' .OR. LMFSCREEN ) THEN
          CALL PPOBSA('Z',KSET,ICOUNTZ,ZPZO,
     &          ZOROG,
     &          ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &          ZTSTAR5,ZT05,ZLNPR5,ZALPH5,
     &          ZUPP,ZVPP,ZTPP,ZHPPL,ZQPP,ZZPP,ZBID)
        ELSE
          CALL PPOBSA('Z',KSET,ICOUNTZ,ZPZO,
     &          ZOROG,
     &          ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,
     &          ZTS5   ,ZT05,ZLNPR5,ZALPH5,
     &          ZUPP,ZVPP,ZTPP,ZHPPL,ZQPP,ZZPP,ZBID)
        ENDIF
      ENDIF

!*          3.6   Ps

      IF ( .NOT.LCANARI .AND. .NOT.LMFSCREEN ) THEN
        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NPAOB) THEN
          IF(CLTSUR.EQ.'TSTAR') THEN
            CALL PPOBSAZ('PS',KSET,ICOUNTP,ZPPO,
     &                   ZOROG,ISLCT,LLEXTLI,
     &                   ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,
     &                   ZTSTAR5,
     &                   ZPPP)
          ELSE
            CALL PPOBSAZ('PS',KSET,ICOUNTP,ZPPO,
     &                   ZOROG,ISLCT,LLEXTLI,
     &                   ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,
     &                   ZTS5,
     &                   ZPPP)
          ENDIF
        ENDIF
      ENDIF

!*          3.7   NEIGE

      IF ( LCANARI .OR. LMFSCREEN ) THEN
        IF(IOBSTYPE.EQ.NSYNOP) THEN
          CALL PPOBSN('R*',KSET,ZORO2,ZOROG,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZUPP,ZVPP,ZTPP,ZRRPP,ZTSPP)
          CALL PPOBSN('RR',KSET,ZORO2,ZOROG,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZUPP,ZVPP,ZTPP,ZRNPP,ZTSPP)
          DO JOBS=1,ILGSET
            DO JNOB=1,ICOUNTRR(JOBS)
              ZRRPP(JOBS,JNOB) = ZRRPP(JOBS,1) + ZRNPP(JOBS,1)

!CCCCC  Pb a resoudre  (cf BU)
!               IF(ZRRPP(JOBS,JNOB) + ZRNPP(JOBS,JNOB).NE.0) THEN
!C S'il y a des RR totales dans le modele, la version modele de RR 
!C total est la version modele du RR neigeux
!C incrementee par l'observation RR total ponderee par la proportion
!C de RR non neigeux du modele
!                  ZRRPP(JOBS,JNOB) = ZRNPP(JOBS,JNOB)/
!     S             (ZRRPP(JOBS,JNOB) + ZRNPP(JOBS,JNOB))*
!     S             ROBSAR(IPOSRR(JOBS,JNOB)+NCMVAR)+ZRRPP(JOBS,JNOB)
!                ELSE
!C S'il n'y a pas de RR totales dans le modele, 
!C la version modele de RR total est egale a l'observation RR total
!                 ZRRPP(JOBS,JNOB) = ROBSAR(IPOSRR(JOBS,JNOB)+NCMVAR)
!              ENDIF
!CCCCC
            ENDDO
          ENDDO
          CALL PPOBSN('SN',KSET,ZORO2,ZOROG,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZUPP,ZVPP,ZTPP,ZSNPP,ZTSPP)
        ENDIF
      ENDIF

!*          3.8   SURFACE TEMPERATURE (FOR SST)

      IF ( LCANARI .OR. LMFSCREEN ) THEN
        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
          CALL PPOBSAC('TS',KSET,ZORO2,ZOROG,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                 ZUPP,ZVPP,ZTPP,ZHPPL,ZTSPP)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       4.       COMPUTATION OF THE DEPARTURES (OBS-MODEL) AND COST
!                 ---------------------------------------------------

!*          4.0   OPTIONAL COMPUTATION OF THE MODEL ERRORS AT OBS POINTS
!                 (NOT IMPLEMENTED YET)

      IF ( LCANARI .OR. LMFSCREEN ) THEN
        IRDB = 0
        CALL CALVER(KSET,IPOSU,ZPUO,ICOUNTU,ZPRESF5,NCMFGE,IRDB)
        CALL CALVER(KSET,IPOSV,ZPVO,ICOUNTV,ZPRESF5,NCMFGE,IRDB)
        CALL CALVER(KSET,IPOSZ,ZPZO,ICOUNTZ,ZPRESF5,NCMFGE,IRDB)

        IF ( IOBSTYPE.EQ.NSYNOP ) THEN
          IRDB = 0
!           CALL CALVER(KSET,IPOSH,ZPHOH,ICOUNTH,ZPRESF5,NCMFGE,IRDB)
          CALL CALVER(KSET,IPOSH2,ZPHO2,ICOUNTH2,ZPRESF5,NCMFGE,IRDB)
          CALL CALVER(KSET,IPOSSN,ZPSNO,ICOUNTSN,ZPRESF5,NCMFGE,IRDB)
          CALL CALVER(KSET,IPOSRR,ZPRRO,ICOUNTRR,ZPRESF5,NCMFGE,IRDB)
          IRDB = 1
!           CALL CALVER(KSET,IPOSH,ZPHOL,ICOUNTH,ZPRESF5,NCMRBOE,IRDB)
        ENDIF

        IF ( IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU ) THEN
          IRDB = 0
          CALL CALVER(KSET,IPOST,ZPTO,ICOUNTT,ZPRESF5,NCMFGE,IRDB)
          CALL CALVER(KSET,IPOSTS,ZPTSO,ICOUNTTS,ZPRESF5,NCMFGE,IRDB)
        ENDIF

      ENDIF

!*          4.2   LOOP OVER OBSERVATIONS SET

      OBS_LOOP2: DO JOBS = 1,ILGSET

        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)

!*          4.2.1 FIND OUT CHECK PARAMETERS

        ICHU = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),IVARU   ,IAREA(JOBS)))
        ICHV = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),IVARV   ,IAREA(JOBS)))
        ICHZ = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR( 8),IAREA(JOBS)))
        ICHT = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR( 7),IAREA(JOBS)))
        ICHH = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR(10),IAREA(JOBS)))
        ICHP = INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR(16),IAREA(JOBS)))
        IF(LCANARI) THEN
          ICHSN = 0
          ICHRR = 0
          ICHP  = 0
        ENDIF

!*          4.2.2 FIND OUT IF THIS OBS SHOULD BE SUBJECTED TO VAR-QC
!*                VAR-QC DOES NOT START UNTIL NITER4D = NITERQC

        LLITERQC=NITER4D.GE.NITERQC .AND. NITERQC.LE.NITER
     &   .AND. .NOT.LOBSREF .AND. LVARQCG
        LLVARQCU = LVARQC(IVARU   ,IAUXENT) .AND. LLITERQC
        LLVARQCV = LVARQC(IVARV   ,IAUXENT) .AND. LLITERQC
        LLVARQCT = LVARQC(NVAR( 7),IAUXENT) .AND. LLITERQC
        LLVARQCH = LVARQC(NVAR(10),IAUXENT) .AND. LLITERQC
        LLVARQCZ = LVARQC(NVAR( 8),IAUXENT) .AND. LLITERQC
        LLVARQCP = LVARQC(NVAR(16),IAUXENT) .AND. LLITERQC

!*          4.3   CALCULATION OF THE DEPARTURES

        ICOUNT=0
        ISIMTY(JOBS)=NMDI

!*          4.3.1 10M U DEPARTURE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHU,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTU,IPOSU,
     &       IVARU,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPUO,ZPUO,
     &       ZUPP,ZUPP,ZPRESH5,ISIMTY)
          ENDIF
        ELSE
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT .OR.
     &     IOBSTYPE.EQ.NSCATT) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHU,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTU,IPOSU,
     &       IVARU,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPUO,ZPUO,
     &       ZU10M,ZU10M,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.2 10M V DEPARTURE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHV,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTV,IPOSV,
     &       IVARV,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPVO,ZPVO,
     &       ZVPP,ZVPP,ZPRESH5,ISIMTY)
          ENDIF
        ELSE
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &     IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT .OR.
     &     IOBSTYPE.EQ.NSCATT) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHV,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTV,IPOSV,
     &       IVARV,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPVO,ZPVO,
     &       ZV10M,ZV10M,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.3 2M T DEPARTURE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHT,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTT,IPOST,
     &       NVAR( 7),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPTO,ZPTO,
     &       ZTPP,ZTPP,ZPRESH5,ISIMTY)
          ENDIF
        ELSE
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU  .OR.
     &     IOBSTYPE.EQ.NTEMP) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHT,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTT,IPOST,
     &       NVAR( 7),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPTO,ZPTO,
     &       ZT2M,ZT2M,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.4 RH DEPARTURE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHH,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTH2,IPOSH2,
     &       NVAR(10),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPHO2,ZPHO2,
     &       ZHPP2,ZHPP2,ZPRESH5,ISIMTY)

            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHH,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTH,IPOSH,
     &       NVAR(10),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPHOH,ZPHOL,
     &       ZHPPH,ZHPPL,ZPRESH5,ISIMTY)
          ENDIF
        ELSE
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NTEMP) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHH,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTH2,IPOSH2,
     &       NVAR(10),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPHO2,ZPHO2,
     &       ZRH2M,ZRH2M,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.5 Z DEPARTURE

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU  .OR.
     &   IOBSTYPE.EQ.NPAOB) THEN
          CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &     ICHZ,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTZ,IPOSZ,
     &     NVAR( 8),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPZO,ZPZO,
     &     ZZPP,ZZPP,ZPRESH5,ISIMTY)
        ENDIF

!*          4.3.6 Ps DEPARTURE

        IF ( .NOT.LCANARI .AND. .NOT.LCANARI ) THEN
          IF(IOBSTYPE.EQ.NSYNOP.OR. IOBSTYPE.EQ.NDRIBU.OR.
     &     IOBSTYPE.EQ.NPAOB) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHP,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTP,IPOSP,
     &       NVAR(16),ZDEP,ZSTDEV,ZAQC,ZLQC,ZPPO,ZPPO,
     &       ZPPP,ZPPP,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.7 NEIGE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHRR,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTRR,IPOSRR,
     &       1,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPRRO,ZPRRO,
     &       ZRRPP,ZRRPP,ZPRESH5,ISIMTY)
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHSN,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTSN,IPOSSN,
     &       1,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPSNO,ZPSNO,
     &       ZSNPP,ZSNPP,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF

!*          4.3.8 TS DEPARTURE

        IF ( LCANARI .OR. LMFSCREEN ) THEN
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            CALL DEPART(NMXLEN,NMXNVO,NMXXENT*NMXNVO,
     &       ICHT,JOBS,KSET,LLVARIAT,ICOUNT,ICOUNTTS,IPOSTS,
     &       1,ZDEP,ZSTDEV,ZAQC,ZLQC,ZPTSO,ZPTSO,
     &       ZTSPP,ZTSPP,ZPRESH5,ISIMTY)
          ENDIF
        ENDIF
!*          4.3.9 SAVES THE ORIGINAL CMA FILE

        IF(.NOT.LCANARI .AND. IOBSTYPE.NE.NSCATT) THEN
          CALL TADJUST(JOBS,KSET,ZOROG(JOBS),-1)
        ENDIF

!*          4.4   AN OPTIONAL END OF THE FRENCH OI

        IF(LCANARI .OR. .NOT.LLFJO) CYCLE OBS_LOOP2

!*          4.5   ERROR CORRELATION MATRIX INVERTION (O-1)
!                 BUT THERE ISN'T ONE. JUST COPY DEPARTURES.

        ZOM1DEP(1:ICOUNT) = ZDEP(1:ICOUNT)

!*          4.6   COMPUTATION OF THE TERM O-1*(OBS-MODEL)
!                 (CLOUDS AND Q ARE DISREGARDED HERE)

        ISUBTY   = ISOBTY(JOBS)
        IAREAS   = IAREA(JOBS)
        IADDU    = 1
        IADDV    = IADDU + ICOUNTU(JOBS)
        IADDT    = IADDV + ICOUNTV(JOBS)
        IADDH    = IADDT + ICOUNTT(JOBS)
        IADDZ    = IADDH + ICOUNTH2(JOBS)
        IADDP    = IADDZ + ICOUNTZ (JOBS)
        LLVCORR  = .FALSE.

!*          4.6.1 WIND COMPONENTS
!*                U AND V ARE QUALITY CONTROLLED TOGETHER
!*                SO JO IS CALCULATED FOR BOTH IN ONE GO
!*                U- AND V- CONTRIBUTIONS TO JO CANNOT BE
!*                DISITINGUSHED IN THAT CASE   /Erik

        ICNTW = ICOUNTU(JOBS)+ICOUNTV(JOBS)
        IF(ICNTW.NE.0) THEN
          IF((LLVARQCU .AND. LLVARQCV) .OR.
     &     (IOBSTYPE.EQ.NSCATT .AND. .NOT.LQSCATT)) THEN
            ZVAL=0.
            ZCOUNT=0.
            I2ND=ICOUNTU(JOBS)
            CALL JOCOST(I2ND,IOBSTYPE,IABNOB,
     &       ZDEP(IADDU),ZOM1DEP(IADDU),ICOUNTU(JOBS),
     &       ZAQC(IADDU),ZLQC(IADDU),LLVARQCU,ZVAL,ZCOUNT,
     &       ZQCW(IADDU),ZOM1DEPQC(IADDU),LLVCORR,ZZ,1)
            PFJO(1,IAUXENT ,ISUBTY,IVARU,IAREAS)=
     &       PFJO(1,IAUXENT ,ISUBTY,IVARU,IAREAS) + ZVAL*0.5
            PFJO(1,IAUXENT ,ISUBTY,IVARV,IAREAS)=
     &       PFJO(1,IAUXENT ,ISUBTY,IVARV,IAREAS) + ZVAL*0.5
            PFJO(2,IAUXENT ,ISUBTY,IVARU,IAREAS)=
     &       PFJO(2,IAUXENT ,ISUBTY,IVARU,IAREAS) + ZCOUNT*0.5
            PFJO(2,IAUXENT ,ISUBTY,IVARV,IAREAS)=
     &       PFJO(2,IAUXENT ,ISUBTY,IVARV,IAREAS) + ZCOUNT*0.5
          ELSE
            CALL JOCOST(0,IOBSTYPE,IABNOB,
     &       ZDEP(IADDU),ZOM1DEP(IADDU),ICOUNTU(JOBS),
     &       ZAQC(IADDU),ZLQC(IADDU),LLVARQCU,
     &       PFJO(1,IAUXENT ,ISUBTY,IVARU   ,IAREAS),
     &       PFJO(2,IAUXENT ,ISUBTY,IVARU   ,IAREAS),
     &       ZQCW(IADDU),ZOM1DEPQC(IADDU),LLVCORR,ZZ,1)
            CALL JOCOST(0,IOBSTYPE,IABNOB,
     &       ZDEP(IADDV),ZOM1DEP(IADDV),ICOUNTV(JOBS),
     &       ZAQC(IADDV),ZLQC(IADDV),LLVARQCV,
     &       PFJO(1,IAUXENT ,ISUBTY,IVARV   ,IAREAS),
     &       PFJO(2,IAUXENT ,ISUBTY,IVARV   ,IAREAS),
     &       ZQCW(IADDV),ZOM1DEPQC(IADDV),LLVCORR,ZZ,1)
          ENDIF

!*          4.6.1b Save result of O-1 and QC in CMA for use in adjoint

          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCU
     &     ,JOBS,ICURPO,ICOUNTU,IPOSU
     &     ,ZOM1DEPQC(IADDU),ZQCW(IADDU))
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCV
     &     ,JOBS,ICURPO,ICOUNTV,IPOSV
     &     ,ZOM1DEPQC(IADDV),ZQCW(IADDV))

!*          4.6.1c Diagnostic print-out of VarQC

          IF(LLVARQCU)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICURPO,ICOUNTU,'U10'
     &     ,ZDEP(IADDU),ZOM1DEP(IADDU),ZOM1DEPQC(IADDU)
     &     ,ZSTDEV(IADDU),ZPUO,ZQCW(IADDU))
          IF(LLVARQCV)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICURPO,ICOUNTV,'V10'
     &     ,ZDEP(IADDV),ZOM1DEP(IADDV),ZOM1DEPQC(IADDV)
     &     ,ZSTDEV(IADDV),ZPVO,ZQCW(IADDV))
        ENDIF

!*          4.6.2a T

        ICNTO = ICOUNTT(JOBS)+ICOUNTH2(JOBS)+ICOUNTZ(JOBS)
        IF(ICOUNTT(JOBS).NE.0) THEN
          CALL JOCOST(0,IOBSTYPE,IABNOB,
     &     ZDEP(IADDT),ZOM1DEP(IADDT),ICOUNTT(JOBS),
     &     ZAQC(IADDT),ZLQC(IADDT),LLVARQCT,
     &     PFJO(1,IAUXENT ,ISUBTY,NVAR( 7),IAREAS),
     &     PFJO(2,IAUXENT ,ISUBTY,NVAR( 7),IAREAS),
     &     ZQCW(IADDT),ZOM1DEPQC(IADDT),LLVCORR,ZZ,1)
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCT
     &     ,JOBS,ICURPO,ICOUNTT,IPOST
     &     ,ZOM1DEPQC(IADDT),ZQCW(IADDT))
          IF(LLVARQCT)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICURPO,ICOUNTT,'T2 '
     &     ,ZDEP(IADDT),ZOM1DEP(IADDT),ZOM1DEPQC(IADDT)
     &     ,ZSTDEV(IADDT),ZPTO,ZQCW(IADDT))
        ENDIF

!*          4.6.2b RH

        IF(ICOUNTH2(JOBS).NE.0) THEN
          CALL JOCOST(0,IOBSTYPE,IABNOB,
     &     ZDEP(IADDH),ZOM1DEP(IADDH),ICOUNTH2(JOBS),
     &     ZAQC(IADDH),ZLQC(IADDH),LLVARQCH,
     &     PFJO(1,IAUXENT ,ISUBTY,NVAR(10),IAREAS),
     &     PFJO(2,IAUXENT ,ISUBTY,NVAR(10),IAREAS),
     &     ZQCW(IADDH),ZOM1DEPQC(IADDH),LLVCORR,ZZ,1)
          CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCH
     &     ,JOBS,ICURPO,ICOUNTH2,IPOSH2
     &     ,ZOM1DEPQC(IADDH),ZQCW(IADDH))
          IF(LLVARQCH)
     &     CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICURPO,ICOUNTH2,'RH2'
     &     ,ZDEP(IADDH),ZOM1DEP(IADDH),ZOM1DEPQC(IADDH)
     &     ,ZSTDEV(IADDH),ZPHO2,ZQCW(IADDH))
        ENDIF

!*          4.6.2c Z, DEFERRED IF LLTC (TIME CORRELATION)

        IF(ICOUNTZ(JOBS).NE.0) THEN
          LLTC=.FALSE.
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            IF(LTC) CALL PRETC(NMXLEN,NMXNVO,JOBS,IPOSZ,IABNOB
     &                        ,ZDEP(IADDZ),ICOUNTZ,LLTC)
          ENDIF
          IF(.NOT.LLTC) THEN
            CALL JOCOST(0,IOBSTYPE,IABNOB,
     &       ZDEP(IADDZ),ZOM1DEP(IADDZ),ICOUNTZ(JOBS),
     &       ZAQC(IADDZ),ZLQC(IADDZ),LLVARQCZ,
     &       PFJO(1,IAUXENT ,ISUBTY,NVAR( 8),IAREAS),
     &       PFJO(2,IAUXENT ,ISUBTY,NVAR( 8),IAREAS),
     &       ZQCW(IADDZ),ZOM1DEPQC(IADDZ),LLVCORR,ZZ,1)
            CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCZ
     &       ,JOBS,ICURPO,ICOUNTZ,IPOSZ
     &       ,ZOM1DEPQC(IADDZ),ZQCW(IADDZ))
            IF(LLVARQCZ)
     &       CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &       ,JOBS,ICURPO,ICOUNTZ,'ZS '
     &       ,ZDEP(IADDZ),ZOM1DEP(IADDZ),ZOM1DEPQC(IADDZ)
     &       ,ZSTDEV(IADDZ),ZPZO,ZQCW(IADDZ))
          ENDIF
        ENDIF

!*          4.6.3  Ps, DEFERRED IF LLTC (TIME CORRELATION)

        IF(ICOUNTP(JOBS) .NE.0) THEN
          LLTC=.FALSE.
          IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU) THEN
            IF(LTC) CALL PRETC(NMXLEN,NMXNVO,JOBS,IPOSP,IABNOB
     &                        ,ZDEP(IADDP),ICOUNTP,LLTC)
          ENDIF
          IF(.NOT.LLTC) THEN
            CALL JOCOST(0,IOBSTYPE,IABNOB,
     &       ZDEP(IADDP),ZOM1DEP(IADDP),ICOUNTP(JOBS),
     &       ZAQC(IADDP),ZLQC(IADDP),LLVARQCP,
     &       PFJO(1,IAUXENT,ISUBTY,NVAR(16),IAREAS),
     &       PFJO(2,IAUXENT,ISUBTY,NVAR(16),IAREAS),
     &       ZQCW(IADDP),ZOM1DEPQC(IADDP),LLVCORR,ZZ,1)
            CALL SETQCCMA(NMXLEN,NMXNVO,NMXXENT*NMXNVO,LLVARQCP
     &       ,JOBS,ICURPO,ICOUNTP,IPOSP
     &       ,ZOM1DEPQC(IADDP),ZQCW(IADDP))
            IF(LLVARQCP)
     &       CALL PRTQC(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &       ,JOBS,ICURPO,ICOUNTP,'PS '
     &       ,ZDEP(IADDP),ZOM1DEP(IADDP),ZOM1DEPQC(IADDP)
     &       ,ZSTDEV(IADDP),ZPPO,ZQCW(IADDP))
          ENDIF
        ENDIF

!*          4.7   FINISH THE COMPUTATION OF THE COST FUNCTION

        IF(ICOUNT.NE.ICNTW+ICNTO+ICOUNTP(JOBS)) THEN
          WRITE(NULOUT,'('' *** ERROR IN SURFACEO'')')
          WRITE(NULOUT,'(''     ICOUNT ='',I10)') ICOUNT
          WRITE(NULOUT,'(''     ICNTW  ='',I10)') ICNTW
          WRITE(NULOUT,'(''     ICNTO  ='',I10)') ICNTO
          WRITE(NULOUT,'(''     ICOUNTP  ='',I10)') ICOUNTP(JOBS)
        ENDIF

!*          4.9   CLOSE THE OBS. SET LOOP

      ENDDO OBS_LOOP2

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SURFACEO
