      SUBROUTINE SURFACAD(KSET,PFJO)
!****-------------------------------------------------------------------
!**** *SURFACAD* - OPERATOR ROUTINE FOR SURFACE OBSERVATIONS - ADJOINT.
!****
!**** D. VASILJEVIC *ECMWF*
!****
!***  PURPOSE : TREATS ONE SET OF SURFACE OBSERVATIONS, PERFORMING THE
!***  -------   FOLLOWING TASKS
!         1. PREPARE FOR INTERPOLATION IN VERTICAL
!         2. EXTRACT OBSERVED PRESSURES
!         6. FIND OUT GRAD. OF J0 WITH RESPECT TO POST-PROCESSED VALUES
!         7. CALCULATE CONTRIBUTION TO THE GRAD. WITH RESPECT TO MODEL
!            VARIABLES (ADJOINT OF THE POST-PROCESSING)
!         8. ADJOINT CALCULATION OF THE ITERPOLATION PREPARATION

!**   INTERFACE
!     ---------
!     *CALL* *SURFACAD(KSET,PFJO)*
!     WHERE KSET =NUMBER (NUMERO) OF THE OBS SET TO BE TREATED (INPUT)
!           PFJO =TABLE TO STORE THE COST FUNCTIONS OF ONE PARTICULAR
!                   TASK (INPUT/OUTPUT).

!        ALSO THE CONTENTS OF YOMMVO, YOMOBA, YOMOBSET ARE AN IMPLICIT
!     INPUTS. THE TABLES OF YOMMVO ARE ALSO USED TO STORE THE GRADS,
!     THEY ARE AN IMPLICIT OUTPUTS.

!        SURFACAD IS CALLED FROM TASKOB

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!        PREINT   - PREPARE INTERPOLATION
!        PREINTS  - PREPARE INTERPOLATION SURFACE VALUES
!        EXTPRES  - EXTRACT OBSERVED PRESSURES
!        EXTPRESS - EXTRACT OBSERVED PRESSURES (SURFACE OBS.)
!        EXHEIGHT - EXTRACT OBSERVED HEIGHT
!        GETDEP   - OBS. DEPARTURES
!        PPGRAD   - GRADIENT WITH RESPECT TO POST-PROCESSED VALUES
!        PPOBSAAD - ADJOINT OF PPOBSA
!        PPOBSAS  - SURFACE OBS PP
!        PPOBSASAD- ADJOINT OF PPOBSAS
!        PPOBSAZA - ADJOINT OF PPOBSAZ
!        PREINTSAD- ADJOINT OF PREINTS
!        PREINTAD - ADJOINT OF PREINT

!**   MODIFICATIONS
!     -------------

!     MIKE FISHER 4/01/95 : Split Adjoint from Direct routine
!     HEIKKI JARVINEN 15/09/95 : NEW CMA- FILE FORMAT
!     ERIK ANDERSSON  11/12/95 : Introducing VarQC
!     ERIK ANDERSSON  12/12/95 : Remove St.lables, Indent
!     ERIK ANDERSSON  01/02/96 : Incorporating Scat in SURFACEO
!     L. ISAKSEN      20/02/96 : NFLEV --> NFLEVG
!     Mike Fisher     96/03/26 - Code for the case LQSCATT=.TRUE.
!     ERIK ANDERSSON  15/10/96 : Pass ICOUNTx() to PPOBSAS

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NMXLEN
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCMA   , ONLY : NMXNVO   ,NMXVAR   ,NMXOTP
      USE YOMCST   , ONLY : R
      USE YOMANCS  , ONLY : NMDI
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMBFL   ,NCMBRIL  ,NCMOCH   ,NARETBP  ,
     &            NARETOC
      USE YOMCMBDY , ONLY : NCMVAR   ,NCMIFC1
      USE YOMMVO   , ONLY : GOMU     ,GOMV     ,GOMT     ,GOMQ     ,
     &            GOMCLW   ,GOMCC    ,GOSP     ,GSCU     ,GSCV     ,
     &            GSCT     ,GSCQ     ,GSCPS    ,GSCTS
      USE YOMOBS   , ONLY : LSCASUR
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOSJO , ONLY : NVAR     ,LQSCATT
      USE YOMCOCTP , ONLY : NSYNOP   ,NDRIBU   ,NTEMP    ,NPILOT   ,
     &            NPAOB    ,NSCATT
      USE YOMEROB  , ONLY : NMXXENT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMVAR   , ONLY : NSIM4D   ,NUPTRA
      USE YOMVNMB  , ONLY : NVNUMB

      IMPLICIT LOGICAL(L)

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
!   ZTSTAR5 :   SURFACE TEMPERATURE (SEE CTSTAR)
!   ZT05    :   SURFACE TEMPERATURE (SEE CTSTAR)
!   ZTS5    :   SURFACE TEMPERATURE (SEE SURBOUND)
!   ZWSF5   :   SOIL WETNESS
!   ZVEGF5  :   VEGETATION
!   ZWLF5   :   SKIN RESERVOIR
!   ZSN5    :   SNOW DEPTH
!   ZSLMF5  :   SEA/LAND MASK
!   ZZ0F5   :   ROUGHNESS LENGTH

      REAL
     & ZPRESH5 (NMXLEN,0:NFLEVG    ),ZPRESF5 (NMXLEN,  NFLEVG    )
     & ,ZGEOPH5 (NMXLEN,0:NFLEVG    ),ZGEOPF5 (NMXLEN,  NFLEVG    )
     & ,ZPXP5   (NMXLEN,0:NFLEVG,NPPM),ZPXPD5  (NMXLEN,0:NFLEVG,NPPM)
     & ,ZPXZ5   (NMXLEN,0:NFLEVG,NPPM),ZPXZD5  (NMXLEN,0:NFLEVG,NPPM)
     & ,ZALPH5  (NMXLEN,  NFLEVG    ),ZLNPR5  (NMXLEN,  NFLEVG    )
     & ,ZDELP5  (NMXLEN,  NFLEVG    ),ZRDELP5 (NMXLEN,  NFLEVG    )
     & ,ZRTGR5  (NMXLEN,  NFLEVG    ),ZOROG   (NMXLEN             )
     & ,ZRPRE5  (NMXLEN,  NFLEVG    ),ZRPP5   (NMXLEN,  NFLEVG    )
     & ,ZT05    (NMXLEN             ),ZTSTAR5 (NMXLEN             )
     & ,ZTS5    (NMXLEN             ),ZSLM5   (NMXLEN             )
     & ,ZWS5    (NMXLEN             ),ZVEG5   (NMXLEN             )
     & ,ZWL5    (NMXLEN             ),ZSN5    (NMXLEN             )
     & ,ZZ05    (NMXLEN             ),ZRH25   (NMXLEN,NFLEVG      )

!   ZWSSCAT :   Obs scat wind speed
!   ZZ0SCAT :   Z0 computed from obs scat wind speed
      REAL ZZ0SCAT(NMXLEN),ZWSSCAT(NMXLEN)

!   ZPRESH  :   INCREMENT OR GRAD. WITH RESPECT TO ZPRESH5
!   ZPRESF  :   .................................. ZPRESF5
!   ZGEOPH  :   .................................. ZGEOPH5
!   ZGEOPF  :   .................................. ZGEOPF5
!   ZPXP    :   .................................. ZPXP5
!   ZPXPD   :   .................................. ZPXPD5
!   ZPXZ    :   .................................. ZPXZ5
!   ZPXZD   :   .................................. ZPXZD5
!   ZALPH   :   .................................. ZALPH5
!   ZLNPR   :   .................................. ZLNPR5
!   ZDELP   :   .................................. ZDELP5
!   ZRDELP  :   .................................. ZRDELP
!   ZRTGR   :   .................................. ZRTGR
!   ZRPRE   :   .................................. ZRPRE5
!   ZRPP    :   .................................. ZRPP5
!   ZTSTAR  :   .................................. ZTSTAR5
!   ZT0     :   .................................. ZT05
!   ZWS     :   .................................. ZWS5
!   ZTS     :   .................................. ZTS5
!   ZVEG    :   .................................. ZVEG5
!   ZWL     :   .................................. ZWL5
!   ZSN     :   .................................. ZSN5
!   ZZ0     :   .................................. ZZ05

      REAL
     & ZPRESH  (NMXLEN,0:NFLEVG    ),ZPRESF  (NMXLEN,  NFLEVG    )
     & ,ZGEOPH  (NMXLEN,0:NFLEVG    ),ZGEOPF  (NMXLEN,  NFLEVG    )
     & ,ZPXP    (NMXLEN,0:NFLEVG,NPPM),ZPXPD   (NMXLEN,0:NFLEVG,NPPM)
     & ,ZPXZ    (NMXLEN,0:NFLEVG,NPPM),ZPXZD   (NMXLEN,0:NFLEVG,NPPM)
     & ,ZALPH   (NMXLEN,  NFLEVG    ),ZLNPR   (NMXLEN,  NFLEVG    )
     & ,ZDELP   (NMXLEN,  NFLEVG    ),ZRDELP  (NMXLEN,  NFLEVG    )
     & ,ZRTGR   (NMXLEN,  NFLEVG    ),ZRPP    (NMXLEN,  NFLEVG    )
     & ,ZRPRE   (NMXLEN,  NFLEVG    ),ZT0     (NMXLEN             )
     & ,ZTSTAR  (NMXLEN             ),ZTS     (NMXLEN             )
     & ,ZWS     (NMXLEN             ),ZZ0     (NMXLEN             )
     & ,ZVEG    (NMXLEN             ),ZWL     (NMXLEN             )
     & ,ZSN     (NMXLEN             )

!   ZUF5   :   MODEL U AT OBS POINTS OF AN OBS. SET KSET
!   ZVF5   :   MODEL V .................................
!   ZTF5   :   MODEL T .............................
!   ZQF5   :   MODEL Q..............................

      REAL
     & ZUF5  (NMXLEN,0:NFLEVG),ZVF5  (NMXLEN,0:NFLEVG)
     & ,ZTF5  (NMXLEN,0:NFLEVG),ZQF5  (NMXLEN,0:NFLEVG)

!   ZUF    :   GRAD. WITH RESPECT TO ZUF5
!   ZVF    :   ..................... ZVF5
!   ZTF    :   ..................... ZTF5
!   ZQF    :   ..................... ZQF5

      REAL
     & ZUF   (NMXLEN,  NFLEVG),ZVF   (NMXLEN,  NFLEVG)
     & ,ZTF   (NMXLEN,  NFLEVG),ZQF   (NMXLEN,  NFLEVG)
     & ,ZCLWF (NMXLEN,  NFLEVG),ZCCF  (NMXLEN,  NFLEVG)

!   ZCPTGZ5 :   STATIC ENERGY
!   ZCP5    :   Cp
!   ZRF5    :   R
!   ZKAP5   :
!   ZWET5   :   WETNESS
!   ZQS5    :   SATURATION HUMIDITY
!   ZCPTS5  :   STATIC ENERGY AT THE SURFACE
!   ZAPHI5  :   GEOPOTENTIAL
!   ZRI5    :   RICHARDSON'S NO.
!   ZBN5    :   STABILITY FUNCTION (NEUTRAL CASE)
!   ZBM5    :   DRAG COEFFICENT FOR MOMENTUM
!   ZBH5    :   DRAG COEFFICENT FOR HEAT
!   ZQN5    :   ZQF5 WITHOUT NEGATIVE VALUES

      REAL
     & ZCPTGZ5  (NMXLEN)
     & ,ZCP5     (NMXLEN,NFLEVG ),ZRF5     (NMXLEN,NFLEVG )
     & ,ZKAP5    (NMXLEN,NFLEVG )
     & ,ZWET5    (NMXLEN)        ,ZQS5     (NMXLEN        )
     & ,ZCPTS5   (NMXLEN        ),ZAPHI5   (NMXLEN,NFLEVG )
     & ,ZES5     (NMXLEN,2      ),ZRI5     (NMXLEN        )
     & ,ZBN5     (NMXLEN        ),ZBM5     (NMXLEN        )
     & ,ZBH5     (NMXLEN        ),ZQN5     (NMXLEN,0:NFLEVG)

!   ZCPTGZ  :  GRADIENT RESPECT TO ZCPTGZ5...
!   ZCPTS   :      "            TO ZCPTS....
!   ZAPHI   :      "            TO ZAPHI5
!   ZBN     :      "            TO ZBN5
!   ZBM     :      "            TO ZBM5
!   ZBH     :      "            TO ZBH5
!   ZQN     :      "            TO ZQN5
!   ZCP     :      "            TO ZCP5
!   ZRF     :      "            TO ZRF5
!   ZKAP    :                   TO ZKAP5

      REAL
     & ZCPTGZ  (NMXLEN)
     & ,ZCP     (NMXLEN,NFLEVG ),ZRF     (NMXLEN,NFLEVG )
     & ,ZKAP    (NMXLEN,NFLEVG )
     & ,ZCPTS   (NMXLEN        ),ZAPHI   (NMXLEN,NFLEVG )
     & ,ZBN     (NMXLEN        ),ZBM     (NMXLEN        )
     & ,ZBH     (NMXLEN        ),ZQN     (NMXLEN,NFLEVG)


!   ZU10M  :   U10 POST-PROCESSED - ALSO USED TO STORE (OVERWRITE) GRAD.
!   ZV10M  :   V10 ...................................................
!   ZT2M   :   T .....................................................
!   ZRH2M  :   RH AT 2M...............................................
!   ZZPP   :   Z .....................................................
!   ZPPP   :   P .....................................................
!   ZBID   :   DUMMY  (Not Used)......................................

      REAL
     & ZZPP  (NMXLEN,NMXNVO )
     & ,ZPPP  (NMXLEN,NMXNVO ),ZBID  (NMXLEN,NMXNVO )
     & ,ZU10M (NMXLEN,NMXNVO ),ZRH2M (NMXLEN,NMXNVO )
     & ,ZV10M (NMXLEN,NMXNVO ),ZT2M  (NMXLEN,NMXNVO )

!   ZPUO   :  U OBSERVED PRESSURE LEVELS
!   ZPVO   :  V ........................
!   ZPTO   :  T.........................
!   ZPHO2  :  RH 2M.....................
!   ZPZO   :  Z ........................
!   ZPPO   :  P ........................


      REAL
     & ZPUO  (NMXLEN,NMXNVO ),ZPVO  (NMXLEN,NMXNVO )
     & ,ZPTO  (NMXLEN,NMXNVO ),ZPZO  (NMXLEN,NMXNVO )
     & ,ZPPO  (NMXLEN,NMXNVO )
     & ,ZPHO2 (NMXLEN,NMXNVO )

!   IPOSU  :  LOCATION OF A GIVEN U IN THE ARRAY R(M)OBSAR
!   IPOSV  :  ................... V ......................
!   IPOST  :  ................... T ......................
!   IPOSH2 :  ................... RH 2M...................
!   IPOSZ  :  ................... Z ......................
!   IPOSP  :  ................... P ......................

      INTEGER
     & IPOSU  (NMXLEN,NMXNVO ),IPOSV  (NMXLEN,NMXNVO )
     & ,IPOST  (NMXLEN,NMXNVO )
     & ,IPOSH2 (NMXLEN,NMXNVO ),IPOSZ  (NMXLEN,NMXNVO )
     & ,IPOSP  (NMXLEN,NMXNVO )

!   ICOUNTU :  NUMBER OF U'S TO TREAT IN A GIVEN SET
!   ICOUNTV :  ......... V'S .......................
!   ICOUNTT :  ......... T'S .......................
!   ICOUNTH2:  ......... RH'S 2M....................
!   ICOUNTZ :  ......... Z'S .......................
!   ICOUNTP :  ......... P'S .......................

      INTEGER
     & ICOUNTU (NMXLEN),ICOUNTV (NMXLEN),ICOUNTT (NMXLEN)
     & ,ICOUNTZ (NMXLEN),ICOUNTP (NMXLEN)
     & ,ICOUNTH2(NMXLEN)

!   ISOBTY  :  SUB OBSERVATION TYPE (SEE DOC)
!   ISIMTY  :  ==> SIMULATION OBSERVATION TYPE,
!              0 =ANY OBSERVATION SIMULATION, BUT
!              1 =DOPPLER WIND LIDAR OBSERVATION SIMULATION
!   IAREA   :  GEOGRAFICAL LOCATION OF THE OBSERVATIONS (SEE DOC)

      INTEGER
     & ISOBTY(NMXLEN),ISIMTY(NMXLEN),IAREA(NMXLEN)

!   ZDEP    : CONTAINS (OBS-MODEL) FOR A GIVEN OBSERVATION
!   ZSTDEV  : OBSERVATION ERROR STANDARD DEVIATION FOR A GIVEN OBS.

      REAL
     & ZDEP  (NMXXENT*NMXNVO),ZSTDEV(NMXXENT*NMXNVO)
     & ,ZOM1DEPQC(NMXXENT*NMXNVO)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------
!*    1.       COMPUTATIONS OF AUX. ARRAYS
!              ---------------------------
      IOBSTYPE=MTYPOB(KSET)
      IF(IOBSTYPE.EQ.NTEMP .OR. IOBSTYPE.EQ.NPILOT) THEN
        IAUXENT=NSYNOP
      ELSE
        IAUXENT=IOBSTYPE
      ENDIF

!*          1.0   TEMPORARY PRESET

!*          1.0.1 CHOICES (ECMWF USE):
!                 1. BETWEEN Tstar AND Ts FOR HEIGHT/PRESSURE
!                 2. HALF/FULL LEVEL USE FOR Ps (ISLCT=1/2)
!                 3. LINEAR/PHYSICAL EXTRAPOLATION BELOW MODEL'S SURFACE

      CLTSUR ='TSTAR'
      LLEXTLI=.FALSE.
      ISLCT  =1
      IF(NSIM4D.EQ.0.AND.KSET.EQ.1) THEN
        WRITE(NULOUT,'('' *** SURFACAD:'')')
        WRITE(NULOUT,'(''     TEMPERATURE USED FOR'',
     &                 '' Z/Ps EXTRAPOLATION: '',A)') CLTSUR
        IF(ISLCT.EQ.1) THEN
          WRITE(NULOUT,'('' HALF LEVELS ARE IN USE'')')
        ELSE
          WRITE(NULOUT,'('' FULL LEVELS ARE IN USE'')')
        ENDIF
        IF(LLEXTLI) THEN
          WRITE(NULOUT,'('' LINEAR EXTRAPOLATION OF'',
     &                   '' P BELOW MODEL SURFACE'')')
        ELSE
          WRITE(NULOUT,'('' PHYSICAL EXTRAPOLATION OF'',
     &                   '' P BELOW MODEL SURFACE'')')
        ENDIF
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

      CALL PREINTS(KSET,
     &             ZPRESH5,ZPRESF5,
     &             ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,
     &             ZTS5,
     &             ZCP5,ZRF5,ZKAP5,
     &             ZWS5,ZVEG5,ZWL5,
     &             ZSN5,ZSLM5,ZZ05,
     &             ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,
     &             ZRI5,ZBN5,ZBM5,ZBH5,
     &             ZLNPR5,ZALPH5)

!     ------------------------------------------------------------------
!*    2.       POST-PROCESSING PREPARATION
!              ---------------------------
!*          2.0   PRESET VARIOUS COUNTERS AND ARRAYS

      DO J01=1,NMXLEN
        ICOUNTU (J01)=0
        ICOUNTV (J01)=0
        ICOUNTZ (J01)=0
        ICOUNTP (J01)=0
        ICOUNTH2(J01)=0
        ICOUNTT (J01)=0
      ENDDO

      DO J02=1,NMXNVO
        DO J01=1,NMXLEN
          ZPUO  (J01,J02)=50000.
          ZPVO  (J01,J02)=50000.
          ZPZO  (J01,J02)=50000.
          ZPPO  (J01,J02)=50000.
          ZPHO2 (J01,J02)=50000.
          ZPTO  (J01,J02)=50000.
        ENDDO
      ENDDO

!*          2.1   LOOP OVER OBSERVATIONS

      OBS_LOOP1: DO JOBS=1,MLNSET(KSET)

!*          2.2   FIND OUT OBSERVATION POINTER

        IABNOB  = MABNOB(JOBS,KSET)
        ICURPO  = MOBPNT(IABNOB)
        ICMBFL  = INTREA(ROBSAR(ICURPO+NCMBFL))
        ICMBRIL = INTREA(ROBSAR(ICURPO+NCMBRIL))

!*          2.3   FIND OUT OBSERVATION AREA

        IF(.NOT.LECMWF) THEN
          IAREA(JOBS)=1
        ELSE
          ICMOCH=INTREA(ROBSAR(ICURPO+NCMOCH))
          IAREA(JOBS)= IBITS(ICMOCH,NARETBP,NARETOC)
        ENDIF

!*          2.3.1 CHECK MODEL HEIGHT AGAINST OBS. HEIGHT

        IF(IOBSTYPE.NE.NSCATT) THEN
          CALL TADJUST(JOBS,KSET,ZOROG(JOBS),1)
        ENDIF

!*          2.4   FIND OUT SUB-OBSERVATION TYPE FOR EACH OBSERVATION
!                 IF LAND SYNOP     ---> ISOBTY=1
!                 IF SHIP           ---> ISOBTY=2
!                 NOT IMPLEMENTED YET :  ISOBTY=1 FOR THE MOMENT
        ISOBTY(JOBS)=1

!*          2.5   EXTRACT OBSERVED PRESSURES

!*          2.5.0 FIND CHECK PARAMETERS

        IF(IOBSTYPE.EQ.NSCATT) THEN
          IVARU=NVAR(20)
          IVARV=NVAR(20)
        ELSE
          IVARU=NVAR( 1)
          IVARV=NVAR( 2)
        ENDIF
        ICHU=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),IVARU   ,IAREA(JOBS)))
        ICHV=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),IVARV   ,IAREA(JOBS)))
        ICHZ=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR( 8),IAREA(JOBS)))
        ICHT=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR( 7),IAREA(JOBS)))
        ICHH=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR(10),IAREA(JOBS)))
        ICHP=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR(16),IAREA(JOBS)))
        IF(ICHU.NE.ICHV) THEN
          WRITE(NULOUT,'('' *** ERROR IN SURFACAD/EXTPRESS;'',
     &     '' U/V EXTRACTION NOT THE SAME'')')
          CALL ENDRUN
        ENDIF

!*          2.5.1 10M U COMPONENT PRESSURES

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU  .OR.
     &   IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT) THEN
          IF(ICHU.NE.-1) THEN
            CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(56),ICOUNTU
     &       ,IPOSU,ZPUO,ZOROG(JOBS),ZSLM5(JOBS))
            CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(57),ICOUNTV
     &       ,IPOSV,ZPVO,ZOROG(JOBS),ZSLM5(JOBS))
          ENDIF
        ELSEIF(IOBSTYPE.EQ.NSCATT) THEN
          IF(ICHU.NE.-1) THEN
            CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(62),ICOUNTU
     &       ,IPOSU,ZPUO,ZOROG(JOBS),ZSLM5(JOBS))
            CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(61),ICOUNTV
     &       ,IPOSV,ZPVO,ZOROG(JOBS),ZSLM5(JOBS))

!*          2.5.2 IF LQSCATT THEN CHOOSE WHICH WIND TO USE

            IF (LQSCATT .AND. ICOUNTU(JOBS).EQ.2 .AND.
     &       ICOUNTV(JOBS).EQ.2) THEN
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

!*          2.5.3 GEOPOTENTIAL

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU  .OR.
     &   IOBSTYPE.EQ.NPAOB) THEN
          IF(ICHZ.NE.-1) THEN
            CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(3),ICOUNTZ
     &       ,IPOSZ,ZPZO,ZOROG(JOBS),ZSLM5(JOBS))
          ENDIF
        ENDIF

!*          2.5.4 Ps AND MSLP

        IF(IOBSTYPE.EQ.NSYNOP .OR.
     &   IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NPAOB      ) THEN
          IF(ICHP.NE.-1) THEN
            CALL EXHEIGHT(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(47),ICOUNTP
     &       ,IPOSP,ZPPO,ZOROG(JOBS))
          ENDIF
        ENDIF

!*          2.5.5 REL. HUMIDITY

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NTEMP ) THEN
          IF(ICHH.NE.-1) THEN
            CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(7),ICOUNTH2
     &       ,IPOSH2,ZPHO2,ZOROG(JOBS),ZSLM5(JOBS))
          ENDIF
        ENDIF

!*          2.5.6 2M TEMPERATURE

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NTEMP ) THEN
          IF(ICHT.NE.-1) THEN
            CALL EXTPRESS(NMXLEN,NMXNVO,JOBS,KSET,NVNUMB(10),ICOUNTT
     &       ,IPOST,ZPTO,ZOROG(JOBS),ZSLM5(JOBS))
          ENDIF
        ENDIF
!*          2.6   CLOSE THE LOOP OVER OBSERVATIONS

      ENDDO OBS_LOOP1

!*          3.1   SCAT WINDS

      IF(IOBSTYPE.EQ.NSCATT .AND. .NOT.LSCASUR) THEN
        CLUV='AUV'
        DO JOBS=1,MLNSET(KSET)
          IF (LQSCATT .AND. ICOUNTU(JOBS).EQ.1 .AND.
     &     ICOUNTV(JOBS).EQ.1) THEN
            ZWSSCAT(JOBS)=SQRT( ROBSAR(IPOSU(JOBS,1)+NCMVAR)**2
     &                         +ROBSAR(IPOSV(JOBS,1)+NCMVAR)**2)
          ELSEIF(ICOUNTU(JOBS).EQ.2 .AND. ICOUNTV(JOBS).EQ.2) THEN
            ZWSSCAT(JOBS)=(SQRT( ROBSAR(IPOSU(JOBS,1)+NCMVAR)**2
     &                          +ROBSAR(IPOSV(JOBS,1)+NCMVAR)**2)
     &                    +SQRT( ROBSAR(IPOSU(JOBS,2)+NCMVAR)**2
     &                          +ROBSAR(IPOSV(JOBS,2)+NCMVAR)**2))/2.
          ELSE
            ZWSSCAT(JOBS)=0.
          ENDIF
        ENDDO
        CALL Z0SIMPLE(MLNSET(KSET),ZWSSCAT,ZZ0SCAT)
      ELSE
        CLUV='U10'
      ENDIF

!*          3.4   REL. HUMIDITY

      IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NTEMP  ) THEN
        CALL PPOBSAS('H2',KSET,ICOUNTH2,ZZ0SCAT,
     &               ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &               ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,
     &               ZRI5,ZBN5,ZBM5,ZBH5,
     &               ZRH2M,ZU10M,ZV10M,ZT2M)
      ENDIF
      DO JLEV = 1,NFLEVG-1
        JL = NFLEVG-JLEV+1
        DO JOBS = 1,MLNSET(KSET)
          ZRH25(JOBS,JL) = ZRH2M(JOBS,JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------
!*       4.       GET THE DEPARTURES (OBS-MODEL), COMPUTE THE 
!*                GRADIENTS WITH RESPECT TO THE POST-PROCESSED
!*                QUANTITIES
!                 --------------------------------------------

!*          4.2   LOOP OVER OBSERVATIONS SET

      OBS_LOOP2: DO JOBS=1,MLNSET(KSET)

!*          4.2.1 FIND OUT CHECK PARAMETERS

        ICHU=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),IVARU   ,IAREA(JOBS)))
        ICHV=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),IVARV   ,IAREA(JOBS)))
        ICHZ=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR( 8),IAREA(JOBS)))
        ICHT=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR( 7),IAREA(JOBS)))
        ICHH=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR(10),IAREA(JOBS)))
        ICHP=INT(PFJO(2,IAUXENT,ISOBTY(JOBS),NVAR(16),IAREA(JOBS)))

!*          4.3   PICK UP THE DEPARTURES, FROM CMA

        ICOUNT=0
        ISIMTY(JOBS)=NMDI

!*          4.3.1 10M U DEPARTURE

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT .OR.
     &   IOBSTYPE.EQ.NSCATT) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHU,JOBS,KSET,ICOUNT,ICOUNTU,IPOSU
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPUO)
        ENDIF

!*          4.3.2 10M V DEPARTURE

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT .OR.
     &   IOBSTYPE.EQ.NSCATT) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHV,JOBS,KSET,ICOUNT,ICOUNTV,IPOSV
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPVO)
        ENDIF

!*          4.3.3 2M T DEPARTURE

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU  .OR.
     &   IOBSTYPE.EQ.NTEMP ) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHT,JOBS,KSET,ICOUNT,ICOUNTT,IPOST
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPTO)
        ENDIF

!*          4.3.4 RH DEPARTURE

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NTEMP ) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHH,JOBS,KSET,ICOUNT,ICOUNTH2,IPOSH2
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPHO2)
        ENDIF

!*          4.3.5 Z DEPARTURE

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU  .OR.
     &   IOBSTYPE.EQ.NPAOB) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHZ,JOBS,KSET,ICOUNT,ICOUNTZ,IPOSZ
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPZO)
        ENDIF

!*          4.3.6 Ps DEPARTURE

        IF(IOBSTYPE.EQ.NSYNOP.OR.
     &   IOBSTYPE.EQ.NDRIBU.OR.
     &   IOBSTYPE.EQ.NPAOB    ) THEN
          CALL GETDEP(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,ICHP,JOBS,KSET,ICOUNT,ICOUNTP,IPOSP
     &     ,ZDEP,ZOM1DEPQC,ZSTDEV,ZPPO)
        ENDIF

!*          4.3.9 SAVES THE ORIGINAL CMA FILE

        IF(IOBSTYPE.NE.NSCATT) THEN
          CALL TADJUST(JOBS,KSET,ZOROG(JOBS),-1)
        ENDIF

!*          4.8   COMPUTATION OF THE GRADIENTS, USING Z.PP ARRAYS TO
!*                STORE THE VALUES OVERWRITING THE DIRECT POST-
!*                PROCESSING VALUES
        ILOCPN=0

!*          4.8.1 ZERO THE GRADIENT ARRAYS

        DO JJJ=1,NMXNVO
          ZU10M(JOBS,JJJ)=0.
          ZV10M(JOBS,JJJ)=0.
          ZT2M (JOBS,JJJ)=0.
          ZRH2M(JOBS,JJJ)=0.
          ZZPP (JOBS,JJJ)=0.
          ZPPP (JOBS,JJJ)=0.
        ENDDO

!*          4.8.2 10M U AND 10M V CONTRIBUTIONS
!          Note that PPGRADSCA does not vectorize at present.
!          However, it is not very costly anyway.

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT .OR.
     &   IOBSTYPE.EQ.NSCATT) THEN
          IF(IOBSTYPE.EQ.NSCATT .AND. .NOT.LQSCATT) THEN
            I2ND=ILOCPN + ICOUNTU(JOBS)
            CALL PPGRADSCA(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &       ,I2ND,JOBS,ICOUNTU,ILOCPN,ZU10M,ZV10M
     &       ,ZDEP,ZOM1DEPQC,ZSTDEV)
            ILOCPN = ILOCPN + ICOUNTU(JOBS) + ICOUNTV(JOBS)
          ELSE
            CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &       ,JOBS,ICOUNTU,ILOCPN,ZU10M,ZOM1DEPQC,ZSTDEV)
            ILOCPN = ILOCPN + ICOUNTU(JOBS)
            CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &       ,JOBS,ICOUNTV,ILOCPN,ZV10M,ZOM1DEPQC,ZSTDEV)
            ILOCPN = ILOCPN + ICOUNTV(JOBS)
          ENDIF
        ENDIF

!*          4.8.4 2M T CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NTEMP ) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTT,ILOCPN,ZT2M,ZOM1DEPQC,ZSTDEV)
          ILOCPN = ILOCPN + ICOUNTT(JOBS)
        ENDIF

!*          4.8.5 2M RH CONTRIBUTIONS -

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NTEMP ) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTH2,ILOCPN,ZRH2M,ZOM1DEPQC,ZSTDEV)
          ILOCPN = ILOCPN + ICOUNTH2(JOBS)
        ENDIF

!*          4.8.6 Z CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NPAOB) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTZ,ILOCPN,ZZPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN = ILOCPN + ICOUNTZ(JOBS)
        ENDIF

!*          4.8.7 Ps CONTRIBUTIONS

        IF(IOBSTYPE.EQ.NSYNOP.OR.
     &   IOBSTYPE.EQ.NDRIBU.OR.
     &   IOBSTYPE.EQ.NPAOB     ) THEN
          CALL PPGRAD(NMXLEN,NMXNVO,NMXXENT*NMXNVO
     &     ,JOBS,ICOUNTP,ILOCPN,ZPPP,ZOM1DEPQC,ZSTDEV)
          ILOCPN = ILOCPN + ICOUNTP(JOBS)
        ENDIF

!*          4.9   CLOSE THE OBS. SET LOOP

      ENDDO OBS_LOOP2
!     ------------------------------------------------------------------
!*       5.       ADJOINT OF THE SECTION 3 (POST-PROCESSING), USING
!                 -------------------------------------------------
!*                THE ADJOINT PP ROUTINES TO COMPUTE THE GRADIENT
!                 -----------------------------------------------

!*          5.1   INITIALISE THE ACCUMULATION GRAD TABLES TO 0.

      DO JOBS=1,NMXLEN
        ZPRESH(JOBS,0)=0.
        ZGEOPH(JOBS,0)=0.
        ZTSTAR(JOBS)=0.
        ZBN   (JOBS)=0.
        ZBH   (JOBS)=0.
        ZBM   (JOBS)=0.
        ZT0   (JOBS)=0.
        ZTS   (JOBS)=0.
        ZCPTGZ(JOBS)=0.
        ZCPTS (JOBS)=0.
        ZWS   (JOBS)=0.
        ZVEG  (JOBS)=0.
        ZWL   (JOBS)=0.
        ZSN   (JOBS)=0.
        ZZ0   (JOBS)=0.
      ENDDO

      DO JLEV=1,NFLEVG
        DO JOBS=1,NMXLEN
          ZUF     (JOBS,JLEV)=0.
          ZVF     (JOBS,JLEV)=0.
          ZTF     (JOBS,JLEV)=0.
          ZQF     (JOBS,JLEV)=0.
          ZQN     (JOBS,JLEV)=0.
          ZCLWF   (JOBS,JLEV)=0.
          ZCCF    (JOBS,JLEV)=0.
          ZAPHI   (JOBS,JLEV)=0.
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

!*          5.3   2M RH CONTRIBUTION

      IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NTEMP) THEN
        CALL PPOBSASAD('H2',KSET,ZZ0SCAT,
     &                 ZPRESH,ZPRESF,ZUF,ZVF,ZTF,ZQN,
     &                 ZCPTGZ,ZCPTS,ZAPHI,ZBN,ZBH,ZBM,
     &                 ZU10M,ZV10M,ZT2M,ZRH2M,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &                 ZAPHI5,ZCPTGZ5,ZCPTS5,ZRH25,ZES5,
     &                 ZRI5,ZBN5,ZBH5,ZBM5)
      ENDIF

!*          5.4   2M T CONTRIBUTION

      IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NTEMP) THEN
        CALL PPOBSASAD('T2',KSET,ZZ0SCAT,
     &                 ZPRESH,ZPRESF,ZUF,ZVF,ZTF,ZQN,
     &                 ZCPTGZ,ZCPTS,ZAPHI,ZBN,ZBH,ZBM,
     &                 ZU10M,ZV10M,ZT2M,ZRH2M,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &                 ZAPHI5,ZCPTGZ5,ZCPTS5,ZRH25,ZES5,
     &                 ZRI5,ZBN5,ZBH5,ZBM5)
      ENDIF

!*          5.6   10M U CONTRIBUTION

      IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NTEMP  .OR. IOBSTYPE.EQ.NPILOT .OR.
     &   IOBSTYPE.EQ.NSCATT) THEN
        CALL PPOBSASAD(CLUV,KSET,ZZ0SCAT,
     &                 ZPRESH,ZPRESF,ZUF,ZVF,ZTF,ZQN,
     &                 ZCPTGZ,ZCPTS,ZAPHI,ZBN,ZBH,ZBM,
     &                 ZU10M,ZV10M,ZT2M,ZRH2M,
     &                 ZPRESH5,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,
     &                 ZAPHI5,ZCPTGZ5,ZCPTS5,ZRH25,ZES5,
     &                 ZRI5,ZBN5,ZBH5,ZBM5)
      ENDIF

!*          5.7   Z CONTRIBUTION

      IF(IOBSTYPE.EQ.NSYNOP .OR. IOBSTYPE.EQ.NDRIBU .OR.
     &   IOBSTYPE.EQ.NPAOB) THEN
        IF(CLTSUR.EQ.'TSTAR') THEN
          CALL PPOBSAAD('Z',KSET,ICOUNTZ,ZPZO,
     &                ZOROG,
     &                ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,
     &                ZTSTAR,ZT0,ZLNPR,ZALPH,
     &                ZBID ,ZBID ,ZBID ,ZBID  ,ZBID ,ZZPP,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTSTAR5,ZT05,ZLNPR5,ZALPH5)
        ELSE
          CALL PPOBSAAD('Z',KSET,ICOUNTZ,ZPZO,
     &                ZOROG,
     &                ZPRESH,ZPRESF,ZPXP,ZPXPD,ZUF,ZVF,ZTF,ZQF,
     &                ZTS,ZT0,ZLNPR,ZALPH,
     &                ZBID ,ZBID ,ZBID ,ZBID  ,ZBID ,ZZPP,
     &                ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,
     &                ZTS5,ZT05,ZLNPR5,ZALPH5)
        ENDIF
      ENDIF

!*          5.8   Ps CONTRIBUTION

      IF(IOBSTYPE.EQ.NSYNOP.OR.
     &   IOBSTYPE.EQ.NDRIBU.OR.
     &   IOBSTYPE.EQ.NPAOB     ) THEN
        IF(CLTSUR.EQ.'TSTAR') THEN
          CALL PPOBSAZA('PS',KSET,ICOUNTP,ZPPO,
     &                  ZOROG,ISLCT,LLEXTLI,
     &                  ZPXZ,ZPXZD,ZGEOPH,ZGEOPF,ZPRESH,ZPRESF,ZTSTAR,
     &                  ZPPP,
     &                  ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,
     &                  ZTSTAR5)
        ELSE
          CALL PPOBSAZA('PS',KSET,ICOUNTP,ZPPO,
     &                  ZOROG,ISLCT,LLEXTLI,
     &                  ZPXZ,ZPXZD,ZGEOPH,ZGEOPF,ZPRESH,ZPRESF,ZTS,
     &                  ZPPP,
     &                  ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,
     &                  ZTS5)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       6.       FINAL GRAD
!                 ----------

!*          6.1   SURFACE PART

      CALL PREINTSAD(KSET,
     &               ZPRESH,ZPRESF,
     &               ZUF,ZVF,ZTF,ZQF,ZQN,
     &               ZTS,
     &               ZCP,ZRF,ZKAP,
     &               ZLNPR,ZALPH,
     &               ZCPTGZ,ZCPTS,ZBN,ZBH,ZBM,
     &               ZAPHI,ZZ0,ZWS,ZVEG,ZWL,ZSN,
     &               ZPRESH5,ZPRESF5,
     &               ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,
     &               ZES5,ZQS5,ZCPTGZ5,ZCPTS5,
     &               ZZ05,ZWS5,ZVEG5,ZWL5,ZSN5,ZSLM5,
     &               ZTS5,
     &               ZLNPR5,ZALPH5,
     &               ZAPHI5,ZWET5,ZCP5,ZRF5,ZKAP5,
     &               ZRI5,ZBN5,ZBM5,ZBH5)

!*          6.2   UPPERAIR PART

!*          6.2.1 SET G.... TABLES TO 0

      IF(IOBSTYPE.EQ.NSCATT) THEN
!OCL NOALIAS
        DO JOBS=1,MLNSET(KSET)
          IABNOB=MABNOB(JOBS,KSET)
          IPOSM=MAPOMM(IABNOB)
          GSCTS(IPOSM)=0.
          GSCPS(IPOSM)=0.
          GSCU (IPOSM)=0.
          GSCV (IPOSM)=0.
          GSCT (IPOSM)=0.
          GSCQ (IPOSM)=0.
        ENDDO
      ELSE
        DO JOBS=1,MLNSET(KSET)
          IABNOB=MABNOB(JOBS,KSET)
          IPOSM=MAPOMM(IABNOB)
          GOSP(IPOSM)=0.
!OCL NOALIAS
          DO JLEV=1,NFLEVG
            GOMU  (JLEV,IPOSM)=0.
            GOMV  (JLEV,IPOSM)=0.
            GOMT  (JLEV,IPOSM)=0.
            GOMQ  (JLEV,IPOSM)=0.
            GOMCLW(JLEV,IPOSM)=0.
            GOMCC (JLEV,IPOSM)=0.
          ENDDO
        ENDDO
      ENDIF

!*          6.2.2 STORE GRAD.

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
!     ------------------------------------------------------------------
!*       9.       RETURN
!                 ------
      RETURN
      END SUBROUTINE SURFACAD
