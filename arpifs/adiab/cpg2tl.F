      SUBROUTINE CPG2TL(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PB2,
     &                  PRCORI,PGM,PRATATH,PRATATX,
     &                  POROG5,POROG5L,POROG5M,POROG,POROGL,POROGM,
     &                  PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,
     &                  PSPT0,PSPT0L,PSPT0M,
     &                  PUT5,PVT5,PUT5L,PVT5L,PDIVT5,PVORT5,
     &                  PSPT5,PSPT5L,PSPT5M)

      USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NG2D9    ,
     &            NG3D9
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LSLAG    ,LSIDG    ,
     &            LMESSP
      USE YOMCT2   , ONLY : NSTOP2
      USE YOMCT3   , ONLY : NSTEP
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMDYN   , ONLY : SIVP     ,TDT      ,RKROMA   ,BETADT
      USE YOMGEM   , ONLY : RSTRET
      USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NCIST    ,
     &            NCIEND   ,NBFPSL2  ,NLATPBF  ,NLOCKSL2 ,NSLB2    ,
     &            NFLDSLB1 ,NFLDSLB2 ,NSLB2EV

#ifdef DOC

!**** *CPG2TL* - Tan. lin. grid point calculations in dynamics (2D model).

!     Purpose.
!     --------
!           Tan. lin. grid point calculations in dynamics.

!**   Interface.
!     ----------
!        *CALL* *CPG2TL*(...)

!        Explicit arguments :
!        --------------------

!        CDCONF    : configuration                    (INPUT)
!        KGL1,KGL2 : kgl1 to kgl2 latitudes of work   (INPUT)
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset
!        PVORT0    : vorticity  time t
!        PDIVT0    : divergence  time t
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PSPT0     : surface pressure variable time t
!   --  longitudinal derivatives ---
!        PUT0L     : zonal wind time t
!        PVT0L     : meridional wind time t
!        PSPT0L    : surface pressure variable time t
!   --  meridional derivatives ---
!        PSPT0M    : surface pressure variable time t
!   --------------------------------------------------------------------
!   --  arrays 5 : idem arrays 0 for the trajectory --

!        PVORT5    : vorticity  time t
!        PDIVT5    : divergence  time t
!        PUT5      : zonal wind time t
!        PVT5      : meridional wind time t
!        PSPT5     : surface pressure variable time t
!   --  longitudinal derivatives ---
!        PUT5L     : zonal wind time t
!        PVT5L     : meridional wind time t
!        PSPT5L    : surface pressure variable time t
!   --  meridional derivatives ---
!        PSPT5M    : surface pressure variable time t

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified by F. Rabier : 91-07-14
!        Modified by J.N Thepaut : 92-03-16 (IO SCHEME)
!        Modified by V.Ducrocq : 92-07-08 (new curvature term)
!        Modified by L.Labbe : 93-04-13 (Orographic term for S.W.)
!        Modified MAR 1994 by K. YESSAD: semi-implicit computations
!                   with not reduced divergence + harmonisation of
!                   notations between eulerian and semi-lag computations
!                   + correction of bugs.
!        Modified 93-11-10 by R. EL Khatib (Interface to GPTF1/GPTF2)
!        Modified 95-03-01 by M.Hamrud (F90 re-write)
!        Modified (OCT 1995) by K. YESSAD: redimensioning of Z(X)NLT9 for
!           2TL SL scheme.
!        Modified 96-04-04 by L.Isaksen (Adapted for Message Passing)
!        Modified 98-01-14 by E.Holm (ozone in calls to SC2RDT9/WRT9 
!                                     and GPTF1/2
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     ------------------------------------------------------------------

!     arrays.
!     -------------

      REAL PB2  (NPROMA,NFLDSLB2,NSLB2)

!     boundaries
      REAL PRCORI (NPROMA )
      REAL PGM    (NPROMA )
      REAL PRATATH(NPROMA )
      REAL PRATATX(NPROMA)
      REAL POROG5 (NPROMA)
      REAL POROG5L(NPROMA)
      REAL POROG5M(NPROMA)
      REAL POROG  (NPROMA)
      REAL POROGL (NPROMA)
      REAL POROGM (NPROMA)

!     time 0.
      REAL PUT0  (NPROMA),PVT0  (NPROMA)
      REAL PUT0L (NPROMA),PVT0L (NPROMA)
      REAL PDIVT0(NPROMA),PVORT0(NPROMA)
      REAL PSPT0 (NPROMA),PSPT0L(NPROMA),PSPT0M(NPROMA)

!     time 5 (trajectory).
      REAL PUT5  (NPROMA),PVT5  (NPROMA)
      REAL PUT5L (NPROMA),PVT5L (NPROMA)
      REAL PDIVT5(NPROMA),PVORT5(NPROMA)
      REAL PSPT5 (NPROMA),PSPT5L(NPROMA),PSPT5M(NPROMA)

!     time 9.

      REAL ZDIVT9  (NPROMA)
      REAL ZUT9    (NPROMA)
      REAL ZVT9    (NPROMA)
      REAL ZTT9    (NPROMA)
      REAL ZQT9    (NPROMA)
      REAL ZO3T9   (NPROMA)
      REAL ZLT9    (NPROMA)
      REAL ZIT9    (NPROMA)
      REAL ZAT9    (NPROMA)
      REAL ZSVT9   (NPROMA,NFPASS)
      REAL ZSPT9   (NPROMA)
      REAL ZTT9L   (NPROMA)
      REAL ZTT9M   (NPROMA)
      REAL ZSPT9L  (NPROMA)
      REAL ZSPT9M  (NPROMA)
      REAL ZSPD9   (NPROMA)
      REAL ZSVD9   (NPROMA)
      REAL ZSPD9L  (NPROMA)
      REAL ZSVD9L  (NPROMA)
      REAL ZSPD9M  (NPROMA)
      REAL ZSVD9M  (NPROMA)
      REAL ZEDOTT9 (NPROMA)
      REAL ZUNLT9  (NPROMA,2)
      REAL ZVNLT9  (NPROMA,2)
      REAL ZTNLT9  (NPROMA,2)
      REAL ZSPNLT9 (NPROMA,2)

!     boundaries
      REAL ZOROG5 (NPROMA),ZOROG5L(NPROMA),ZOROG5M(NPROMA)
      REAL ZOROG  (NPROMA),ZOROGL (NPROMA),ZOROGM (NPROMA)

      REAL ZHC2SM2(NPROMA)
      REAL ZBDT   (NPROMA)
      REAL ZPARITY(NFLDSLB1)
      REAL ZDUM(NPROMA)

      INTERFACE
#include "mgetbuf.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    Time dimension.
!              --------------


      IF    (CDCONF.EQ.'A')THEN
        ZDT=TDT
        ZTE=1.
      ELSEIF(CDCONF.EQ.'E')THEN
        ZDT=1.
        ZTE=0.
      ELSE
        ZDT=0.
        ZTE=0.
        CALL ABOR1(' CPG2TL - UNKNOWN CONFIGURATION ')
      ENDIF
      LLSHW=NCONF.EQ.201.OR.NCONF.EQ.121.OR.NCONF.EQ.321.OR.
     &      NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621.OR.
     &      NCONF.EQ.821
      LLVEQ=NCONF.EQ.202.OR.NCONF.EQ.122.OR.NCONF.EQ.322.OR.
     &      NCONF.EQ.422.OR.NCONF.EQ.522.OR.NCONF.EQ.622
      LLGRW=NCONF.EQ.203.OR.NCONF.EQ.123.OR.NCONF.EQ.323.OR.
     &      NCONF.EQ.423.OR.NCONF.EQ.523.OR.NCONF.EQ.623

      IPCT=NLATPBF(KGL1)
      IF(NSTEP.GT.0) THEN
        LLFSTEP=.FALSE.
      ELSE
        LLFSTEP=.TRUE.
      ENDIF
      IF(NSTEP.LT.NSTOP2-1) THEN
        LLLSTEP=.FALSE.
      ELSE
        LLLSTEP=.TRUE.
      ENDIF
      IF (LMESSP) THEN
        IST =1
        IEND=KNUMB
        ISTC =1
        IENDC=KNUMB
      ELSE
        IST =NDIST(KGL1)
        IEND=NDIEND(KGL2)
        ISTC =NCIST(KGL1)
        IENDC=NCIEND(KGL2)
      ENDIF

      IF (LSLAG) THEN
        WRITE (NULOUT,*)
     &    'TANGENT LINEAR OF 2D MODEL NOT CODED FOR SEMI-LAGRANGIAN.'
        CALL ABOR1('CPG2TL')
      ENDIF

!     ------------------------------------------------------------------

!*       2.    Interface to global arrays.
!              ---------------------------


!*       2.1   T-DT

      LLREAD=.NOT.LLFSTEP
      IFLDT9=NG3D9*NFLEVG+NG2D9

      IF(LLREAD) THEN
        CALL SC2RDT9(ISTC,IENDC,KSTGLO-1,IPCT,IFLDT9
     &  ,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZSPT9
     &  ,ZTT9L,ZTT9M,ZSPT9L,ZSPT9M
     &  ,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M
     &  ,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZDUM,ZDUM,ZDUM )
      ENDIF


      CALL GPTF2(IST,IEND,LLFSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,
     & PSPT0M,PLT0,PIT0,PAT0,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,
     & ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZSPT9,ZSPT9L,
     & ZSPT9M,ZLT9,ZIT9,ZAT9,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9CM)

!        2.2   BOUNDARY CONDITIONS

      IF(LOROCTV)THEN
        DO JROF=IST,IEND
          ZOROG  (JROF)=POROG  (JROF)
          ZOROGL (JROF)=POROGL (JROF)
          ZOROGM (JROF)=POROGM (JROF)
          ZOROG5 (JROF)=POROG5 (JROF)
          ZOROG5L(JROF)=POROG5L(JROF)
          ZOROG5M(JROF)=POROG5M(JROF)
        ENDDO
      ELSE
        DO JROF=IST,IEND
          ZOROG  (JROF)=0.
          ZOROGL (JROF)=0.
          ZOROGM (JROF)=0.
          ZOROG5 (JROF)=0.
          ZOROG5L(JROF)=0.
          ZOROG5M(JROF)=0.
        ENDDO
      ENDIF

!*       2.3   MAP FACTOR


      DO JROF=IST,IEND
        PUT0  (JROF)=PUT0  (JROF)* PGM(JROF)
        PVT0  (JROF)=PVT0  (JROF)* PGM(JROF)
        PUT0L (JROF)=PUT0L (JROF)*(PGM(JROF)**2)
        PVT0L (JROF)=PVT0L (JROF)*(PGM(JROF)**2)
        PDIVT0(JROF)=PDIVT0(JROF)*(PGM(JROF)**2)
        PVORT0(JROF)=PVORT0(JROF)*(PGM(JROF)**2)
        PSPT0L(JROF)=PSPT0L(JROF)* PGM(JROF)
        PSPT0M(JROF)=PSPT0M(JROF)* PGM(JROF)
        ZUT9  (JROF)=ZUT9  (JROF)* PGM(JROF)
        ZVT9  (JROF)=ZVT9  (JROF)* PGM(JROF)
        ZDIVT9(JROF)=ZDIVT9(JROF)*(PGM(JROF)**2)
        ZSPT9L(JROF)=ZSPT9L(JROF)* PGM(JROF)
        ZSPT9M(JROF)=ZSPT9M(JROF)* PGM(JROF)
        PUT5  (JROF)=PUT5  (JROF)* PGM(JROF)
        PVT5  (JROF)=PVT5  (JROF)* PGM(JROF)
        PUT5L (JROF)=PUT5L (JROF)*(PGM(JROF)**2)
        PVT5L (JROF)=PVT5L (JROF)*(PGM(JROF)**2)
        PDIVT5(JROF)=PDIVT5(JROF)*(PGM(JROF)**2)
        PVORT5(JROF)=PVORT5(JROF)*(PGM(JROF)**2)
        PSPT5L(JROF)=PSPT5L(JROF)* PGM(JROF)
        PSPT5M(JROF)=PSPT5M(JROF)* PGM(JROF)
        IF(LOROCTV)THEN
          ZOROGL(JROF)=ZOROGL(JROF)* PGM(JROF)
          ZOROGM(JROF)=ZOROGM(JROF)* PGM(JROF)
          ZOROG5L(JROF)=ZOROG5L(JROF)* PGM(JROF)
          ZOROG5M(JROF)=ZOROG5M(JROF)* PGM(JROF)
        ENDIF
      ENDDO

!*       2.4   LOCATE SEMI-LAGRANGIAN BUFFERS

      IF (LMESSP) THEN
        IB2 = (KSTGLO-1)/NPROMA+1
      ELSE
        IUSE = NSLBCT(6,IPCT)
        IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &                 LMLTSK,LLNEWB)
      ENDIF
      ISLB2U1 = 1
      ISLB2V1 = 2
      ISLB2SP1= 3
      IF (LSLAG) THEN

        ISLBUF1  = 1
        ISLB1U9  = 1
        ISLB1V9  = 2
        ISLB1SP9 = 3
        ISLB1SP0 = 4
        ISLB1UR0 = 5
        ISLB1VR0 = 6
        ISLBUF1D = 7
      ENDIF

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------


      IF(LLSHW)THEN

        IF(.NOT.LSLAG) THEN

!*    3.1   EXPLICIT STEP.


          DO JROF=IST,IEND
            PB2(JROF,ISLB2U1,IB2)=ZUT9(JROF)*ZTE+ZDT*(
     &         PVORT0(JROF)*PVT5(JROF)
     &        +PVORT5(JROF)*PVT0(JROF)
     &        - PVT0L(JROF)*PVT5(JROF)
     &        - PVT5L(JROF)*PVT0(JROF)
     &        - PUT0L(JROF)*PUT5(JROF)
     &        - PUT5L(JROF)*PUT0(JROF)
     &        +(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))
     &            *PRATATX(JROF)
     &        +PRCORI(JROF)*PVT0(JROF)
     &        -PSPT0L(JROF)               )
            PB2(JROF,ISLB2V1,IB2)=ZVT9(JROF)*ZTE+ZDT*(
     &        -PDIVT0(JROF)*PVT5(JROF)
     &        -PDIVT5(JROF)*PVT0(JROF)
     &        - PVT0L(JROF)*PUT5(JROF)
     &        - PVT5L(JROF)*PUT0(JROF)
     &        + PUT0L(JROF)*PVT5(JROF)
     &        + PUT5L(JROF)*PVT0(JROF)
     &        -(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))
     &            *PRATATH(JROF)
     &        -PRCORI(JROF)*PUT0(JROF)
     &        -PSPT0M(JROF)               )
            PB2(JROF,ISLB2SP1,IB2)=ZSPT9(JROF)*ZTE-ZDT*(
     &           PUT0(JROF)*(PSPT5L(JROF)-ZOROG5L(JROF))
     &        +  PUT5(JROF)*(PSPT0L(JROF)-ZOROGL(JROF))
     &        +  PVT0(JROF)*(PSPT5M(JROF)-ZOROG5M(JROF))
     &        +  PVT5(JROF)*(PSPT0M(JROF)-ZOROGM(JROF))
     &        +PDIVT0(JROF)*(PSPT5(JROF)-ZOROG5(JROF))
     &        +PDIVT5(JROF)*(PSPT0(JROF)-ZOROG(JROF))  )
          ENDDO

!*    3.2   SEMI-IMPLICIT ADJUSTMENT.


          ZBT=BETADT*0.5*ZDT*ZTE
          DO JROF=IST,IEND
            IF (LSIDG) THEN
              ZHC2SM2(JROF)=SIVP(1)
              ZBDT(JROF)=ZBT*ZHC2SM2(JROF)
            ELSE
              ZHC2SM2(JROF)=SIVP(1)*RSTRET*RSTRET/(PGM(JROF)*PGM(JROF))
              ZBDT(JROF)=ZBT*ZHC2SM2(JROF)
            ENDIF
          ENDDO

          DO JROF=IST,IEND
            PB2(JROF,ISLB2SP1,IB2)=PB2(JROF,ISLB2SP1,IB2)
     &          +ZBDT(JROF)*(2.*PDIVT0(JROF)-ZDIVT9(JROF)*RKROMA)
            PB2(JROF,ISLB2U1,IB2)=PB2(JROF,ISLB2U1,IB2)
     &          +ZBT*(2.*PSPT0L(JROF)-ZSPT9L(JROF)*RKROMA)
            PB2(JROF,ISLB2V1,IB2)=PB2(JROF,ISLB2V1,IB2)
     &          +ZBT*(2.*PSPT0M(JROF)-ZSPT9M(JROF)*RKROMA)
          ENDDO

        ELSE

!*          3.3   SEMI-LAGRANGIAN INITIALIZATIONS

        ENDIF

!     ------------------------------------------------------------------

!*       4.    VORTICITY EQUATION MODEL.
!              -------------------------

      ELSEIF(LLVEQ)THEN
        DO JROF=IST,IEND
          PB2(JROF,ISLB2U1,IB2)=ZUT9(JROF)*ZTE+ZDT*(
     &         PVORT0(JROF)*PVT5(JROF)
     &        +PVORT5(JROF)*PVT0(JROF)
     &        - PVT0L(JROF)*PVT5(JROF)
     &        - PVT5L(JROF)*PVT0(JROF)
     &        - PUT0L(JROF)*PUT5(JROF)
     &        - PUT5L(JROF)*PUT0(JROF)
     &        +(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))
     &            *PRATATX(JROF)
     &        +PRCORI(JROF)*PVT0(JROF)    )
          PB2(JROF,ISLB2V1,IB2)=ZVT9(JROF)*ZTE+ZDT*(
     &        -PDIVT0(JROF)*PVT5(JROF)
     &        -PDIVT5(JROF)*PVT0(JROF)
     &        - PVT0L(JROF)*PUT5(JROF)
     &        - PVT5L(JROF)*PUT0(JROF)
     &        + PUT0L(JROF)*PVT5(JROF)
     &        + PUT5L(JROF)*PVT0(JROF)
     &        -(PUT0 (JROF)*PUT5(JROF)+PVT0(JROF)*PVT5(JROF))
     &            *PRATATH(JROF)
     &        -PRCORI(JROF)*PUT0(JROF)    )
          PB2(JROF,ISLB2SP1,IB2)=0.
        ENDDO

!     ------------------------------------------------------------------

!*       5.    LINEAR GRAVITY WAVE MODEL.
!              ---------------------------

      ELSEIF(LLGRW)THEN
        ZMEHEI=SIVP(1)
        DO JROF=IST,IEND
          PB2(JROF,ISLB2U1,IB2) =ZUT9(JROF) -PSPT0L(JROF) *ZDT
          PB2(JROF,ISLB2V1,IB2) =ZVT9(JROF) -PSPT0M(JROF) *ZDT
          PB2(JROF,ISLB2SP1,IB2)=ZSPT9(JROF)-SIVP(1)*ZDT*PDIVT0(JROF)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       6.    MAP FACTOR
!              -----------


      DO JROF=IST,IEND
        PUT0  (JROF)=PUT0  (JROF)/ PGM(JROF)
        PVT0  (JROF)=PVT0  (JROF)/ PGM(JROF)
        PUT0L (JROF)=PUT0L (JROF)/(PGM(JROF)**2)
        PVT0L (JROF)=PVT0L (JROF)/(PGM(JROF)**2)
        PDIVT0(JROF)=PDIVT0(JROF)/(PGM(JROF)**2)
        PVORT0(JROF)=PVORT0(JROF)/(PGM(JROF)**2)
        PSPT0L(JROF)=PSPT0L(JROF)/ PGM(JROF)
        PSPT0M(JROF)=PSPT0M(JROF)/ PGM(JROF)
        ZUT9  (JROF)=ZUT9  (JROF)/ PGM(JROF)
        ZVT9  (JROF)=ZVT9  (JROF)/ PGM(JROF)
        ZDIVT9(JROF)=ZDIVT9(JROF)/(PGM(JROF)**2)
        ZSPT9L(JROF)=ZSPT9L(JROF)/ PGM(JROF)
        ZSPT9M(JROF)=ZSPT9M(JROF)/ PGM(JROF)
        ZOROGL(JROF)=ZOROGL(JROF)/ PGM(JROF)
        ZOROGM(JROF)=ZOROGM(JROF)/ PGM(JROF)
      ENDDO


!     ------------------------------------------------------------------

!*       7.    TIME FILTER (PART 1)
!              --------------------

      CALL GPTF1(IST,IEND,LLLSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,
     & PSPT0M,PLT0,PIT0,PAT0,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,
     & ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZSPT9,ZSPT9L,
     & ZSPT9M,ZLT9,ZIT9,ZAT9,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M)

      LLWRITE=.NOT.LLLSTEP
      IF(LLWRITE) THEN
        CALL SC2WRT9(ISTC,IENDC,KSTGLO-1,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZSPT9
     &   ,ZTT9L,ZTT9M,ZSPT9L,ZSPT9M
     &   ,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M
     &   ,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZDUM,ZDUM,ZDUM )
      ENDIF


!     ------------------------------------------------------------------

!*       8.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------

      IF (LSLAG) THEN
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPG2TL
