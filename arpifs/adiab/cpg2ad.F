      SUBROUTINE CPG2AD(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PB2,
     &                  PRCORI,PGM,PRATATH,PRATATX,
     &                  POROG5,POROG5L,POROG5M,
     &                  POROG,POROGL,POROGM,
     &                  PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,
     &                  PSPT0,PSPT0L,PSPT0M,
     &                  PUT5,PVT5,PUT5L,PVT5L,PDIVT5,PVORT5,
     &                  PSPT5,PSPT5L,PSPT5M)

      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGUN    ,NDGUX    ,
     &            NFLEVG   ,NFPASS   ,NPROMA   ,NG2D9    ,NG3D9
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LSLAG    ,LSIDG    ,
     &            LMESSP
      USE YOMCT2   , ONLY : NSTOP2
      USE YOMCT3   , ONLY : NSTEP
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMDYN   , ONLY : SIVP     ,TDT      ,RKROMA   ,BETADT
      USE YOMGEM   , ONLY : RSTRET
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,
     &            NBFPSL1  ,NBFPSL2  ,NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,
     &            NSLWIDE  ,NSLB1    ,NSLB2    ,NFLDSLB1 ,NFLDSLB2 ,
     &            NSLB1EV  ,NSLB2EV

#ifdef DOC

!**** *CPG2AD* - Grid point calculations, 2-D model - adjoint.

!     Purpose.
!     --------
!     adjoint grid point calculations in dynamics.

!**   Interface.
!     ----------
!        *CALL* *CPG2AD(...)

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration   (input)
!        KGL1,KGL2 : kgl1 to kgl2 latitudes of work   (input)
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset
!        PRCORI    : Coriolis force
!        PGM       : Weighting factor
!        PRATATH   : RA*TAN(THETA) on real sphere
!        PRATATX   : Curvature term for LAM (for u eq.)
!        POROG5    : Orography
!        POROG5L   : Orography zonal derivative
!        POROG5M   : Orography meridional derivative
!        PVORT0    : vorticity  time t
!        PDIVT0    : divergence  time t
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PSPT0     : surface pressure variable time t
!        POROG     : orography variable time t
!   --  longitudinal derivatives ---
!        PUT0L     : zonal wind time t
!        PVT0L     : meridional wind time t
!        PSPT0L    : surface pressure variable time t
!        POROGL    : orography variable time t
!   --  meridional derivatives ---
!        PSPT0M    : surface pressure variable time t
!        POROGM    : orography variable time t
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
!       OROG5,OROG5L,OROG5M (YOMGC5) trajectory orography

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
!        Modified by JN Thepaut: 92-03-17 (IO scheme)
!        Modified by D.Dent    : 92-06-25   Remove event logic
!        Modified by V.Ducrocq : 92-07-08 (new curvature term)
!        Modified by L.Labbe   : 93-04-15 (orography as trajectory and
!                                          control variable)
!        Modified MAR 1994 by K. YESSAD: semi-implicit computations
!                   with not reduced divergence + harmonisation of
!                   notations between eulerian and semi-lag computations
!                   + correction of bugs.
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified (OCT 1995) by K. YESSAD: redimensioning of Z(X)NLT9 for
!           2TL SL scheme.
!      Modified 96-04-04 by L.Isaksen (Adapted for Message Passing)
!      Modified 98-01-14 by E.Holm (ozone in calls to SC2RDT9/WRT9 
!                                   and GPTF1AD/2AD)
!      Modified 98-03-04 by C. Temperton (calling sequence changed to
!                                         match that of CPG2TL)

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     ------------------------------------------------------------------

!     arrays.
!     -------

      REAL PB2  (NPROMA,NFLDSLB2,NSLB2)

!     boundaries
      REAL PRCORI (NPROMA)
      REAL PGM    (NPROMA)
      REAL PRATATH(NPROMA)
      REAL PRATATX(NPROMA)
      REAL POROG5 (NPROMA)
      REAL POROG5L(NPROMA)
      REAL POROG5M(NPROMA)
!     time 0.
      REAL PUT0  (NPROMA),PVT0  (NPROMA)
      REAL PUT0L (NPROMA),PVT0L (NPROMA)
      REAL PDIVT0(NPROMA),PVORT0(NPROMA)
      REAL PSPT0 (NPROMA),PSPT0L(NPROMA),PSPT0M(NPROMA)
      REAL POROG (NPROMA),POROGL(NPROMA),POROGM(NPROMA)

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

      REAL ZHC2SM2(NPROMA)
      REAL ZBDT   (NPROMA)
      REAL ZPARITY(NFLDSLB1)

      REAL ZOROG5 (NPROMA)
      REAL ZOROG5L(NPROMA)
      REAL ZOROG5M(NPROMA)
      REAL ZDUM(NPROMA)

      INTERFACE
#include "mfindbuf.h"
#include "mdonebuf.h"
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
        CALL ABOR1(' CPG2AD - UNKNOWN CONFIGURATION ')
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
      IF(NSTEP.GT.0) THEN
        LLRSTEP=.FALSE.
      ELSE
        LLRSTEP=.TRUE.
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
     &   'ADJOINT OF 2D MODEL NOT CODED FOR SEMI-LAGRANGIAN.'
        CALL ABOR1('CPG2AD')
      ENDIF

!     ------------------------------------------------------------------

!*       2.    Interface to global arrays.
!              ---------------------------


!*       2.1   T-DT

      LLREAD=.NOT.LLLSTEP
      IFLDT9=NG3D9*NFLEVG+NG2D9

      IF(LLREAD) THEN
        CALL SC2RDT9(ISTC,IENDC,KSTGLO-1,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZSPT9
     &   ,ZTT9L,ZTT9M,ZSPT9L,ZSPT9M
     &   ,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M
     &   ,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZDUM,ZDUM,ZDUM )
      ENDIF

      IF(LOROCTV)THEN
        DO JROF=IST,IEND
          ZOROG5 (JROF)=POROG5 (JROF)
          ZOROG5L(JROF)=POROG5L(JROF)
          ZOROG5M(JROF)=POROG5M(JROF)
        ENDDO
      ELSE
        DO JROF=IST,IEND
          ZOROG5 (JROF)=0.
          ZOROG5L(JROF)=0.
          ZOROG5M(JROF)=0.
        ENDDO
      ENDIF

!*       2.4   LOCATE SEMI-LAGRANGIAN BUFFERS

      IF (LMESSP) THEN
        IB2 = (KSTGLO-1)/NPROMA+1
      ELSE
        IB2 = MFINDBUF(IPCT,NBFPSL2,NSLB2)
      ENDIF
      ISLB2U1 = 1
      ISLB2V1 = 2
      ISLB2SP1= 3
      IF (LSLAG) THEN

        WRITE(NULOUT,'(A)') ' ADJOINT OF SEMILAGRANGIAN NOT CODED'
        CALL ABOR1('CPG2AD')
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

!*       8.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------


      IF(LSLAG)THEN
      ENDIF
!     ------------------------------------------------------------------

!*       7.    TIME FILTER (PART 1)
!              --------------------

      CALL GPTF1AD(IST,IEND,LLLSTEP,
     & PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM ,ZDUM ,ZDUM ,PSPT0,PSPT0L,
     & PSPT0M,
     & ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM ,ZDUM ,ZDUM ,ZSPT9,ZSPT9L,
     & ZSPT9M)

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
        IF(LOROCTV)THEN
          POROGL(JROF)=POROGL(JROF)/ PGM(JROF)
          POROGM(JROF)=POROGM(JROF)/ PGM(JROF)
        ENDIF
        ZUT9  (JROF)=ZUT9  (JROF)/ PGM(JROF)
        ZVT9  (JROF)=ZVT9  (JROF)/ PGM(JROF)
        ZDIVT9(JROF)=ZDIVT9(JROF)/(PGM(JROF)**2)
        ZSPT9L(JROF)=ZSPT9L(JROF)/ PGM(JROF)
        ZSPT9M(JROF)=ZSPT9M(JROF)/ PGM(JROF)
      ENDDO
      DO JROF=IST,IEND
        PUT5  (JROF)=PUT5  (JROF)* PGM(JROF)
        PVT5  (JROF)=PVT5  (JROF)* PGM(JROF)
        PUT5L (JROF)=PUT5L (JROF)*(PGM(JROF)**2)
        PVT5L (JROF)=PVT5L (JROF)*(PGM(JROF)**2)
        PDIVT5(JROF)=PDIVT5(JROF)*(PGM(JROF)**2)
        PVORT5(JROF)=PVORT5(JROF)*(PGM(JROF)**2)
        PSPT5L(JROF)=PSPT5L(JROF)* PGM(JROF)
        PSPT5M(JROF)=PSPT5M(JROF)* PGM(JROF)
        IF(LOROCTV)THEN
          ZOROG5L(JROF)=ZOROG5L(JROF)* PGM(JROF)
          ZOROG5M(JROF)=ZOROG5M(JROF)* PGM(JROF)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------


      IF(LLSHW)THEN

        IF(.NOT.LSLAG) THEN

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
            PDIVT0(JROF)=PDIVT0(JROF)+
     &       PB2(JROF,ISLB2SP1,IB2)*ZBDT(JROF)*2.
            ZDIVT9(JROF)=ZDIVT9(JROF)-
     &       PB2(JROF,ISLB2SP1,IB2)*ZBDT(JROF)*RKROMA
            PSPT0L(JROF)=PSPT0L(JROF)+
     &       PB2(JROF,ISLB2U1 ,IB2)*ZBT*2.
            ZSPT9L(JROF)=ZSPT9L(JROF)-
     &       PB2(JROF,ISLB2U1 ,IB2)*ZBT*RKROMA
            PSPT0M(JROF)=PSPT0M(JROF)+
     &       PB2(JROF,ISLB2V1 ,IB2)*ZBT*2.
            ZSPT9M(JROF)=ZSPT9M(JROF)-
     &       PB2(JROF,ISLB2V1 ,IB2)*ZBT*RKROMA
          ENDDO

!*    3.1   EXPLICIT STEP.


          DO JROF=IST,IEND
            ZUT9  (JROF)=ZUT9  (JROF)+
     &       PB2(JROF,ISLB2U1,IB2)*ZTE
            PVORT0(JROF)=PVORT0(JROF)+
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PVT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)+
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PVORT5(JROF)
            PVT0L (JROF)=PVT0L (JROF)-
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PVT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)-
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PVT5L (JROF)
            PUT0L (JROF)=PUT0L (JROF)-
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PUT5  (JROF)
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PUT5L (JROF)
            PUT0  (JROF)=PUT0  (JROF)+
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PUT5  (JROF)*PRATATX(JROF)
            PVT0  (JROF)=PVT0  (JROF)+
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PVT5  (JROF)*PRATATX(JROF)
            PVT0  (JROF)=PVT0  (JROF)+
     &       PB2(JROF,ISLB2U1,IB2)*ZDT*PRCORI(JROF)
            PSPT0L(JROF)=PSPT0L(JROF)-
     &       PB2(JROF,ISLB2U1,IB2)*ZDT

            ZVT9  (JROF)=ZVT9  (JROF)+
     &       PB2(JROF,ISLB2V1,IB2)*ZTE
            PDIVT0(JROF)=PDIVT0(JROF)-
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PVT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)-
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PDIVT5(JROF)
            PVT0L (JROF)=PVT0L (JROF)-
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PUT5  (JROF)
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PVT5L (JROF)
            PUT0L (JROF)=PUT0L (JROF)+
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PVT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)+
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PUT5L (JROF)
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PUT5  (JROF)*PRATATH(JROF)
            PVT0  (JROF)=PVT0  (JROF)-
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PVT5  (JROF)*PRATATH(JROF)
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,ISLB2V1,IB2)*ZDT*PRCORI(JROF)
            PSPT0M(JROF)=PSPT0M(JROF)-
     &       PB2(JROF,ISLB2V1,IB2)*ZDT

            ZSPT9 (JROF)=ZSPT9 (JROF)+
     &       PB2(JROF,ISLB2SP1,IB2)*ZTE
            PUT0  (JROF)=PUT0  (JROF)-
     &       PB2(JROF,ISLB2SP1,IB2)*ZDT*(PSPT5L(JROF)-ZOROG5L(JROF))
            PSPT0L(JROF)=PSPT0L(JROF)-
     &       PB2(JROF,ISLB2SP1,IB2)*ZDT*PUT5  (JROF)
            PVT0  (JROF)=PVT0  (JROF)-
     &       PB2(JROF,ISLB2SP1,IB2)*ZDT*(PSPT5M(JROF)-ZOROG5M(JROF))
            PSPT0M(JROF)=PSPT0M(JROF)-
     &       PB2(JROF,ISLB2SP1,IB2)*ZDT*PVT5  (JROF)
            PDIVT0(JROF)=PDIVT0(JROF)-
     &       PB2(JROF,ISLB2SP1,IB2)*ZDT*(PSPT5 (JROF)-ZOROG5 (JROF))
            PSPT0 (JROF)=PSPT0 (JROF)-
     &       PB2(JROF,ISLB2SP1,IB2)*ZDT*PDIVT5(JROF)
            IF(LOROCTV)THEN
              POROG (JROF)=POROG (JROF)+
     &         PB2(JROF,ISLB2SP1,IB2)*ZDT*PDIVT5(JROF)
              POROGL(JROF)=POROGL(JROF)+
     &         PB2(JROF,ISLB2SP1,IB2)*ZDT*PUT5  (JROF)
              POROGM(JROF)=POROGM(JROF)+
     &         PB2(JROF,ISLB2SP1,IB2)*ZDT*PVT5  (JROF)
            ENDIF
          ENDDO

        ELSE

!*          3.3   SEMI-LAGRANGIAN INITIALIZATIONS

!*          3.4   SEMI-LAGRANGIAN CONTINUITY EQUATION.

!*          3.5   MOMENTUM EQUATION AND REAL WIND.

!           Caution for AD users: Do not use adjoint
!            semi-lagrangian scheme. To be coded later.

        ENDIF

!     ------------------------------------------------------------------

!*       4.    VORTICITY EQUATION MODEL.
!              -------------------------

      ELSEIF(LLVEQ)THEN
        DO JROF=IST,IEND
          PSPT0 (JROF)=0.
          PSPT0L(JROF)=0.
          PSPT0M(JROF)=0.
          ZSPT9 (JROF)=0.
          ZSPT9L(JROF)=0.
          ZSPT9M(JROF)=0.
          ZUT9  (JROF)=ZUT9  (JROF)+PB2(JROF,ISLB2U1,IB2)*ZTE
          PVORT0(JROF)=PVORT0(JROF)+PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PVT5  (JROF)
          PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PVORT5(JROF)
          PVT0L (JROF)=PVT0L (JROF)-PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PVT5  (JROF)
          PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PVT5L (JROF)
          PUT0L (JROF)=PUT0L (JROF)-PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PUT5  (JROF)
          PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PUT5L (JROF)
          PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PRCORI(JROF)

          ZVT9  (JROF)=ZVT9  (JROF)+PB2(JROF,ISLB2V1,IB2)*ZTE
          PDIVT0(JROF)=PDIVT0(JROF)-PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PVT5  (JROF)
          PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PDIVT5(JROF)
          PVT0L (JROF)=PVT0L (JROF)-PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PUT5  (JROF)
          PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PVT5L (JROF)
          PUT0L (JROF)=PUT0L (JROF)+PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PVT5  (JROF)
          PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PUT5L (JROF)
          PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PRCORI(JROF)
          PUT0  (JROF)=PUT0  (JROF)-PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PUT5  (JROF)
     &     *PRATATH(JROF)
          PUT0  (JROF)=PUT0  (JROF)+PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PUT5  (JROF)
     &     *PRATATX(JROF)
          PVT0  (JROF)=PVT0  (JROF)-PB2(JROF,ISLB2V1,IB2)*ZDT*
     &     PVT5  (JROF)
     &     *PRATATH(JROF)
          PVT0  (JROF)=PVT0  (JROF)+PB2(JROF,ISLB2U1,IB2)*ZDT*
     &     PVT5  (JROF)
     &     *PRATATX(JROF)
        ENDDO

!     ------------------------------------------------------------------

!*       5.    LINEAR GRAVITY WAVE MODEL.
!              ---------------------------


      ELSEIF(LLGRW)THEN
        ZMEHEI=SIVP(1)
        DO JROF=IST,IEND
          ZUT9  (JROF)=ZUT9  (JROF)+PB2(JROF,ISLB2U1,IB2)*ZTE
          PSPT0L(JROF)=PSPT0L(JROF)-PB2(JROF,ISLB2U1,IB2)*ZDT
          ZVT9  (JROF)=ZVT9  (JROF)+PB2(JROF,ISLB2V1,IB2)*ZTE
          PSPT0M(JROF)=PSPT0M(JROF)-PB2(JROF,ISLB2V1,IB2)*ZDT
          ZSPT9 (JROF)=ZSPT9 (JROF)+PB2(JROF,ISLB2SP1,IB2)*ZTE
          PDIVT0(JROF)=PDIVT0(JROF)-SIVP(1)*ZDT*PB2(JROF,ISLB2SP1,IB2)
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
        IF(LOROCTV)THEN
          POROGL(JROF)=POROGL(JROF)* PGM(JROF)
          POROGM(JROF)=POROGM(JROF)* PGM(JROF)
        ENDIF
        ZUT9  (JROF)=ZUT9  (JROF)* PGM(JROF)
        ZVT9  (JROF)=ZVT9  (JROF)* PGM(JROF)
        ZDIVT9(JROF)=ZDIVT9(JROF)*(PGM(JROF)**2)
        ZSPT9L(JROF)=ZSPT9L(JROF)* PGM(JROF)
        ZSPT9M(JROF)=ZSPT9M(JROF)* PGM(JROF)
      ENDDO

      CALL GPTF2AD(IST,IEND,LLRSTEP,
     & PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM ,ZDUM ,ZDUM ,PSPT0,PSPT0L,
     & PSPT0M,
     & ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM ,ZDUM ,ZDUM ,ZSPT9,ZSPT9L,
     & ZSPT9M)

      LLWRITE=.NOT.LLFSTEP
      IF(LLWRITE) THEN
        CALL SC2WRT9(ISTC,IENDC,KSTGLO-1,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZSPT9
     &   ,ZTT9L,ZTT9M,ZSPT9L,ZSPT9M
     &   ,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M
     &   ,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZDUM,ZDUM,ZDUM )
      ENDIF

!*       9.1  SIGNAL BUFFER HAS BEEN USED

      IF(LSLAG) THEN
        IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSA,NDGUN))
        IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGEN,NDGUX))
        DO JGL = IGLST,IGLEN
          IPCT=NLATPBF(JGL)
          IDONE=MDONEBUF(IPCT,NBFPSL1,NSLB1,
     &                   NLOCKSL1,NSLB1EV,LMLTSK)
        ENDDO
      ELSE
        DO JGL=KGL1,KGL2
          IPCT=NLATPBF(JGL)
          IDONE=MDONEBUF(IPCT,NBFPSL2,NSLB2,
     &                   NLOCKSL2,NSLB2EV,LMLTSK)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPG2AD
