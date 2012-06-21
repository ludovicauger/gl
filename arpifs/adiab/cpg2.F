      SUBROUTINE CPG2(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PB1,PB2,
     &                PRCORI,PGM,PRATATH,PRATATX,PGOMVRL,PGOMVRM,
     &                POROG,POROGL,POROGM,
     &                PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0,
     &                PSPT0,PSPT0L,PSPT0M)


      USE YOMDIM   , ONLY : NDGL     ,NDGSUR   ,NDGSA    ,NDGEN    ,
     &            NDLSUR   ,NFLEVG   ,NFPASS   ,NPROMA   ,NG2D9    ,
     &            NG3D9
      USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LSLAG    ,LRPOLE   ,
     &            LSIDG    ,LCUD     ,LMESSP   ,LTWOTL
      USE YOMCT2   , ONLY : NSTOP2
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : SIVP     ,RCUDWL   ,NVLAG    ,NWLAG    ,
     &            TDT      ,RKROMA   ,BETADT   ,VESL     ,VESLA    ,
     &            LADVF    ,LCORAN   ,LIMPF    ,LEVGO    ,LELTRA   ,
     &            TSTEP    ,LSETTLS
      USE YOMGEM   , ONLY : NLOEN    ,RSTRET
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NDIST    ,NDIEND   ,
     &            NCIST    ,NCIEND   ,NBFPSL1  ,NBFPSL2  ,NLATPBF  ,
     &            NLOCKSL1 ,NLOCKSL2 ,NSLB1    ,NSLB2    ,NFLDSLB1 ,
     &            NFLDSLB2 ,NSLB1EV  ,NSLB2EV  ,NBFLDA
      USE PTRSLB1  , ONLY : RPARSL1

#ifdef DOC

!**** *CPG2* - Grid point calculations - 2-D model.

!     Purpose.
!     --------
!           Grid point calculations in dynamics - 2-D MODEL.

!**   Interface.
!     ----------
!        *CALL* *CPG2(...)

!        Explicit arguments :
!        --------------------

!        CDCONF    : configuration of work                       (I)
!        KGL1,KGL2 : first and last latitude of computations     (I)
!        KNUMB     : number of elements of arrays for which          
!                    computations are performed (MP version)     (I)
!        KSTGLO    : global offset (MP version)                  (I)
!        PB1       : SL buffer for quantities to be interpolated (O)
!        PB2       : Buffer for t+dt quantities                  (O)
!        PRCORI    : Coriolis parameter                          (I)
!        PGM       : Mapping factor                              (I/O)
!        PRATATH   : First curvature term                        (I)
!        PRATATX   : Second curvature term                       (I)
!        PGOMVRL   : Zonal component of 2*Omega vectorial r      (I)
!        PGOMVRM   : Meridian component of 2*Omega vectorial r   (I)
!        POROG     : Orography                                   (I)
!        POROGL    : Zonal component of orography derivative     (I/O)
!        POROGM    : Meridian component of orography derivative  (I/O)
!        PUT0      : zonal wind time t                           (I)
!        PVT0      : meridian wind time t                        (I)
!        PUT0L     : zonal derivative of zonal wind time t       (I/O)
!        PVT0L     : zonal derivative of meridian wind time t    (I/O)
!        PDIVT0    : divergence  time t                          (I/O)
!        PVORT0    : vorticity  time t                           (I/O)
!        PSPT0     : surface pressure variable time t            (I)
!        PSPT0L    : zonal derivative of PSPT0                   (I/O)
!        PSPT0M    : meridian derivative of PSPT0                (I/O)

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
!        Modified 92-02-01 by M.H. Hamrud (IO scheme)
!        Modified 92-07-08 by V. Ducrocq (new curvature term)
!        K. YESSAD: DECEMBER 1992 (introduction of a decentering factor
!                   in semi-implicit terms and terms averaged along the
!                   semi-lagrangian trajectory).
!        Modified 93-04-13 by L. Labbe (orographic term in S.W.)
!        Modified OCT 1993 by K. YESSAD: semi-implicit computations
!                   with not reduced divergence + harmonisation of
!                   notations between eulerian and semi-lag computations.
!        Modified 94-01-28 by M. Tolstykh (orography term in shallow water
!                   semi-lagrangian scheme).
!        Modified 93-11-10 by R. EL Khatib (Interface to GPTF1/GPTF2)
!        Modified 94-08-31 by M. Tolstykh:
!                   * CUD-5 semi-lagrangian scheme.
!                   * Variable decentering.
!                   * Modification of decentering: VESL+VESL1*M for
!                      semi-implicit terms and VESL1*M for explicit terms.
!                   * Coriolis term now explicit in momentum SL equation.
!                   * t-terms now averaged along the SL trajectory in
!                      momentum equation.
!        K. YESSAD (JAN 1995):
!            - Modify call to LACUDL for optimisations.
!            - Constant part of decentering factor becomes VESLA for
!              explicit terms (+ corrections of bugs with decentering factor).
!            - Use of switch LADVF to choose explicit or implicit formulation
!              for Coriolis term.
!            - Treat semi-implicit terms at time t as an average along the
!              semi-lagrangian trajectory, even for equations where t terms
!              are interpolated at the medium point, for consistency with
!              3D model.
!            - Simplification of treatment of NVLAG=2 formulation of
!              continuity equation (buffer SLB1WR0 no longer required).
!        Modified 95-03-01 by M.Hamrud (F90 re-write)
!        Modified (OCT 1995) by K. YESSAD: redimensioning of Z(X)NLT9 for
!          2TL SL scheme.
!        Modified APRIL 1996 by K. YESSAD: call to INIPEX.
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!        Modified 97-05-14 by C.Temperton (options NVLAG=3, NWLAG=3 added)
!        Modified 97-05-19 by C.Temperton (options LCORAN,LEVGO,LIMPF added)
!        Modified 98-01-14 by E.Holm (changed argument order in calls to 
!                                     SC2RDT9/WRT9 and GPTF1/2)
!        Modified 98-01-19 by C.Temperton (2TL semi-Lagrangian scheme)      
!        Modified 98-04-03 by C.Temperton (option LSETTLS added)      
!        Modified 98-03-20 by K.YESSAD (use RPARSL1 instead of ZPARITY, allows
!          to correct a bug in the DM SL code). 
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF



!     ------------------------------------------------------------------

!     arrays.
!     -------
      REAL PB1  (NPROMA,NFLDSLB1,NSLB1)
      REAL PB2  (NPROMA,NFLDSLB2,NSLB2)

!     boundaries
      REAL PRCORI (NPROMA )
      REAL PGM (NPROMA )
      REAL PRATATH (NPROMA )
      REAL PRATATX(NPROMA)
      REAL PGOMVRL(NPROMA)
      REAL PGOMVRM(NPROMA)
      REAL POROG  (NPROMA)
      REAL POROGL (NPROMA)
      REAL POROGM (NPROMA)

!     time 0.
      REAL PUT0  (NPROMA),PVT0  (NPROMA)
      REAL PUT0L (NPROMA),PVT0L (NPROMA)
      REAL PDIVT0(NPROMA),PVORT0(NPROMA)
      REAL PSPT0 (NPROMA),PSPT0L(NPROMA),PSPT0M(NPROMA)

!     time 9.
      REAL ZDIVT9  (NPROMA)
      REAL ZUT9    (NPROMA)
      REAL ZVT9    (NPROMA)
      REAL ZSPT9   (NPROMA)
      REAL ZSPT9L  (NPROMA)
      REAL ZSPT9M  (NPROMA)
      REAL ZSPNLT9 (NPROMA)

      REAL ZUR    (NPROMA)
      REAL ZVR    (NPROMA)
      REAL ZBDT   (NPROMA)
      REAL ZDUM(NPROMA)

      INTERFACE
#include "mgetbuf.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    Time dimension .
!              ----------------


      IF    (CDCONF.EQ.'A')THEN
        ZDT=TDT
        ZTE=1.
      ELSEIF(CDCONF.EQ.'E')THEN
        ZDT=1.
        ZTE=0.
      ELSEIF(CDCONF.EQ.'B')THEN
        ZDT=0.
        ZTE=1.
      ELSE  
        CALL ABOR1(' CPG2 - UNKNOWN CONFIGURATION ')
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
      IF(NSTEP.LT.NSTOP2) THEN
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

!     ------------------------------------------------------------------

!*       2.    Interface to global arrays.
!              ---------------------------


!*       2.1   T-DT

      LLREAD=.NOT.LLFSTEP
      IFLDT9=NG3D9*NFLEVG+NG2D9

      IF(LLREAD) THEN
        CALL SC2RDT9(ISTC,IENDC,KSTGLO-1,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9
     &   ,ZDUM,ZDUM,ZSPT9L,ZSPT9M
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM )
      ENDIF

      CALL GPTF2(IST,IEND,LLFSTEP,
     & PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM,ZDUM,ZDUM,PSPT0,PSPT0L,
     & PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     & ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM,ZDUM,ZDUM,ZSPT9,ZSPT9L,
     & ZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

!*       2.3   MAP FACTOR

      DO JLON=IST,IEND
        PUT0  (JLON)=PUT0  (JLON)* PGM(JLON)
        PVT0  (JLON)=PVT0  (JLON)* PGM(JLON)
        PUT0L (JLON)=PUT0L (JLON)*(PGM(JLON)**2)
        PVT0L (JLON)=PVT0L (JLON)*(PGM(JLON)**2)
        PDIVT0(JLON)=PDIVT0(JLON)*(PGM(JLON)**2)
        PVORT0(JLON)=PVORT0(JLON)*(PGM(JLON)**2)
        PSPT0L(JLON)=PSPT0L(JLON)* PGM(JLON)
        PSPT0M(JLON)=PSPT0M(JLON)* PGM(JLON)
        ZUT9  (JLON)=ZUT9  (JLON)* PGM(JLON)
        ZVT9  (JLON)=ZVT9  (JLON)* PGM(JLON)
        IF (.NOT.LTWOTL) THEN
          ZDIVT9(JLON)=ZDIVT9(JLON)*(PGM(JLON)**2)
          ZSPT9L(JLON)=ZSPT9L(JLON)* PGM(JLON)
          ZSPT9M(JLON)=ZSPT9M(JLON)* PGM(JLON)
        ENDIF
        POROGL(JLON)=POROGL(JLON)* PGM(JLON)
        POROGM(JLON)=POROGM(JLON)* PGM(JLON)
      ENDDO

!*       2.4   LOCATE SEMI-LAGRANGIAN BUFFERS

      IF (LMESSP) THEN
        IB2 = 1
      ELSE
        IUSE = NSLBCT(6,IPCT)
        IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &   LMLTSK,LLNEWB)
      ENDIF
      ISLB2U1 = 1
      ISLB2V1 = 2
      ISLB2SP1= 3
!  The next two added to allow L2TLFF option:
      ISLB2USI= 4
      ISLB2VSI= 5
!  The next two added to allow LSETTLS option:
      ISLB2URL= 6
      ISLB2VRL= 7
      IF (LSLAG) THEN
        IF (LMESSP) THEN
          IB1 = 1
        ELSE
          IUSE = NSLBCT(5,IPCT)
          IB1  = MGETBUF(IPCT,IUSE,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,
     &     LMLTSK,LLNEWB)
        ENDIF

        ISLBUF1  = 1
        ISLB1U9  = 1
        ISLB1V9  = 2
        ISLB1SP9 = 3
        IF (NWLAG.EQ.1) THEN
          ISLB1U0  = 1
          ISLB1V0  = 2
          ISLB1SP0 = 4
          ISLB1UR0 = 5
          ISLB1VR0 = 6
          ISLBUF1D = 7
        ELSEIF (NWLAG.EQ.3) THEN
          ISLB1U0  = 4
          ISLB1V0  = 5
          ISLB1SP0 = 6
          ISLB1UR0 = 7
          ISLB1VR0 = 8
          ISLBUF1D = 9
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3.    SHALLOW WATER MODEL.
!              --------------------

      IF(LLSHW)THEN

        IF(.NOT.LSLAG) THEN

!*    3.1   EXPLICIT STEP FOR EULERIAN SCHEME.


          DO JROF=IST,IEND
            PB2(JROF,ISLB2U1,IB2)=ZUT9(JROF)*ZTE+ZDT*(
     &            PVORT0(JROF)*PVT0(JROF)
     &           - PVT0L(JROF)*PVT0(JROF)
     &           - PUT0L(JROF)*PUT0(JROF)
     &           +(PUT0 (JROF)*PUT0(JROF)+PVT0(JROF)*PVT0(JROF))*0.5
     &           *PRATATX(JROF)
     &           +PRCORI(JROF)*PVT0(JROF)
     &           -PSPT0L(JROF)               )
            PB2(JROF,ISLB2V1,IB2)=ZVT9(JROF)*ZTE+ZDT*(
     &           -PDIVT0(JROF)*PVT0(JROF)
     &           - PVT0L(JROF)*PUT0(JROF)
     &           + PUT0L(JROF)*PVT0(JROF)
     &           -(PUT0 (JROF)*PUT0(JROF)+PVT0(JROF)*PVT0(JROF))*0.5
     &           *PRATATH(JROF)
     &           -PRCORI(JROF)*PUT0(JROF)
     &           -PSPT0M(JROF)               )
            PB2(JROF,ISLB2SP1,IB2)=ZSPT9(JROF)*ZTE-ZDT*(
     &           PUT0(JROF)*(PSPT0L(JROF)-POROGL(JROF))
     &         + PVT0(JROF)*(PSPT0M(JROF)-POROGM(JROF))
     &         + PDIVT0(JROF)*(PSPT0(JROF)-POROG(JROF)) )
          ENDDO

!*    3.2   SEMI-IMPLICIT ADJUSTMENT FOR EULERIAN SCHEME.

          ZBT=BETADT*0.5*ZDT*ZTE
          DO JROF=IST,IEND
            IF (LSIDG) THEN
              ZBDT(JROF)=ZBT*SIVP(1)
            ELSE
              ZBDT(JROF)=ZBT*SIVP(1)*RSTRET*RSTRET/(PGM(JROF)*PGM(JROF))
            ENDIF
          ENDDO

          DO JROF=IST,IEND
            PB2(JROF,ISLB2SP1,IB2)=PB2(JROF,ISLB2SP1,IB2)
     &          +ZBDT(JROF)*(2.*PDIVT0(JROF)-ZDIVT9(JROF)*RKROMA)
            PB2(JROF,ISLB2U1,IB2)=PB2(JROF,ISLB2U1,IB2)
     &          +ZBT*(2.*PSPT0L(JROF)-ZSPT9L(JROF)*RKROMA)
            PB2(JROF,ISLB2V1,IB2)=PB2(JROF,ISLB2V1,IB2)
     &          +ZBT*(2.*PSPT0M(JROF)-ZSPT9M(JROF)*RKROMA)
            IF (LIMPF) THEN
              PB2(JROF,ISLB2U1,IB2)=PB2(JROF,ISLB2U1,IB2)
     &          -ZBT*PRCORI(JROF)*(2.*PVT0(JROF)-ZVT9(JROF)*RKROMA)
              PB2(JROF,ISLB2V1,IB2)=PB2(JROF,ISLB2V1,IB2)
     &          +ZBT*PRCORI(JROF)*(2.*PUT0(JROF)-ZUT9(JROF)*RKROMA)
            ENDIF
          ENDDO

        ELSE

!*          3.3   SEMI-LAGRANGIAN INITIALIZATIONS FOR SI SCHEME AND
!                 DECENTERING FACTOR.

          ZBT=BETADT*0.5*TDT
          DO JROF=IST,IEND
            IF (LSIDG) THEN
              ZBDT(JROF)=ZBT*SIVP(1)
            ELSE
              ZBDT(JROF)=ZBT*SIVP(1)*RSTRET*RSTRET/(PGM(JROF)*PGM(JROF))
            ENDIF
          ENDDO

          ZESGM=1.-VESL
          ZESGP=1.+VESL
          ZESAM=1.-VESLA
          ZESAP=1.+VESLA

!*          3.4   SEMI-LAGRANGIAN  CONTINUITY EQUATION.

          IF (LTWOTL) THEN

!     Two-time-level scheme:
 
            DO JROF=IST,IEND
 
              ZSPNL=-0.5*TDT*PDIVT0(JROF)*(PSPT0(JROF)-POROG(JROF))
     &                 +ZBDT(JROF)*PDIVT0(JROF)
              IF (LEVGO) THEN
                ZSPNL=ZSPNL+0.5*TDT*(PUT0(JROF)*POROGL(JROF)
     &                          +PVT0(JROF)*POROGM(JROF))
              ENDIF
              ZSPSI=ZBDT(JROF)*PDIVT0(JROF)
              IF (LLFSTEP) THEN
                ZSPNLX=ZSPNL
              ELSE
                IF (LSETTLS) THEN
                  ZSPNLX=2.0*ZSPNL-ZSPNLT9(JROF)
                ELSE
                  ZSPNLX=1.5*ZSPNL-0.5*ZSPNLT9(JROF)   !"normal" value
                ENDIF
!  --------------------------------------------------------------------
!  the following is for the "really 2TL scheme" with lagged phi'*D:
!               ZSPNLX=ZSPNL
!  --------------------------------------------------------------------
              ENDIF  
              ZSPNLT9(JROF)=ZSPNL
              IF (NVLAG.EQ.1) THEN
                PB1(JROF,ISLB1SP9,IB1)=PSPT0(JROF)-ZESGM*ZSPSI
                PB1(JROF,ISLB1SP0,IB1)=2.0*ZSPNLX
                PB2(JROF,ISLB2SP1,IB2)=0.0
              ELSEIF (NVLAG.EQ.3) THEN
                PB1(JROF,ISLB1SP9,IB1)=PSPT0(JROF)
                PB1(JROF,ISLB1SP0,IB1)=ZESAM*ZSPNLX-ZESGM*ZSPSI
                IF (LSETTLS) THEN
                  PB2(JROF,ISLB2SP1,IB2)=ZESAP*ZSPNL
                ELSE
                  PB2(JROF,ISLB2SP1,IB2)=ZESAP*ZSPNLX   !"normal" value
                ENDIF
              ENDIF

            ENDDO

          ELSE

!     Three-time-level scheme:

            IF(NVLAG.EQ.1) THEN

              DO JROF=IST,IEND
                PB1(JROF,ISLB1SP9,IB1)=ZSPT9(JROF)
     &             -ZESGM*ZBDT(JROF)*ZDIVT9(JROF)
     &             +ZESGM*ZBDT(JROF)*PDIVT0(JROF)
                PB1(JROF,ISLB1SP0,IB1)=
     &             -TDT*PDIVT0(JROF)*(PSPT0(JROF)-POROG(JROF))
                IF (LEVGO) THEN
                  PB1(JROF,ISLB1SP0,IB1)=PB1(JROF,ISLB1SP0,IB1)+TDT*
     &             (PUT0(JROF)*POROGL(JROF)+PVT0(JROF)*POROGM(JROF))
                ENDIF
                PB2(JROF,ISLB2SP1,IB2)=ZESGP*ZBDT(JROF)*PDIVT0(JROF)
              ENDDO

            ELSEIF(NVLAG.EQ.2) THEN

              DO JROF=IST,IEND
                ZDDG =0.5*TDT*PDIVT0(JROF)
                ZJM=(1.-ZDDG)/(1.+ZDDG)
                ZJ0=1./(1.+ZDDG)
                PB1(JROF,ISLB1SP9,IB1)=(ZSPT9(JROF)-POROG(JROF))*ZJM
     &             -ZESGM*ZBDT(JROF)*ZDIVT9(JROF)*ZJM
     &             +ZESGM*ZBDT(JROF)*PDIVT0(JROF)*ZJ0
                PB2(JROF,ISLB2SP1,IB2)=POROG(JROF)
     &             +ZESGP*ZBDT(JROF)*PDIVT0(JROF)*ZJ0
                PB1(JROF,ISLB1SP0,IB1)=0.
              ENDDO

            ELSEIF(NVLAG.EQ.3) THEN

              DO JROF=IST,IEND
                PB1(JROF,ISLB1SP9,IB1)=ZSPT9(JROF)
                PB1(JROF,ISLB1SP0,IB1)=
     &             ZESGM*ZBDT(JROF)*(PDIVT0(JROF)-ZDIVT9(JROF))
     &            -0.5*TDT*PDIVT0(JROF)*(PSPT0(JROF)-POROG(JROF))
                PB2(JROF,ISLB2SP1,IB2)=ZESGP*ZBDT(JROF)*PDIVT0(JROF)
     &            -0.5*TDT*PDIVT0(JROF)*(PSPT0(JROF)-POROG(JROF))
                IF (LEVGO) THEN
                  PB1(JROF,ISLB1SP0,IB1)=PB1(JROF,ISLB1SP0,IB1)+0.5*TDT*
     &               (PUT0(JROF)*POROGL(JROF)+PVT0(JROF)*POROGM(JROF))
                  PB2(JROF,ISLB2SP1,IB2)=PB2(JROF,ISLB2SP1,IB2)+0.5*TDT*
     &               (PUT0(JROF)*POROGL(JROF)+PVT0(JROF)*POROGM(JROF))
                ENDIF
              ENDDO

            ENDIF

          ENDIF

          IF (.NOT.LEVGO.AND..NOT.(NVLAG.EQ.2)) THEN

            DO JROF=IST,IEND
              PB1(JROF,ISLB1SP9,IB1)=PB1(JROF,ISLB1SP9,IB1)-POROG(JROF)
              PB2(JROF,ISLB2SP1,IB2)=PB2(JROF,ISLB2SP1,IB2)+POROG(JROF)
            ENDDO

          ENDIF

!*       3.5   MOMENTUM EQUATION AND REAL WIND.

          IF (LTWOTL) THEN

!     Two-time-level scheme:

            DO JROF=IST,IEND
              ZUSI = 0.5*TDT*PSPT0L(JROF)
              ZVSI = 0.5*TDT*PSPT0M(JROF)
              IF (LADVF) THEN
                PB2(JROF,ISLB2U1,IB2) = -PGOMVRL(JROF)
                PB2(JROF,ISLB2V1,IB2) = -PGOMVRM(JROF)
              ELSEIF (LIMPF) THEN
                ZUSI=ZUSI-0.5*TDT*PRCORI(JROF)*PVT0(JROF)
                ZVSI=ZVSI+0.5*TDT*PRCORI(JROF)*PUT0(JROF)
                PB2(JROF,ISLB2U1,IB2) = 0.0
                PB2(JROF,ISLB2V1,IB2) = 0.0
              ENDIF
              IF (LELTRA) THEN
                PB1(JROF,ISLB1UR0,IB1) = PUT0(JROF)
     &                 +0.5*TDT*(PRCORI(JROF)*PVT0(JROF)-PSPT0L(JROF))
                PB1(JROF,ISLB1VR0,IB1) = PVT0(JROF)
     &                 -0.5*TDT*(PRCORI(JROF)*PUT0(JROF)+PSPT0M(JROF))
              ELSE
                IF (LLFSTEP) THEN
                  PB1(JROF,ISLB1UR0,IB1) = PUT0(JROF)
                  PB1(JROF,ISLB1VR0,IB1) = PVT0(JROF)
                ELSE
                  IF (LSETTLS) THEN
! -- the following are for Mariano's "new 2TL scheme":
                    PB1(JROF,ISLB1UR0,IB1) = 2.0*PUT0(JROF)-ZUT9(JROF)
                    PB1(JROF,ISLB1VR0,IB1) = 2.0*PVT0(JROF)-ZVT9(JROF)
                  ELSE
! "normal" values:
                    PB1(JROF,ISLB1UR0,IB1) = 
     &                                   1.5*PUT0(JROF)-0.5*ZUT9(JROF)
                    PB1(JROF,ISLB1VR0,IB1) = 
     &                                   1.5*PVT0(JROF)-0.5*ZVT9(JROF)
                  ENDIF
                ENDIF
              ENDIF
              IF (LSETTLS) THEN
                PB2(JROF,ISLB2URL,IB2) = PUT0(JROF)
                PB2(JROF,ISLB2VRL,IB2) = PVT0(JROF)
              ELSE
                PB2(JROF,ISLB2URL,IB2) = PB1(JROF,ISLB1UR0,IB1)
                PB2(JROF,ISLB2VRL,IB2) = PB1(JROF,ISLB1VR0,IB1)
              ENDIF
              PB2(JROF,ISLB2USI,IB2) = ZUSI
              PB2(JROF,ISLB2VSI,IB2) = ZVSI
              IF (NWLAG.EQ.1) THEN
                PB1(JROF,ISLB1U9,IB1) = PUT0(JROF)-ZESGM*ZUSI
                PB1(JROF,ISLB1V9,IB1) = PVT0(JROF)-ZESGM*ZVSI
              ELSEIF (NWLAG.EQ.3) THEN
                PB1(JROF,ISLB1U9,IB1) = PUT0(JROF) 
                PB1(JROF,ISLB1V9,IB1) = PVT0(JROF) 
                PB1(JROF,ISLB1U0,IB1) = -ZESGM*ZUSI
                PB1(JROF,ISLB1V0,IB1) = -ZESGM*ZVSI
              ENDIF
            ENDDO

          ELSE

!     Three-time-level scheme:

            DO JROF=IST,IEND
              ZUR(JROF) = ZESGM*ZBT*(PSPT0L(JROF)-ZSPT9L(JROF))
     &            -ZESAM*0.5*TDT*PSPT0L(JROF)
              ZVR(JROF) = ZESGM*ZBT*(PSPT0M(JROF)-ZSPT9M(JROF))
     &            -ZESAM*0.5*TDT*PSPT0M(JROF)
              PB2(JROF,ISLB2U1,IB2) = ZESGP*ZBT*PSPT0L(JROF)
     &            -ZESAP*0.5*TDT*PSPT0L(JROF)
              PB2(JROF,ISLB2V1,IB2) = ZESGP*ZBT*PSPT0M(JROF)
     &            -ZESAP*0.5*TDT*PSPT0M(JROF)
              IF (LADVF) THEN
                PB2(JROF,ISLB2U1,IB2) = PB2(JROF,ISLB2U1,IB2)
     &              -PGOMVRL(JROF)
                PB2(JROF,ISLB2V1,IB2) = PB2(JROF,ISLB2V1,IB2)
     &              -PGOMVRM(JROF)
              ELSE
                ZUR(JROF)=
     &              ZUR(JROF)+ZESAM*0.5*TDT*PRCORI(JROF)*PVT0(JROF)
                ZVR(JROF)=
     &              ZVR(JROF)-ZESAM*0.5*TDT*PRCORI(JROF)*PUT0(JROF)
                PB2(JROF,ISLB2U1,IB2) = PB2(JROF,ISLB2U1,IB2)
     &              +ZESAP*0.5*TDT*PRCORI(JROF)*PVT0(JROF)
                PB2(JROF,ISLB2V1,IB2) = PB2(JROF,ISLB2V1,IB2)
     &              -ZESAP*0.5*TDT*PRCORI(JROF)*PUT0(JROF)
              ENDIF
              IF (LIMPF) THEN
                ZUR(JROF) = ZUR(JROF)
     &            -ZESGM*ZBT*PRCORI(JROF)*(PVT0(JROF)-ZVT9(JROF))
                ZVR(JROF) = ZVR(JROF)
     &            +ZESGM*ZBT*PRCORI(JROF)*(PUT0(JROF)-ZUT9(JROF))
                PB2(JROF,ISLB2U1,IB2) = PB2(JROF,ISLB2U1,IB2)
     &            -ZESGP*ZBT*PRCORI(JROF)*PVT0(JROF)
                PB2(JROF,ISLB2V1,IB2) = PB2(JROF,ISLB2V1,IB2)
     &            +ZESGP*ZBT*PRCORI(JROF)*PUT0(JROF)
              ENDIF
              PB1(JROF,ISLB1UR0,IB1) = PUT0(JROF)
              PB1(JROF,ISLB1VR0,IB1) = PVT0(JROF)
              PB2(JROF,ISLB2URL,IB2) = PUT0(JROF)
              PB2(JROF,ISLB2VRL,IB2) = PVT0(JROF)
            ENDDO

            IF (NWLAG.EQ.1) THEN

              DO JROF=IST,IEND
                PB1(JROF,ISLB1U9,IB1) = ZUT9(JROF)+ZUR(JROF) 
                PB1(JROF,ISLB1V9,IB1) = ZVT9(JROF)+ZVR(JROF) 
              ENDDO

            ELSEIF (NWLAG.EQ.3) THEN

              DO JROF=IST,IEND
                PB1(JROF,ISLB1U9,IB1) = ZUT9(JROF) 
                PB1(JROF,ISLB1V9,IB1) = ZVT9(JROF) 
                PB1(JROF,ISLB1U0,IB1) = ZUR(JROF)
                PB1(JROF,ISLB1V0,IB1) = ZVR(JROF)
              ENDDO

            ENDIF

          ENDIF

          IF (LADVF.AND..NOT.LCORAN) THEN
            DO JROF=IST,IEND
              PB1(JROF,ISLB1U9,IB1)=PB1(JROF,ISLB1U9,IB1)+PGOMVRL(JROF)
              PB1(JROF,ISLB1V9,IB1)=PB1(JROF,ISLB1V9,IB1)+PGOMVRM(JROF)
            ENDDO
          ENDIF

        ENDIF

!     ------------------------------------------------------------------

!*       4.    VORTICITY EQUATION MODEL.
!              -------------------------

      ELSEIF(LLVEQ)THEN
        DO JROF=IST,IEND
          PB2(JROF,ISLB2U1,IB2)=ZUT9(JROF)*ZTE+ZDT*(
     &         PVORT0(JROF)*PVT0(JROF)
     &        - PVT0L(JROF)*PVT0(JROF)
     &        - PUT0L(JROF)*PUT0(JROF)
     &        +(PUT0 (JROF)*PUT0(JROF)+PVT0(JROF)*PVT0(JROF))*0.5
     &            *PRATATX(JROF)
     &        +PRCORI(JROF)*PVT0(JROF)    )
          PB2(JROF,ISLB2V1,IB2)=ZVT9(JROF)*ZTE+ZDT*(
     &        -PDIVT0(JROF)*PVT0(JROF)
     &        - PVT0L(JROF)*PUT0(JROF)
     &        + PUT0L(JROF)*PVT0(JROF)
     &        -(PUT0 (JROF)*PUT0(JROF)+PVT0(JROF)*PVT0(JROF))*0.5
     &            *PRATATH(JROF)
     &        -PRCORI(JROF)*PUT0(JROF)    )
          PB2(JROF,ISLB2SP1,IB2)=0.
        ENDDO

!     ------------------------------------------------------------------

!*       5.    LINEAR GRAVITY WAVE MODEL.
!              ---------------------------


      ELSEIF(LLGRW)THEN
        DO JROF=IST,IEND
          PB2(JROF,ISLB2U1,IB2) =ZUT9(JROF)*ZTE -PSPT0L(JROF) *ZDT
          PB2(JROF,ISLB2V1,IB2) =ZVT9(JROF)*ZTE -PSPT0M(JROF) *ZDT
          PB2(JROF,ISLB2SP1,IB2)=ZSPT9(JROF)*ZTE
     &          -SIVP(1)*ZDT*PDIVT0(JROF)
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
        IF (.NOT.LTWOTL) THEN
          ZDIVT9(JROF)=ZDIVT9(JROF)/(PGM(JROF)**2)
          ZSPT9L(JROF)=ZSPT9L(JROF)/ PGM(JROF)
          ZSPT9M(JROF)=ZSPT9M(JROF)/ PGM(JROF)
        ENDIF
        POROGL(JROF)=POROGL(JROF)/ PGM(JROF)
        POROGM(JROF)=POROGM(JROF)/ PGM(JROF)
      ENDDO

!     ------------------------------------------------------------------

!*       7.    TIME FILTER (PART 1)
!              --------------------

      CALL GPTF1(IST,IEND,LLLSTEP,
     & PUT0,PVT0,ZDUM,ZDUM,ZDUM,PDIVT0,ZDUM,ZDUM,ZDUM,PSPT0,PSPT0L,
     & PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     & ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDIVT9,ZDUM,ZDUM,ZDUM,ZSPT9,ZSPT9L,
     & ZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

      LLWRITE=.NOT.LLLSTEP
      IF(LLWRITE) THEN
        CALL SC2WRT9(ISTC,IENDC,KSTGLO-1,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZSPT9
     &   ,ZDUM,ZDUM,ZSPT9L,ZSPT9M
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM
     &   ,ZDUM,ZDUM,ZDUM,ZDUM,ZSPNLT9,ZDUM,ZDUM,ZDUM )
      ENDIF


!     ------------------------------------------------------------------

!*       8.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------
      IF(LSLAG.AND..NOT.LMESSP) THEN

        IF (LCUD) THEN
          IBFLB = NFLDSLB1 - NBFLDA
        ELSE
          IBFLB = NFLDSLB1
        ENDIF

        CALL EXTMERB(KGL1,KGL2,NPROMA,IBFLB,NDGSA,NDGEN,NSTABUF,
     &             NLOEN,PB1(1,ISLBUF1,IB1))

        IF (LCUD) THEN
          CALL LACUDL(NPROMA,KGL1,KGL2,NBFLDA,NSTABUF(KGL1),NLOEN(KGL1)
     &                ,NDLSUR,RCUDWL
     &       ,PB1(1,ISLBUF1,IB1),PB1(1,ISLBUF1D,IB1))
          CALL EXTMERB(KGL1,KGL2,NPROMA,NBFLDA
     &                 ,NDGSA,NDGEN,NSTABUF, NLOEN
     &                 ,PB1(1,ISLBUF1D,IB1))
        ENDIF

        DO JGL=KGL1,KGL2

          CALL INIPEX(JGL,LRPOLE,NDGL,NDGSUR,IX,IY)

          IF(IX.NE.-999)THEN
            IPCTY=NLATPBF(IY)
            IUSEY=NSLBCT(5,IPCTY)
            IB1Y=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,
     &               NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
            CALL EXTPOLB(IX,IY,NPROMA,NFLDSLB1,NSTABUF,NLOEN(IX),
     &          PB1(1,ISLBUF1,IB1),PB1(1,ISLBUF1,IB1Y),RPARSL1)

            CALL EXTMERB(IY,IY,NPROMA,NFLDSLB1,NDGSA,NDGEN,
     &          NSTABUF,NLOEN,PB1(1,ISLBUF1,IB1Y))
          ENDIF

        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPG2
