      SUBROUTINE CPGTL(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,PB2,
     & PRCORI,PGM,PGEMU,PGELAM,PRATATH,PRATATX,POROG,
     & PVORT0,PDIVT0,PUT0,PVT0,PTT0,PQT0,PO3T0,PSVT0,PSPT0,
     & PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L,PSVT0L,PSPT0L,
     & PTT0M,PQT0M,PO3T0M,PSVT0M,PSPT0M,
     & PVORT5,PDIVT5,PUT5,PVT5,PTT5,PQT5,PO3T5,PSVT5,PSPT5,
     & PUT5L,PVT5L,PTT5L,PQT5L,PO3T5L,PSVT5L,PSPT5L,
     & PTT5M,PQT5M,PO3T5M,PSVT5M,PSPT5M,
     & PRAB3C,PRAB4C,PRAB6C,PRAB3N,PRAB4N,PRAB6N,
     & PRAT1C,PRAT2C,PRAT3C,PRAT4C,PRAT5C,
     & PRAT1N,PRAT2N,PRAT3N,PRAT4N,PRAT5N,
     & PCOR,PAC )



      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NFPASS   ,NPROMA   ,
     &            NG2D9    ,NG3D9    ,NPROMM   ,LVOR     ,LGRAQ    ,
     &            LUVDER   ,LSPO3
      USE YOMCT0   , ONLY : LMLTSK   ,LIOGP5   ,LSLAG    ,LMESSP   ,
     &            LRUBC 
      USE YOMCT2   , ONLY : NSTOP2
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCST   , ONLY : RD       ,RV
      USE YOMDYN   , ONLY : NLOSP    ,TDT
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,
     &            NSTTYP   ,RSTRET
      USE YOMRIP   , ONLY : RIP0
      USE YOMLUN   , ONLY : NULOUT
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP5 ,NEXPBGP5
      USE YOMSC2   , ONLY : NSLBCT   ,NDIST    ,NDIEND   ,NCIST    ,
     &            NCIEND   ,NBFPSL2  ,NLATPBF  ,NLOCKSL2 ,NSLB2    ,
     &            NFLDSLB2 ,NSLB2EV
      USE YOMPHY   , ONLY : LOZONE
      USE YOMGP5B  , ONLY : NLENGP5B ,GP5BUF   ,NSTAGP5B
      USE YOMPHY2  , ONLY : TSPHY
      USE YOMPHY3  , ONLY : RII0
      USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS
      USE YOMIOP   , ONLY : NG3D95   ,NG2D95   ,NG2DS5
      USE YOPHLC   , ONLY : NVDFLC   ,LSPHLC
      USE YOMDPHY  , ONLY : NGP5     ,NTSSG
      USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,
     &            MSLB2O31 ,MSLB2SV1 ,MSLB2SP1 ,MSLB2U9  ,MSLB2V9  ,
     &            MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,
     &            MSLB2A9  ,MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,
     &            MSLB2SPSI
      USE PTRGPD5  , ONLY : MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFGETRL5,
     &            MVFITM5  ,MVFVEG5  ,MVFVRLAN5,MVFVRLDI5

#ifdef DOC
!**** *CPGTL* - Tan. lin. grid point calculations.

!     Purpose.
!     --------
!           Tan. lin. grid point calculations.

!**   Interface.
!     ----------
!        *CALL* *CPGTL(...)*

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration of work
!        KGL1,KGL2 : first and last latitude of computations
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        PB2       : Semi-Lagrangian buffer 2
!        PRCORI    : Coriolis force
!        PGM       : Weighting factor
!        PRATATH   : RA*TAN(THETA) on real sphere
!        PRATATX   : Curvature term for LAM (for u eq.)
!        POROG     : Orography 
!        PVORT0    : vorticity  time t
!        PDIVT0    : divergence  time t
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : humidity time t
!        PO3T0     : ozone time t
!        PSVT0     : passiv scalars time t
!        PSPT0     : surface pressure variable time t
!   --  longitudinal derivatives ---
!        PUT0L     : zonal wind time t
!        PVT0L     : meridional wind time t
!        PTT0L     : temperature time t
!        PQT0L     : humidity time t
!        PO3T0L    : ozone time t
!        PSVT0L    : passiv scalars time t
!        PSPT0L    : surface pressure variable time t
!   --  meridional derivatives ---
!        PTT0M     : temperature time t
!        PQT0M     : humidity time t
!        PO3T0M    : ozone time t
!        PSVT0M    : passiv scalars time t
!        PSPT0M    : surface pressure variable time t
!   same thing but for trajectory.
!        PVORT5    : vorticity  time t
!        PDIVT5    : divergence  time t
!        PUT5      : zonal wind time t
!        PVT5      : meridional wind time t
!        PTT5      : temperature time t
!        PQT5      : humidity time t
!        PO3T5     : ozone time t
!        PSVT5     : passiv scalars time t
!        PSPT5     : surface pressure variable time t
!   --  longitudinal derivatives ---
!        PUT5L     : zonal wind time t
!        PVT5L     : meridional wind time t
!        PTT5L     : temperature time t
!        PQT5L     : humidity time t
!        PO3T5L    : ozone time t
!        PSVT5L    : passiv scalars time t
!        PSPT5L    : surface pressure variable time t
!   --  meridional derivatives ---
!        PTT5M     : temperature time t
!        PQT5M     : humidity time t
!        PO3T5M    : ozone time t
!        PSVT5M    : passiv scalars time t
!        PSPT5M    : surface pressure variable time t

! - CONSTANTES FOR SIMPLIFIED RADIATION SCHEME

! PAC       : Curtis matrix for thermal radiation for clear sky
! PCOR      : correction for cloudiness for thermal radiation

! PRAB3C    : clear-sky parallel/diffuse reflectivity.  ---    
! PRAB4C    : clear-sky diffuse transmissivity.            | equivalent
! PRAB6C    : clear-sky diffuse reflectivity.              | coefficients
! PRAB3N    : cloudy parallel/diffuse reflectivity.        | from bottom 
! PRAB4N    : cloudy diffuse transmissivity.               | to given 
! PRAB6N    : cloudy diffuse reflectivity.              ---  level

! PRAT1C    : clear-sky parallel transmissivity.        ---
! PRAT2C    : clear-sky parallel/diffuse transmissivity.   | 
! PRAT3C    : clear-sky parallel/diffuse reflectivity.     | 
! PRAT4C    : clear-sky diffuse transmissivity.            | equivalent
! PRAT5C    : clear-sky diffuse reflectivity.              | coefficients
! PRAT1N    : cloudy parallel transmissivity.              | from top 
! PRAT2N    : cloudy parallel/diffuse transmissivity.      | to given 
! PRAT3N    : cloudy parallel/diffuse reflectivity.        | level
! PRAT4N    : cloudy diffuse transmissivity.               |
! PRAT5N    : cloudy diffuse reflectivity.              ---   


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
!        Original     : 88-02-04
!        J.N. Thepaut : 89-04-07 Modifications for IO scheme.
!        V.Ducrocq    : 92-07-08 Introduction of a new curvature term
!                                and modify the call to CPDYNTL
!        E.Bazile     : 94-05-16 Modif for the call GPRCP,GPRCPTL (Liquid Water)
!        R. EL Khatib : 93-11-10 Interface to GPTF1/GPTF2
!        K. YESSAD    : Oct 95   Redimensioning of Z(X)NLT9 for 2TL SL
!                                scheme.
!        L. Isaksen   : 96-02-02 Message passing option added
!        M. Janiskova : 96-11-25 Call for simplified phys.par.
!        J.F. Mahfouf : 97-02-25 Initialisation of SL buffers at t-dt
!        J.M. Piriou  : 97-08-21 APLPARSTL's arguments lock.
!        E. Holm      : 98-01-14 Included ozone
!        F. Veerse    : 97-11-13 Dimensions of ZUNTL9,ZVNLT9,ZTNLT9,ZSPNLT9
!        R. El Khatib : 97-12-23 PEVT0 ,LRUBC in GPCTY
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF

!     Control of parametrizations
!     ---------------------------
!     Simplified phys.param. switches
!     -------------------------------
!     ECMWF physics switches
!     ----------------------
!     Surface fields and geographical constants

      REAL PB2  (NPROMA,NFLDSLB2,NSLB2)
      REAL PRCORI (NPROMA )
      REAL PGEMU  (NPROMA)
      REAL PGELAM (NPROMA)
      REAL PGM    (NPROMA )
      REAL PRATATH(NPROMA )
      REAL PRATATX(NPROMA)
      REAL POROG  (NPROMA )
      REAL PVORT0(NPROMA,NFLEVG)
      REAL PDIVT0(NPROMA,NFLEVG)
      REAL PUT0(NPROMA,NFLEVG)
      REAL PVT0(NPROMA,NFLEVG)
      REAL PTT0(NPROMA,NFLEVG)
      REAL PQT0(NPROMA,NFLEVG)
      REAL PO3T0(NPROMA,NFLEVG)
      REAL PSVT0(NPROMA,NFLEVG,NFPASS)
      REAL PSPT0(NPROMA)
      REAL PUT0L(NPROMA,NFLEVG)
      REAL PVT0L(NPROMA,NFLEVG)
      REAL PTT0L(NPROMA,NFLEVG)
      REAL PQT0L(NPROMA,NFLEVG)
      REAL PO3T0L(NPROMA,NFLEVG)
      REAL PSVT0L(NPROMA,NFLEVG,NFPASS)
      REAL PSPT0L(NPROMA)
      REAL PTT0M(NPROMA,NFLEVG)
      REAL PQT0M(NPROMA,NFLEVG)
      REAL PO3T0M(NPROMA,NFLEVG)
      REAL PSVT0M(NPROMA,NFLEVG,NFPASS)
      REAL PSPT0M(NPROMA)
      REAL PVORT5(NPROMA,NFLEVG)
      REAL PDIVT5(NPROMA,NFLEVG)
      REAL PUT5(NPROMA,NFLEVG)
      REAL PVT5(NPROMA,NFLEVG)
      REAL PTT5(NPROMA,NFLEVG)
      REAL PQT5(NPROMA,NFLEVG)
      REAL PO3T5(NPROMA,NFLEVG)
      REAL PSVT5(NPROMA,NFLEVG,NFPASS)
      REAL PSPT5(NPROMA)
      REAL PUT5L(NPROMA,NFLEVG)
      REAL PVT5L(NPROMA,NFLEVG)
      REAL PTT5L(NPROMA,NFLEVG)
      REAL PQT5L(NPROMA,NFLEVG)
      REAL PO3T5L(NPROMA,NFLEVG)
      REAL PSVT5L(NPROMA,NFLEVG,NFPASS)
      REAL PSPT5L(NPROMA)
      REAL PTT5M(NPROMA,NFLEVG)
      REAL PQT5M(NPROMA,NFLEVG)
      REAL PO3T5M(NPROMA,NFLEVG)
      REAL PSVT5M(NPROMA,NFLEVG,NFPASS)
      REAL PSPT5M(NPROMA)

      REAL PAC(NPROMM,(NFLEVG+1)*(NFLEVG+1))
      REAL PCOR(NPROMM,NFLEVG)

      REAL PRAB3C(NPROMM,NFLEVG),PRAB3N(NPROMM,NFLEVG),
     &     PRAB4C(NPROMM,NFLEVG),PRAB4N(NPROMM,NFLEVG),
     &     PRAB6C(NPROMM,NFLEVG),PRAB6N(NPROMM,NFLEVG)
      REAL PRAT1C(NPROMM,NFLEVG),PRAT1N(NPROMM,NFLEVG),
     &     PRAT2C(NPROMM,NFLEVG),PRAT2N(NPROMM,NFLEVG),
     &     PRAT3C(NPROMM,NFLEVG),PRAT3N(NPROMM,NFLEVG),
     &     PRAT4C(NPROMM,NFLEVG),PRAT4N(NPROMM,NFLEVG),
     &     PRAT5C(NPROMM,NFLEVG),PRAT5N(NPROMM,NFLEVG)

!     ------------------------------------------------------------------

!     Local arrays.
!     -------------

!     time 0.

      REAL ZRT0  (NPROMA,NFLEVG)
      REAL ZRT0L (NPROMA,NFLEVG),ZRT0M (NPROMA,NFLEVG)

      REAL ZSPT0 (NPROMA),ZSPT0L(NPROMA),ZSPT0M(NPROMA)
      REAL ZSPT9 (NPROMA),ZSPT9L(NPROMA),ZSPT9M(NPROMA)


!     time 5.

      REAL ZRT5  (NPROMA,NFLEVG)
      REAL ZRT5L (NPROMA,NFLEVG),ZRT5M (NPROMA,NFLEVG)

!     time 9.

!     SEMILAGRANGIAN BUFFERS

      REAL ZDIVT9  (NPROMA,NFLEVG)
      REAL ZUT9    (NPROMA,NFLEVG)
      REAL ZVT9    (NPROMA,NFLEVG)
      REAL ZTT9    (NPROMA,NFLEVG)
      REAL ZQT9    (NPROMA,NFLEVG)
      REAL ZO3T9   (NPROMA,NFLEVG)
      REAL ZLT9    (NPROMA,NFLEVG)
      REAL ZIT9    (NPROMA,NFLEVG)
      REAL ZAT9    (NPROMA,NFLEVG)
      REAL ZSVT9   (NPROMA,NFLEVG,NFPASS)
      REAL ZZSPT9  (NPROMA)
      REAL ZTT9L   (NPROMA,NFLEVG)
      REAL ZTT9M   (NPROMA,NFLEVG)
      REAL ZZSPT9L (NPROMA)
      REAL ZZSPT9M (NPROMA)
      REAL ZSPD9   (NPROMA,NFLEVG)
      REAL ZSVD9   (NPROMA,NFLEVG)
      REAL ZSPD9L  (NPROMA,NFLEVG)
      REAL ZSVD9L  (NPROMA,NFLEVG)
      REAL ZSPD9M  (NPROMA,NFLEVG)
      REAL ZSVD9M  (NPROMA,NFLEVG)
      REAL ZEDOTT9 (NPROMA,NFLEVG)
      REAL ZUNLT9  (NPROMA,NFLEVG,2)
      REAL ZVNLT9  (NPROMA,NFLEVG,2)
      REAL ZTNLT9  (NPROMA,NFLEVG,2)
      REAL ZSPNLT9 (NPROMA,NFLEVG,2)

!     === COMPUTED BY GPPRE AND GPPRETL ===
! ZPRE0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE0F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

      REAL ZPRE0(NPROMA,0:NFLEVG),ZPRE0F(NPROMA,NFLEVG)

! ZPRE5  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE5F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

      REAL ZPRE5(NPROMA,0:NFLEVG),ZPRE5F(NPROMA,NFLEVG)
      REAL ZPRE95(NPROMM,0:NFLEVG),ZPRE95F(NPROMM,NFLEVG)

! ZPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

      REAL ZPRE9(NPROMA,0:NFLEVG),ZPRE9F(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPXYB AND GPXYBTL ===
! ZDELP0 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP0: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR0 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH0 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR0 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE0 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP0  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

      REAL ZDELP0(NPROMA,0:NFLEVG+1),ZRDELP0(NPROMA,NFLEVG)
      REAL ZLNPR0(NPROMA,  NFLEVG  ),ZALPH0 (NPROMA,NFLEVG)
      REAL ZRTGR0(NPROMA,  NFLEVG  )
      REAL ZRPRE0(NPROMA,  NFLEVG  ),ZRPP0(NPROMA,NFLEVG)
! ZDELP5 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP5: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR5 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH5 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR5 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE5 : (NPROMA,  NFLEVG  )   ; INVERSE OF SURFACE PRESSURE
! ZRPP5  : (NPROMA,  NFLEVG  )   ; INVERSE OF P(j)*P(j-1)

      REAL ZDELP5(NPROMA,0:NFLEVG+1),ZRDELP5(NPROMA,NFLEVG)
      REAL ZLNPR5(NPROMA,  NFLEVG  ),ZALPH5 (NPROMA,NFLEVG)
      REAL ZRTGR5(NPROMA,  NFLEVG  )
      REAL ZRPRE5(NPROMA,  NFLEVG  ),ZRPP5  (NPROMA,NFLEVG)

      REAL ZDELP95(NPROMM,0:NFLEVG+1),ZRDELP95(NPROMM,NFLEVG)
      REAL ZLNPR95(NPROMM,  NFLEVG  ),ZALPH95 (NPROMM,NFLEVG)
      REAL ZRTGR95(NPROMM,  NFLEVG  )
      REAL ZRPRE95(NPROMM,  NFLEVG  ),ZRPP95  (NPROMM,NFLEVG)

! ZDELP9 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP9: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR9 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH9 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR9 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE9 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP9  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

      REAL ZDELP9(NPROMA,0:NFLEVG+1),ZRDELP9(NPROMA,NFLEVG)
      REAL ZLNPR9(NPROMA,  NFLEVG  ),ZALPH9 (NPROMA,NFLEVG)
      REAL ZRTGR9(NPROMA,  NFLEVG  )
      REAL ZRPRE9(NPROMA,  NFLEVG  ),ZRPP9(NPROMA,NFLEVG)


!     ==== COMPUTED BY GPRCP AND GPRCPTL ===
! ZR0    : (NPROMA,NFLEVG)       ; R
! ZCP0   : (NPROMA,NFLEVG)       ; CP
! ZKAP0  : (NPROMA,NFLEVG)       ; R/CP

      REAL ZR0(NPROMA,NFLEVG),ZCP0(NPROMA,NFLEVG),ZKAP0(NPROMA,NFLEVG)

! ZR5    : (NPROMA,NFLEVG)       ; R
! ZCP5   : (NPROMA,NFLEVG)       ; CP
! ZKAP5  : (NPROMA,NFLEVG)       ; R/CP

      REAL ZR5(NPROMA,NFLEVG),ZCP5(NPROMA,NFLEVG),ZKAP5(NPROMA,NFLEVG)
      REAL ZR95(NPROMM,NFLEVG),ZCP95(NPROMM,NFLEVG)
      REAL ZKAP95(NPROMM,NFLEVG)

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP
! ZKAP9  : (NPROMA,NFLEVG)       ; R/CP

      REAL ZR9(NPROMA,NFLEVG),ZCP9(NPROMA,NFLEVG),ZKAP9(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPGRPTL ===

! ZSGRTL  :  (NPROMA,  NFLEVG  ) ; terme de force de pression
! ZSGRTM  :  (NPROMA,  NFLEVG  )

      REAL ZSGRTL(NPROMA,  NFLEVG  ), ZSGRTM(NPROMA,  NFLEVG)


!     ==== COMPUTED BY GPGEO AND GPGEOTL ===
! ZPHI0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF0 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

      REAL ZPHI0(NPROMA,0:NFLEVG),ZPHIF0(NPROMA,NFLEVG)

! ZPHI9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

      REAL ZPHI9(NPROMA,0:NFLEVG),ZPHIF9(NPROMA,NFLEVG)

! ZPHI5  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF5 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

      REAL ZPHI5(NPROMA,0:NFLEVG),ZPHIF5(NPROMA,NFLEVG)
      REAL ZPHI95(NPROMM,0:NFLEVG),ZPHIF95(NPROMM,NFLEVG)

!     ==== COMPUTED BY GPCTY AND GPCTYTL ===
! ZEVEL0 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL0 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV0 : (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
! ZDIVP0 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)
!     ==== COMPUTED BY GPCTY ONLY ===
! ZEVT0  : (NPROMA)              : ETA DOT D P/D ETA AT THE TOP

      REAL ZEVEL0(NPROMA,0:NFLEVG)
      REAL ZSDIV0(NPROMA,0:NFLEVG)
      REAL ZVVEL0(NPROMA,  NFLEVG)
      REAL ZDIVP0(NPROMA,  NFLEVG)
      REAL ZEVT0(NPROMA)

! ZEVEL5 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL5 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV5 : (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
! ZDIVP5 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)

      REAL ZEVEL5(NPROMA,0:NFLEVG)
      REAL ZSDIV5(NPROMA,0:NFLEVG)
      REAL ZVVEL5(NPROMA,  NFLEVG)
      REAL ZDIVP5(NPROMA,  NFLEVG)

! ZEVEL9 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL9 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV9 : (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
! ZDIVP9 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)

      REAL ZEVEL9(NPROMA,0:NFLEVG)
      REAL ZSDIV9(NPROMA,0:NFLEVG)
      REAL ZVVEL9(NPROMA,  NFLEVG)
      REAL ZDIVP9(NPROMA,  NFLEVG)

!     ==== COMPUTED BY CPGTL ===
! ZKENE0 : (NPROMA,NFLEVG)      ; Kinetic energy by unit of mass time 0
! ZPRE0L  : (NPROMA)            ; E-O derivative of Ps ,time 0
! ZPRE0M  : (NPROMA)            ; N-S derivative of Ps ,time 0

      REAL ZKENE0(NPROMA,NFLEVG)
      REAL ZPRE0L(NPROMA),ZPRE0M(NPROMA)
      REAL ZPRE5L(NPROMA),ZPRE5M(NPROMA)

      REAL ZDUM(NPROMA,NFLEVG)
      REAL ZGP5(NPROMA,NGP5)

!     ==== COMPUTED BY CPPHINPTL ====
! ZMU0 : (NPROMA)          ; SOLAR ANGLE
! ZCVGQ: (NPROMA,NFLEVG)    ; CONVERGENCE OF HUMIDITY

      REAL ZMU0(NPROMM),ZCVGQ(NPROMM,NFLEVG)

! ZCVGQ5: (NPROMA,NFLEV)    ; CONVERGENCE OF HUMIDITY

      REAL ZCVGQ5(NPROMM,NFLEVG)

!     ==== FIELDS FOR SIMPL.PHYS.PARAM. ====

      REAL ZUT95(NPROMM,NFLEVG),ZVT95(NPROMM,NFLEVG),
     &     ZTT95(NPROMM,NFLEVG),ZQT95(NPROMM,NFLEVG)
      REAL ZPSPT95(NPROMM)
!CC
      REAL ZDIFCQ(NPROMM,0:NFLEVG), ZDIFCS(NPROMM,0:NFLEVG)
      REAL ZDIFTQ(NPROMM,0:NFLEVG), ZDIFTS(NPROMM,0:NFLEVG)
      REAL ZFCCQN(NPROMM,0:NFLEVG), ZFCCQL(NPROMM,0:NFLEVG)
      REAL ZFCSQN(NPROMM,0:NFLEVG), ZFCSQL(NPROMM,0:NFLEVG)
      REAL ZFPLCL(NPROMM,0:NFLEVG), ZFPLCN(NPROMM,0:NFLEVG)
      REAL ZFPLSL(NPROMM,0:NFLEVG), ZFPLSN(NPROMM,0:NFLEVG)
      REAL ZFRSO (NPROMM,0:NFLEVG,NTSSG+1)
      REAL ZFRTH (NPROMM,0:NFLEVG,NTSSG+1)
      REAL ZSTRCU(NPROMM,0:NFLEVG), ZSTRCV(NPROMM,0:NFLEVG)
      REAL ZSTRDU(NPROMM,0:NFLEVG), ZSTRDV(NPROMM,0:NFLEVG)
      REAL ZSTRTU(NPROMM,0:NFLEVG), ZSTRTV(NPROMM,0:NFLEVG)
      REAL ZFDIS (NPROMA,0:NFLEVG)

      REAL ZDIFCQ5(NPROMM,0:NFLEVG), ZDIFCS5(NPROMM,0:NFLEVG)
      REAL ZDIFTQ5(NPROMM,0:NFLEVG), ZDIFTS5(NPROMM,0:NFLEVG)
      REAL ZFCCQN5(NPROMM,0:NFLEVG), ZFCCQL5(NPROMM,0:NFLEVG)
      REAL ZFCSQN5(NPROMM,0:NFLEVG), ZFCSQL5(NPROMM,0:NFLEVG)
      REAL ZFPLCL5(NPROMM,0:NFLEVG), ZFPLCN5(NPROMM,0:NFLEVG)
      REAL ZFPLSL5(NPROMM,0:NFLEVG), ZFPLSN5(NPROMM,0:NFLEVG)
      REAL ZFRSO5 (NPROMM,0:NFLEVG,NTSSG+1)
      REAL ZFRTH5 (NPROMM,0:NFLEVG,NTSSG+1)
      REAL ZSTRCU5(NPROMM,0:NFLEVG), ZSTRCV5(NPROMM,0:NFLEVG)
      REAL ZSTRDU5(NPROMM,0:NFLEVG), ZSTRDV5(NPROMM,0:NFLEVG)
      REAL ZSTRTU5(NPROMM,0:NFLEVG), ZSTRTV5(NPROMM,0:NFLEVG)
!CC
      REAL ZTENDU(NPROMM,NFLEVG), ZTENDV(NPROMM,NFLEVG)
      REAL ZTENDH(NPROMM,NFLEVG), ZTENDQ(NPROMM,NFLEVG)

      REAL ZTENDU5(NPROMM,NFLEVG), ZTENDV5(NPROMM,NFLEVG)
      REAL ZTENDH5(NPROMM,NFLEVG), ZTENDQ5(NPROMM,NFLEVG)

      REAL ZQS (NPROMM),ZTS (NPROMM),ZSNS(NPROMM)
      REAL ZQS1(NPROMM),ZTS1(NPROMM),ZSNS1(NPROMM)


      INTERFACE
#include "sc2rdg.h"
#include "mgetbuf.h"
      END INTERFACE
!     ------------------------------------------------------------------

!*       1.    Interface to global arrays/work files.
!              --------------------------------------
      CALL TSKVAL(ITASK,IGPTSK)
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
!     IF(CDCONF.EQ.'E'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'M') THEN
!        LLFSTEP=.TRUE.
!        LLLSTEP=.TRUE.
!     ENDIF
! Adiabatic NNMI iteration
      LLADNMI= CDCONF.EQ.'E' .OR. CDCONF.EQ.'F'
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

!*             Read of stored model trajectory at t-dt
!              ---------------------------------------

      IF (LTRAJPS.AND..NOT.LLADNMI) THEN
        IFIELDS=NG3D95*NFLEVG+NG2D95
        CALL RDPHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,
     &                 ZUT95,ZVT95,ZTT95,ZQT95,ZPSPT95)
        CALL RDPHTRSF(NSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,
     &                ZQS,ZTS,ZSNS)
        KSTEP=NSTEP+1
        CALL RDPHTRSF(KSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,
     &                ZQS1,ZTS1,ZSNS1)

      ENDIF

!*       1.1   T-DT INCLUDING PART 2 OF TIME FILTER

      LLREAD=.NOT.LLFSTEP
      IFLDT9=NG3D9*NFLEVG+NG2D9
      IF(LLREAD) THEN
        CALL SC2RDT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZZSPT9
     &   ,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M
     &   ,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M
     &   ,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZDUM,ZDUM,ZDUM )
      ENDIF

      CALL GPTF2(IST,IEND,LLFSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,
     & PSPT0L,PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     & ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,
     & ZZSPT9L,ZZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

!*       1.3   SURFACE PRESSURE VARIABLES AND SURFACE VARIABLES
      DO JROF=IST,IEND
        IF(NLOSP.EQ.0)THEN
          ZPRE5 (JROF,NFLEVG)=EXP(PSPT5(JROF))
          ZPRE5L(JROF      )=PSPT5L(JROF)*ZPRE5(JROF,NFLEVG)*PGM(JROF)
          ZPRE5M(JROF      )=PSPT5M(JROF)*ZPRE5(JROF,NFLEVG)*PGM(JROF)
          ZSPT0 (JROF      )=PSPT0 (JROF)
          ZPRE0 (JROF,NFLEVG)=PSPT0(JROF) *ZPRE5(JROF,NFLEVG)
          ZSPT0L(JROF      )=PSPT0L(JROF)  *PGM(JROF)
          ZPRE0L(JROF      )=(PSPT5L(JROF)*ZPRE0(JROF,NFLEVG)
     &     +ZPRE5(JROF,NFLEVG)*PSPT0L(JROF))*PGM(JROF)
          ZSPT0M(JROF      )=PSPT0M(JROF)   *PGM(JROF)
          ZPRE0M(JROF      )=(PSPT5M(JROF)*ZPRE0(JROF,NFLEVG)
     &     +ZPRE5(JROF,NFLEVG)*PSPT0M(JROF))*PGM(JROF)
          ZSPT9 (JROF      )=ZZSPT9 (JROF)
          ZSPT9L(JROF      )=ZZSPT9L(JROF)    *PGM(JROF)
          ZSPT9M(JROF      )=ZZSPT9M(JROF)    *PGM(JROF)
          IF (LSIMPH.AND..NOT.LLADNMI) THEN
            ZPRE95(JROF,NFLEVG)=EXP(ZPSPT95(JROF))
            ZPRE9 (JROF,NFLEVG)=ZZSPT9(JROF) *ZPRE95(JROF,NFLEVG)
          ENDIF
        ELSEIF(NLOSP.EQ.1)THEN
          ZPRE5 (JROF,NFLEVG)=PSPT5(JROF)
          ZPRE5L(JROF      )=PSPT5L(JROF)    *PGM(JROF)
          ZPRE5M(JROF      )=PSPT5M(JROF)    *PGM(JROF)
          ZSPT0 (JROF      )=PSPT0 (JROF)
          ZPRE0 (JROF,NFLEVG)=PSPT0(JROF)
          ZSPT0L(JROF      )=PSPT0L(JROF)    *PGM(JROF)
          ZSPT0M(JROF      )=PSPT0M(JROF)    *PGM(JROF)
          ZPRE0L(JROF      )=PSPT0L(JROF)    *PGM(JROF)
          ZPRE0M(JROF      )=PSPT0M(JROF)    *PGM(JROF)
          ZSPT9 (JROF      )=ZZSPT9 (JROF)
          ZSPT9L(JROF      )=ZZSPT9L(JROF)   *PGM(JROF)
          ZSPT9M(JROF      )=ZZSPT9M(JROF)   *PGM(JROF)
          IF (LSIMPH.AND..NOT.LLADNMI) THEN
            ZPRE95(JROF,NFLEVG)=ZPSPT95(JROF)
            ZPRE9 (JROF,NFLEVG)=ZZSPT9(JROF)
          ENDIF
        ENDIF
      ENDDO


!    SURFACE VARIABLES

      CALL SC2RDG(NPROMA,IPCT,NGP5,NIOGPP,NDGSA,
     & GP5BUF,NLENGP5B,NSTAGP5B(IPCT),KSTGLO,LIOGP5,
     & ISTC,IENDC,NPCKFGP5,NEXPBGP5,ZGP5)

!*       1.4   OZONE PHYSICO-CHEMICAL PROPERTIES
!              NOT CODED YET

!*       1.5  INFORMATION ON INTERNAL AREAS - DIAGNOSTICS DDH
!*            POLE POINTS (SEMI-LAG VERSION.) ARE
!*            ASSIGNED TO AN ARBITRARY AREA, WITH A ZERO WEIGHT:
!*            THEY ARE EXCLUDED FROM DDH DIAGNOSTICS (SEE ROUTINE SUMDDH)
!              NOT CODED YET

!*       1.6   MAP FACTOR
      IF(.NOT.(RSTRET.EQ.1.0.AND.NSTTYP.EQ.1)) THEN
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            PUT0  (JROF,JLEV)=PUT0  (JROF,JLEV)      * PGM(JROF)
            ZUT9  (JROF,JLEV)=ZUT9  (JROF,JLEV)        * PGM(JROF)
            PVT0  (JROF,JLEV)=PVT0  (JROF,JLEV)      * PGM(JROF)
            ZVT9  (JROF,JLEV)=ZVT9  (JROF,JLEV)        * PGM(JROF)
            PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)      *(PGM(JROF)**2)
            ZDIVT9(JROF,JLEV)=ZDIVT9(JROF,JLEV)      *(PGM(JROF)**2)
            PTT0L (JROF,JLEV)=PTT0L (JROF,JLEV)      * PGM(JROF)
            ZTT9L (JROF,JLEV)=ZTT9L (JROF,JLEV)      * PGM(JROF)
            PTT0M (JROF,JLEV)=PTT0M (JROF,JLEV)      * PGM(JROF)
            ZTT9M (JROF,JLEV)=ZTT9M (JROF,JLEV)      * PGM(JROF)
!       trajectory
            PUT5  (JROF,JLEV)=PUT5  (JROF,JLEV)      * PGM(JROF)
            PVT5  (JROF,JLEV)=PVT5  (JROF,JLEV)      * PGM(JROF)
            PDIVT5(JROF,JLEV)=PDIVT5(JROF,JLEV)      *(PGM(JROF)**2)
            PTT5L (JROF,JLEV)=PTT5L (JROF,JLEV)      * PGM(JROF)
            PTT5M (JROF,JLEV)=PTT5M (JROF,JLEV)      * PGM(JROF)

            IF(LUVDER) THEN
              PUT0L (JROF,JLEV)=PUT0L (JROF,JLEV)   *(PGM(JROF)**2)
              PVT0L (JROF,JLEV)=PVT0L (JROF,JLEV)   *(PGM(JROF)**2)
!          trajectory
              PUT5L (JROF,JLEV)=PUT5L (JROF,JLEV)   *(PGM(JROF)**2)
              PVT5L (JROF,JLEV)=PVT5L (JROF,JLEV)   *(PGM(JROF)**2)
            ENDIF
            IF(LVOR) THEN
!          trajectory
              PVORT0(JROF,JLEV)=PVORT0(JROF,JLEV)   *(PGM(JROF)**2)
!          trajectory
              PVORT5(JROF,JLEV)=PVORT5(JROF,JLEV)   *(PGM(JROF)**2)
            ENDIF
            IF(LGRAQ) THEN
              PQT0L (JROF,JLEV)=PQT0L (JROF,JLEV)   * PGM(JROF)
              PQT0M (JROF,JLEV)=PQT0M (JROF,JLEV)   * PGM(JROF)
!          trajectory
              PQT5L (JROF,JLEV)=PQT5L (JROF,JLEV)   * PGM(JROF)
              PQT5M (JROF,JLEV)=PQT5M (JROF,JLEV)   * PGM(JROF)
            ENDIF
            IF(LSPO3) THEN
              PO3T0L (JROF,JLEV)=PO3T0L (JROF,JLEV)   * PGM(JROF)
              PO3T0M (JROF,JLEV)=PO3T0M (JROF,JLEV)   * PGM(JROF)
!          trajectory
              PO3T5L (JROF,JLEV)=PO3T5L (JROF,JLEV)   * PGM(JROF)
              PO3T5M (JROF,JLEV)=PO3T5M (JROF,JLEV)   * PGM(JROF)
            ENDIF
          ENDDO
        ENDDO
        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              PSVT0L(JROF,JLEV,JVAR)=PSVT0L(JROF,JLEV,JVAR)*PGM(JROF)
              PSVT0M(JROF,JLEV,JVAR)=PSVT0M(JROF,JLEV,JVAR)*PGM(JROF)
!       trajectory
              PSVT5L(JROF,JLEV,JVAR)=PSVT5L(JROF,JLEV,JVAR)*PGM(JROF)
              PSVT5M(JROF,JLEV,JVAR)=PSVT5M(JROF,JLEV,JVAR)*PGM(JROF)
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!*       1.7   SEMI-LAGRANGIAN BUFFERS
      IUSE = NSLBCT(6,IPCT)
      IF (LMESSP) THEN
        IB2=(KSTGLO-1)/NPROMA+1
      ELSE
        IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &   LMLTSK,LLNEWB)
      ENDIF
      IF(LSLAG) THEN
        WRITE(NULOUT,'(A)') ' T.L. OF SEMILAGRANGIAN NOT CODED'
        CALL ABOR1('CPGTL')
      ENDIF
!     ------------------------------------------------------------------

!*       2.    Initialize auxillary variables
!              ------------------------------


!*    2.1   Compute pressure

      CALL GPPREH  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE5)
      CALL GPPREHTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE0)
      IF (LSIMPH.AND..NOT.LLADNMI) THEN
        CALL GPPREH  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE95)
        CALL GPPREHTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9)
      ENDIF

!*    2.2   Compute auxillary arrays related to the vertical

      CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &          ,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5
     &          ,ZRPRE5,ZRPP5)
      CALL GPXYBTL(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &          ,ZPRE0,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0
     &          ,ZRPRE0,ZRPP0
     &          ,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZRPRE5,ZRPP5)
      CALL GPPREF  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPRE5,ZPRE5F)
      CALL GPPREFTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH0,ZPRE0,ZPRE0F
     &                                           ,ZALPH5,ZPRE5,ZPRE5F)
      IF (LSIMPH.AND..NOT.LLADNMI) THEN
        CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &   ,ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZALPH95
     &   ,ZRTGR95,ZRPRE95,ZRPP95)
        CALL GPXYBTL(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &   ,ZPRE9,ZDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZRTGR9
     &   ,ZRPRE9,ZRPP9
     &   ,ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZRPRE95,ZRPP95)
        CALL GPPREF  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH95,ZPRE95
     &   ,ZPRE95F)
        CALL GPPREFTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,ZPRE9
     &   ,ZPRE9F,ZALPH95,ZPRE95,ZPRE95F)
      ENDIF

!*    2.3   Compute R, Cp and Kappa

      CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PQT5,ZDUM,ZDUM,ZCP5,ZR5,ZKAP5)
      CALL GPRCPTL(NPROMA,IST,IEND,NFLEVG,PQT0,ZDUM,ZDUM,
     &             ZCP0,ZR0,ZKAP0,ZCP5,ZR5)
      IF (LSIMPH.AND..NOT.LLADNMI) THEN
        CALL GPRCP(NPROMA,IST,IEND,NFLEVG,ZQT95,ZDUM,ZDUM,ZCP95,ZR95
     &   ,ZKAP95)
        CALL GPRCPTL(NPROMA,IST,IEND,NFLEVG,ZQT9,ZDUM,ZDUM,ZCP9,ZR9
     &   ,ZKAP9,ZCP95,ZR95)
      ENDIF

!*    2.4   Solve continuity equation

      CALL GPCTY(NPROMA,IST,IEND,NFLEVG,VDELB,VBH
     &          ,PUT5  ,PVT5  ,PDIVT5,ZEVT0,LRUBC
     &          ,ZDELP5(1,1)  ,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5
     &          ,ZPRE5L,ZPRE5M ,ZEVEL5,ZVVEL5,ZSDIV5
     &          ,ZDIVP5)

      CALL GPCTYTL(NPROMA,IST,IEND,NFLEVG,VDELB,VBH
     &          ,PUT0  ,PVT0  ,PDIVT0
     &          ,ZDELP0(1,1)  ,ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0
     &          ,ZPRE0L,ZPRE0M ,ZEVEL0,ZVVEL0,ZSDIV0
     &          ,ZDIVP0
     &          ,PUT5  ,PVT5  ,PDIVT5
     &          ,ZDELP5(1,1)  ,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5
     &          ,ZPRE5L,ZPRE5M,ZSDIV5
     &          )

!*    2.5   Integrate Hydrostatics

      DO JROF=IST,IEND
        ZPHI0(JROF,NFLEVG)=0.
        ZPHI9(JROF,NFLEVG)=0.
        ZPHI5(JROF,NFLEVG)=POROG(JROF)
        IF (LSIMPH.AND..NOT.LLADNMI) THEN
          ZPHI95(JROF,NFLEVG)=POROG(JROF)
        ENDIF
      ENDDO
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG
     &  ,ZPHI5,ZPHIF5,PTT5,ZR5,ZLNPR5,ZALPH5)
      CALL GPGEOTL(NPROMA,IST,IEND,NFLEVG
     &  ,ZPHI0,ZPHIF0,PTT0,ZR0,ZLNPR0,ZALPH0
     &  ,PTT5,ZR5,ZLNPR5,ZALPH5)
      IF (LSIMPH.AND..NOT.LLADNMI) THEN
        CALL GPGEO(NPROMA,IST,IEND,NFLEVG
     &   ,ZPHI95,ZPHIF95,ZTT95,ZR95,ZLNPR95,ZALPH95)
        CALL GPGEOTL(NPROMA,IST,IEND,NFLEVG
     &   ,ZPHI9,ZPHIF9,ZTT9,ZR9,ZLNPR9,ZALPH9
     &   ,ZTT95,ZR95,ZLNPR95,ZALPH95)
      ENDIF

!*    2.6   Computes kinetic energy

      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          ZKENE0(JROF,JLEV)=(PUT0(JROF,JLEV)*PUT5(JROF,JLEV)
     &     +PVT0(JROF,JLEV)*PVT5(JROF,JLEV))
        ENDDO
      ENDDO


!*    2.7   Computation of the pressure force

!*    2.7.1 Computations of RT and its derivatives

      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          ZRT5(JROF,JLEV)=ZR5(JROF,JLEV)*PTT5(JROF,JLEV)
          ZRT5L(JROF,JLEV)=(RV-RD)*PTT5(JROF,JLEV)*PQT5L(JROF,JLEV)
     &     + ZR5(JROF,JLEV)*PTT5L(JROF,JLEV)
          ZRT5M(JROF,JLEV)=(RV-RD)*PTT5(JROF,JLEV)*PQT5M(JROF,JLEV)
     &     + ZR5(JROF,JLEV)*PTT5M(JROF,JLEV)
          ZRT0(JROF,JLEV)= ZR5(JROF,JLEV)*PTT0(JROF,JLEV)
     &     +ZR0(JROF,JLEV)*PTT5(JROF,JLEV)
          ZRT0L(JROF,JLEV)= (RV-RD)*PTT5(JROF,JLEV)*PQT0L(JROF,JLEV)
     &     +(RV-RD)*PTT0(JROF,JLEV)*PQT5L(JROF,JLEV)
     &     + ZR5(JROF,JLEV)*PTT0L(JROF,JLEV)
     &     + ZR0(JROF,JLEV)*PTT5L(JROF,JLEV)
          ZRT0M(JROF,JLEV)= (RV-RD)*PTT5(JROF,JLEV)*PQT0M(JROF,JLEV)
     &     +(RV-RD)*PTT0(JROF,JLEV)*PQT5M(JROF,JLEV)
     &     + ZR5(JROF,JLEV)*PTT0M(JROF,JLEV)
     &     + ZR0(JROF,JLEV)*PTT5M(JROF,JLEV)
        ENDDO
      ENDDO

      CALL GPGRPTL(NPROMA,IST,IEND,NFLEVG ,VC    ,VBH
     &               ,ZRT5  ,ZRT5L ,ZRT5M ,ZPRE5L,ZPRE5M
     &               ,ZRPRE5,ZRPP5 ,ZLNPR5,ZALPH5
     &               ,ZRT0  ,ZRT0L ,ZRT0M ,ZPRE0L,ZPRE0M
     &               ,ZRPRE0,ZRPP0 ,ZLNPR0,ZALPH0
     &               ,ZSGRTL,ZSGRTM
     &               )

!     ------------------------------------------------------------------

!*       3.    Time dimension.
!              --------------


      ZDT=0.
      ZDTPHY=0.
      ZTE=0.
      ZLS=1.
      IF(LSLAG) ZLS=0.
      IF    (CDCONF.EQ.'A')THEN
        ZDT=TDT
        ZDTPHY=TDT
        ZTE=1.
      ELSEIF(CDCONF.EQ.'E'.OR.CDCONF.EQ.'F') THEN
        ZDT=1.
        ZDTPHY=0.
        ZTE=0.
      ENDIF

      DO JLEV=1,NFLEVG
        ILU1 = MSLB2U1 +JLEV-1
        ILV1 = MSLB2V1 +JLEV-1
        ILT1 = MSLB2T1 +JLEV-1
        ILQ1 = MSLB2Q1 +JLEV-1
        ILO31= MSLB2O31+JLEV-1
        DO JROF=IST,IEND
          PB2(JROF,ILU1,IB2)=ZUT9(JROF,JLEV)*ZTE*ZLS
          PB2(JROF,ILV1,IB2)=ZVT9(JROF,JLEV)*ZTE*ZLS
          PB2(JROF,ILT1,IB2)=ZTT9(JROF,JLEV)*ZTE*ZLS
          PB2(JROF,ILQ1,IB2)=ZQT9(JROF,JLEV)*ZTE*ZLS
          IF (LSPO3) THEN
            PB2(JROF,ILO31,IB2)=ZO3T9(JROF,JLEV)*ZTE*ZLS
          ENDIF
        ENDDO
      ENDDO

      DO JROF=IST,IEND
        PB2(JROF,MSLB2SP1,IB2)=ZSPT9(JROF)*ZTE*ZLS
      ENDDO


!*          3.1    Scalar variables

      DO JVAR=1,NFPASS
        DO JLEV=1,NFLEVG
          ILEV=MSLB2SV1+(JVAR-1)*NFLEVG+JLEV-1
          DO JROF=IST,IEND
            PB2(JROF,ILEV,IB2)=ZSVT9(JROF,JLEV,JVAR)*ZTE*ZLS
          ENDDO
        ENDDO
      ENDDO


!*    3.2   Initialization of indices for the scalar variables
!           which pass through physics

      IOZONE=0
      IF (LOZONE) THEN
!         IOZONE : Ozone number
        IOZONE=1
        IF (IOZONE.GT.NFPASS) THEN
          WRITE(NULOUT,*)'*********ERROR ON OZONE INDEX'
          CALL ABOR1('CPGTL: ABOR1 CALLED')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       5.    Call physics.
!              -------------

!        5. 1  Call simplified physics
!              -----------------------

!        5.1.1 Call parametrization
!              --------------------

      IF (LSIMPH.AND..NOT.LLADNMI) THEN

!     SOLAR FLUX AT THE TOP (/YOMPHY3/)
!      introduce season correction
        RII0 = RIP0

        TSPHY = MAX(ZDTPHY,1.)

        CALL CPPHINPTL(IST,IEND,
     &   PGEMU,PGELAM,
     &   PUT5,PVT5,PQT5,PQT5L,PQT5M,ZRDELP5,ZEVEL5,
     &   PUT0,PVT0,PQT0,PQT0L,PQT0M,ZRDELP0,ZEVEL0,
     &   ZMU0,ZCVGQ5,ZCVGQ)

        CALL APLPARSTL (IST,IEND,NPROMA,1,NFLEVG,NTSSG,
     &   ZPHI95,ZPRE95,ZPHIF95,ZPRE95F,ZDELP95(1,1),ZRDELP95,
     &   ZUT95,ZVT95,ZTT95,ZQT95,ZCVGQ5,
     &   ZPHI9,ZPRE9,ZPHIF9,ZPRE9F,ZDELP9(1,1),ZRDELP9,
     &   ZUT9,ZVT9,ZTT9,ZQT9,ZCVGQ,
     &   ZSNS,ZTS,ZQS,ZTS1,ZQS1,
     &   ZGP5(1,MVFGETRL5),ZGP5(1,MVFITM5),ZGP5(1,MVFVEG5),
     &   ZGP5(1,MVFZ0F5),ZGP5(1,MVFVRLAN5),ZGP5(1,MVFVRLDI5),
     &   ZGP5(1,MVFALBF5),ZGP5(1,MVFEMISF5),ZMU0,PGM,
     &   PAC,PCOR,
     &   PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,
     &   PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,
     &   PRAT4C,PRAT4N,PRAT5C,PRAT5N,           
     &   ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,
     &   ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,
     &   ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,ZFRSO5,ZFRTH5,
     &   ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,ZSTRTU5,ZSTRTV5,
     &   ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,
     &   ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,
     &   ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRSO,ZFRTH,
     &   ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV,'PARSTL ')

!        5.1.2 Computation of tendencies T,u,v and Q
!              -------------------------------------

        CALL CPTENDSMTL (NPROMA,IST,IEND,NFLEVG,
     &   ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,
     &   ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,
     &   ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,
     &   ZFRSO5,ZFRTH5,
     &   ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,
     &   ZSTRTU5,ZSTRTV5,
     &   ZRDELP95,ZPHIF95,
     &   ZUT95,ZVT95,ZTT95,ZQT95,
     &   ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,
     &   ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,
     &   ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,
     &   ZFRSO,ZFRTH,
     &   ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,
     &   ZSTRTU,ZSTRTV,
     &   ZRDELP9,ZPHIF9,
     &   ZUT9,ZVT9,ZTT9,ZQT9,
     &   ZQS,ZTS,POROG,
     &   ZTENDU5,ZTENDV5,ZTENDH5,ZTENDQ5,
     &   ZTENDU,ZTENDV,ZTENDH,ZTENDQ)

!        5.1.3 Computation of evolution of T, u, v and Q
!              -----------------------------------------

        CALL CPUTQYSTL (NPROMA,IST,IEND,NFLEVG,ZDTPHY,
     &   ZTENDH5,ZTENDQ5,ZTENDU5,ZTENDV5,
     &   ZCP95,ZDELP95(1,1),ZTT95,ZUT95,ZVT95,
     &   ZTENDH,ZTENDQ,ZTENDU,ZTENDV,
     &   ZCP9,ZDELP9(1,1),ZTT9,ZUT9,ZVT9,
     &   ZFDIS,PB2(1,MSLB2T1,IB2),PB2(1,MSLB2Q1,IB2),
     &   PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2))

      ENDIF

!     ------------------------------------------------------------------

!*       7.    Dynamics.
!              ---------


!*    7.1   Schema semi-lagrangien.

      IF(LSLAG) THEN

      ELSE
        CALL CPDYNTL(CDCONF
     &   ,NPROMA,IST,IEND
     &   ,ZDT,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2)
     &   ,PB2(1,MSLB2T1,IB2),PB2(1,MSLB2Q1,IB2)
     &   ,PB2(1,MSLB2O31,IB2),PB2(1,MSLB2SP1,IB2)
     &   ,ZSDIV0,ZPRE0,ZEVEL0,PGM,PUT0,PVT0,PTT0,PQT0,PO3T0,ZRDELP0
     &   ,ZKAP0,PRATATH,PRATATX,ZKENE0,ZSPT0L,ZSPT0M
     &   ,ZVVEL0,ZSGRTL,ZSGRTM
     &   ,PVORT0,PRCORI,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M
     &   ,ZDIVT9,PDIVT0,PUT0L,PVT0L,ZSPT9L,ZSPT9M,ZTT9L,ZTT9M
     &   ,NFPASS,PB2(1,MSLB2SV1,IB2),PSVT0,PSVT0L,PSVT0M
     &   ,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2),PB2(1,MSLB2TSI,IB2)
     &   ,PB2(1,MSLB2SPSI,IB2)
     &   ,PSVT5,PSVT5L,PSVT5M
     &   ,ZSDIV5,ZPRE5,ZEVEL5,PDIVT5,PUT5,PVT5,PTT5,PQT5,PO3T5,ZRDELP5
     &   ,ZKAP5,ZVVEL5,PVORT5,PTT5L,PTT5M,PQT5L,PQT5M,PO3T5L,PO3T5M
     &   ,PUT5L,PVT5L)
      ENDIF

!     7.3 SIMPLE PHYSICS.
!     -------------------


      IF (CDCONF.NE.'E'.AND.CDCONF.NE.'F'.AND.
     &                                     LSPHLC) THEN
        IF(NVDFLC.EQ.1) THEN

          CALL VDIFLCZTL (IST,IEND,NPROMA,NFLEVG
     &     ,ZDT
     &     ,ZGP5(1,MVFITM5 )
     &     ,ZPHI5
     &     ,ZPHIF5,ZCP5,ZR5,ZRDELP5
     &     ,PUT5,PVT5,PTT5,ZPRE5
     &     ,ZPHI0
     &     ,ZPHIF0,ZCP0,ZR0,ZRDELP0
     &     ,PUT0,PVT0,PTT0,ZPRE0
     &     ,ZUT9,ZVT9,ZTT9
     &     ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2T1,IB2))
!           WRITE(NULOUT,'('' >> CPGTL: END VDIFLCZTL'')')
        ELSEIF (NVDFLC.EQ.2) THEN
!           WRITE(NULOUT,'('' >> CPGTL: CALL VDIFLCZ1TL'')')
          CALL VDIFLCZ1TL (IST,IEND,NPROMA,NFLEVG
     &     ,ZDT
     &     ,ZGP5(1,MVFITM5 )
     &     ,ZPHI5
     &     ,ZPHIF5,ZCP5,ZR5,ZRDELP5
     &     ,PUT5,PVT5,PTT5,ZPRE5
     &     ,ZPHI0
     &     ,ZPHIF0,ZCP0,ZR0,ZRDELP0
     &     ,PUT0,PVT0,PTT0,ZPRE0
     &     ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2T1,IB2))
          WRITE(NULOUT,'('' >> CPGTL: END VDIFLCZ1TL'')')
        ENDIF
      ENDIF

!*    7.4     FILL THE SL BUFFERS FOR T-DT
!     ------------------------------------  

      CALL GPINISLB9(IST,IEND,LLADNMI
     & ,PUT0   ,PVT0    ,PTT0   ,PQT0  ,PO3T0 ,ZDUM  ,ZDUM ,ZDUM 
     & ,ZSPT0
     & ,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9  ,ZAT9 
     & ,ZSPT9
     & ,PB2(1,MSLB2U9,IB2) ,PB2(1,MSLB2V9,IB2) ,PB2(1,MSLB2T9,IB2)
     & ,PB2(1,MSLB2Q9,IB2) ,PB2(1,MSLB2O39,IB2),PB2(1,MSLB2L9,IB2) 
     & ,PB2(1,MSLB2I9,IB2) ,PB2(1,MSLB2A9,IB2) ,PB2(1,MSLB2SP9,IB2)
     & )

!     ------------------------------------------------------------------

!*       9.    Interface to global arrays.
!              ---------------------------


!*    9.1   Extension over the poles

      IF(LSLAG.AND..NOT.LMESSP) THEN

      ENDIF

!*    9.2   SURFACE FIELDS TIMESTEPPING
!*    9.4 PSEUDO HISTORICAL CLOUDINESS

!*    9.5   CUMUL OF FLUX DIAGNOSTICS


!*       9.6   MAP FACTOR
      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          PUT0  (JROF,JLEV)=PUT0  (JROF,JLEV)      / PGM(JROF)
          ZUT9  (JROF,JLEV)=ZUT9  (JROF,JLEV)      / PGM(JROF)
          PVT0  (JROF,JLEV)=PVT0  (JROF,JLEV)      / PGM(JROF)
          ZVT9  (JROF,JLEV)=ZVT9  (JROF,JLEV)      / PGM(JROF)
          PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)      /(PGM(JROF)**2)
          ZDIVT9(JROF,JLEV)=ZDIVT9(JROF,JLEV)      /(PGM(JROF)**2)
          PTT0L (JROF,JLEV)=PTT0L (JROF,JLEV)      / PGM(JROF)
          ZTT9L (JROF,JLEV)=ZTT9L (JROF,JLEV)      / PGM(JROF)
          PTT0M (JROF,JLEV)=PTT0M (JROF,JLEV)      / PGM(JROF)
          ZTT9M (JROF,JLEV)=ZTT9M (JROF,JLEV)      / PGM(JROF)
!     trajectory
          PUT5  (JROF,JLEV)=PUT5  (JROF,JLEV)      / PGM(JROF)
          PVT5  (JROF,JLEV)=PVT5  (JROF,JLEV)      / PGM(JROF)
          PDIVT5(JROF,JLEV)=PDIVT5(JROF,JLEV)      /(PGM(JROF)**2)
          PTT5L (JROF,JLEV)=PTT5L (JROF,JLEV)      / PGM(JROF)
          PTT5M (JROF,JLEV)=PTT5M (JROF,JLEV)      / PGM(JROF)
          IF(LUVDER) THEN
            PUT0L (JROF,JLEV)=PUT0L (JROF,JLEV)   /(PGM(JROF)**2)
            PVT0L (JROF,JLEV)=PVT0L (JROF,JLEV)   /(PGM(JROF)**2)
!        trajectory
            PUT5L (JROF,JLEV)=PUT5L (JROF,JLEV)   /(PGM(JROF)**2)
            PVT5L (JROF,JLEV)=PVT5L (JROF,JLEV)   /(PGM(JROF)**2)
          ENDIF
          IF(LVOR) THEN
            PVORT0(JROF,JLEV)=PVORT0(JROF,JLEV)   /(PGM(JROF)**2)
!        trajectory
            PVORT5(JROF,JLEV)=PVORT5(JROF,JLEV)   /(PGM(JROF)**2)
          ENDIF
          IF(LGRAQ) THEN
            PQT0L (JROF,JLEV)=PQT0L (JROF,JLEV)   / PGM(JROF)
            PQT0M (JROF,JLEV)=PQT0M (JROF,JLEV)   / PGM(JROF)
!        trajectory
            PQT5L (JROF,JLEV)=PQT5L (JROF,JLEV)   / PGM(JROF)
            PQT5M (JROF,JLEV)=PQT5M (JROF,JLEV)   / PGM(JROF)
          ENDIF
          IF(LSPO3) THEN
            PO3T0L (JROF,JLEV)=PO3T0L (JROF,JLEV)   / PGM(JROF)
            PO3T0M (JROF,JLEV)=PO3T0M (JROF,JLEV)   / PGM(JROF)
!        trajectory
            PO3T5L (JROF,JLEV)=PO3T5L (JROF,JLEV)   / PGM(JROF)
            PO3T5M (JROF,JLEV)=PO3T5M (JROF,JLEV)   / PGM(JROF)
          ENDIF
        ENDDO
      ENDDO

      DO JVAR=1,NFPASS
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            PSVT0L(JROF,JLEV,JVAR)=PSVT0L(JROF,JLEV,JVAR)/PGM(JROF)
            PSVT0M(JROF,JLEV,JVAR)=PSVT0M(JROF,JLEV,JVAR)/PGM(JROF)
!     trajectory
            PSVT5L(JROF,JLEV,JVAR)=PSVT5L(JROF,JLEV,JVAR)/PGM(JROF)
            PSVT5M(JROF,JLEV,JVAR)=PSVT5M(JROF,JLEV,JVAR)/PGM(JROF)
          ENDDO
        ENDDO
      ENDDO

!*       9.7   TIME FILTER (PART 1)
      CALL GPTF1(IST,IEND,LLLSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,
     & PSPT0M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     &ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,ZZSPT9L,
     & ZZSPT9M,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)

!*       9.8   WRITE TO WORK FILES
      LLWRITE=.NOT.LLLSTEP
      IF(LLWRITE) THEN
        CALL SC2WRT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZZSPT9
     &   ,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M
     &   ,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M
     &   ,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZDUM,ZDUM,ZDUM )
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPGTL
