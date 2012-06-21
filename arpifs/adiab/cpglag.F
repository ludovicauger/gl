      SUBROUTINE CPGLAG(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KNUMBE,
     & KWORK,
     & PWORK,KPROC,KASLB1,PB1,PB2,
     & PRCORI,PGEMU,PGELAM,PGESLO,PGECLO,PGM,POROG,
     & PGNORDL,PGNORDM,PGSQM2,PCOLON,PSILON,PRINDX,PRINDY,PGAW,
     & PSTOPHU,PSTOPHV,PSTOPHT,PSTOPHQ,
     & PUT1,PVT1,PTT1,PQT1,PO3T1,PLT1,PIT1,PSPD1,PSVD1,PSVT1,PSPT1,
     & PAT1,PVVELPP,PTPP)


      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDGUN    ,NDGUX    ,
     &            NFLEVG   ,NFPASS   ,NPROMA   ,LGPO3    ,LGPL     ,
     &            LGPI     ,LGPA     ,LSPO3    ,LSPL     ,LSPI     ,
     &            LSPA
      USE YOMCT0   , ONLY : NSTART   ,NFRCO    ,LMLTSK   ,LIOGPP   ,
     &            LSLAG    ,LTWOTL   ,LNHDYN   ,LMESSP
      USE YOMCT2   , ONLY : NSTOP2
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : NLOSP    ,NSITER   ,TSTEP    ,TDT      ,
     &            LADVAMV
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMRIP   , ONLY : RIP0     ,RCODEC   ,RSIDEC   ,RCOVSR   ,
     &            RSIVSR
      USE YOERIP   , ONLY : RIP0M    ,RCODECM  ,RSIDECM  ,RCOVSRM  ,
     &            RSIVSRM
      USE YOMRIP15 , ONLY : RIP0M15
      USE YOMNMIA  , ONLY : NACUMTS  ,NACUMTF  ,RTACUMT  ,LACUMTND
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMIOP   , ONLY : NG3D95   ,NG3P95   ,NG3S95   ,NG2D95
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,
     &            NBFPSL1  ,NBFPSL2  ,NLATPBF  ,NLOCKSL1 ,NLOCKSL2 ,
     &            NSLWIDE  ,NSLB1    ,NSLB2    ,NFLDSLB1 ,NFLDSLB2 ,
     &            NSLB1EV  ,NSLB2EV
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMPHY   , ONLY : LMPHYS   ,LRAYFM   ,LRAYFM15
      USE YOMPHY2  , ONLY : TSPHY
      USE YOMPHY3  , ONLY : RII0
      USE YOEPHY   , ONLY : LEPHYS   ,LEZERO   ,LAGPHY   ,LEO3CH
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVXP     ,NVXP2    ,
     &            NCSS     ,NCXP     ,NVRADF   ,NVEXTR   ,NVXTR2   ,
     &            NCEXTR   ,NVCLIS   ,NTOZ1D   ,NTOZ2D   ,NTOZ3D
      USE YOPHNC   , ONLY : LETRAJP
      USE YOMTEND  , ONLY : GTENDU   ,GTENDV   ,GTENDT   ,GTNDPS   ,
     &            NTNDPNT
      USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,MSLB1Q9  ,
     &            MSLB1O39 ,MSLB1L9  ,MSLB1I9  ,MSLB1A9  ,MSLB1SV9 ,
     &            MSLB1PD9 ,MSLB1VD9 ,MSLB1Y9  ,
     &            MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,
     &            MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,MSLB1Q0  ,
     &            MSLB1PD0 ,MSLB1VD0 ,MSLB1C9  ,MSLB1SP9 ,MSLB1SP0 ,
     &            MSLB1C0  ,MSLB1UZ9 ,MSLB1VZ9 ,MSLB1TZ9 ,MSLB1QZ9 ,
     &            MSLB1O3Z9,MSLB1LZ9 ,MSLB1IZ9 ,MSLB1AZ9 ,MSLB1SVZ9,
     &            MSLB1UZ0 ,MSLB1VZ0 ,MSLB1TZ0 ,MSLB1QZ0 ,MSLB1O3Z0,
     &            MSLB1LZ0 ,MSLB1IZ0 ,MSLB1AZ0 ,MSLB1SVZ0,MSLB1DER
      USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,
     &            MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2PD1 ,
     &            MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,MSLB2U0  ,
     &            MSLB2V0  ,MSLB2T0  ,MSLB2SP0 ,MSLB2U9  ,MSLB2V9  ,
     &            MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,
     &            MSLB2A9  ,MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,
     &            MSLB2PDSI,MSLB2VDSI,MSLB2SPSI,MSLB2VVEL,MSLB2URL ,
     &            MSLB2VRL ,MSLB2WRL 
      USE PTRGP0   , ONLY : MGP0     ,MWAVES0  ,MTSLNU0  ,MQLINU0  ,
     &            MFSNNU0  ,MTRENU0  ,MWRENU0
      USE PTRGP9   , ONLY : MGP9     ,MEXTRP9  ,MXTRP29  ,MTSLNU9  ,
     &            MQLINU9  ,MFSNNU9  ,MTRENU9  ,MWRENU9
      USE PTRGP1   , ONLY : MEXTRP1  ,MXTRP21  ,MTSLNU1  ,MQLINU1  ,
     &            MFSNNU1  ,MTRENU1  ,MWRENU1
      USE PTRGPD   , ONLY : MVEXTRA  ,MVEXTR2  ,MVFZ0F   ,MVFALBF  ,
     &            MVFEMISF ,MVFGETRL ,MVFITM   ,MVFVEG   ,MVFVRLAN ,
     &            MVFVRLDI ,MVFSIG   ,MVFASQ   ,MVFLZ0H  ,MVNTOP   ,
     &            MVNBAS   ,MVNACPR  ,MVREMTD  ,MVREMTU  ,MVRTRSW  ,
     &            MVRCLFR  ,MVRCLLW  ,MVRCLIW  ,MVDLSP   ,MVDCP    ,
     &            MVDSF    ,MVDBLD   ,MVDSSHF  ,MVDSLHF  ,MVDMSL   ,
     &            MVDTCC   ,MVD10U   ,MVD10V   ,MVD2T    ,MVD2D    ,
     &            MVDSSR   ,MVDSTR   ,MVDTSR   ,MVDTTR   ,MVDEWSS  ,
     &            MVDNSSS  ,MVDE     ,MVDCCC   ,MVDLCC   ,MVDMCC   ,
     &            MVDHCC   ,MVDLGWS  ,MVDMGWS  ,MVDGWD   ,MVDMX2T  ,
     &            MVDMN2T  ,MVDRO    ,MVDALB   ,MVDIEWSS ,MVDINSSS ,
     &            MVDISSHF ,MVDIE    ,MVDCSF   ,MVDLSSF  ,MVDZ0F   ,
     &            MVDLZ0H  ,MVDTCW   ,MVDTCWV  ,MVDTCO3  ,MVDSSRD  ,
     &            MVDSTRD

#ifdef DOC
!**** *CPGLAG* - Grid point calculations - lagged part.

!     Purpose.
!     --------
!           Grid point calculations lagged part.

!**   Interface.
!     ----------
!        *CALL* *CPGLAG*

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration of work
!        KGL1,KGL2 : first and last latitude of computations
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        PWORK     : work array for FFT
!        KWORK     : dimension of PWORK
!        KPROC     : packet number
!        PUT1      : u at time t+dt
!        PVT1      : v at time t+dt
!        PTT1      : T at time t+dt
!        PQT1      : Q at time t+dt
!        PO3T1     : ozone mixing ratio at time t+dt
!        PLT1      : W at time t+dt
!        PIT1      : S at time t+dt
!        PSPD1     : Scaled Pressure Departure at time t+dt
!        PSVD1     : Scaled Vertical Divergence at time t+dt
!        PSVT1     : passiv scalar var at time t+dt
!        PSPT1     : surface pressure variable at time t+dt
!        PVVELPP   : vertical velocity
!        PTPP      : T for model-level post-processing (needed in case
!                                                    of spectral RT)
!        PAT1      : cloud fraction at time t+dt

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SCAN2M.

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-02-01
!      D. Giard : 92-05-22  adaptation of NNMI to semi-lag. scheme
!      D.Dent   : 92-06-25  Remove event logic
!      D. Giard : 92-10-30  CDCONF='M' for total tendencies (NNMI)
!      D. Giard : 92-11-26  accumulation of diab. tend. for lagged physics
!      D. Giard : 92-12-23  correction of CDCONF='M' (time-step)
!      K. Yessad: 18/12/1992. Non interpolating vertical semi-lag scheme.
!      M. Hamrud: 93-02-15 "post-physics" moved to POSTPHY
!      D. Giard : 93-04-08  time-step for dynamical tendencies
!      D. Giard : 93-05-17  LLADNMI
!      D. Giard : 93-05-24  ACUMTND2 --> CPACTND2
!      M. Deque : 93-05-27 subgrid surface temperature and fluxes
!      M. Hamrud/P. Viterbo :93-10-05 New ECMFW surface scheme
!      Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!      Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!      M.Hamrud : 94-01-31 Memory savings (pass some local arrays to
!                          LAPINE for use as work space)
!      Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!      M. Deque : 94-09-05 Aerosols and thermal roughness
!      C. Temperton: 94-05-12 : Spectral RT option
!      Modified 94-06-20 by M.Hamrud : upper air grid-point file
!      Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!      Modified 94-10-17 by M. Tolstykh: CUD-5 interpolation
!      Modified 95-01-18 by M.Hamrud (cleaning and splitting)
!      Modified 95-02-06 by C. Temperton: two-time-level scheme
!      Modified 95-06-06 by D. Giard : time-step for semi-lag. tendencies
!      Modified 95-10-18 by J.F. Mahfouf : storage of the trajectory t-dt
!      Modified 95-08-25 by T. Stockdale: accumulation of fluxes for coupling
!      Modified OCT 1995 by K. YESSAD:
!        - Update dummy arguments of LAPINE for accurate 2TL SL scheme.
!      Modified 96-02-20 by MPP Group  : Adapted for Message Passing
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified 96-06-01 by M. Janousek and R. Bubnova: SL non-hydrostatic
!      Modified 96-05-29 by D. Giard : CDCONF='X' for initial fluxes
!      Modified 97-05-29 by M. Deque : Frozen FMR                   
!      Modified 97-06-13 by J. Bidlot : add wave specific fields
!      Modified 98-01-08 by E. Holm : Included ozone in Eulerian model
!      Modified 98-05-27 by E. Holm : Reorder ozone in calls to LAPINE and CALLPAR
!      Modified 98-07-31 by K. YESSAD: cleaning
!      Modified 98-10-21 by Z. Bencetic Klaic: control on NTOZ1D
!        - removal of options requiring an anterior point in the 2TLSL
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     Ozone arrays
!     ------------


      CHARACTER*1 CDCONF
      REAL PWORK(KWORK)
      REAL PB1  (KASLB1,NFLDSLB1,NSLB1)
      REAL PB2  (NPROMA,NFLDSLB2,NSLB2)
      REAL PRCORI (NPROMA)
      REAL PGEMU  (NPROMA)
      REAL PGELAM (NPROMA)
      REAL PGESLO (NPROMA)
      REAL PGECLO (NPROMA)
      REAL PGM    (NPROMA)
      REAL POROG  (NPROMA)
      REAL PGNORDL(NPROMA)
      REAL PGNORDM(NPROMA)
      REAL PGSQM2 (NPROMA)
      REAL PCOLON (NPROMA)
      REAL PSILON (NPROMA)
      REAL PRINDX (NPROMA)
      REAL PRINDY (NPROMA)
      REAL PGAW   (NPROMA)
      REAL PSTOPHU(NPROMA)
      REAL PSTOPHV(NPROMA)
      REAL PSTOPHT(NPROMA)
      REAL PSTOPHQ(NPROMA)
      REAL PUT1 (NPROMA,NFLEVG)
      REAL PVT1 (NPROMA,NFLEVG)
      REAL PTT1 (NPROMA,NFLEVG)
      REAL PQT1 (NPROMA,NFLEVG)
      REAL PO3T1(NPROMA,NFLEVG)
      REAL PLT1 (NPROMA,NFLEVG)
      REAL PIT1 (NPROMA,NFLEVG)
      REAL PSPD1(NPROMA,NFLEVG)
      REAL PSVD1(NPROMA,NFLEVG)
      REAL PVVELPP(NPROMA,NFLEVG)
      REAL PTPP (NPROMA,NFLEVG)
      REAL PSVT1(NPROMA,NFLEVG,NFPASS)
      REAL PSPT1(NPROMA)
      REAL PAT1 (NPROMA,NFLEVG)

!     POINTER BLOCKS


! ZPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE
      REAL ZPRE9(NPROMA,0:NFLEVG),ZPRE9F(NPROMA,NFLEVG)
! ZDELP9 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP9: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR9 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH9 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR9 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE9 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP9  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

      REAL ZDELP9(NPROMA,0:NFLEVG+1),ZRDELP9(NPROMA,NFLEVG)
      REAL ZLNPR9(NPROMA,  NFLEVG  ),ZALPH9 (NPROMA,NFLEVG)
      REAL ZDUM  (NPROMA,  NFLEVG  )

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP

      REAL ZR9(NPROMA,NFLEVG),ZCP9(NPROMA,NFLEVG)

! ZPHI9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

      REAL ZPHI9(NPROMA,0:NFLEVG),ZPHIF9(NPROMA,NFLEVG)

! ZMU0  : (NPROMA)            ; SOLAR ANGLE
! ZMU0M : (NPROMA)            ; SOLAR ANGLE (between radiation steps)

      REAL ZMU0(NPROMA)
      REAL ZMU0M(NPROMA)
!     --- ECMWF EXTRA ARRAYS, TIME 1 ---
      REAL ZPRS1(NPROMA,0:NFLEVG), ZPRSF1(NPROMA,NFLEVG)

!     --- FLUXES FROM PARAMETERISATIONS ---
      REAL ZDIFCQ(NPROMA,0:NFLEVG), ZDIFCS(NPROMA,0:NFLEVG)
      REAL ZDIFTQ(NPROMA,0:NFLEVG), ZDIFTS(NPROMA,0:NFLEVG)
      REAL ZDIFTQN(NPROMA,0:NFLEVG),ZDIFTQL(NPROMA,0:NFLEVG)
      REAL ZFCCQN(NPROMA,0:NFLEVG), ZFCCQL(NPROMA,0:NFLEVG)
      REAL ZFCSQN(NPROMA,0:NFLEVG), ZFCSQL(NPROMA,0:NFLEVG)
      REAL ZFCQLNG(NPROMA,0:NFLEVG),ZFCQNNG(NPROMA,0:NFLEVG)
      REAL ZFCQNG(NPROMA,0:NFLEVG), ZFPLCL(NPROMA,0:NFLEVG)
      REAL ZFPLCN(NPROMA,0:NFLEVG), ZFPLSL(NPROMA,0:NFLEVG)
      REAL ZFPLSN(NPROMA,0:NFLEVG), ZFRSO (NPROMA,0:NFLEVG)
      REAL ZFRTH (NPROMA,0:NFLEVG), ZSTRCU(NPROMA,0:NFLEVG)
      REAL ZSTRCV(NPROMA,0:NFLEVG), ZSTRDU(NPROMA,0:NFLEVG)
      REAL ZSTRDV(NPROMA,0:NFLEVG), ZSTRTU(NPROMA,0:NFLEVG)
      REAL ZSTRTV(NPROMA,0:NFLEVG), ZVD2Q(NPROMA)

!     --- FLUXES FROM PARAMETERISATIONS AND TENDENCIES COMP.
      REAL ZFHPSL(NPROMA,0:NFLEVG), ZFHPSN(NPROMA,0:NFLEVG)
      REAL ZFHPCL(NPROMA,0:NFLEVG), ZFHPCN(NPROMA,0:NFLEVG)

!     --- SURFACE TENDENCIES ---
      REAL ZSNSE1(NPROMA), ZTSAE1(NPROMA,NCSS)
      REAL ZWLE1 (NPROMA), ZTLE1(NPROMA), ZWSAE1(NPROMA,NCSS)
      REAL ZEXTRE1(NPROMA,NCXP,NVXP),ZXTR2E1(NPROMA,NVXP2)

!     --- MISCELLANEOUS PARAMETERISATIONS, 2D ARRAYS ---
      REAL ZNEB   (NPROMA,NFLEVG), ZQLI   (NPROMA,NFLEVG)
      REAL ZQICE  (NPROMA,NFLEVG)
      REAL ZQSAT  (NPROMA,NFLEVG)
      REAL ZFRSOC(NPROMA,0:1),ZFRTHC(NPROMA,0:1)
      REAL ZFRSOD(NPROMA)    ,ZFRTHD(NPROMA)

!     --- OZONE PHOTO-CHEMISTRY FIELDS ---
      REAL ZKOZO(NPROMA,NFLEVG*NVCLIS+1)

!     --- 1D DIAGNOSTIC FIELDS, SURFACE FLUXES
      REAL ZEMIS  (NPROMA)
      REAL ZFCHSP (NPROMA),ZFCLL  (NPROMA)
      REAL ZFCLN  (NPROMA),ZFEVN  (NPROMA),ZFEVL  (NPROMA)
      REAL ZFLWSP (NPROMA)
      REAL ZFONTE (NPROMA)
      REAL ZRUISP (NPROMA)
      REAL ZRUISS (NPROMA),ZQS    (NPROMA)
      REAL ZUSTRG (NPROMA),ZVSTRG (NPROMA),ZVDISG (NPROMA)
      REAL ZVDIS  (NPROMA)

      INTEGER IBUFP1(NDGSA:NDGEN)
      REAL ZGP (NPROMA,NGP)
      REAL ZGP1(NPROMA,NGPP)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------


!*       1.    Interface to global arrays.
!              ---------------------------


!*       1.1   INITIAL COMPUTATIONS

      CALL TSKVAL(ITASK,IGPTSK)
      IPCT = NLATPBF(KGL1)

      IF(NSTEP.GT.0) THEN
        LLFSTEP = .FALSE.
      ELSE
        LLFSTEP = .TRUE.
      ENDIF

      IF(NSTEP.LT.NSTOP2) THEN
        LLLSTEP = .FALSE.
      ELSE
        LLLSTEP = .TRUE.
      ENDIF
! Adiabatic NNMI iteration
      LLADNMI = CDCONF.EQ.'E' .OR. CDCONF.EQ.'F'
! NNMI iteration or initial fluxes
      IF (LLADNMI .OR. CDCONF.EQ.'M' .OR. CDCONF.EQ.'X') THEN
        LLFSTEP = .TRUE.
        LLLSTEP = .TRUE.
      ENDIF
! Time-step for tendencies (dyn.:TSTEP (eul) or RTACUMT (slag), total:RTACUMT)
      IF (LLADNMI) THEN
        IF (LSLAG) THEN
          ZDT = RTACUMT
        ELSE
          ZDT = TSTEP
        ENDIF
      ELSEIF (CDCONF.EQ.'M') THEN
        ZDT = RTACUMT
      ELSE
        ZDT= TDT
      ENDIF

      IF(CDCONF.EQ.'B') THEN
        LLMLPP = .TRUE.
      ELSE
        LLMLPP = .FALSE.
      ENDIF
! Physics is called in CPGLAG
      LLDIAB = (LMPHYS.OR.LEPHYS) .AND. LAGPHY

      IF (LMESSP) THEN
        IST   = 1
        IEND  = KNUMB
        ISTC  = 1
        IENDC = KNUMBE
      ELSE
        IST   = NDIST(KGL1)
        IEND  = NDIEND(KGL2)
        ISTC  = NCIST(KGL1)
        IENDC = NCIEND(KGL2)
      ENDIF
! Advection of cloud variables
      LLADVL = .FALSE.
      LLADVI = .FALSE.
      LLADVA = .FALSE.
      IF(LADVAMV) THEN
        IF(LSPL.OR.LGPL) LLADVL = .TRUE.
        IF(LSPI.OR.LGPI) LLADVI = .TRUE.
        IF(LSPA.OR.LGPA) LLADVA = .TRUE.
      ENDIF

!*       1.2   SEMI-LAGRANGIAN BUFFERS

      IB2 = MFINDBUF(IPCT,NBFPSL2,NSLB2)

      IF(LSLAG) THEN
        IB1 = MFINDBUF(IPCT,NBFPSL1,NSLB1)

!*       1.4   BUFFER POINTER

        IF (.NOT.LMESSP) THEN
          DO JGL=NDGSA,NDGEN
            IBUFP1(JGL) = 0
          ENDDO
          IGLST = MAX(KGL1-NSLWIDE,MAX(NDGSA,NDGUN))
          IGLEN = MIN(KGL2+NSLWIDE,MIN(NDGEN,NDGUX))
          DO JGL = IGLST,IGLEN
            IPCTR = NLATPBF(JGL)
            IBUFP1(JGL) = MFINDBUF(IPCTR,NBFPSL1,NSLB1)
          ENDDO
        ENDIF
      ENDIF

!*       1.5   SURFACE PRESSURE VARIABLES

      IF (LLDIAB .AND. .NOT.LLADNMI) THEN
        DO JROF=IST,IEND
          IF(NLOSP.EQ.0)THEN
            ZPRE9 (JROF,NFLEVG) = EXP(PB2(JROF,MSLB2SP9,IB2))
          ELSEIF(NLOSP.EQ.1)THEN
            ZPRE9 (JROF,NFLEVG) = PB2(JROF,MSLB2SP9,IB2)
          ENDIF
        ENDDO
      ENDIF

!*       1.6   SURFACE FIELDS FOR PHYSICS

      IF (LLDIAB .AND. .NOT.LLADNMI) THEN
        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &   GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &   ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)
        DO JROF=IST,IEND
          ZQS(JROF) = 0.
        ENDDO
        IF(LLFSTEP) THEN
          DO JFLD=1,NGPP
            IFLD0 = MGP0+JFLD-1
            IFLD9 = MGP9+JFLD-1
            DO JROF=IST,IEND
              ZGP(JROF,IFLD9) = ZGP(JROF,IFLD0)
            ENDDO
          ENDDO
        ENDIF
        DO JFLD=1,NGPP
          IFLD9 = MGP9+JFLD-1
          DO JROF=IST,IEND
            ZGP1(JROF,JFLD) = ZGP(JROF,IFLD9)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       2.   SEMI-LAGRANGIAN  COMPUTATIONS
!             -----------------------------

!*       2.1  SEMI-LAGRANGIAN (FLUX ARRAYS USED AS WORK SPACE)

      IF(LSLAG) THEN
        IFLDN=0
        IFLDX=NFLDSLB1-1

!        Caution: arrays ZDIFCQ to ZSTRTV are here only work arrays
!                 which have no relationship with physics. These arrays are
!                 dummy arguments only to save memory in CPGLAG.

        CALL LAPINE(IST,IEND,KSTGLO,KASLB1,NPROMA,IFLDN,IFLDX,NSLB1
     &   ,IBUFP1,PCOLON,PSILON,PGM,PGEMU,PGSQM2,PGECLO,PGESLO,PGNORDL
     &   ,PGNORDM,PRINDX,PRINDY
     &   ,PB1(1,MSLB1UR0,1)  ,PB1(1,MSLB1VR0,1)   ,PB1(1,MSLB1WR0,1)
     &   ,PB1(1,MSLB1UR9,1)  ,PB1(1,MSLB1VR9,1)
     &   ,PB2(1,MSLB2URL,IB2),PB2(1,MSLB2VRL,IB2) ,PB2(1,MSLB2WRL,IB2)
     &   ,PB1(1,MSLB1SP0,1)  ,PB1(1,MSLB1SP9,1)   ,PB1(1,MSLB1U9,1)
     &   ,PB1(1,MSLB1V9,1)   ,PB1(1,MSLB1T9,1)    ,PB1(1,MSLB1Q9,1)
     &   ,PB1(1,MSLB1O39,1)  ,PB1(1,MSLB1L9,1)    ,PB1(1,MSLB1I9,1)
     &   ,PB1(1,MSLB1A9,1)
     &   ,PB1(1,MSLB1SV9,1)  ,PB1(1,MSLB1C9,1)    ,PB1(1,MSLB1VD9,1)
     &   ,PB1(1,MSLB1PD9,1)  ,PB1(1,MSLB1Y9,1)    ,PB1(1,MSLB1UZ9,1)
     &   ,PB1(1,MSLB1VZ9,1)  ,PB1(1,MSLB1TZ9,1)   ,PB1(1,MSLB1QZ9,1)
     &   ,PB1(1,MSLB1O3Z9,1) ,PB1(1,MSLB1LZ9,1)   ,PB1(1,MSLB1IZ9,1)
     &   ,PB1(1,MSLB1AZ9,1)
     &   ,PB1(1,MSLB1SVZ9,1) ,PB1(1,MSLB1U0,1)    ,PB1(1,MSLB1V0,1)
     &   ,PB1(1,MSLB1T0,1)   ,PB1(1,MSLB1Q0,1)    ,PB1(1,MSLB1C0,1)
     &   ,PB1(1,MSLB1VD0,1)  ,PB1(1,MSLB1PD0,1)
     &   ,PB1(1,MSLB1UZ0,IB1),PB1(1,MSLB1VZ0,IB1) ,PB1(1,MSLB1TZ0,IB1)
     &   ,PB1(1,MSLB1QZ0,IB1),PB1(1,MSLB1O3Z0,IB1),PB1(1,MSLB1LZ0,IB1)
     &   ,PB1(1,MSLB1IZ0,IB1),PB1(1,MSLB1AZ0,IB1)
     &   ,PB1(1,MSLB1SVZ0,IB1),PB1(1,MSLB1DER,1)
     &   ,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2)  ,PB2(1,MSLB2T1,IB2)
     &   ,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2O31,IB2) ,PB2(1,MSLB2L1,IB2)
     &   ,PB2(1,MSLB2I1,IB2) ,PB2(1,MSLB2A1,IB2) 
     &   ,PB2(1,MSLB2SV1,IB2),PB2(1,MSLB2VD1,IB2)
     &   ,PB2(1,MSLB2PD1,IB2),PB2(1,MSLB2Y1,IB2)  ,PB2(1,MSLB2SP1,IB2)
     &   ,ZDIFCQ ,ZDIFCS ,ZDIFTQ ,ZDIFTS ,ZDIFTQN
     &   ,ZDIFTQL,ZFCCQN ,ZFCCQL ,ZFCSQN ,ZFCSQL
     &   ,ZFCQLNG,ZFCQNNG,ZFCQNG ,ZFPLCL ,ZFPLCN
     &   ,ZFHPSL ,ZFPLSL ,ZFPLSN ,ZFRSO  ,ZFRTH  ,ZSTRCU
     &   ,ZSTRCV ,ZSTRDU ,ZSTRDV ,ZSTRTU ,ZSTRTV)


!*       2.2  SIGNAL BUFFER HAS BEEN USED

        IF (.NOT.LMESSP) THEN
          IGLST=MAX(KGL1-NSLWIDE,MAX(NDGSA,NDGUN))
          IGLEN=MIN(KGL2+NSLWIDE,MIN(NDGEN,NDGUX))
          DO JGL = IGLST,IGLEN
            IPCTR=NLATPBF(JGL)
            IDONE=MDONEBUF(IPCTR,NBFPSL1,NSLB1,
     &                     NLOCKSL1,NSLB1EV,LMLTSK)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3.   PREPARE FOR PHYSICS  COMPUTATIONS
!             ---------------------------------

      IF (LLDIAB .AND. .NOT.LLADNMI) THEN

!*      3.1   Compute pressure

        CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9)

!*      3.2   Compute auxiliary arrays related to the vertical

        CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &            ,ZPRE9,ZDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZDUM
     &            ,ZDUM,ZDUM)
        CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,ZPRE9,ZPRE9F)

!*      3.3   Compute R, Cp (and Kappa=ZDUM)

        CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PB2(1,MSLB2Q9,IB2),
     &   PB2(1,MSLB2I9,IB2),PB2(1,MSLB2L9,IB2),
     &   ZCP9,ZR9,ZDUM)

!*       3.4   Integrate Hydrostatics

        DO JROF=IST,IEND
          ZPHI9(JROF,NFLEVG) = POROG(JROF)
        ENDDO

        CALL GPGEO(NPROMA,IST,IEND,NFLEVG
     &     ,ZPHI9,ZPHIF9,PB2(1,MSLB2T9,IB2),ZR9,ZLNPR9,ZALPH9)

!*       3.5   Astronomy.

        DO JROF=IST,IEND
          ZMU0(JROF)=MAX( RSIDEC*PGEMU(JROF)
     &     -RCODEC*RCOVSR*SQRT(1.-PGEMU(JROF)**2)*COS(PGELAM(JROF))
     &     +RCODEC*RSIVSR*SQRT(1.-PGEMU(JROF)**2)*SIN(PGELAM(JROF))
     &     ,0.)
        ENDDO

        DO JROF=IST,IEND
          ZMU0M(JROF)=MAX( RSIDECM*PGEMU(JROF)
     &     -RCODECM*RCOVSRM*SQRT(1.-PGEMU(JROF)**2)*COS(PGELAM(JROF))
     &     +RCODECM*RSIVSRM*SQRT(1.-PGEMU(JROF)**2)*SIN(PGELAM(JROF))
     &     ,0.)
        ENDDO


!*       3.6  STORE T0+DYN.TEND IN CASE OF ACC. OF DIAB. TEND
!             USE T1 ARRAYS AS WORK-SPACE

        IF (LACUMTND) THEN
          DO JLEV=1,NFLEVG
            ILEV = JLEV-1
            DO JROF=IST,IEND
              PTT1(JROF,JLEV) = PB2(JROF,MSLB2T1+ILEV,IB2)
              PUT1(JROF,JLEV) = PB2(JROF,MSLB2U1+ILEV,IB2)
              PVT1(JROF,JLEV) = PB2(JROF,MSLB2V1+ILEV,IB2)
              PQT1(JROF,JLEV) = PB2(JROF,MSLB2Q1+ILEV,IB2)
              IF(LSPO3.OR.LGPO3) THEN
                PO3T1(JROF,JLEV) = PB2(JROF,MSLB2O31+ILEV,IB2)
              ENDIF
              IF(LSPL.OR.LGPL) THEN
                PLT1(JROF,JLEV) = PB2(JROF,MSLB2L1+ILEV,IB2)
              ENDIF
              IF(LSPI.OR.LGPI) THEN
                PIT1(JROF,JLEV) = PB2(JROF,MSLB2I1+ILEV,IB2)
              ENDIF
              IF(LSPA.OR.LGPA) THEN
                PAT1(JROF,JLEV) = PB2(JROF,MSLB2A1+ILEV,IB2)
              ENDIF
            ENDDO
          ENDDO
        ENDIF

!*       3.7  ADIABATIC TENDENCIES AS INPUT FOR PHYSICS
!             (SLB2T1 ETC. TEMPORALY USED FOR TENDENCIES)

        IF (CDCONF.EQ.'M') THEN
          ZDTPHY=RTACUMT
        ELSE
          ZDTPHY=TDT
        ENDIF
        TSPHY = MAX(ZDTPHY,1.)

        CALL GPMKTEND(IST,IEND,TSPHY
     &  ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)
     &  ,PB2(1,MSLB2Q1,IB2),PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2)
     &  ,PB2(1,MSLB2I1,IB2),PB2(1,MSLB2A1,IB2)
     &  ,PB2(1,MSLB2U9,IB2),PB2(1,MSLB2V9,IB2) ,PB2(1,MSLB2T9,IB2)
     &  ,PB2(1,MSLB2Q9,IB2),PB2(1,MSLB2O39,IB2),PB2(1,MSLB2L9,IB2)
     &  ,PB2(1,MSLB2I9,IB2),PB2(1,MSLB2A9,IB2)
     &   )

        IF (NLOSP.EQ.0) THEN
          DO JROF=IST,IEND
            ZPRS1(JROF,NFLEVG) = EXP(PB2(JROF,MSLB2SP1,IB2))
          ENDDO
        ELSE
          DO JROF=IST,IEND
            ZPRS1(JROF,NFLEVG) = PB2(JROF,MSLB2SP1,IB2)
          ENDDO
        ENDIF

        CALL GPPRE(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRS1,ZPRSF1)

!*       3.9 MISC.

!     SOLAR FLUX AT THE TOP (/YOMPHY3/)
!      introduce season correction
        RII0 = RIP0
        IF(LRAYFM) RII0 = RIP0M
        IF(LRAYFM15) RII0 = RIP0M15
      ENDIF

!*       3.10 OZONE CHEMISTRY.

      IF(LEO3CH) THEN
        IF(NTOZ3D.GT.0.OR.NTOZ2D.GT.0.OR.NTOZ1D.GT.0) THEN
          IF (LMESSP) THEN
            CALL GPINOZSTDM(IST,IEND,KSTGLO,ZKOZO)
          ELSE
            CALL GPINOZSTSM(IST,IEND,KSTGLO,KGL1,KGL2,ZKOZO,ZDUMMY)
          ENDIF   
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       4.   CALL PHYSICS
!             -------------

      IF (LLDIAB .AND. .NOT.LLADNMI) THEN


!*     4.1  STORE THE MODEL TRAJECTORY AT T-DT


        IF  (LETRAJP) THEN

          IFIELDS=NG3D95*NFLEVG+NG3P95*(NFLEVG+1)+NG3S95*NCSS+
     &     NG2D95     
          CALL WRPHTRAJ (NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS
     &     ,PB2(1,MSLB2T9 ,IB2),PB2(1,MSLB2Q9 ,IB2)
     &     ,PB2(1,MSLB2U9 ,IB2),PB2(1,MSLB2V9 ,IB2),PB2(1,MSLB2VVEL,IB2)
     &     ,PB2(1,MSLB2SP9,IB2),PB2(1,MSLB2SP1,IB2)
     &     ,PB2(1,MSLB2T1 ,IB2),PB2(1,MSLB2Q1 ,IB2)
     &     ,PB2(1,MSLB2U1 ,IB2),PB2(1,MSLB2V1 ,IB2)
     &     ,ZGP(1,MVREMTD),ZGP(1,MVRTRSW),ZGP(1,MQLINU9),ZGP(1,MTSLNU9)
     &     ,ZGP(1,MFSNNU9),ZGP(1,MWRENU9),ZGP(1,MTRENU9),ZGP(1,MVDIEWSS)
     &     ,ZGP(1,MVDINSSS),ZGP(1,MVDISSHF),ZGP(1,MVDIE),ZGP(1,MVFASQ) 
     &     ,ZGP(1,MVNTOP)  ,ZGP(1,MVNBAS)  ,ZGP(1,MVNACPR)
     &     ,ZGP(1,MVDZ0F)  ,ZGP(1,MVDLZ0H)                             )

        ENDIF    

!*     4.2  CALL PHYSICS


        CALL CALLPAR (IST,IEND,NPROMA,NCSS,NCXP,NVXP,NVXP2
     &  ,NCEXTR,NVEXTR,NVXTR2,NVRADF
     &  ,1,NFLEVG,KPROC,NSTART,NSTEP,NVCLIS
! - INPUT
     &  ,ZPHI9   ,ZPRE9  ,ZPHIF9 ,ZPRE9F ,ZDELP9(1,1)
     &  ,PB2(1,MSLB2U9,IB2) ,PB2(1,MSLB2V9,IB2) ,PB2(1,MSLB2T9,IB2)
     &  ,PB2(1,MSLB2Q9,IB2) ,PB2(1,MSLB2O39,IB2),PB2(1,MSLB2L9,IB2) 
     &  ,PB2(1,MSLB2I9,IB2) ,PB2(1,MSLB2A9,IB2) ,ZCP9
     &  ,ZGP(1,MFSNNU9),ZGP(1,MTSLNU9),ZGP(1,MWRENU9),ZGP(1,MTRENU9)
     &  ,ZGP(1,MQLINU9),ZGP(1,MEXTRP9),ZGP(1,MXTRP29)
     &  ,PB2(1,MSLB2VVEL,IB2),ZPRS1
     &  ,ZGP(1,MVDIEWSS),ZGP(1,MVDINSSS),ZGP(1,MVDISSHF),ZGP(1,MVDIE)
     &  ,ZGP(1,MWAVES0)
     &  ,ZPRSF1  ,PGECLO ,PGESLO ,ZGP(1,MVFALBF) ,PRCORI
     &  ,ZGP(1,MVFEMISF),ZGP(1,MVFITM) ,ZGP(1,MVFVEG)
     &  ,ZGP(1,MVFZ0F)  ,ZMU0   ,ZMU0M 
     &  ,ZGP(1,MVFGETRL),ZGP(1,MVFVRLAN),ZGP(1,MVFVRLDI),ZGP(1,MVFSIG)
     &  ,ZGP(1,MVFASQ ) ,ZGP(1,MVFLZ0H) ,PGEMU,ZKOZO
     &  ,PSTOPHU,PSTOPHV,PSTOPHT,PSTOPHQ
! - UPDATED
     &  ,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)
     &  ,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2)
     &  ,PB2(1,MSLB2I1,IB2) ,PB2(1,MSLB2A1,IB2) 
     &  ,ZGP(1,MVREMTD),ZGP(1,MVREMTU),ZGP(1,MVRTRSW)
     &  ,ZGP(1,MVNTOP) ,ZGP(1,MVNBAS) ,ZGP(1,MVNACPR)
! - OUTPUT
     &  ,ZDIFCQ  ,ZDIFCS ,ZDIFTQ ,ZDIFTS,ZFCQNG  ,ZFPLCL ,ZFPLCN,ZFPLSL
     &  ,ZFPLSN  ,ZFHPCL ,ZFHPCN ,ZFHPSL,ZFHPSN  ,ZFRSO  ,ZFRSOC
     &  ,ZFRSOD
     &  ,ZFRTH   ,ZFRTHC ,ZFRTHD
     &  ,ZSTRCU  ,ZSTRCV ,ZSTRDU ,ZSTRDV,ZSTRTU  ,ZSTRTV
     &  ,ZDIFTQN ,ZDIFTQL,ZFCCQN ,ZFCCQL,ZFCSQN  ,ZFCSQL ,ZFCQLNG
     &  ,ZFCQNNG ,ZNEB   ,ZQICE  ,ZQLI  ,ZQSAT
     &  ,ZGP(1,MVEXTRA)  ,ZGP(1,MVEXTR2) ,ZGP(1,MVDALB )  ,ZEMIS 
     &  ,ZGP(1,MVRCLFR)  ,ZGP(1,MVRCLLW) ,ZGP(1,MVRCLIW)
     &  ,ZFCHSP  ,ZFEVL  ,ZFEVN  ,ZFLWSP,ZFONTE  ,ZGP(1,MVDZ0F)
     &  ,ZGP(1,MVDLZ0H)  ,ZRUISP  ,ZRUISS ,ZFCLL  ,ZFCLN
     &  ,ZGP(1,MVD10U )  ,ZGP(1,MVD10V ) ,ZGP(1,MVD2T)   ,ZGP(1,MVD2D)
     &  ,ZVD2Q
     &  ,ZGP(1,MVDCCC )  ,ZGP(1,MVDLCC ) ,ZGP(1,MVDMCC)  ,ZGP(1,MVDHCC)
     &  ,ZGP(1,MVDTCC)
     &  ,ZVDIS   ,ZVDISG ,ZUSTRG ,ZVSTRG
     &  ,ZSNSE1  ,ZTSAE1 ,ZWLE1  ,ZTLE1 ,ZWSAE1  ,ZEXTRE1,ZXTR2E1
     &  ,ZGP1(1,MWAVES0+1),ZGP1(1,MWAVES0+2) )

!*       4.3  NEW T+1, ACC. OF TEND. FOR NMI, DIAGNOSTICS

        IF(LEZERO) THEN
          IPROMT=NPROMA
        ELSE
          IPROMT=1
        ENDIF

        CALL POSTPHY(    IST    ,IEND   ,LLFSTEP,LLMLPP
     &  ,KPROC  ,NCSS   ,NCXP   ,NVXP   ,IPROMT ,KSTGLO
     &  ,NVXP2  ,ZDTPHY ,KGL1   ,KGL2   ,IPCT   ,KWORK  ,PWORK  ,IGPTSK
     &  ,PB2(1,MSLB2U9,IB2),PB2(1,MSLB2V9,IB2) ,PB2(1,MSLB2T9,IB2) 
     &  ,PB2(1,MSLB2Q9,IB2),PB2(1,MSLB2O39,IB2),PB2(1,MSLB2L9,IB2) 
     &  ,PB2(1,MSLB2I9,IB2),PB2(1,MSLB2A9,IB2) 
     &  ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2) 
     &  ,PB2(1,MSLB2Q1,IB2),PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2) 
     &  ,PB2(1,MSLB2I1,IB2),PB2(1,MSLB2A1,IB2) 
     &  ,ZCP9   ,ZDELP9 ,ZDIFTQ ,ZDIFCQ ,ZDIFTS ,ZDIFCS
     &  ,ZFRSO  ,ZFRSOD ,ZFRTH  ,ZFRTHD
     &  ,ZFHPCL ,ZFHPCN ,ZFHPSL ,ZFHPSN ,ZFPLCL
     &  ,ZFPLCN ,ZFPLSL ,ZFPLSN ,ZSTRCU ,ZSTRCV ,ZSTRDU ,ZSTRDV
     &  ,ZDIFTQN,ZDIFTQL,ZFCCQN ,ZFCCQL ,ZFCSQN ,ZFCSQL ,ZFCQLNG
     &  ,ZFCQNNG,ZSTRTU ,ZSTRTV ,ZRDELP9
     &  ,ZPHIF9 ,ZGP(1,MTRENU9 ),ZQS    ,POROG  ,ZFEVL  ,ZFEVN
     &  ,PGESLO ,PGECLO ,ZGP(1,MVFITM ) ,ZGP(1,MVFVEG)  ,ZGP(1,MVDZ0F)
     &  ,ZTSAE1 ,ZTLE1  ,ZWSAE1 ,ZWLE1  ,ZSNSE1 ,ZEXTRE1,ZXTR2E1
     &  ,ZGP1(1,MFSNNU1),ZGP1(1,MTSLNU1),ZGP1(1,MWRENU1),ZGP1(1,MTRENU1)
     &  ,ZGP1(1,MQLINU1),ZGP1(1,MEXTRP1),ZGP1(1,MXTRP21)
     &  ,PUT1   ,PVT1   ,PTT1   ,PQT1   ,PO3T1  ,PLT1   ,PIT1   ,PAT1 
     &  ,ZPRE9  ,ZPRE9F ,ZGP(1,MFSNNU0 ),ZGP(1,MWRENU0 ),ZFCLL  ,ZFCLN
     &  ,ZGP(1,MTRENU0 ),ZGP(1,MTSLNU0 ),ZGP(1,MQLINU0 ),ZGP(1,MVD2T)
     &  ,ZVD2Q          ,ZGP(1,MVD10U)  ,ZGP(1,MVD10V)  ,ZGP(1,MVDLZ0H)
     &  ,ZGP(1,MVDALB )
     &  ,ZVDIS  ,ZVDISG ,ZUSTRG
     &  ,ZVSTRG ,ZRUISS
     &  ,ZGP(1,MVDLSP ) ,ZGP(1,MVDCP  ) ,ZGP(1,MVDSF   ),ZGP(1,MVDBLD)
     &  ,ZGP(1,MVDSSHF ),ZGP(1,MVDSLHF ),ZGP(1,MVDMSL)
     &  ,ZGP(1,MVDSSR  ),ZGP(1,MVDSTR )
     &  ,ZGP(1,MVDSSRD ),ZGP(1,MVDSTRD)
     &  ,ZGP(1,MVDTSR  ),ZGP(1,MVDTTR)
     &  ,ZGP(1,MVDIEWSS),ZGP(1,MVDINSSS)
     &  ,ZGP(1,MVDEWSS ),ZGP(1,MVDNSSS ),ZGP(1,MVDE    ),ZGP(1,MVDLGWS)
     &  ,ZGP(1,MVDISSHF),ZGP(1,MVDIE   ),ZGP(1,MVDTCW  ),ZGP(1,MVDTCWV)
     &  ,ZGP(1,MVDMGWS ),ZGP(1,MVDGWD  ),ZGP(1,MVDMX2T ),ZGP(1,MVDMN2T)
     &  ,ZGP(1,MVDRO   ),ZGP(1,MVDCSF  ),ZGP(1,MVDLSSF) ,ZGP(1,MVDTCO3)
     &  ,PGNORDL,PGNORDM,PGEMU,PGSQM2,PGELAM,PGAW,ZFCQNG ,ZFCHSP ,ZFLWSP
     &  ,ZFONTE ,ZRUISP )

      ENDIF

!*    4.3  Accumulation of coupled fields

      IF(NFRCO.NE.0.AND.LAGPHY) THEN
        CALL CUMCOE (NPROMA ,IST ,IEND ,KSTGLO ,KGL1 ,KGL2,
     &   ZSTRDU(1,NFLEVG) ,ZSTRTU(1,NFLEVG),
     &   ZSTRDV(1,NFLEVG) ,ZSTRTV(1,NFLEVG),
     &   ZFRTH (1,NFLEVG) ,ZFRSO (1,NFLEVG), 
     &   ZFCLL            ,ZFCLN,
     &   ZDIFTS(1,NFLEVG) ,ZDIFTQ(1,NFLEVG),
     &   ZFPLCL(1,NFLEVG) ,ZFPLCN(1,NFLEVG),
     &   ZFPLSL(1,NFLEVG) ,ZFPLSN(1,NFLEVG),
     &   ZRUISS           ,ZRUISP)
      ENDIF

!     ------------------------------------------------------------------

!*       5.   FINISH
!             ------

!*       5.1  TRANSFER FROM BUFFER TO T+DT ARRAYS (USUAL CASE)

      CALL GPENDTR(CDCONF,IST,IEND,LLADNMI,LLMLPP,ZDT
     & ,PB2(1,MSLB2U1,IB2)  ,PB2(1,MSLB2V1,IB2)  ,PB2(1,MSLB2T1,IB2)
     & ,PB2(1,MSLB2Q1,IB2)  ,PB2(1,MSLB2O31,IB2) ,PB2(1,MSLB2L1,IB2)
     & ,PB2(1,MSLB2I1,IB2)  ,PB2(1,MSLB2A1,IB2)
     & ,PB2(1,MSLB2PD1,IB2) ,PB2(1,MSLB2VD1,IB2) ,PB2(1,MSLB2SV1,IB2)
     & ,PB2(1,MSLB2SP1,IB2)
     & ,PB2(1,MSLB2U0,IB2)  ,PB2(1,MSLB2V0,IB2)  ,PB2(1,MSLB2T0,IB2)
     & ,PB2(1,MSLB2SP0,IB2) ,PB2(1,MSLB2VVEL,IB2)
     & ,PB2(1,MSLB2USI,IB2) ,PB2(1,MSLB2VSI,IB2) ,PB2(1,MSLB2TSI,IB2)
     & ,PB2(1,MSLB2SPSI,IB2),PB2(1,MSLB2PDSI,IB2),PB2(1,MSLB2VDSI,IB2)
     & ,PUT1    ,PVT1     ,PTT1    ,PQT1   ,PO3T1  ,PLT1   ,PIT1  ,PAT1
     & ,PSPD1   ,PSVD1    ,PSVT1   ,PSPT1  ,PVVELPP,PTPP)

!*       5.2   WRITE OUT NON-HYDROSTATIC STRANGER Y

      IF (LNHDYN.AND.LSLAG.AND.NSITER.GT.0) THEN
        CALL ESTRCPL(IST,IEND,ISTC,IENDC,KSTGLO,IPCT
     & ,PB2(1,MSLB2Y1,IB2))

      ENDIF

!*       5.4  SIGNAL BUFFER HAS BEEN USED

      IF (.NOT.LMESSP) THEN
        DO JGL=KGL1,KGL2
          IPCTR = NLATPBF(JGL)
          IDONE = MDONEBUF(IPCTR,NBFPSL2,NSLB2,
     &                     NLOCKSL2,NSLB2EV,LMLTSK)
        ENDDO
      ENDIF

!*       5.5  LAST STEP IN ACCUMULATION OF DIABATIC TENDENCIES

      IF(LACUMTND.AND..NOT.LMESSP) THEN
        CALL CPACTND2(KGL1,KGL2,IST,IEND,IPCT,KWORK,PWORK,
     &                PUT1,PVT1,PTT1,PQT1,PSPT1)
      ELSEIF (LMESSP.AND.LACUMTND.AND.NSTEP.EQ.NACUMTF-1) THEN
        ZNORM = 1. / REAL(NACUMTF - NACUMTS + 1)
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            PTT1(JROF,JLEV) = GTENDT(JROF+NTNDPNT,JLEV) * ZNORM
            PUT1(JROF,JLEV) = GTENDU(JROF+NTNDPNT,JLEV) * ZNORM
            PVT1(JROF,JLEV) = GTENDV(JROF+NTNDPNT,JLEV) * ZNORM
          ENDDO
        ENDDO

        DO JROF=IST,IEND
          PSPT1(JROF) = GTNDPS(JROF+NTNDPNT) * ZNORM
        ENDDO
!     ------------------------------------------------------------------

!*       5.54  SET Q ARRAY TO 0.
!              -----------------

        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            PQT1(JROF,JLEV) = 0.0
          ENDDO
        ENDDO
      ENDIF
      IF (LMESSP) NTNDPNT=NTNDPNT+IEND-IST+1

!*       5.6  DIVIDE BY MAP FACTOR

      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          PUT1(JROF,JLEV) = PUT1(JROF,JLEV)/PGM(JROF)
          PVT1(JROF,JLEV) = PVT1(JROF,JLEV)/PGM(JROF)
        ENDDO
      ENDDO

!*    5.7   SURFACE FIELDS TIMESTEPPING

!     NO TIME-STEPPING FOR SURFACE FIELDS IF NNMI ITERATION.

      IF (LLDIAB .AND. .NOT.LLADNMI) THEN
        IF (CDCONF.NE.'M'.AND.CDCONF.NE.'X') THEN
          IF (LTWOTL) THEN

            DO JFLD=1,NGPP
              IFLD0 = MGP0+JFLD-1
              IFLD9 = MGP9+JFLD-1
              DO JROF=IST,IEND
                ZGP(JROF,IFLD9) = ZGP1(JROF,JFLD)
                ZGP(JROF,IFLD0) = ZGP1(JROF,JFLD)
              ENDDO
            ENDDO

          ELSE     
            CALL GPTFP(IST,IEND,ZGP(1,MGP9),ZGP(1,MGP0),ZGP1)
          ENDIF

          CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &     GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &     ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPGLAG
