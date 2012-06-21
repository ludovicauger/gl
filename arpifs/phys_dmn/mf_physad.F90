SUBROUTINE MF_PHYSAD &
 & (KST,KEND,KPCT,KGL3,KGL4,KOFF,KSTGLO,LDRETCFOU,PDTPHY, &
 & PBASCOTC,PBASSITC,PFORAB3C,PFORAB4C,PFORAB6C,PFORAB3N,PFORAB4N,PFORAB6N, &
 & PFORAT1C,PFORAT2C,PFORAT3C,PFORAT4C,PFORAT5C,PFORAT1N,PFORAT2N,PFORAT3N, &
 & PFORAT4N,PFORAT5N,PFOCOR,PFOAC, &
 & PGELAM,PGEMU,PGM,POROG, &
 & PUT0,PVT0,PTT0,PQT0,PQT0L,PQT0M, &
 & PCP0,PDELP0,PRDELP0,PHI0,PHIF0,PRE0,PRE0F,PEVEL0, &
 & PUT9,PVT9,PTT9,PQT9, &
 & PCP9,PDELP9,PRDELP9,PHI9,PHIF9,PRE9,PRE9F, &
 & PQS,PQS1,PSNS,PTS,PTS1, &
 & PB2, &
 & KFIELDS, &
 & PRAB3C,PRAB4C,PRAB6C,PRAB3N,PRAB4N,PRAB6N,PRAT1C,PRAT2C,PRAT3C,PRAT4C, &
 & PRAT5C,PRAT1N,PRAT2N,PRAT3N,PRAT4N,PRAT5N,PCOR,PAC, &
 & PUT5,PVT5,PTT5,PQT5,PQT5L,PQT5M, &
 & PCP5,PDELP5,PRDELP5,PHI5,PHIF5,PRE5,PRE5F,PEVEL5, &
 & PUT95,PVT95,PTT95,PQT95, &
 & PCP95,PDELP95,PRDELP95,PHI95,PHIF95,PRE95,PRE95F, &
 & PGP5CST,CDLOCK)
!
#include "tsmbkind.h"
!
USE YOMCT0   , ONLY : LTWOTL
USE YOMPHY2  , ONLY : TSPHY
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NTCMAX   ,NPROMM
USE YOMDIMT  , ONLY : NPROMT
USE YOMCT3   , ONLY : NSTEP
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMSIMPHL, ONLY : LTRAJPST ,LRAYSP
USE YOMRCOEF , ONLY : LRCOEF   ,NG3SR    ,NGMTR
USE YOMIOP   , ONLY : NG3DT95  ,NG3PR95  ,NG2DSF5
USE YOMDPHY  , ONLY : NTSSG
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1
USE TRAJ_CONST, ONLY: MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFGETRL5,&
           &MVFITM5  ,MVFVEG5  ,MVFVRLAN5,MVFVRLDI5,NTRAJ_CST
USE TRAJECTORY, ONLY: get_traj_sfc, NGP5
!
!
!
#ifdef DOC
!**** *MF_PHYSAD* - METEO-FRANCE physics: adjoint grid point calculations.
!
!     Purpose.
!     --------
!        METEO-FRANCE physics: adjoint grid point calculations.
!
!**   Interface.
!     ----------
!        *CALL* *MF_PHYSAD(...)*
!
!        Explicit arguments :
!        --------------------
!
!     INPUT in TL and AD:
!     -------------------
!        KST       : first element of work.
!        KEND      : last element of work.
!        KPCT      : packet number.
!        KGL3,KGL4 : DM-local first and last latitude of computations
!                    - bounds NPROMA-packets for calculations.
!        KOFF      : index offset between NPROMM-arrays and NBDYSZ-arrays.
!        KSTGLO    : global offset.
!        LDRETCFOU : .T. -> CPPFTTCINV is called.
!        PDTPHY    : timestep used in the physics.
!        PBASCOTC  : cosine basis for Fourier transforms done in CPPFTTCINV.
!        PBASSITC  : sine basis for Fourier transforms done in CPPFTTCINV.
!        PFORAB3C  : clear-sky parallel/diffuse reflectivity (in Fourier).
!        PFORAB4C  : clear-sky diffuse transmissivity (in Fourier).
!        PFORAB6C  : clear-sky diffuse reflectivity (in Fourier).
!        PFORAB3N  : cloudy parallel/diffuse reflectivity (in Fourier).
!        PFORAB4N  : cloudy diffuse transmissivity (in Fourier).
!        PFORAB6N  : cloudy diffuse reflectivity (in Fourier).
!        PFORAT1C  : clear-sky parallel transmissivity (in Fourier).
!        PFORAT2C  : clear-sky parallel/diffuse transmissivity (in Fourier).
!        PFORAT3C  : clear-sky parallel/diffuse reflectivity (in Fourier).
!        PFORAT4C  : clear-sky diffuse transmissivity (in Fourier).
!        PFORAT5C  : clear-sky diffuse reflectivity (in Fourier).
!        PFORAT1N  : cloudy parallel transmissivity (in Fourier).
!        PFORAT2N  : cloudy parallel/diffuse transmissivity (in Fourier).
!        PFORAT3N  : cloudy parallel/diffuse reflectivity (in Fourier).
!        PFORAT4N  : cloudy diffuse transmissivity (in Fourier).
!        PFORAT5N  : cloudy diffuse reflectivity (in Fourier).
!        PFOCOR    : correction for cloudiness for thermal radiation (in Four.).
!        PFOAC     : Curtis matrix for thermal rad. for clear sky (in Four.).
!        PGELAM    : geographic longitude.
!        PGEMU     : sine of geographic latitude.
!        PGM       : mapping factor.
!        POROG     : surface orography.
!
!     INPUT in TL, INPUT/OUTPUT in AD:
!     --------------------------------
!        PUT0      : zonal wind time t.
!        PVT0      : meridian wind time t.
!        PTT0      : temperature at time t.
!        PQT0      : humidity at time t.
!        PQT0L     : zonal derivative of humidity at time t.
!        PQT0M     : meridian derivative of humidity at time t.
!        PCP0      : "cp" at time t.
!        PDELP0    : pressure depth "delta prehyd" of layers at time t.
!        PRDELP0   : inverse of "delta prehyd" of layers at time t.
!        PHI0      : geopotential height on interlayers at time t.
!        PHIF0     : geopotential height on layers at time t.
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE0F     : hydrostatic pressure "prehyd" on layers at time t.
!        PEVEL0    : "etadot d prehyd / d eta" on interlayers at time t.
!        PUT9      : zonal wind at time t-dt.
!        PVT9      : meridian wind at time t-dt.
!        PTT9      : temperature at time t-dt.
!        PQT9      : humidity at time t-dt.
!        PCP9      : "cp" at time t-dt.
!        PDELP9    : pressure depth "delta prehyd" of layers at time t-dt.
!        PRDELP9   : inverse of "delta prehyd" of layers at time t-dt.
!        PHI9      : geopotential height on interlayers at time t-dt.
!        PHIF9     : geopotential height on layers at time t-dt.
!        PRE9      : hydrostatic pressure "prehyd" on interlayers at time t-dt.
!        PRE9F     : hydrostatic pressure "prehyd" on layers at time t-dt.
!
!     INPUT in TL and AD:
!     -------------------
!        PQS       : surface specific humidity at t or t-dt accord. to ltwotl.
!        PQS1      : surface specific humidity at t+dt.
!        PSNS      : mass of snow per unit surf at t or t-dt accord. to ltwotl.
!        PTS       : surface temperature at t or t-dt accord. to ltwotl.
!        PTS1      : surface temperature at t+dt.
!
!     INPUT/OUTPUT in TL and AD:
!     --------------------------
!        PB2       : buffer 2 (stores data between non lagged and lagged
!                    grid-point computations).
!
!     OUTPUT in TL and AD:
!     --------------------
!        KFIELDS   : number of "physical tendencies" fields to be stored
!                    on trajectory buffer.
!        PRAB3C    : clear-sky parallel/diffuse reflectivity (in g.p.).
!        PRAB4C    : clear-sky diffuse transmissivity (in g.p.).
!        PRAB6C    : clear-sky diffuse reflectivity (in g.p.).
!        PRAB3N    : cloudy parallel/diffuse reflectivity (in g.p.).
!        PRAB4N    : cloudy diffuse transmissivity (in g.p.).
!        PRAB6N    : cloudy diffuse reflectivity (in g.p.).
!        PRAT1C    : clear-sky parallel transmissivity (in g.p.).
!        PRAT2C    : clear-sky parallel/diffuse transmissivity (in g.p.).
!        PRAT3C    : clear-sky parallel/diffuse reflectivity (in g.p.).
!        PRAT4C    : clear-sky diffuse transmissivity (in g.p.).
!        PRAT5C    : clear-sky diffuse reflectivity (in g.p.).
!        PRAT1N    : cloudy parallel transmissivity (in g.p.).
!        PRAT2N    : cloudy parallel/diffuse transmissivity (in g.p.).
!        PRAT3N    : cloudy parallel/diffuse reflectivity (in g.p.).
!        PRAT4N    : cloudy diffuse transmissivity (in g.p.).
!        PRAT5N    : cloudy diffuse reflectivity (in g.p.).
!        PCOR      : correction for cloudiness for thermal radiation in g.p.
!        PAC       : Curtis matrix for thermal radiation for clear sky in g.p.
!
!     INPUT FOR TRAJECTORY ("5" ARRAYS) in TL and AD:
!     -----------------------------------------------
!        PUT5      : zonal wind time t.
!        PVT5      : meridian wind time t.
!        PTT5      : temperature time t.
!        PQT5      : humidity at time t.
!        PQT5L     : zonal derivative of humidity at time t.
!        PQT5M     : meridian derivative of humidity at time t.
!        PCP5      : "cp" at time t.
!        PDELP5    : pressure depth "delta prehyd" of layers at time t.
!        PRDELP5   : inverse of "delta prehyd" of layers at time t.
!        PHI5      : geopotential height on interlayers at time t.
!        PHIF5     : geopotential height on layers at time t.
!        PRE5      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE5F     : hydrostatic pressure "prehyd" on layers at time t.
!        PEVEL5    : "etadot d prehyd / d eta" on interlayers at time t.
!        PUT95     : zonal wind at time t-dt.
!        PVT95     : meridian wind at time t-dt.
!        PTT95     : temperature at time t-dt.
!        PQT95     : humidity at time t-dt.
!        PCP95     : "cp" at time t-dt.
!        PDELP95   : pressure depth "delta prehyd" of layers at time t-dt.
!        PRDELP95  : inverse of "delta prehyd" of layers at time t-dt.
!        PHI95     : geopotential height on interlayers at time t-dt.
!        PHIF95    : geopotential height on layers at time t-dt.
!        PRE95     : hydrostatic pressure "prehyd" on interlayers at time t-dt.
!        PRE95F    : hydrostatic pressure "prehyd" on layers at time t-dt.
!        PGP5CST   : surface grid-point fields.
!
!     INPUT-TEST:
!     -----------
!        CDLOCK    : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.
!
!        Implicit arguments :
!        --------------------
!
!     Method.
!     -------
!        See documentation
!
!     Externals.
!     ----------
!
!     Reference.
!     ----------
!
!     Author.
!     -------
!        2000-12-04: F. Bouyssel & J.M. Piriou
!
!     Modifications.
!     --------------
!      Modified :
!       K. YESSAD and F. BOUYSSEL (FEB 2001): adapt code to SL2TL + cleaning.
!       01-03, mesospheric drag - F. Bouyssel
!     ------------------------------------------------------------------
#endif
!
IMPLICIT NONE
!
! * INPUT (also INPUT in TL):
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEND
INTEGER_M,INTENT(IN)  :: KPCT
INTEGER_M,INTENT(IN)  :: KGL3
INTEGER_M,INTENT(IN)  :: KGL4
INTEGER_M,INTENT(IN)  :: KOFF
INTEGER_M,INTENT(IN)  :: KSTGLO
LOGICAL,INTENT(IN)    :: LDRETCFOU
REAL_B,INTENT(IN)     :: PDTPHY
REAL_B,INTENT(IN)     :: PBASCOTC(NTCMAX,NPROMM)
REAL_B,INTENT(IN)     :: PBASSITC(NTCMAX,NPROMM)
REAL_B,INTENT(IN)     :: PFORAB3C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAB4C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAB6C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAB3N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAB4N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAB6N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT1C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT2C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT3C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT4C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT5C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT1N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT2N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT3N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT4N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFORAT5N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFOCOR(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PFOAC((NFLEVG+1)*(NFLEVG+1),0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN)     :: PGELAM(NPROMA)
REAL_B,INTENT(IN)     :: PGEMU(NPROMA)
REAL_B,INTENT(IN)     :: PGM(NPROMA)
REAL_B,INTENT(IN)     :: POROG(NPROMA)

! * INPUT/OUTPUT (INPUT in TL):
REAL_B,INTENT(INOUT)  :: PUT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PCP0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PDELP0(NPROMA,0:NFLEVG+1)
REAL_B,INTENT(INOUT)  :: PRDELP0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PHI0(NPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PHIF0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PRE0(NPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PRE0F(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PEVEL0(NPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PUT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PCP9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PDELP9(NPROMA,0:NFLEVG+1)
REAL_B,INTENT(INOUT)  :: PRDELP9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PHI9(NPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PHIF9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PRE9(NPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PRE9F(NPROMA,NFLEVG)

! * INPUT (also INPUT in TL):
REAL_B,INTENT(IN)     :: PQS(NPROMM)
REAL_B,INTENT(IN)     :: PQS1(NPROMM)
REAL_B,INTENT(IN)     :: PSNS(NPROMM)
REAL_B,INTENT(IN)     :: PTS(NPROMM)
REAL_B,INTENT(IN)     :: PTS1(NPROMM)

! * INPUT/OUTPUT (also INPUT/OUTPUT in TL):
REAL_B,INTENT(INOUT)  :: PB2(NPROMA,NFLDSLB2)

! * OUTPUT (also OUTPUT in TL):
INTEGER_M,INTENT(OUT) :: KFIELDS
REAL_B,INTENT(OUT)    :: PRAB3C(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAB4C(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAB6C(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAB3N(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAB4N(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAB6N(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT1C(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT2C(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT3C(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT4C(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT5C(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT1N(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT2N(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT3N(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT4N(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PRAT5N(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PCOR(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PAC(NPROMM,(NFLEVG+1)*(NFLEVG+1))

! * INPUT FOR TRAJECTORY ("5" ARRAYS) (also INPUT in TL):
REAL_B,INTENT(IN)     :: PUT5(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PVT5(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PTT5(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PQT5(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PQT5L(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PQT5M(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PCP5(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PDELP5(NPROMT,0:NFLEVG+1)
REAL_B,INTENT(IN)     :: PRDELP5(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PHI5(NPROMT,0:NFLEVG)
REAL_B,INTENT(IN)     :: PHIF5(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PRE5(NPROMT,0:NFLEVG)
REAL_B,INTENT(IN)     :: PRE5F(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PEVEL5(NPROMT,0:NFLEVG)
REAL_B,INTENT(IN)     :: PUT95(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PVT95(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PTT95(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PQT95(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PCP95(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PDELP95(NPROMT,0:NFLEVG+1)
REAL_B,INTENT(IN)     :: PRDELP95(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PHI95(NPROMT,0:NFLEVG)
REAL_B,INTENT(IN)     :: PHIF95(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PRE95(NPROMT,0:NFLEVG)
REAL_B,INTENT(IN)     :: PRE95F(NPROMT,NFLEVG)
REAL_B,INTENT(IN)     :: PGP5CST(NPROMT,NTRAJ_CST)

! * INPUT-TEST:
CHARACTER*9,INTENT(IN):: CDLOCK

!     ------------------------------------------------------------------

!     Local arrays.
!     -------------

! * LOCAL REAL:

!     ==== COMPUTED BY CPPHINPAD ====
! ZMU0 : (NPROMM)           ; SOLAR ANGLE
! ZMU0M: (NPROMM)           ; SOLAR ANGLE (mean between radiation steps)
! ZCVGQ: (NPROMM,NFLEVG)    ; CONVERGENCE OF HUMIDITY

REAL_B :: ZMU0(NPROMM),ZCVGQ(NPROMM,NFLEVG)
REAL_B :: ZMU0M(NPROMM)

!     --- 1D DIAGNOSTIC FIELDS, MOON RADIATION.
! ZMU0LU   : (NPROMM)         ; LUNAR ANGLE.
REAL_B :: ZMU0LU(NPROMM)

! ZCVGQ5: (NPROMM,NFLEVG)   ; CONVERGENCE OF HUMIDITY
!
REAL_B :: ZCVGQ5(NPROMM,NFLEVG)

!     ==== FIELDS FOR SIMPL.PHYS.PARAM. ====

REAL_B :: ZDIFCQ(NPROMM,0:NFLEVG), ZDIFCS(NPROMM,0:NFLEVG)
REAL_B :: ZDIFTQ(NPROMM,0:NFLEVG), ZDIFTS(NPROMM,0:NFLEVG)
REAL_B :: ZFCCQN(NPROMM,0:NFLEVG), ZFCCQL(NPROMM,0:NFLEVG)
REAL_B :: ZFCSQN(NPROMM,0:NFLEVG), ZFCSQL(NPROMM,0:NFLEVG)
REAL_B :: ZFPLCL(NPROMM,0:NFLEVG), ZFPLCN(NPROMM,0:NFLEVG)
REAL_B :: ZFPLSL(NPROMM,0:NFLEVG), ZFPLSN(NPROMM,0:NFLEVG)
REAL_B :: ZFRSO (NPROMM,0:NFLEVG,NTSSG+1)
REAL_B :: ZFRTH (NPROMM,0:NFLEVG,NTSSG+1)
REAL_B :: ZSTRCU(NPROMM,0:NFLEVG), ZSTRCV(NPROMM,0:NFLEVG)
REAL_B :: ZSTRDU(NPROMM,0:NFLEVG), ZSTRDV(NPROMM,0:NFLEVG)
REAL_B :: ZSTRTU(NPROMM,0:NFLEVG), ZSTRTV(NPROMM,0:NFLEVG)
REAL_B :: ZSTRMU(NPROMM,0:NFLEVG), ZSTRMV(NPROMM,0:NFLEVG)
REAL_B :: ZFRMH (NPROMM,0:NFLEVG)
REAL_B :: ZFDIS (NPROMA,0:NFLEVG)

REAL_B :: ZDIFCQ5(NPROMM,0:NFLEVG), ZDIFCS5(NPROMM,0:NFLEVG)
REAL_B :: ZDIFTQ5(NPROMM,0:NFLEVG), ZDIFTS5(NPROMM,0:NFLEVG)
REAL_B :: ZFCCQN5(NPROMM,0:NFLEVG), ZFCCQL5(NPROMM,0:NFLEVG)
REAL_B :: ZFCSQN5(NPROMM,0:NFLEVG), ZFCSQL5(NPROMM,0:NFLEVG)
REAL_B :: ZFPLCL5(NPROMM,0:NFLEVG), ZFPLCN5(NPROMM,0:NFLEVG)
REAL_B :: ZFPLSL5(NPROMM,0:NFLEVG), ZFPLSN5(NPROMM,0:NFLEVG)
REAL_B :: ZFRSO5 (NPROMM,0:NFLEVG,NTSSG+1)
REAL_B :: ZFRTH5 (NPROMM,0:NFLEVG,NTSSG+1)
REAL_B :: ZSTRCU5(NPROMM,0:NFLEVG), ZSTRCV5(NPROMM,0:NFLEVG)
REAL_B :: ZSTRDU5(NPROMM,0:NFLEVG), ZSTRDV5(NPROMM,0:NFLEVG)
REAL_B :: ZSTRTU5(NPROMM,0:NFLEVG), ZSTRTV5(NPROMM,0:NFLEVG)
REAL_B :: ZSTRMU5(NPROMM,0:NFLEVG), ZSTRMV5(NPROMM,0:NFLEVG)
REAL_B :: ZFRMH5 (NPROMM,0:NFLEVG)

REAL_B :: ZKTROV5(NPROMM,0:NFLEVG),ZKUROV5(NPROMM,0:NFLEVG)
REAL_B :: ZXTROV5(NPROMM,0:NFLEVG),ZXUROV5(NPROMM,0:NFLEVG)
REAL_B :: ZCDROV5(NPROMM),ZCHROV5(NPROMM),ZXDROV5(NPROMM),ZXHROV5(NPROMM)

REAL_B :: ZTENDU(NPROMM,NFLEVG), ZTENDV(NPROMM,NFLEVG)
REAL_B :: ZTENDH(NPROMM,NFLEVG), ZTENDQ(NPROMM,NFLEVG)

REAL_B :: ZTENDU5(NPROMM,NFLEVG), ZTENDV5(NPROMM,NFLEVG)
REAL_B :: ZTENDH5(NPROMM,NFLEVG), ZTENDQ5(NPROMM,NFLEVG)

!     RADIATION COEFFICIENTS (for preliminary solution)

REAL_B :: ZAC(NFLEVG+1,NFLEVG+1)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IFIELDSS, IFIELDST, IJL, JL1, JL2, JLEV, JROF, JSG

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'MF_PHYSAD') CALL ABOR1('MF_PHYSAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!
!        1.0 Preliminary calculations.
!            -------------------------
!

TSPHY = MAX(PDTPHY,_ONE_)

DO JLEV = 0, NFLEVG
  DO JROF = KST, KEND
    ZDIFCQ(JROF,JLEV) = _ZERO_
    ZDIFCS(JROF,JLEV) = _ZERO_
    ZDIFTQ(JROF,JLEV) = _ZERO_
    ZDIFTS(JROF,JLEV) = _ZERO_
    ZFPLCL(JROF,JLEV) = _ZERO_
    ZFPLCN(JROF,JLEV) = _ZERO_
    ZFPLSL(JROF,JLEV) = _ZERO_
    ZFPLSN(JROF,JLEV) = _ZERO_
    ZFCCQN(JROF,JLEV) = _ZERO_
    ZFCCQL(JROF,JLEV) = _ZERO_
    ZFCSQN(JROF,JLEV) = _ZERO_
    ZFCSQL(JROF,JLEV) = _ZERO_
    ZSTRCU(JROF,JLEV) = _ZERO_
    ZSTRCV(JROF,JLEV) = _ZERO_
    ZSTRDU(JROF,JLEV) = _ZERO_
    ZSTRDV(JROF,JLEV) = _ZERO_
    ZSTRTU(JROF,JLEV) = _ZERO_
    ZSTRTV(JROF,JLEV) = _ZERO_
    ZSTRMU(JROF,JLEV) = _ZERO_
    ZSTRMV(JROF,JLEV) = _ZERO_
    ZFRMH (JROF,JLEV) = _ZERO_
    ZFDIS (JROF,JLEV) = _ZERO_
  ENDDO
ENDDO

DO JSG  = 1, NTSSG+1
  DO JLEV = 0, NFLEVG
    DO JROF = KST, KEND
      ZFRSO(JROF,JLEV,JSG) = _ZERO_
      ZFRTH(JROF,JLEV,JSG) = _ZERO_
    ENDDO
  ENDDO
ENDDO

DO JLEV = 1, NFLEVG
  DO JROF = KST, KEND
    ZTENDU(JROF,JLEV) = _ZERO_
    ZTENDQ(JROF,JLEV) = _ZERO_
    ZTENDV(JROF,JLEV) = _ZERO_
    ZTENDH(JROF,JLEV) = _ZERO_
    ZCVGQ (JROF,JLEV) = _ZERO_
  ENDDO
ENDDO

!
CALL CPPHINP (KST,KEND,&
  &PGEMU,PGELAM,&
  &PUT5,PVT5,PQT5,PQT5L,PQT5M,PRDELP5,PEVEL5,&
  &ZMU0,ZMU0LU,ZMU0M,ZCVGQ5)
!
! * transforms Fourier into grid-point transmission coefficients
!   for simplified physics.
!
IF (LDRETCFOU) THEN
  CALL CPPFTTCINV(KGL3,KGL4,KOFF &
    &,PBASCOTC,PBASSITC &
    &,PFORAB3C,PFORAB4C,PFORAB6C,PFORAB3N,PFORAB4N,PFORAB6N &
    &,PFORAT1C,PFORAT2C,PFORAT3C,PFORAT4C,PFORAT5C &
    &,PFORAT1N,PFORAT2N,PFORAT3N,PFORAT4N,PFORAT5N &
    &,PFOCOR,PFOAC &
    &,PRAB3C,PRAB4C,PRAB6C,PRAB3N,PRAB4N,PRAB6N &
    &,PRAT1C,PRAT2C,PRAT3C,PRAT4C,PRAT5C &
    &,PRAT1N,PRAT2N,PRAT3N,PRAT4N,PRAT5N &
    &,PCOR,PAC)
! * Simplified physics now reads a horizontally-constant field for PAC:
!   take PFOAC(..,0,kgl3) to initialize ZAC.
  DO JL2=1,NFLEVG+1
    DO JL1=1,NFLEVG+1
      IJL=JL1+(JL2-1)*(NFLEVG+1)
      ZAC(JL1,JL2)=PFOAC(IJL,0,KGL3)
    ENDDO
  ENDDO
ENDIF
!
IF (LRAYSP.AND.LRCOEF) THEN
  IFIELDSS=NG3SR*NFLEVG
  IFIELDST=NGMTR*(NFLEVG+1)
  CALL RDRADCOEF(KST,KEND,KSTGLO,KPCT,IFIELDSS,IFIELDST,&
    &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
    &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
    &PRAT4C,PRAT4N,PRAT5C,PRAT5N,PCOR,ZAC)
ENDIF

!     ------------------------------------------------------------------

!
!        1.4 Compute the trajectories for phys.fluxes and tendencies
!            --------------------------------------------------------
!

!
IF (LTRAJPST) THEN

  KFIELDS=NG3DT95*NFLEVG+NG3PR95*(NFLEVG+1)+NG2DSF5
  CALL RDPHTRAJTM(NSTEP,KST,KEND,KSTGLO,KPCT,KFIELDS,&
    &ZCVGQ5 ,&
    &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
    &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
    &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,ZFRSO5 ,ZFRTH5 ,&
    &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,ZSTRTU5,ZSTRTV5,&
    &ZSTRMU5,ZSTRMV5,ZFRMH5 ,&
    &ZKTROV5,ZKUROV5,ZXTROV5,ZXUROV5,&
    &ZCDROV5,ZCHROV5,ZXDROV5,ZXHROV5,&
    &ZTENDU5,ZTENDV5,ZTENDH5,ZTENDQ5 )

ELSE

  IF (LTWOTL) THEN

    CALL APLPARSADT (KST,KEND,NPROMA,1,NFLEVG,NTSSG,NSTEP,&
      &PHI5,PRE5,PHIF5,PRE5F,PDELP5(1,1),PRDELP5,&
      &PUT5,PVT5,PTT5,PQT5,PCP5,ZCVGQ5,&
      &PSNS,PTS,PQS,PTS1,PQS1,&
      &PGP5CST(1,MVFGETRL5),PGP5CST(1,MVFITM5),PGP5CST(1,MVFVEG5),&
      &PGP5CST(1,MVFZ0F5),PGP5CST(1,MVFVRLAN5),PGP5CST(1,MVFVRLDI5),&
      &PGP5CST(1,MVFALBF5),PGP5CST(1,MVFEMISF5),ZMU0,PGM,&
      &ZAC,PCOR,&
      &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
      &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
      &PRAT4C,PRAT4N,PRAT5C,PRAT5N,&
      &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
      &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
      &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,ZFRSO5,ZFRTH5,&
      &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,ZSTRTU5,ZSTRTV5,&
      &ZKTROV5,ZKUROV5,ZXTROV5,ZXUROV5,&
      &ZCDROV5,ZCHROV5,ZXDROV5,ZXHROV5,&
      &ZSTRMU5,ZSTRMV5,ZFRMH5 ,'PARSADT')

    CALL CPTENDSMAT (NPROMA,KST,KEND,NFLEVG,&
      &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
      &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
      &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,&
      &ZFRSO5,ZFRTH5,&
      &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,&
      &ZSTRTU5,ZSTRTV5,&
      &ZSTRMU5,ZSTRMV5,ZFRMH5 ,&
      &PRDELP5,PHIF5,&
      &PUT5,PVT5,PTT5,PQT5,&
      &PQS,PTS,POROG,&
      &ZTENDU5,ZTENDV5,ZTENDH5,ZTENDQ5)

  ELSE

    CALL APLPARSADT (KST,KEND,NPROMA,1,NFLEVG,NTSSG,NSTEP,&
      &PHI95,PRE95,PHIF95,PRE95F,PDELP95(1,1),PRDELP95,&
      &PUT95,PVT95,PTT95,PQT95,PCP95,ZCVGQ5,&
      &PSNS,PTS,PQS,PTS1,PQS1,&
      &PGP5CST(1,MVFGETRL5),PGP5CST(1,MVFITM5),PGP5CST(1,MVFVEG5),&
      &PGP5CST(1,MVFZ0F5),PGP5CST(1,MVFVRLAN5),PGP5CST(1,MVFVRLDI5),&
      &PGP5CST(1,MVFALBF5),PGP5CST(1,MVFEMISF5),ZMU0,PGM,&
      &ZAC,PCOR,&
      &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
      &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
      &PRAT4C,PRAT4N,PRAT5C,PRAT5N,&
      &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
      &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
      &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,ZFRSO5,ZFRTH5,&
      &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,ZSTRTU5,ZSTRTV5,&
      &ZKTROV5,ZKUROV5,ZXTROV5,ZXUROV5,&
      &ZCDROV5,ZCHROV5,ZXDROV5,ZXHROV5,&
      &ZSTRMU5,ZSTRMV5,ZFRMH5 ,'PARSADT')

    CALL CPTENDSMAT (NPROMA,KST,KEND,NFLEVG,&
      &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
      &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
      &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,&
      &ZFRSO5,ZFRTH5,&
      &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,&
      &ZSTRTU5,ZSTRTV5,&
      &ZSTRMU5,ZSTRMV5,ZFRMH5 ,&
      &PRDELP95,PHIF95,&
      &PUT95,PVT95,PTT95,PQT95,&
      &PQS,PTS,POROG,&
      &ZTENDU5,ZTENDV5,ZTENDH5,ZTENDQ5)

  ENDIF

ENDIF

!
!        1.3 Computation of evolution of T, u, v and Q
!            -----------------------------------------
!

! Remark: the approximation currently (and provisionally) made is that the
! non-lagged physics is evaluated at the final point of the SL-trajectory in
! the semi-Lagrangian scheme, for the AD of the simplified physics.
! So tendencies are put in PB2 in all cases (and not PB1 for the
! SL scheme as it is done in the direct code).

IF (LTWOTL) THEN

  CALL CPUTQYSAD (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
    &ZTENDH5,ZTENDQ5,ZTENDU5,ZTENDV5,&
    &PCP5,PDELP5(1,1),PTT5,PUT5,PVT5,&
    &ZTENDH,ZTENDQ,ZTENDU,ZTENDV,&
    &PCP0,PDELP0(1,1),PTT0,PUT0,PVT0,&
    &ZFDIS,PB2(1,MSLB2T1),PB2(1,MSLB2Q1),&
    &PB2(1,MSLB2U1),PB2(1,MSLB2V1))

ELSE

  CALL CPUTQYSAD (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
    &ZTENDH5,ZTENDQ5,ZTENDU5,ZTENDV5,&
    &PCP95,PDELP95(1,1),PTT95,PUT95,PVT95,&
    &ZTENDH,ZTENDQ,ZTENDU,ZTENDV,&
    &PCP9,PDELP9(1,1),PTT9,PUT9,PVT9,&
    &ZFDIS,PB2(1,MSLB2T1),PB2(1,MSLB2Q1),&
    &PB2(1,MSLB2U1),PB2(1,MSLB2V1))

ENDIF

!
!        1.2 Computation of tendencies T,u,v and Q
!            -------------------------------------
!

IF (LTWOTL) THEN

  CALL CPTENDSMAD (NPROMA,KST,KEND,NFLEVG,&
    &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
    &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
    &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,&
    &ZFRSO5,ZFRTH5,&
    &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,&
    &ZSTRTU5,ZSTRTV5,&
    &ZSTRMU5,ZSTRMV5,ZFRMH5 ,&
    &PRDELP5,PHIF5,&
    &PUT5,PVT5,PTT5,PQT5,&
    &ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,&
    &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
    &ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,&
    &ZFRSO,ZFRTH,&
    &ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,&
    &ZSTRTU,ZSTRTV,&
    &ZSTRMU,ZSTRMV,ZFRMH,&
    &PRDELP0,PHIF0,&
    &PUT0,PVT0,PTT0,PQT0,&
    &PQS,PTS,POROG,&
    &ZTENDU5,ZTENDV5,ZTENDH5,ZTENDQ5,&
    &ZTENDU,ZTENDV,ZTENDH,ZTENDQ)

ELSE

  CALL CPTENDSMAD (NPROMA,KST,KEND,NFLEVG,&
    &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
    &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
    &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,&
    &ZFRSO5,ZFRTH5,&
    &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,&
    &ZSTRTU5,ZSTRTV5,&
    &ZSTRMU5,ZSTRMV5,ZFRMH5 ,&
    &PRDELP95,PHIF95,&
    &PUT95,PVT95,PTT95,PQT95,&
    &ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,&
    &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
    &ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,&
    &ZFRSO,ZFRTH,&
    &ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,&
    &ZSTRTU,ZSTRTV,&
    &ZSTRMU,ZSTRMV,ZFRMH,&
    &PRDELP9,PHIF9,&
    &PUT9,PVT9,PTT9,PQT9,&
    &PQS,PTS,POROG,&
    &ZTENDU5,ZTENDV5,ZTENDH5,ZTENDQ5,&
    &ZTENDU,ZTENDV,ZTENDH,ZTENDQ)

ENDIF

!
!        1.1 Call parametrization
!            --------------------
!

IF (LTWOTL) THEN

  CALL APLPARSAD (KST,KEND,NPROMA,1,NFLEVG,NTSSG,NSTEP,&
    &PHI5,PRE5,PHIF5,PRE5F,PDELP5(1,1),PRDELP5,&
    &PUT5,PVT5,PTT5,PQT5,PCP5,ZCVGQ5,&
    &PHI0,PRE0,PHIF0,PRE0F,PDELP0(1,1),PRDELP0,&
    &PUT0,PVT0,PTT0,PQT0,PCP0,ZCVGQ,&
    &PSNS,PTS,PQS,PTS1,PQS1,&
    &PGP5CST(1,MVFGETRL5),PGP5CST(1,MVFITM5),PGP5CST(1,MVFVEG5),&
    &PGP5CST(1,MVFZ0F5),PGP5CST(1,MVFVRLAN5),PGP5CST(1,MVFVRLDI5),&
    &PGP5CST(1,MVFALBF5),PGP5CST(1,MVFEMISF5),ZMU0,PGM,&
    &ZAC,PCOR,&
    &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
    &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
    &PRAT4C,PRAT4N,PRAT5C,PRAT5N,&
    &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
    &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
    &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,ZFRSO5,ZFRTH5,&
    &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,ZSTRTU5,ZSTRTV5,&
    &ZKTROV5,ZKUROV5,ZXTROV5,ZXUROV5,&
    &ZCDROV5,ZCHROV5,ZXDROV5,ZXHROV5,&
    &ZSTRMU5,ZSTRMV5,ZFRMH5 ,&
    &ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,&
    &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
    &ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRSO,ZFRTH,&
    &ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV,&
    &ZSTRMU,ZSTRMV,ZFRMH,'PARSAD ')

ELSE

  CALL APLPARSAD (KST,KEND,NPROMA,1,NFLEVG,NTSSG,NSTEP,&
    &PHI95,PRE95,PHIF95,PRE95F,PDELP95(1,1),PRDELP95,&
    &PUT95,PVT95,PTT95,PQT95,PCP95,ZCVGQ5,&
    &PHI9,PRE9,PHIF9,PRE9F,PDELP9(1,1),PRDELP9,&
    &PUT9,PVT9,PTT9,PQT9,PCP9,ZCVGQ,&
    &PSNS,PTS,PQS,PTS1,PQS1,&
    &PGP5CST(1,MVFGETRL5),PGP5CST(1,MVFITM5),PGP5CST(1,MVFVEG5),&
    &PGP5CST(1,MVFZ0F5),PGP5CST(1,MVFVRLAN5),PGP5CST(1,MVFVRLDI5),&
    &PGP5CST(1,MVFALBF5),PGP5CST(1,MVFEMISF5),ZMU0,PGM,&
    &ZAC,PCOR,&
    &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
    &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
    &PRAT4C,PRAT4N,PRAT5C,PRAT5N,&
    &ZDIFCQ5,ZDIFCS5,ZDIFTQ5,ZDIFTS5,&
    &ZFCCQL5,ZFCCQN5,ZFCSQL5,ZFCSQN5,&
    &ZFPLCL5,ZFPLCN5,ZFPLSL5,ZFPLSN5,ZFRSO5,ZFRTH5,&
    &ZSTRCU5,ZSTRCV5,ZSTRDU5,ZSTRDV5,ZSTRTU5,ZSTRTV5,&
    &ZKTROV5,ZKUROV5,ZXTROV5,ZXUROV5,&
    &ZCDROV5,ZCHROV5,ZXDROV5,ZXHROV5,&
    &ZSTRMU5,ZSTRMV5,ZFRMH5 ,&
    &ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,&
    &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
    &ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRSO,ZFRTH,&
    &ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV,&
    &ZSTRMU,ZSTRMV,ZFRMH,'PARSAD ')

ENDIF

CALL CPPHINPAD (KST,KEND,&
  &PUT5,PVT5,PQT5,PQT5L,PQT5M,PRDELP5,PEVEL5,&
  &PUT0,PVT0,PQT0,PQT0L,PQT0M,PRDELP0,PEVEL0,&
  &ZCVGQ5,ZCVGQ)

!     ------------------------------------------------------------------

END SUBROUTINE MF_PHYSAD
