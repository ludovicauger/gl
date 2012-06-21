SUBROUTINE CPGTL(CDCONF,LDRETCFOU,LDRETC,&
 &KGL3,KGL4,KOFF,&
 &KNUMB,KSTGLO,KNUMBE,KSLB1,KSLB2,&
 &PB1,PB2,&
 &PRCORI,PGM,PGEMU,PGELAM,&
 &PRATATH,PRATATX,POROG,POROGL,&
 &POROGM,POROGLL,POROGMM,POROGLM,&
 &PBASCOTC,PBASSITC,&
 &PVORT0,PDIVT0,PUT0,PVT0,PTT0,PQT0,PO3T0,PSVT0,PSPT0,&
 &PSPD0,PSVD0,&
 &PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L,PSVT0L,PSPT0L,&
 &PSPD0L,PSVD0L,&
 &PTT0M,PQT0M,PO3T0M,PSVT0M,PSPT0M,&
 &PSPD0M,PSVD0M,&
 &PVORT5,PDIVT5,PUT5,PVT5,PTT5,PQT5,PO3T5,PSVT5,PSPT5,&
 &PSPD5,PSVD5,&
 &PUT5L,PVT5L,PTT5L,PQT5L,PO3T5L,PSVT5L,PSPT5L,&
 &PSPD5L,PSVD5L,&
 &PTT5M,PQT5M,PO3T5M,PSVT5M,PSPT5M,&
 &PSPD5M,PSVD5M,&
 &PACM,&
 &PFORAB3C,PFORAB4C,PFORAB6C,PFORAB3N,PFORAB4N,PFORAB6N,&
 &PFORAT1C,PFORAT2C,PFORAT3C,PFORAT4C,PFORAT5C,&
 &PFORAT1N,PFORAT2N,PFORAT3N,PFORAT4N,PFORAT5N,&
 &PFOCOR,PFOAC,&
 &PRAB3C,PRAB4C,PRAB6C,PRAB3N,PRAB4N,PRAB6N,&
 &PRAT1C,PRAT2C,PRAT3C,PRAT4C,PRAT5C,&
 &PRAT1N,PRAT2N,PRAT3N,PRAT4N,PRAT5N,&
 &PCOR,PAC)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NFPASS   ,NPROMA   ,&
            &NDGEN    ,NDGSUR  ,NDGL     ,NPROMNH  ,NTCMAX   ,&
            &NG2D9    ,NG3D9   ,NPROMM   ,LVOR     ,LGRAQ    ,&
            &LUVDER   ,LSPO3   ,LGPO3    ,NFGPNH
USE YOMDIMT  , ONLY : NPROMT
USE YOMCT0   , ONLY : LSLAG    ,&
            &LRUBC    ,LNHDYN   ,LVSLWBC  ,LTWOTL  ,LSPRT
USE YOMIOPNH , ONLY : NG3NH95  ,LTRAJNH
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV
USE YOMDYN   , ONLY : NLOSP    ,TDT      ,NVLAG    ,LADVF    ,&
            &L2TLFF  ,SITLAF   ,SITLAH   ,SIDPHI   ,NSITER   ,&
            &NCURRENT_ITER
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,&
            &NSTTYP   ,RSTRET
USE YOMRIP   , ONLY : RIP0
USE YOMLUN   , ONLY : NULOUT
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,&
           &NSLB2    ,&
           &NFLDSLB2 ,NSLB1    ,NFLDSLB1
USE YOMPHY   , ONLY : LOZONE   ,LMPHYS
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LTRAJPST ,LRAYSP
USE YOMRCOEF , ONLY : LRCOEF   ,NG3SR    ,NGMTR
USE YOMIOP   , ONLY : NG3D95   ,NG3DT95  ,NG3PR95  ,NG2D95   ,&
           &NG2DSF5  ,NG2DS5
USE YOPHLC   , ONLY : LSPHLC
USE YOMDPHY  , ONLY : NTSSG
USE YOMTRSL  , ONLY : NTRSLTYPE
USE PTRSLB1  , ONLY : RPARSL1  ,MSLBUF1  ,MSLB1U9  ,MSLB1V9  ,&
            &MSLB1T9  ,MSLB1Q9  ,MSLB1O39 ,MSLB1SV9 ,MSLB1C9  ,&
            &MSLB1U95 ,MSLB1V95 ,MSLB1T95 ,&
            &MSLB1Q95 ,MSLB1O395,MSLB1C95 ,&
            &MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,&
            &MSLB1C0  ,MSLB1SP9 ,&
            &MSLB1SP0 ,MSLB1U05 ,MSLB1V05 ,MSLB1T05 ,&
            &MSLB1C05 ,MSLB1SP95,MSLB1SP05,MSLB1UR0 ,MSLB1VR0 ,&
            &MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,MSLB1UR05,MSLB1VR05,&
            &MSLB1WR05,MSLB1UR95,MSLB1VR95,MSLB1UP9 ,MSLB1VP9 ,&
            &MSLB1TP9 ,MSLB1QP9 ,MSLB1O3P9 
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2SV1 ,MSLB2SP1 ,MSLB2U9  ,MSLB2V9  ,&
            &MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,&
            &MSLB2A9  ,MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,&
            &MSLB2SPSI,MSLB2PD1 ,MSLB2VD1 ,MSLB2PDSI,MSLB2VDSI,&
            &MSLB2U15 ,MSLB2V15 ,MSLB2URL ,MSLB2VRL ,MSLB2WRL ,&
            &MSLB2URL5,MSLB2VRL5,MSLB2WRL5,MSLB2VVEL
USE TRAJ_CONST, ONLY: MVFZ0F5  ,MVFALBF5 ,MVFEMISF5,MVFGETRL5,&
           &MVFITM5  ,MVFVEG5  ,MVFVRLAN5,MVFVRLDI5,NTRAJ_CST
USE TRAJECTORY, ONLY: get_traj_sfc, NGP5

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
!        LDRETCFOU : .T. -> CPPFTTCINV is called.
!        LDRETC    : .T. -> FFT are called to get transmission
!                    coefficients from spectral space.
!        KGL3,KGL4 : DM-local first and last latitude of computations
!                    - bounds NPROMA-packets for SM and DM calculations.
!        KOFF      : index offset between NPROMM-arrays and NBDYSZ-arrays.
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        KNUMBE    : number of elements of arrays for which buffer read/write
!                    are performed (used in message passing version)
!        KSLB1     : third dimension (number of buffers) for PB1
!        KSLB2     : third dimension (number of buffers) for PB2
!        PB1       : Semi-Lagrangian buffer 1
!        PB2       : Semi-Lagrangian buffer 2
!        PRCORI    : Coriolis force
!        PGM       : Weighting factor
!        PRATATH   : RA*TAN(THETA) on real sphere
!        PRATATX   : Curvature term for LAM (for u eq.)
!        POROG     : Orography
!        POROGL    : d Orography / dx
!        POROGM    : d Orography / dy
!        POROGLL   : d^2 Orography / dx^2
!        POROGMM   : d^2 Orography / dy^2
!        POROGLM   : d^2 Orography / dx dy
!        POROGL    : Orography (zonal derivative) 
!        POROGM    : Orography (meridional derivative) 
!        PVORT0    : vorticity  time t
!        PDIVT0    : divergence  time t
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : humidity time t
!        PO3T0     : ozone time t
!        PSVT0     : passiv scalars time t
!        PSPT0     : surface pressure variable time t
!        PSPD0     : scaled pressure departure (nh) time t
!        PSVD0     : pseudo vertical divergence (nh) time t
!   --  longitudinal derivatives ---
!        PUT0L     : zonal wind time t
!        PVT0L     : meridional wind time t
!        PTT0L     : temperature time t
!        PQT0L     : humidity time t
!        PO3T0L    : ozone time t
!        PSVT0L    : passiv scalars time t
!        PSPT0L    : surface pressure variable time t
!        PSPD0L    : scaled pressure departure (nh) time t
!        PSVD0L    : pseudo vertical divergence (nh) time t
!   --  meridional derivatives ---
!        PTT0M     : temperature time t
!        PQT0M     : humidity time t
!        PO3T0M    : ozone time t
!        PSVT0M    : passiv scalars time t
!        PSPT0M    : surface pressure variable time t
!        PSPD0M    : scaled pressure departure (nh) time t
!        PSVD0M    : pseudo vertical divergence (nh) time t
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
!        PSPD5     : scaled pressure departure (nh) time t
!        PSVD5     : pseudo vertical divergence (nh) time t
!   --  longitudinal derivatives ---
!        PUT5L     : zonal wind time t
!        PVT5L     : meridional wind time t
!        PTT5L     : temperature time t
!        PQT5L     : humidity time t
!        PO3T5L    : ozone time t
!        PSVT5L    : passiv scalars time t
!        PSPT5L    : surface pressure variable time t
!        PSPD5L    : scaled pressure departure (nh) time t
!        PSVD5L    : pseudo vertical divergence (nh) time t
!   --  meridional derivatives ---
!        PTT5M     : temperature time t
!        PQT5M     : humidity time t
!        PO3T5M    : ozone time t
!        PSVT5M    : passiv scalars time t
!        PSPT5M    : surface pressure variable time t
!        PSPD5M    : scaled pressure departure (nh) time t
!        PSVD5M    : pseudo vertical divergence (nh) time t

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

! PACM      : global average of Curtis matrix (only used if LDRETC=T).

! PFORAB3C,PFORAB4C,PFORAB6C,PFORAB3N,PFORAB4N,PFORAB6N,
! PFORAT1C,PFORAT2C,PFORAT3C,PFORAT4C,PFORAT5C,
! PFORAT1N,PFORAT2N,PFORAT3N,PFORAT4N,PFORAT5N,
! PFOCOR,PFOAC: the same as PRAB3C to PAC but in Fourier coefficients.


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
!        M. Janiskova : 99-02-22 Reading radiation coefficients
!        Modified 98-07-31 by K. YESSAD: cleanings.
!         - No longer third dimension to 'NLT9' arrays (removal of VESLA).
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        M. Janiskova : 99-07-21 computation of vertic.velocity perturbation
!        C. Temperton : 99-08-18 T/L of semi-Lagrangian scheme
!        Modified 99-09-17 by C. Temperton: change CPDYNTL call to enable
!                          the combination Eulerian + LIMPF
!        C. Temperton : 99-10-06 VDIFLCZTL for semi-Lagrangian
!        Modified 99-02-01 by M. Charron: non-hydrostatic
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-11-15 by K. YESSAD:
!         - new "zsdvbc5" in "gpcty", use "zsdvbc5" in "cpdyntl", "gnhdyntl"
!           and the future "lacdyntl".
!         - cleaning of "cpdyntl".
!        Modified 00-02-04 by C. Fischer: add dummy KNUMBE
!        Modified 00-08-15 Y.Tremolet: use module TRAJECTORY
!        Modified 00-10-02 C. Fischer : call gnhsimtl (moved from scan2mtl)
!        Modified 01-02-07 K. Yessad and F. Bouyssel:
!         - adapt MF_PHYSTL to SL2TL + cleaning of MF_PHYSTL.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


CHARACTER*1 CDCONF
LOGICAL,INTENT(IN) :: LDRETCFOU
LOGICAL,INTENT(IN) :: LDRETC

!     DUMMY INTEGER SCALARS
INTEGER_M,INTENT(IN) :: KGL3
INTEGER_M,INTENT(IN) :: KGL4
INTEGER_M,INTENT(IN) :: KOFF
INTEGER_M :: KNUMB
INTEGER_M :: KNUMBE
INTEGER_M :: KSTGLO
INTEGER_M :: KSLB1
INTEGER_M :: KSLB2


!     Control of parametrizations
!     ---------------------------
!     Simplified phys.param. switches
!     -------------------------------
!     ECMWF physics switches
!     ----------------------
!     Surface fields and geographical constants

REAL_B :: PB1  (NPROMA,NFLDSLB1)
REAL_B :: PB2  (NPROMA,NFLDSLB2)
REAL_B :: PRCORI (NPROMA )
REAL_B :: PGEMU  (NPROMA)
REAL_B :: PGELAM (NPROMA)
REAL_B :: PGM    (NPROMA )
REAL_B :: PRATATH(NPROMA )
REAL_B :: PRATATX(NPROMA)
REAL_B :: POROG  (NPROMA )
REAL_B :: POROGL (NPROMA )
REAL_B :: POROGM (NPROMA )
REAL_B :: PGOMVRL(NPROMA )
REAL_B :: PGOMVRM(NPROMA )
REAL_B :: POROGLL(NPROMA )
REAL_B :: POROGMM(NPROMA )
REAL_B :: POROGLM(NPROMA )
REAL_B,INTENT(IN) :: PBASCOTC(NTCMAX,NPROMM)
REAL_B,INTENT(IN) :: PBASSITC(NTCMAX,NPROMM)
REAL_B :: PVORT0(NPROMA,NFLEVG)
REAL_B :: PDIVT0(NPROMA,NFLEVG)
REAL_B :: PUT0(NPROMA,NFLEVG)
REAL_B :: PVT0(NPROMA,NFLEVG)
REAL_B :: PTT0(NPROMA,NFLEVG)
REAL_B :: PQT0(NPROMA,NFLEVG)
REAL_B :: PO3T0(NPROMA,NFLEVG)
REAL_B :: PSVT0(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0(NPROMA)
REAL_B :: PSPD0(NPROMA,NFLEVG)
REAL_B :: PSVD0(NPROMA,NFLEVG)
REAL_B :: PUT0L(NPROMA,NFLEVG)
REAL_B :: PVT0L(NPROMA,NFLEVG)
REAL_B :: PTT0L(NPROMA,NFLEVG)
REAL_B :: PQT0L(NPROMA,NFLEVG)
REAL_B :: PO3T0L(NPROMA,NFLEVG)
REAL_B :: PSVT0L(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0L(NPROMA)
REAL_B :: PSPD0L(NPROMA,NFLEVG)
REAL_B :: PSVD0L(NPROMA,NFLEVG)
REAL_B :: PTT0M(NPROMA,NFLEVG)
REAL_B :: PQT0M(NPROMA,NFLEVG)
REAL_B :: PO3T0M(NPROMA,NFLEVG)
REAL_B :: PSVT0M(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0M(NPROMA)
REAL_B :: PSPD0M(NPROMA,NFLEVG)
REAL_B :: PSVD0M(NPROMA,NFLEVG)
REAL_B :: PVORT5(NPROMA,NFLEVG)
REAL_B :: PDIVT5(NPROMA,NFLEVG)
REAL_B :: PUT5(NPROMA,NFLEVG)
REAL_B :: PVT5(NPROMA,NFLEVG)
REAL_B :: PTT5(NPROMA,NFLEVG)
REAL_B :: PQT5(NPROMA,NFLEVG)
REAL_B :: PO3T5(NPROMA,NFLEVG)
REAL_B :: PSVT5(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT5(NPROMA)
REAL_B :: PSPD5(NPROMA,NFLEVG)
REAL_B :: PSVD5(NPROMA,NFLEVG)
REAL_B :: PUT5L(NPROMA,NFLEVG)
REAL_B :: PVT5L(NPROMA,NFLEVG)
REAL_B :: PTT5L(NPROMA,NFLEVG)
REAL_B :: PQT5L(NPROMA,NFLEVG)
REAL_B :: PO3T5L(NPROMA,NFLEVG)
REAL_B :: PSVT5L(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT5L(NPROMA)
REAL_B :: PSPD5L(NPROMA,NFLEVG)
REAL_B :: PSVD5L(NPROMA,NFLEVG)
REAL_B :: PTT5M(NPROMA,NFLEVG)
REAL_B :: PQT5M(NPROMA,NFLEVG)
REAL_B :: PO3T5M(NPROMA,NFLEVG)
REAL_B :: PSVT5M(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT5M(NPROMA)
REAL_B :: PSPD5M(NPROMA,NFLEVG)
REAL_B :: PSVD5M(NPROMA,NFLEVG)

REAL_B,INTENT(IN) :: PACM(NFLEVG+1,NFLEVG+1)

REAL_B,INTENT(IN) :: PFORAB3C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAB4C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAB6C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAB3N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAB4N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAB6N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT1C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT2C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT3C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT4C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT5C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT1N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT2N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT3N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT4N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFORAT5N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFOCOR(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(IN) :: PFOAC((NFLEVG+1)*(NFLEVG+1),0:2*NTCMAX,KGL3:KGL4)

REAL_B :: PAC(NPROMM,(NFLEVG+1)*(NFLEVG+1))
REAL_B :: PCOR(NPROMM,NFLEVG)

REAL_B :: PRAB3C(NPROMM,NFLEVG),PRAB3N(NPROMM,NFLEVG),&
     &PRAB4C(NPROMM,NFLEVG),PRAB4N(NPROMM,NFLEVG),&
     &PRAB6C(NPROMM,NFLEVG),PRAB6N(NPROMM,NFLEVG)
REAL_B :: PRAT1C(NPROMM,NFLEVG),PRAT1N(NPROMM,NFLEVG),&
     &PRAT2C(NPROMM,NFLEVG),PRAT2N(NPROMM,NFLEVG),&
     &PRAT3C(NPROMM,NFLEVG),PRAT3N(NPROMM,NFLEVG),&
     &PRAT4C(NPROMM,NFLEVG),PRAT4N(NPROMM,NFLEVG),&
     &PRAT5C(NPROMM,NFLEVG),PRAT5N(NPROMM,NFLEVG)

!     ------------------------------------------------------------------

!     Local arrays.
!     -------------

!     time 0.

REAL_B :: ZRT0  (NPROMA,NFLEVG)
REAL_B :: ZRT0L (NPROMA,NFLEVG),ZRT0M (NPROMA,NFLEVG)

REAL_B :: ZSPT0 (NPROMA),ZSPT0L(NPROMA),ZSPT0M(NPROMA)
REAL_B :: ZSPT9 (NPROMA),ZSPT9L(NPROMA),ZSPT9M(NPROMA)


!     time 5.

REAL_B :: ZRT5  (NPROMA,NFLEVG)
REAL_B :: ZRT5L (NPROMA,NFLEVG),ZRT5M (NPROMA,NFLEVG)

!     time 9.

!     SEMILAGRANGIAN BUFFERS

REAL_B :: ZDIVT9  (NPROMA,NFLEVG)
REAL_B :: ZVORT9  (NPROMA,NFLEVG)
REAL_B :: ZUT9    (NPROMA,NFLEVG)
REAL_B :: ZUT9L   (NPROMA,NFLEVG)
REAL_B :: ZVT9    (NPROMA,NFLEVG)
REAL_B :: ZVT9L   (NPROMA,NFLEVG)
REAL_B :: ZTT9    (NPROMA,NFLEVG)
REAL_B :: ZQT9    (NPROMA,NFLEVG)
REAL_B :: ZO3T9   (NPROMA,NFLEVG)
REAL_B :: ZLT9    (NPROMA,NFLEVG)
REAL_B :: ZIT9    (NPROMA,NFLEVG)
REAL_B :: ZAT9    (NPROMA,NFLEVG)
REAL_B :: ZSVT9   (NPROMA,NFLEVG,NFPASS)
REAL_B :: ZZSPT9  (NPROMA)
REAL_B :: ZTT9L   (NPROMA,NFLEVG)
REAL_B :: ZTT9M   (NPROMA,NFLEVG)
REAL_B :: ZZSPT9L (NPROMA)
REAL_B :: ZZSPT9M (NPROMA)
REAL_B :: ZSPD9   (NPROMA,NFLEVG)
REAL_B :: ZSVD9   (NPROMA,NFLEVG)
REAL_B :: ZSPD9L  (NPROMA,NFLEVG)
REAL_B :: ZSVD9L  (NPROMA,NFLEVG)
REAL_B :: ZSPD9M  (NPROMA,NFLEVG)
REAL_B :: ZSVD9M  (NPROMA,NFLEVG)
REAL_B :: ZEDOTT9 (NPROMA,NFLEVG)
REAL_B :: ZUNLT9  (NPROMA,NFLEVG)
REAL_B :: ZVNLT9  (NPROMA,NFLEVG)
REAL_B :: ZTNLT9  (NPROMA,NFLEVG)
REAL_B :: ZSPNLT9 (NPROMA,NFLEVG)

!     time 9  (trajectory).

REAL_B :: ZO3T95  (NPROMA,NFLEVG)
REAL_B :: ZEDOTT95(NPROMA,NFLEVG)
REAL_B :: ZUNLT95 (NPROMA,NFLEVG)
REAL_B :: ZVNLT95 (NPROMA,NFLEVG)
REAL_B :: ZTNLT95 (NPROMA,NFLEVG)
REAL_B :: ZSPNLT95(NPROMA,NFLEVG)

REAL_B :: ZDIVT95 (NPROMA,NFLEVG)
REAL_B :: ZVORT95 (NPROMA,NFLEVG)
REAL_B :: ZUT95L  (NPROMA,NFLEVG)
REAL_B :: ZVT95L  (NPROMA,NFLEVG)

!     === COMPUTED BY GPPRE AND GPPRETL ===
! ZPRE0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE0F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL_B :: ZPRE0(NPROMA,0:NFLEVG),ZPRE0F(NPROMA,NFLEVG)

! ZPRE5  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE5F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL_B :: ZPRE5(NPROMA,0:NFLEVG),ZPRE5F(NPROMA,NFLEVG)
REAL_B :: ZPRE95(NPROMT,0:NFLEVG),ZPRE95F(NPROMT,NFLEVG)

! ZPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL_B :: ZPRE9(NPROMA,0:NFLEVG),ZPRE9F(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPXYB AND GPXYBTL ===
! ZDELP0 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP0: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR0 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH0 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR0 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE0 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP0  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

REAL_B :: ZDELP0(NPROMA,0:NFLEVG+1),ZRDELP0(NPROMA,NFLEVG)
REAL_B :: ZLNPR0(NPROMA,  NFLEVG  ),ZALPH0 (NPROMA,NFLEVG)
REAL_B :: ZRTGR0(NPROMA,  NFLEVG  )
REAL_B :: ZRPRE0(NPROMA,  NFLEVG  ),ZRPP0(NPROMA,NFLEVG)
! ZDELP5 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP5: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR5 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH5 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR5 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE5 : (NPROMA,  NFLEVG  )   ; INVERSE OF SURFACE PRESSURE
! ZRPP5  : (NPROMA,  NFLEVG  )   ; INVERSE OF P(j)*P(j-1)

REAL_B :: ZDELP5(NPROMA,0:NFLEVG+1),ZRDELP5(NPROMA,NFLEVG)
REAL_B :: ZLNPR5(NPROMA,  NFLEVG  ),ZALPH5 (NPROMA,NFLEVG)
REAL_B :: ZRTGR5(NPROMA,  NFLEVG  )
REAL_B :: ZRPRE5(NPROMA,  NFLEVG  ),ZRPP5  (NPROMA,NFLEVG)

REAL_B :: ZDELP95(NPROMT,0:NFLEVG+1),ZRDELP95(NPROMT,NFLEVG)
REAL_B :: ZLNPR95(NPROMT,  NFLEVG  ),ZALPH95 (NPROMT,NFLEVG)
REAL_B :: ZRTGR95(NPROMT,  NFLEVG  )
REAL_B :: ZRPRE95(NPROMT,  NFLEVG  ),ZRPP95  (NPROMT,NFLEVG)

! ZDELP9 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP9: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR9 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH9 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR9 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE9 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP9  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

REAL_B :: ZDELP9(NPROMA,0:NFLEVG+1),ZRDELP9(NPROMA,NFLEVG)
REAL_B :: ZLNPR9(NPROMA,  NFLEVG  ),ZALPH9 (NPROMA,NFLEVG)
REAL_B :: ZRTGR9(NPROMA,  NFLEVG  )
REAL_B :: ZRPRE9(NPROMA,  NFLEVG  ),ZRPP9(NPROMA,NFLEVG)

!     ==== USED IN NON HYDROSTATIC ===

! ZD3Y   : (NPROMNH,  NFLEVG  )   ; EXPLICIT PART OF THE Y-TERM:
!                                   Y9 - 2*Y0
! ZWW0   : (NPROMNH,  NFLEVG  )   ; WEIGHTS FOR HALF-LEVEL WIND
!                                   CALCULATION
! ZRRED0 : (NPROMNH,  NFLEVG  )   ; REDUCED GAS CONSTANT BY (1. + Prond)
! ZRRED9 : (NPROMNH,  NFLEVG  )   ;         idem
! ZRTR0  : (NPROMNH,  NFLEVG  )   ; TEMPERATURE * ZRRED0
! ZGPHL  : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL GEOPOTENTIAL GRADIENT
! ZGPHM  : (NPROMNH,0:NFLEVG  )
! ZGRAWL : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL w * g GRADIENT
! ZGRAWM : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL w * g GRADIENT
! ZLHU0  : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL zonal wind
! ZLHV0  : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL meridional wind
! ZLHU9  : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL zonal wind at t- dt
! ZLHV9  : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL meridional wind at t-dt

REAL_B :: ZD3Y  (NPROMNH,  NFLEVG) ,ZWW0  (NPROMNH,  NFLEVG)
REAL_B :: ZRRED0(NPROMNH,  NFLEVG) ,ZRTR0 (NPROMNH,  NFLEVG)
REAL_B :: ZRRED9(NPROMNH,  NFLEVG)
REAL_B :: ZGPHL (NPROMNH,0:NFLEVG) ,ZGPHM (NPROMNH,0:NFLEVG)
REAL_B :: ZGRAWL(NPROMNH,0:NFLEVG) ,ZGRAWM(NPROMNH,0:NFLEVG)
REAL_B :: ZLHU0 (NPROMNH,0:NFLEVG) ,ZLHV0 (NPROMNH,0:NFLEVG)
REAL_B :: ZLHU9 (NPROMNH,0:NFLEVG) ,ZLHV9 (NPROMNH,0:NFLEVG)

! ZD3Y5  : (NPROMNH,  NFLEVG  )   ; EXPLICIT PART OF THE Y-TERM:
!                                   Y9 - 2*Y0
! ZRRED5 : (NPROMNH,  NFLEVG  )   ; REDUCED GAS CONSTANT BY (1. + Prond)
! ZRRED95: (NPROMNH,  NFLEVG  )   ; REDUCED GAS CONSTANT BY (1. + Prond)
! ZRTR5  : (NPROMNH,  NFLEVG  )   ; TEMPERATURE5 * ZRRED5
! ZWW5   : (NPROMNH,  NFLEVG  )   ; WEIGHTS FOR HALF-LEVEL WIND
!                                   CALCULATION
! ZLHU5  : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL zonal wind
! ZLHV5  : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL meridional wind
! ZLHU95 : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL zonal wind at t- dt
! ZLHV95 : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL meridional wind at t-dt
! ZGPHL5 : (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL GEOPOTENTIAL GRADIENT
! ZGPHM5 : (NPROMNH,0:NFLEVG  )
! ZGRAWL5: (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL w * g GRADIENT
! ZGRAWM5: (NPROMNH,0:NFLEVG  )   ; HALF-LEVEL w * g GRADIENT

REAL_B :: ZD3Y5 (NPROMNH,  NFLEVG)
REAL_B :: ZRRED5(NPROMNH,  NFLEVG) ,ZRRED95(NPROMNH,  NFLEVG)
REAL_B :: ZSPD95(NPROMNH,  NFLEVG) ,ZSVD95 (NPROMNH,  NFLEVG)
REAL_B :: ZRTR5 (NPROMNH,  NFLEVG) ,ZWW5   (NPROMNH,  NFLEVG)
REAL_B :: ZLHU5 (NPROMNH,0:NFLEVG) ,ZLHV5 (NPROMNH,0:NFLEVG)
REAL_B :: ZLHU95(NPROMNH,0:NFLEVG) ,ZLHV95(NPROMNH,0:NFLEVG)
REAL_B :: ZGPHL5(NPROMNH,0:NFLEVG) ,ZGPHM5(NPROMNH,0:NFLEVG)
REAL_B :: ZGRAWL5(NPROMNH,0:NFLEVG),ZGRAWM5(NPROMNH,0:NFLEVG)

! A rajouter: les termes en "5" (a voir)

!     ==== COMPUTED BY GPRCP AND GPRCPTL ===
! ZR0    : (NPROMA,NFLEVG)       ; R
! ZCP0   : (NPROMA,NFLEVG)       ; CP
! ZKAP0  : (NPROMA,NFLEVG)       ; R/CP

REAL_B :: ZR0(NPROMA,NFLEVG),ZCP0(NPROMA,NFLEVG),ZKAP0(NPROMA,NFLEVG)

! ZR5    : (NPROMA,NFLEVG)       ; R
! ZCP5   : (NPROMA,NFLEVG)       ; CP
! ZKAP5  : (NPROMA,NFLEVG)       ; R/CP

REAL_B :: ZR5(NPROMA,NFLEVG),ZCP5(NPROMA,NFLEVG),ZKAP5(NPROMA,NFLEVG)
REAL_B :: ZR95(NPROMA,NFLEVG),ZCP95(NPROMA,NFLEVG)
REAL_B :: ZKAP95(NPROMA,NFLEVG)

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP
! ZKAP9  : (NPROMA,NFLEVG)       ; R/CP

REAL_B :: ZR9(NPROMA,NFLEVG),ZCP9(NPROMA,NFLEVG),ZKAP9(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPGRPTL ===

! ZSGRTL  :  (NPROMA,  NFLEVG  ) ; terme de force de pression
! ZSGRTM  :  (NPROMA,  NFLEVG  )

REAL_B :: ZSGRTL(NPROMA,  NFLEVG  ), ZSGRTM(NPROMA,  NFLEVG)
REAL_B :: ZSGRT5L(NPROMA,  NFLEVG  ), ZSGRT5M(NPROMA,  NFLEVG)

!     ==== COMPUTED BY GPGEO AND GPGEOTL ===
! ZPHI0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF0 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL_B :: ZPHI0(NPROMA,0:NFLEVG),ZPHIF0(NPROMA,NFLEVG)

! ZPHI9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL_B :: ZPHI9(NPROMA,0:NFLEVG),ZPHIF9(NPROMA,NFLEVG)

! ZPHI5  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF5 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL_B :: ZPHI5(NPROMA,0:NFLEVG),ZPHIF5(NPROMA,NFLEVG)
REAL_B :: ZPHI95(NPROMA,0:NFLEVG),ZPHIF95(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPCTY AND GPCTYTL ===
! ZEVEL0 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL0 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV0 : (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
! ZDIVP0 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)
!     ==== COMPUTED BY GPCTY ONLY ===
! ZEVT0  : (NPROMA)              : ETA DOT D P/D ETA AT THE TOP

REAL_B :: ZEVEL0(NPROMA,0:NFLEVG)
REAL_B :: ZSDIV0(NPROMA,0:NFLEVG)
REAL_B :: ZVVEL0(NPROMA,  NFLEVG)
REAL_B :: ZDIVP0(NPROMA,  NFLEVG)
REAL_B :: ZEVT0(NPROMA)

! ZEVEL5 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL5 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV5 : (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
!                                  without "lrubc" and "delta m=1".
! ZSDVBC5: (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
!                                  with "lrubc" and "delta m=1".
! ZDIVP5 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)

REAL_B :: ZEVEL5(NPROMA,0:NFLEVG)
REAL_B :: ZSDIV5(NPROMA,0:NFLEVG)
REAL_B :: ZSDVBC5(NPROMA,0:NFLEVG)
REAL_B :: ZVVEL5(NPROMA,  NFLEVG)
REAL_B :: ZDIVP5(NPROMA,  NFLEVG)

!     ==== COMPUTED BY CPGTL ===
! ZKENE0 : (NPROMA,NFLEVG)      ; Kinetic energy by unit of mass time 0
! ZPRE0L  : (NPROMA)            ; E-O derivative of Ps ,time 0
! ZPRE0M  : (NPROMA)            ; N-S derivative of Ps ,time 0

REAL_B :: ZKENE0(NPROMA,NFLEVG)
REAL_B :: ZPRE0L(NPROMA),ZPRE0M(NPROMA)
REAL_B :: ZPRE5L(NPROMA),ZPRE5M(NPROMA)

REAL_B :: ZDUM(NPROMA,NFLEVG)
REAL_B :: ZGP5(NPROMA,NGP5),ZGP5CST(NPROMA,NTRAJ_CST)

!     ==== FIELDS FOR SIMPL.PHYS.PARAM. ====

! [ZUT95 etc. no longer needed - arrays are provided anyway for the
!  semi-Lagrangian scheme ]

REAL_B :: ZUT95(NPROMT,NFLEVG),ZVT95(NPROMT,NFLEVG),&
     &ZTT95(NPROMT,NFLEVG),ZQT95(NPROMT,NFLEVG)
REAL_B :: ZPSPT95(NPROMT)

REAL_B :: ZQS (NPROMM),ZTS (NPROMM),ZSNS(NPROMM)
REAL_B :: ZQS1(NPROMM),ZTS1(NPROMM),ZSNS1(NPROMM)

!     NON-HYDROSTATIC INTERMEDIATE STORAGE FOR CORRECTOR STEP

REAL_B ,ALLOCATABLE :: ZGPNH(:,:)
REAL_B ,ALLOCATABLE :: ZGPNH5(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIELDS, &
             &IEND, IENDC, ILEV, ILO31, ILQ1, ILT1, &
             &ILU1, ILV1, IOZONE, IPROMVC, IST, ISTC, &
             &IUSE, JLEV, JROF,&
             &ILSPD1, ILSVD1, INHFIELDS,  &
             &IPCT, IPCTY, IUSEY, JGL, IX, IY, &
             &JVAR, KSTEP, ILVVEL, IBLK, &
             &INHD, IGPN3Y, IGPNGL, IGPNGM, IGPNH, IGPNRR, IGPNWW, &
             &IGPN3Y5, IGPNGL5, IGPNGM5, IGPNH5, IGPNRR5, IGPNWW5, &
             &IITFIELDS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLADNMI, LLFSTEP, LLLSTEP, LLNEWB, LLFULLIMP
LOGICAL :: LLVERCOR, LLNHSITER, LLNHSFIRST

!     LOCAL REAL SCALARS
REAL_B :: ZDT, ZLS, ZTE
REAL_B :: ZDTPHY
! * useless dummy arguments if "lvercor=.f.":
REAL_B :: ZVCRSSA5F,ZVCRSSA5H,ZVCASRS5F,ZVCASRS5H,ZVCRSSA5FL,ZVCRSSA5FM

INTERFACE
#include "sc2rdg.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1.    Interface to global arrays/work files.
!              --------------------------------------

! --- Relaxation of thin layer hypothesis not yet coded ----------------------
LLVERCOR=.FALSE.
IPROMVC=1
! ----------------------------------------------------------------------------

IPCT=1
IF(NSTEP > 0) THEN
  LLFSTEP=.FALSE.
ELSE
  LLFSTEP=.TRUE.
ENDIF
IF(NSTEP < NSTOP2) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

LLFULLIMP=.FALSE.

! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LNHDYN.AND.(.NOT.LLFULLIMP).AND.NSITER > 0.AND.NCURRENT_ITER == 0
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LLFULLIMP).AND.&
 &(LNHDYN).AND.(CDCONF == 'S')

!     IF(CDCONF.EQ.'E'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'M') THEN
!        LLFSTEP=.TRUE.
!        LLLSTEP=.TRUE.
!     ENDIF
! Adiabatic NNMI iteration
LLADNMI= CDCONF == 'E' .OR. CDCONF == 'F'
IST =1
IEND=KNUMB
ISTC =1
IENDC=KNUMBE

INHD=0
IF (LNHDYN) THEN
  IF (.NOT.ALLOCATED(ZGPNH)) ALLOCATE(ZGPNH(NPROMA,NFGPNH))
  IF (.NOT.ALLOCATED(ZGPNH5)) ALLOCATE(ZGPNH5(NPROMA,NFGPNH))
  IGPNH= 1
  IGPN3Y = IGPNH
  IGPNRR = IGPN3Y+NFLEVG
  IGPNGL = IGPNRR+NFLEVG
  IGPNGM = IGPNGL+NFLEVG
  IGPNWW = IGPNGM+NFLEVG
  ZGPNH=_ZERO_
  IGPNH5= 1
  IGPN3Y5 = IGPNH5
  IGPNRR5 = IGPN3Y5+NFLEVG
  IGPNGL5 = IGPNRR5+NFLEVG
  IGPNGM5 = IGPNGL5+NFLEVG
  IGPNWW5 = IGPNGM5+NFLEVG
  ZGPNH5=_ONE_
  INHD=1
  IF (LLNHSITER) THEN
    CALL SC2RDG(GPNHBUF,IPCT,KSTGLO,ISTC,IENDC,ZGPNH)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

! switch off most of T-DT in case where we are in the NHS iteration

IF (.NOT.LLNHSITER) THEN

!*             Read of stored model trajectory at t-dt
!              ---------------------------------------

  IF (LSLAG.AND.NTRSLTYPE == 1) THEN
    IFIELDS=7*NFLEVG
    CALL RDSLTRAJ(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
     &ZUT95,ZVT95,ZEDOTT95,ZUNLT95,ZVNLT95,ZTNLT95,ZSPNLT95,&
     &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
     &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
  ENDIF

  IF (LTRAJPS.AND..NOT.LLADNMI) THEN
    IFIELDS=NG3D95*NFLEVG+NG2D95
    CALL RDPHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
     &ZUT95,ZVT95,ZTT95,ZQT95,ZPSPT95)
    CALL RDPHTRSF(NSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,ZQS,ZTS,ZSNS)
    KSTEP=NSTEP+1
    CALL RDPHTRSF(KSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,ZQS1,ZTS1,ZSNS1)

  ENDIF
  IF (LNHDYN.AND.LTRAJNH) THEN
    INHFIELDS=NG3NH95*NFLEVG+1
    CALL RDNHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,INHFIELDS,&
     &ZSPD95,ZSVD95,ZVORT95,ZDIVT95,ZUT95L,ZVT95L,&
     &ZUT95,ZVT95,ZTT95,ZPSPT95)
  ENDIF

!*       1.1   T-DT INCLUDING PART 2 OF TIME FILTER

  IF(.NOT.LLFSTEP) THEN
    CALL SC2RDT9(.FALSE.,ISTC,IENDC,KSTGLO,IPCT&
     &,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZZSPT9 &
     &,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M &
     &,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M &
     &,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9 &
     &,ZDUM,ZDUM,ZDUM &
     &,ZVORT9,ZUT9L,ZVT9L &
     &,ZDUM,ZDUM)
  ENDIF

  CALL GPTF2(IST,IEND,LLFSTEP,&
   &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,&
   &PSPT0L,PSPT0M,ZDUM,ZDUM,ZDUM,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,&
   &PSVD0M,&
   &ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,&
   &ZZSPT9L,ZZSPT9M,ZDUM,ZDUM,ZDUM,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,&
   &ZSVD9M,PVORT0,PUT0L,PVT0L,ZVORT9,ZUT9L,ZVT9L)

! end of test on llnhsiter

ENDIF

! NHS iteration: corrective step: read trajectory

IF (LLNHSITER.AND.LTRAJNH) THEN

  IITFIELDS=13*NFLEVG+1
  CALL RDITTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IITFIELDS,&
   &PUT5,PVT5,PTT5,PSVD5,ZGPNH5(1,IGPN3Y5),ZGPNH5(1,IGPNRR5),&
   &ZGPNH5(1,IGPNGL5),ZGPNH5(1,IGPNGM5),ZGPNH5(1,IGPNWW5),&
   &PVORT5,PDIVT5,PUT5L,PVT5L,PSPT5)

ENDIF

!*       1.2   BOUNDARY CONDITIONS MAP FACTOR

DO JROF=IST,IEND
  POROGL (JROF)=POROGL (JROF)*PGM(JROF)
  POROGM (JROF)=POROGM (JROF)*PGM(JROF)
  IF(LNHDYN) THEN
    POROGLL(JROF)=POROGLL(JROF)*PGM(JROF)**2
    POROGMM(JROF)=POROGMM(JROF)*PGM(JROF)**2
    POROGLM(JROF)=POROGLM(JROF)*PGM(JROF)**2
  ENDIF
ENDDO

!*       1.3   SURFACE PRESSURE VARIABLES AND SURFACE VARIABLES

DO JROF=IST,IEND
  IF(NLOSP == 0)THEN
    ZPRE5 (JROF,NFLEVG)=EXP(PSPT5(JROF))
    ZPRE5L(JROF      )=PSPT5L(JROF)*ZPRE5(JROF,NFLEVG)*PGM(JROF)
    ZPRE5M(JROF      )=PSPT5M(JROF)*ZPRE5(JROF,NFLEVG)*PGM(JROF)
    ZSPT0 (JROF      )=PSPT0 (JROF)
    ZPRE0 (JROF,NFLEVG)=PSPT0(JROF) *ZPRE5(JROF,NFLEVG)
    ZSPT0L(JROF      )=PSPT0L(JROF)  *PGM(JROF)
    ZPRE0L(JROF      )=(PSPT5L(JROF)*ZPRE0(JROF,NFLEVG)&
     &+ZPRE5(JROF,NFLEVG)*PSPT0L(JROF))*PGM(JROF)
    ZSPT0M(JROF      )=PSPT0M(JROF)   *PGM(JROF)
    ZPRE0M(JROF      )=(PSPT5M(JROF)*ZPRE0(JROF,NFLEVG)&
     &+ZPRE5(JROF,NFLEVG)*PSPT0M(JROF))*PGM(JROF)
    IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
      ZSPT9 (JROF      )=ZZSPT9 (JROF)
      ZSPT9L(JROF      )=ZZSPT9L(JROF)    *PGM(JROF)
      ZSPT9M(JROF      )=ZZSPT9M(JROF)    *PGM(JROF)
      IF ((LSIMPH.AND..NOT.LLADNMI).OR.LNHDYN) THEN
        ZPRE95(JROF,NFLEVG)=EXP(ZPSPT95(JROF))
        ZPRE9 (JROF,NFLEVG)=ZZSPT9(JROF) *ZPRE95(JROF,NFLEVG)
      ENDIF
    ENDIF
  ELSEIF(NLOSP == 1)THEN
    ZPRE5 (JROF,NFLEVG)=PSPT5(JROF)
    ZPRE5L(JROF      )=PSPT5L(JROF)    *PGM(JROF)
    ZPRE5M(JROF      )=PSPT5M(JROF)    *PGM(JROF)
    ZSPT0 (JROF      )=PSPT0 (JROF)
    ZPRE0 (JROF,NFLEVG)=PSPT0(JROF)
    ZSPT0L(JROF      )=PSPT0L(JROF)    *PGM(JROF)
    ZSPT0M(JROF      )=PSPT0M(JROF)    *PGM(JROF)
    ZPRE0L(JROF      )=PSPT0L(JROF)    *PGM(JROF)
    ZPRE0M(JROF      )=PSPT0M(JROF)    *PGM(JROF)
    IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
      ZSPT9 (JROF      )=ZZSPT9 (JROF)
      ZSPT9L(JROF      )=ZZSPT9L(JROF)   *PGM(JROF)
      ZSPT9M(JROF      )=ZZSPT9M(JROF)   *PGM(JROF)
      IF ((LSIMPH.AND..NOT.LLADNMI).OR.LNHDYN) THEN
        ZPRE95(JROF,NFLEVG)=ZPSPT95(JROF)
        ZPRE9 (JROF,NFLEVG)=ZZSPT9(JROF)
      ENDIF
    ENDIF
  ENDIF
ENDDO


!    SURFACE VARIABLES

IBLK=(KSTGLO-1)/NPROMA+1
IF (.NOT.LLNHSITER) &
 &CALL GET_TRAJ_SFC(ZGP5,ZGP5CST,NSTEP,IBLK)

!*       1.4   OZONE PHYSICO-CHEMICAL PROPERTIES
!              NOT CODED YET

!*       1.5  INFORMATION ON INTERNAL AREAS - DIAGNOSTICS DDH
!              NOT CODED YET

!*       1.6   MAP FACTOR

IF(.NOT.(RSTRET == _ONE_.AND.NSTTYP == 1)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PUT0  (JROF,JLEV) = PUT0  (JROF,JLEV)      * PGM(JROF)
      PVT0  (JROF,JLEV) = PVT0  (JROF,JLEV)      * PGM(JROF)
      IF (.NOT.LLNHSITER) THEN
        ZUT9  (JROF,JLEV) = ZUT9  (JROF,JLEV)      * PGM(JROF)
        ZVT9  (JROF,JLEV) = ZVT9  (JROF,JLEV)      * PGM(JROF)
      ENDIF
      PDIVT0(JROF,JLEV) = PDIVT0(JROF,JLEV)      *(PGM(JROF)**2)
      PTT0L (JROF,JLEV) = PTT0L (JROF,JLEV)      * PGM(JROF)
      PTT0M (JROF,JLEV) = PTT0M (JROF,JLEV)      * PGM(JROF)
      IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
        ZDIVT9(JROF,JLEV)=ZDIVT9(JROF,JLEV)      *(PGM(JROF)**2)
        ZTT9L (JROF,JLEV)=ZTT9L (JROF,JLEV)      * PGM(JROF)
        ZTT9M (JROF,JLEV)=ZTT9M (JROF,JLEV)      * PGM(JROF)
      ENDIF
!        trajectory
      PUT5  (JROF,JLEV) = PUT5  (JROF,JLEV)      * PGM(JROF)
      PVT5  (JROF,JLEV) = PVT5  (JROF,JLEV)      * PGM(JROF)
      PDIVT5(JROF,JLEV) = PDIVT5(JROF,JLEV)      *(PGM(JROF)**2)
      PTT5L (JROF,JLEV) = PTT5L (JROF,JLEV)      * PGM(JROF)
      PTT5M (JROF,JLEV) = PTT5M (JROF,JLEV)      * PGM(JROF)

      IF(LUVDER) THEN
        PUT0L (JROF,JLEV) = PUT0L (JROF,JLEV)   *(PGM(JROF)**2)
        PVT0L (JROF,JLEV) = PVT0L (JROF,JLEV)   *(PGM(JROF)**2)
        IF ((.NOT.LTWOTL).AND.LVSLWBC.AND..NOT.LLNHSITER) THEN
          ZUT9L(JROF,JLEV) = ZUT9L(JROF,JLEV)   *(PGM(JROF)**2)
          ZVT9L(JROF,JLEV) = ZVT9L(JROF,JLEV)   *(PGM(JROF)**2)
        ENDIF
!        trajectory
        PUT5L (JROF,JLEV) = PUT5L (JROF,JLEV)   *(PGM(JROF)**2)
        PVT5L (JROF,JLEV) = PVT5L (JROF,JLEV)   *(PGM(JROF)**2)
      ENDIF
      IF(LVOR) THEN
        PVORT0(JROF,JLEV) = PVORT0(JROF,JLEV)   *(PGM(JROF)**2)
        IF ((.NOT.LTWOTL).AND.LVSLWBC.AND..NOT.LLNHSITER) THEN
          ZVORT9(JROF,JLEV) = ZVORT9(JROF,JLEV) *(PGM(JROF)**2)
        ENDIF
!        trajectory
        PVORT5(JROF,JLEV) = PVORT5(JROF,JLEV)   *(PGM(JROF)**2)
      ENDIF
      IF(LGRAQ) THEN
        PQT0L (JROF,JLEV) = PQT0L (JROF,JLEV)   * PGM(JROF)
        PQT0M (JROF,JLEV) = PQT0M (JROF,JLEV)   * PGM(JROF)
!        trajectory
        PQT5L (JROF,JLEV) = PQT5L (JROF,JLEV)   * PGM(JROF)
        PQT5M (JROF,JLEV) = PQT5M (JROF,JLEV)   * PGM(JROF)
      ENDIF
      IF(LSPO3) THEN
        PO3T0L(JROF,JLEV) = PO3T0L(JROF,JLEV)   * PGM(JROF)
        PO3T0M(JROF,JLEV) = PO3T0M(JROF,JLEV)   * PGM(JROF)
!        trajectory
        PO3T5L(JROF,JLEV) = PO3T5L(JROF,JLEV)   * PGM(JROF)
        PO3T5M(JROF,JLEV) = PO3T5M(JROF,JLEV)   * PGM(JROF)
      ENDIF
      IF(LNHDYN) THEN
        PSPD0L(JROF,JLEV) = PSPD0L(JROF,JLEV)   * PGM(JROF)
        PSVD0L(JROF,JLEV) = PSVD0L(JROF,JLEV)   * PGM(JROF)
        PSPD0M(JROF,JLEV) = PSPD0M(JROF,JLEV)   * PGM(JROF)
        PSVD0M(JROF,JLEV) = PSVD0M(JROF,JLEV)   * PGM(JROF)
        IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
          ZSPD9L(JROF,JLEV) = ZSPD9L(JROF,JLEV)   * PGM(JROF)
          ZSPD9M(JROF,JLEV) = ZSPD9M(JROF,JLEV)   * PGM(JROF)
          ZSVD9L(JROF,JLEV) = ZSVD9L(JROF,JLEV)   * PGM(JROF)
          ZSVD9M(JROF,JLEV) = ZSVD9M(JROF,JLEV)   * PGM(JROF)
        ENDIF
!        trajectory
        PSPD5L(JROF,JLEV) = PSPD5L(JROF,JLEV)   * PGM(JROF)
        PSVD5L(JROF,JLEV) = PSVD5L(JROF,JLEV)   * PGM(JROF)
        PSPD5M(JROF,JLEV) = PSPD5M(JROF,JLEV)   * PGM(JROF)
        PSVD5M(JROF,JLEV) = PSVD5M(JROF,JLEV)   * PGM(JROF)
      ENDIF
    ENDDO
  ENDDO

  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PSVT0L(JROF,JLEV,JVAR) = PSVT0L(JROF,JLEV,JVAR)* PGM(JROF)
        PSVT0M(JROF,JLEV,JVAR) = PSVT0M(JROF,JLEV,JVAR)* PGM(JROF)
!        trajectory
        PSVT5L(JROF,JLEV,JVAR) = PSVT5L(JROF,JLEV,JVAR)* PGM(JROF)
        PSVT5M(JROF,JLEV,JVAR) = PSVT5M(JROF,JLEV,JVAR)* PGM(JROF)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       1.7   SEMI-LAGRANGIAN BUFFERS
! zero the SL2 buffer:
  PB2(:,:)=_ZERO_            ! (OK for LMESSP?)
! zero the SL1 buffer:
  PB1(:,:)=_ZERO_            ! (OK for LMESSP?)

!     ------------------------------------------------------------------

!*       2.    Initialize auxillary variables
!              ------------------------------


!*    2.1   Compute pressure

CALL GPPREH  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE5)
CALL GPPREHTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE0)
IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
 &(LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN
  CALL GPPREH  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE95)
  CALL GPPREHTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9)
ENDIF

!*    2.2   Compute auxillary arrays related to the vertical

CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
          &,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5 &
          &,ZRPRE5,ZRPP5)
CALL GPXYBTL(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
          &,ZPRE0,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0 &
          &,ZRPRE0,ZRPP0 &
          &,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZRPRE5,ZRPP5)
CALL GPPREF  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPRE5,ZPRE5F)
CALL GPPREFTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH0,ZPRE0,ZPRE0F &
                                           &,ZALPH5,ZPRE5,ZPRE5F)

IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
 &(LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN
  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
   &,ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZALPH95 &
   &,ZRTGR95,ZRPRE95,ZRPP95)
  CALL GPXYBTL(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
   &,ZPRE9,ZDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZRTGR9 &
   &,ZRPRE9,ZRPP9 &
   &,ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZRPRE95,ZRPP95)
  CALL GPPREF  (NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH95,ZPRE95,ZPRE95F)
  CALL GPPREFTL(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,ZPRE9 &
   &,ZPRE9F,ZALPH95,ZPRE95,ZPRE95F)
ENDIF

IF (.NOT.LLNHSITER) THEN

!*    2.3   Compute R, Cp and Kappa

  CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PQT5,ZDUM,ZDUM,ZCP5,ZR5,ZKAP5)
  CALL GPRCPTL(NPROMA,IST,IEND,NFLEVG,PQT0,ZDUM,ZDUM,ZCP0,ZR0,ZKAP0,ZCP5,ZR5)
  IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
    CALL GPRCP(NPROMA,IST,IEND,NFLEVG,ZQT95,ZDUM,ZDUM,ZCP95,ZR95,ZKAP95)
    CALL GPRCPTL(NPROMA,IST,IEND,NFLEVG,ZQT9,ZDUM,ZDUM,ZCP9,ZR9 &
     &,ZKAP9,ZCP95,ZR95)
  ENDIF

  IF(LNHDYN) THEN
    DO JLEV = 1, NFLEVG
      DO JROF = IST,IEND
        ZRRED5(JROF,JLEV) = ZR5(JROF,JLEV)/(_ONE_+PSPD5(JROF,JLEV)*&
         &SITLAF(JLEV)/ZPRE5F(JROF,JLEV))
        ZRRED0(JROF,JLEV) = ZR0(JROF,JLEV)/(_ONE_+PSPD5(JROF,JLEV)*&
         &SITLAF(JLEV)/ZPRE5F(JROF,JLEV)) -&
         &(SITLAF(JLEV)*ZR5(JROF,JLEV)/ZPRE5F(JROF,JLEV))/&
         &(_ONE_+SITLAF(JLEV)*PSPD5(JROF,JLEV)/ZPRE5F(JROF,JLEV) )**2 *&
         &(PSPD0(JROF,JLEV) - PSPD5(JROF,JLEV)/ZPRE5F(JROF,JLEV) *&
         &ZPRE0F(JROF,JLEV))
        IF(.NOT.LTWOTL.AND.LSIMPH) THEN
          ZRRED95(JROF,JLEV) = ZR95(JROF,JLEV)/(_ONE_+ZSPD95(JROF,JLEV)&
           &*SITLAF(JLEV)/ZPRE95F(JROF,JLEV))
          ZRRED9(JROF,JLEV) = ZR9(JROF,JLEV)/(_ONE_+ZSPD95(JROF,JLEV)*&
           &SITLAF(JLEV)/ZPRE95F(JROF,JLEV)) -&
           &(SITLAF(JLEV)*ZR95(JROF,JLEV)/ZPRE95F(JROF,JLEV))/&
           &(_ONE_+SITLAF(JLEV)*ZSPD95(JROF,JLEV)/ZPRE95F(JROF,JLEV))**2 &
           &*(ZSPD9(JROF,JLEV) - ZSPD95(JROF,JLEV)/&
           &ZPRE95F(JROF,JLEV)*ZPRE9F(JROF,JLEV))
        ENDIF
        ZRTR5(JROF,JLEV)  = ZRRED5(JROF,JLEV)*PTT5(JROF,JLEV)
        ZRTR0(JROF,JLEV)  = ZRRED5(JROF,JLEV)*PTT0(JROF,JLEV) +&
         &ZRRED0(JROF,JLEV)*PTT5(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

!*    2.4   Solve continuity equation

  CALL GPCTY(LLVERCOR,NPROMA,IPROMVC,IST,IEND,NFLEVG,VDELB,VBH &
          &,PUT5  ,PVT5  ,PDIVT5,ZEVT0,LRUBC &
          &,ZDELP5(1,1)  ,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,ZPRE5L,ZPRE5M &
          &,ZVCRSSA5F,ZVCRSSA5H,ZVCASRS5F,ZVCASRS5H,ZVCRSSA5FL,ZVCRSSA5FM &
          &,ZEVEL5,ZVVEL5,ZSDIV5,ZSDVBC5,ZDIVP5,ZPRE5,ZDUM &
          &,'GPCTY')

  CALL GPCTYTL(NPROMA,IST,IEND,NFLEVG,VDELB,VBH &
          &,PUT0  ,PVT0  ,PDIVT0 &
          &,ZDELP0(1,1)  ,ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0 &
          &,ZPRE0L,ZPRE0M ,ZEVEL0,ZVVEL0,ZSDIV0 &
          &,ZDIVP0 &
          &,PUT5  ,PVT5  ,PDIVT5 &
          &,ZDELP5(1,1)  ,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5 &
          &,ZPRE5L,ZPRE5M,ZSDIV5 &
          &)

!*    2.4.1  Compute perturbation of vertical velocity

  DO JLEV=1,NFLEVG
    ILVVEL=MSLB2VVEL+JLEV-1
    DO JROF=IST,IEND
      PB2(JROF,ILVVEL)=ZVVEL5(JROF,JLEV)*ZPRE0F(JROF,JLEV)&
       &+ZPRE5F(JROF,JLEV)*ZVVEL0(JROF,JLEV)
    ENDDO
  ENDDO

!*    2.5   Integrate Hydrostatics

  DO JROF=IST,IEND
    ZPHI0(JROF,NFLEVG)=_ZERO_
    ZPHI9(JROF,NFLEVG)=_ZERO_
    ZPHI5(JROF,NFLEVG)=POROG(JROF)
    IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
      ZPHI95(JROF,NFLEVG)=POROG(JROF)
    ENDIF
  ENDDO

  IF(LNHDYN) THEN
    CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI5,ZPHIF5,PTT5,ZRRED5,ZLNPR5,ZALPH5)
    CALL GPGEOTL(NPROMA,IST,IEND,NFLEVG &
     &,ZPHI0,ZPHIF0,PTT0,ZRRED0,ZLNPR0,ZALPH0 &
     &,PTT5,ZRRED5,ZLNPR5,ZALPH5)
    IF(.NOT.LTWOTL.AND.LSIMPH) THEN
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG &
       &,ZPHI95,ZPHIF95,ZTT95,ZRRED95,ZLNPR95,ZALPH95)
      CALL GPGEOTL(NPROMA,IST,IEND,NFLEVG &
       &,ZPHI9,ZPHIF9,ZTT9,ZRRED9,ZLNPR9,ZALPH9 &
       &,ZTT95,ZRRED95,ZLNPR95,ZALPH95)
    ENDIF
  ELSE
    CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI5,ZPHIF5,PTT5,ZR5,ZLNPR5,ZALPH5)
    CALL GPGEOTL(NPROMA,IST,IEND,NFLEVG &
     &,ZPHI0,ZPHIF0,PTT0,ZR0,ZLNPR0,ZALPH0 &
     &,PTT5,ZR5,ZLNPR5,ZALPH5)
    IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG &
       &,ZPHI95,ZPHIF95,ZTT95,ZR95,ZLNPR95,ZALPH95)
      CALL GPGEOTL(NPROMA,IST,IEND,NFLEVG &
       &,ZPHI9,ZPHIF9,ZTT9,ZR9,ZLNPR9,ZALPH9 &
       &,ZTT95,ZR95,ZLNPR95,ZALPH95)
    ENDIF
  ENDIF

!*    2.6   Computes kinetic energy

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZKENE0(JROF,JLEV)=(PUT0(JROF,JLEV)*PUT5(JROF,JLEV)&
       &+PVT0(JROF,JLEV)*PVT5(JROF,JLEV))
    ENDDO
  ENDDO

! end of test on llnhsiter

ENDIF

!*    2.6.2 Compute half-level winds for non-hydrostatic

IF(LNHDYN) THEN
  IF (.NOT.LLNHSITER) THEN
    CALL GPHLWITL(NPROMA,IST,IEND,ZLNPR5,ZALPH5,ZWW5,ZLNPR0,ZALPH0,ZWW0)
    CALL GPHLUVTL(NPROMA,IST,IEND,PUT5,PVT5,ZLHU5,ZLHV5,ZWW5 &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,PVORT5,PDIVT5,PUT5L,PVT5L &
     &,ZALPH5,PTT5,ZRRED5 &
     &,PUT0,PVT0,ZLHU0,ZLHV0,ZWW0 &
     &,PVORT0,PDIVT0,PUT0L,PVT0L &
     &,ZALPH0,PTT0,ZRRED0)
    IF (.NOT.LTWOTL) THEN
      CALL GPHLUVTL(NPROMA,IST,IEND,ZUT95,ZVT95,ZLHU95,ZLHV95,ZWW5 &
       &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
       &,ZVORT95,ZDIVT95,ZUT95L,ZVT95L &
       &,ZALPH95,ZTT95,ZRRED95 &
       &,ZUT9,ZVT9,ZLHU9,ZLHV9,ZWW0 &
       &,ZVORT9,ZDIVT9,ZUT9L,ZVT9L &
       &,ZALPH9,ZTT9,ZRRED9)
    ENDIF
  ELSE
    CALL GPHLUVTL(NPROMA,IST,IEND,PUT5,PVT5,ZLHU5,ZLHV5,ZGPNH5(1,IGPNWW5) &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,PVORT5,PDIVT5,PUT5L,PVT5L &
     &,ZALPH5,PTT5,ZGPNH5(1,IGPNRR5) &
     &,PUT0,PVT0,ZLHU0,ZLHV0,ZGPNH(1,IGPNWW) &
     &,PVORT0,PDIVT0,PUT0L,PVT0L &
     &,ZALPH0,PTT0,ZGPNH(1,IGPNRR))
  ENDIF
ENDIF

IF (.NOT.LLNHSITER) THEN

!*    2.7   Computation of the pressure force

!*    2.7.1 Computations of RT and its derivatives

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZRT5(JROF,JLEV)=ZR5(JROF,JLEV)*PTT5(JROF,JLEV)
      ZRT0(JROF,JLEV)= ZR5(JROF,JLEV)*PTT0(JROF,JLEV)&
       &+ZR0(JROF,JLEV)*PTT5(JROF,JLEV)
      IF (LSPRT) THEN
        ZRT5L(JROF,JLEV)=RD*PTT5L(JROF,JLEV)
        ZRT5M(JROF,JLEV)=RD*PTT5M(JROF,JLEV)
        ZRT0L(JROF,JLEV)=RD*PTT0L(JROF,JLEV)
        ZRT0M(JROF,JLEV)=RD*PTT0M(JROF,JLEV)
      ELSE
        ZRT5L(JROF,JLEV)=(RV-RD)*PTT5(JROF,JLEV)*PQT5L(JROF,JLEV)&
         &+ ZR5(JROF,JLEV)*PTT5L(JROF,JLEV)
        ZRT5M(JROF,JLEV)=(RV-RD)*PTT5(JROF,JLEV)*PQT5M(JROF,JLEV)&
         &+ ZR5(JROF,JLEV)*PTT5M(JROF,JLEV)
        ZRT0L(JROF,JLEV)= (RV-RD)*PTT5(JROF,JLEV)*PQT0L(JROF,JLEV)&
         &+(RV-RD)*PTT0(JROF,JLEV)*PQT5L(JROF,JLEV)&
         &+ ZR5(JROF,JLEV)*PTT0L(JROF,JLEV)&
         &+ ZR0(JROF,JLEV)*PTT5L(JROF,JLEV)
        ZRT0M(JROF,JLEV)= (RV-RD)*PTT5(JROF,JLEV)*PQT0M(JROF,JLEV)&
         &+(RV-RD)*PTT0(JROF,JLEV)*PQT5M(JROF,JLEV)&
         &+ ZR5(JROF,JLEV)*PTT0M(JROF,JLEV)&
         &+ ZR0(JROF,JLEV)*PTT5M(JROF,JLEV)
      ENDIF
    ENDDO
  ENDDO

  IF(LNHDYN) THEN

    CALL GNHGRPTL(NPROMA ,IST    ,IEND   ,NFLEVG  ,VC ,VBH &
     &,ZRTR0  ,ZRT0L  ,ZRT0M  ,ZPRE0L ,ZPRE0M &
     &,ZRPP0  ,ZLNPR0 ,ZALPH0 ,ZPRE0  ,POROGL ,POROGM &
     &,ZPRE0F ,POROGLL,POROGMM,POROGLM &
     &,PSPD0L ,PSPD0M &
     &,PVORT0 ,PDIVT0 ,PSVD0L ,PSVD0M &
     &,PUT0   ,PUT0L  ,PVT0   ,PVT0L  ,PSPD0 &
     &,ZRDELP0,ZRTGR0 ,SITLAF ,SIDPHI ,SITLAH &
     &,ZSGRTL ,ZSGRTM ,ZGPHL  ,ZGPHM  ,ZGRAWL ,ZGRAWM &
     &,ZRTR5  ,ZRT5L  ,ZRT5M  ,ZPRE5L ,ZPRE5M &
     &,ZRPP5  ,ZLNPR5 ,ZALPH5 ,ZPRE5  &
     &,ZPRE5F ,PSPD5L ,PSPD5M &
     &,PVORT5 ,PDIVT5 ,PSVD5L ,PSVD5M &
     &,PUT5   ,PUT5L  ,PVT5   ,PVT5L  ,PSPD5 &
     &,ZRDELP5,ZRTGR5 &
     &,ZGPHL5 ,ZGPHM5 ,ZGRAWL5,ZGRAWM5)

  ELSE

    CALL GPGRPTL(NPROMA,IST,IEND,NFLEVG ,VC    ,VBH &
     &,ZRT5  ,ZRT5L ,ZRT5M ,ZPRE5L,ZPRE5M &
     &,ZRPRE5,ZRPP5 ,ZLNPR5,ZALPH5 &
     &,POROGL,POROGM &
     &,ZRT0  ,ZRT0L ,ZRT0M ,ZPRE0L,ZPRE0M &
     &,ZRPRE0,ZRPP0 ,ZLNPR0,ZALPH0 &
     &,ZSGRTL,ZSGRTM,ZSGRT5L,ZSGRT5M &
     &)
  ENDIF

! end of test on llnhsiter

ENDIF

!     ------------------------------------------------------------------

!*       3.    Time dimension.
!              --------------


ZDT=_ZERO_
ZDTPHY=_ZERO_
ZTE=_ZERO_
ZLS=_ONE_
IF(LSLAG) ZLS=_ZERO_
IF    (CDCONF == 'A'.OR.CDCONF == 'S')THEN
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=_ONE_
ELSEIF(CDCONF == 'E'.OR.CDCONF == 'F') THEN
  ZDT=_ONE_
  ZDTPHY=_ZERO_
  ZTE=_ZERO_
ENDIF

IF (.NOT.LLNHSITER) THEN

  DO JLEV=1,NFLEVG
    ILU1 = MSLB2U1 +JLEV-1
    ILV1 = MSLB2V1 +JLEV-1
    ILT1 = MSLB2T1 +JLEV-1
    ILQ1 = MSLB2Q1 +JLEV-1
    ILO31= MSLB2O31+JLEV-1
    ILSPD1= MSLB2PD1+JLEV-1
    ILSVD1= MSLB2VD1+JLEV-1
    IF (LTWOTL) THEN
      DO JROF=IST,IEND
        PB2(JROF,ILU1)=PUT0(JROF,JLEV)*ZTE*ZLS
        PB2(JROF,ILV1)=PVT0(JROF,JLEV)*ZTE*ZLS
        PB2(JROF,ILT1)=PTT0(JROF,JLEV)*ZTE*ZLS
        PB2(JROF,ILQ1)=PQT0(JROF,JLEV)*ZTE*ZLS
        IF (LGPO3.OR.LSPO3) THEN
          PB2(JROF,ILO31)=PO3T0(JROF,JLEV)*ZTE*ZLS
        ENDIF
      ENDDO
    ELSE
      DO JROF=IST,IEND
        PB2(JROF,ILU1)=ZUT9(JROF,JLEV)*ZTE*ZLS
        PB2(JROF,ILV1)=ZVT9(JROF,JLEV)*ZTE*ZLS
        PB2(JROF,ILT1)=ZTT9(JROF,JLEV)*ZTE*ZLS
        PB2(JROF,ILQ1)=ZQT9(JROF,JLEV)*ZTE*ZLS
        IF (LGPO3.OR.LSPO3) THEN
          PB2(JROF,ILO31)=ZO3T9(JROF,JLEV)*ZTE*ZLS
        ENDIF
        IF (LNHDYN) THEN
          PB2(JROF,ILSPD1)=ZSPD9(JROF,JLEV)*ZTE*ZLS
          PB2(JROF,ILSVD1)=ZSVD9(JROF,JLEV)*ZTE*ZLS
        ENDIF
      ENDDO
    ENDIF
  ENDDO

  IF (LTWOTL) THEN
    DO JROF=IST,IEND
      PB2(JROF,MSLB2SP1)=PSPT0(JROF)*ZTE*ZLS
    ENDDO
  ELSE
    DO JROF=IST,IEND
      PB2(JROF,MSLB2SP1)=ZSPT9(JROF)*ZTE*ZLS
    ENDDO
  ENDIF

!*          3.1    Scalar variables

  DO JVAR=1,NFPASS
    DO JLEV=1,NFLEVG
      ILEV=MSLB2SV1+(JVAR-1)*NFLEVG+JLEV-1
      IF (LTWOTL) THEN
        DO JROF=IST,IEND
          PB2(JROF,ILEV)=PSVT0(JROF,JLEV,JVAR)*ZTE*ZLS
        ENDDO
      ELSE
        DO JROF=IST,IEND
          PB2(JROF,ILEV)=ZSVT9(JROF,JLEV,JVAR)*ZTE*ZLS
        ENDDO
      ENDIF
    ENDDO
  ENDDO

ENDIF

!*    3.2   Initialization of indices for the scalar variables
!           which pass through physics

IOZONE=0
IF (LOZONE) THEN
!         IOZONE : Ozone number
  IOZONE=1
  IF (IOZONE > NFPASS) THEN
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

IF (LSIMPH.AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN

  CALL MF_PHYSTL &
 & (IST,IEND,IPCT,KGL3,KGL4,KOFF,KSTGLO,LDRETCFOU,ZDTPHY, &
 & PBASCOTC,PBASSITC,PFORAB3C,PFORAB4C,PFORAB6C,PFORAB3N,PFORAB4N,PFORAB6N, &
 & PFORAT1C,PFORAT2C,PFORAT3C,PFORAT4C,PFORAT5C,PFORAT1N,PFORAT2N,PFORAT3N, &
 & PFORAT4N,PFORAT5N,PFOCOR,PFOAC, &
 & PGELAM,PGEMU,PGM,POROG, &
 & PUT0,PVT0,PTT0,PQT0,PQT0L,PQT0M, &
 & ZCP0,ZDELP0,ZRDELP0,ZPHI0,ZPHIF0,ZPRE0,ZPRE0F,ZEVEL0, &
 & ZUT9,ZVT9,ZTT9,ZQT9, &
 & ZCP9,ZDELP9,ZRDELP9,ZPHI9,ZPHIF9,ZPRE9,ZPRE9F, &
 & ZQS,ZQS1,ZSNS,ZTS,ZTS1, &
 & PB2, &
 & IFIELDS, &
 & PRAB3C,PRAB4C,PRAB6C,PRAB3N,PRAB4N,PRAB6N,PRAT1C,PRAT2C,PRAT3C,PRAT4C, &
 & PRAT5C,PRAT1N,PRAT2N,PRAT3N,PRAT4N,PRAT5N,PCOR,PAC, &
 & PUT5,PVT5,PTT5,PQT5,PQT5L,PQT5M, &
 & ZCP5,ZDELP5,ZRDELP5,ZPHI5,ZPHIF5,ZPRE5,ZPRE5F,ZEVEL5, &
 & ZUT95,ZVT95,ZTT95,ZQT95, &
 & ZCP95,ZDELP95,ZRDELP95,ZPHI95,ZPHIF95,ZPRE95,ZPRE95F, &
 & ZGP5CST,'MF_PHYSTL')

ENDIF

!     ------------------------------------------------------------------

!*       7.    Dynamics.
!              ---------


!*    7.1   Schema semi-lagrangien.

IF(LLNHSITER) THEN
!     ------------------------------------------------------------------
!*       7.0   NHS iteration: corrective step: trajectory read in 1.1
!
!*             corrector computation

  CALL GNHSIMTL(IST,IEND,&
   &POROGL,POROGM,&
   &PUT0,PVT0,PTT0,PSVD0,ZLHU0,ZLHV0,ZLNPR0,&
   &ZGPNH(1,IGPN3Y),ZGPNH(1,IGPNRR),ZGPNH(1,IGPNGL),ZGPNH(1,IGPNGM),&
   &PB2(1,MSLB2PD1),&
   &PUT5,PVT5,PTT5,PSVD5,ZLHU5,ZLHV5,ZLNPR5,&
   &ZGPNH5(1,IGPN3Y5),ZGPNH5(1,IGPNRR5),ZGPNH5(1,IGPNGL5),ZGPNH5(1,IGPNGM5))

ELSEIF(LSLAG) THEN

  CALL LACDYNTL(CDCONF,NPROMA,IST,IEND,NFPASS,ZDT &
   &,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZSVT9 &
   &,ZDIVT9,ZSPT9,ZTT9L,ZTT9M,ZSPT9L,ZSPT9M,ZPRE9 &
   &,ZUT95,ZVT95,ZTT95,ZQT95,ZO3T95 &
   &,PUT0,PVT0,PTT0,PQT0,PO3T0,PSVT0 &
   &,PDIVT0,PSPT0,PTT0L,PTT0M,PSPT0L,PSPT0M &
   &,ZPRE0,ZPRE0F &
   &,ZKAP0,ZDELP9,ZLNPR0,ZLNPR9,ZALPH0 &
   &,ZDELP0,ZRDELP0,ZEVEL0,ZVVEL0,ZSGRTL,ZSGRTM &
   &,PUT5,PVT5,PTT5,PQT5,PO3T5 &
   &,PDIVT5,PSPT5,PTT5L,PTT5M,PSPT5L,PSPT5M &
   &,ZPRE5,ZKAP5,ZDELP5,ZRDELP5,ZEVEL5,ZVVEL5 &
   &,ZSGRT5L,ZSGRT5M &
   &,PGM,PRCORI,PGOMVRL,PGOMVRM,PRATATX,PRATATH &
   &,POROG,POROGL,POROGM &
   &,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9 & 
   &,ZEDOTT95,ZUNLT95,ZVNLT95,ZTNLT95,ZSPNLT95 &
   &,PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9) &
   &,PB1(1,MSLB1Q9),PB1(1,MSLB1O39),PB1(1,MSLB1SV9) &
   &,PB1(1,MSLB1C9) &
   &,PB1(1,MSLB1U95),PB1(1,MSLB1V95),PB1(1,MSLB1T95) &
   &,PB1(1,MSLB1Q95),PB1(1,MSLB1O395),PB1(1,MSLB1C95) &
   &,PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0) &
   &,PB1(1,MSLB1C0),PB1(1,MSLB1SP9) &
   &,PB1(1,MSLB1SP0) &
   &,PB1(1,MSLB1U05),PB1(1,MSLB1V05),PB1(1,MSLB1T05) &
   &,PB1(1,MSLB1C05),PB1(1,MSLB1SP95) &
   &,PB1(1,MSLB1SP05) &
   &,PB2(1,MSLB2U1),PB2(1,MSLB2V1),PB2(1,MSLB2T1) &
   &,PB2(1,MSLB2Q1),PB2(1,MSLB2O31),PB2(1,MSLB2SV1) &
   &,PB2(1,MSLB2SP1) &
   &,PB2(1,MSLB2U15),PB2(1,MSLB2V15) &
   &,PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0) &
   &,PB1(1,MSLB1UR9),PB1(1,MSLB1VR9) &
   &,PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI) &
   &,PB2(1,MSLB2SPSI) &
   &,PB1(1,MSLB1UR05),PB1(1,MSLB1VR05),PB1(1,MSLB1WR05) &
   &,PB1(1,MSLB1UR95),PB1(1,MSLB1VR95) &
   &,PB1(1,MSLB1UP9),PB1(1,MSLB1VP9),PB1(1,MSLB1TP9) &
   &,PB1(1,MSLB1QP9),PB1(1,MSLB1O3P9) &
   &,PB2(1,MSLB2URL),PB2(1,MSLB2VRL),PB2(1,MSLB2WRL) &
   &,PB2(1,MSLB2URL5),PB2(1,MSLB2VRL5),PB2(1,MSLB2WRL5) )
!       Wow!

!     7.15 SIMPLE PHYSICS.
!     -------------------

  IF (CDCONF /= 'E'.AND.CDCONF /= 'F'.AND.LSPHLC) THEN

    CALL VDIFLCZTL (IST,IEND,NPROMA,NFLEVG &
     &,ZDT &
     &,ZGP5CST(1,MVFITM5 )&
     &,ZPHI5 &
     &,ZPHIF5,ZCP5,ZR5,ZRDELP5 &
     &,PUT5,PVT5,PTT5,ZPRE5 &
     &,ZPHI0 &
     &,ZPHIF0,ZCP0,ZR0,ZRDELP0 &
     &,PUT0,PVT0,PTT0,ZPRE0 &      !!! Assumes LTWOTL=.TRUE. !!!
     &,PUT0,PVT0,PTT0 &       
     &,PB2(1,MSLB2U1),PB2(1,MSLB2V1),PB2(1,MSLB2T1))

! N.B. VDIFLCZTL doesn't update the trajectory, so:

    IF (NTRSLTYPE == 1.AND.LADVF.AND.L2TLFF) THEN
      ZDUM(:,:)=_ZERO_
      CALL VDIFLCZ (IST,IEND,NPROMA,NFLEVG &
       &,ZDT &
       &,ZGP5CST(1,MVFITM5)&
       &,ZPHI5 &
       &,ZPHIF5,ZCP5,ZR5,ZRDELP5 &
       &,PUT5,PVT5,PTT5,ZPRE5 &
       &,PUT5,PVT5,PTT5 &
       &,PB2(1,MSLB2U15),PB2(1,MSLB2V15)&
       &,ZDUM)                                ! (MSLB2T15 doesn't exist) 
    ENDIF

  ENDIF

  IF (NTRSLTYPE == 2) THEN
    IFIELDS=14*NFLEVG+1
    IF (LADVF.AND.L2TLFF) IFIELDS=IFIELDS+2*NFLEVG
    IF (NVLAG == 1) IFIELDS=IFIELDS+NFLEVG+1
    IF (LGPO3.OR.LSPO3) IFIELDS=IFIELDS+NFLEVG
    CALL RDSLTRAJ(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
     &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
     &PB1(1,MSLB1U95+1) ,PB1(1,MSLB1V95+1) ,&
     &PB1(1,MSLB1T95+1) ,PB1(1,MSLB1Q95+1) ,&
     &PB1(1,MSLB1O395+1) ,PB1(1,MSLB1C95+1) ,&
     &PB1(1,MSLB1U05+1) ,PB1(1,MSLB1V05+1) ,&
     &PB1(1,MSLB1T05+1) ,PB1(1,MSLB1C05+1) ,&
     &PB1(1,MSLB1SP95) ,PB1(1,MSLB1SP05) ,&
     &PB2(1,MSLB2U15) ,PB2(1,MSLB2V15) ,&
     &PB1(1,MSLB1UR05+1),PB1(1,MSLB1VR05+1) ,&
     &PB1(1,MSLB1WR05+1) ,&
     &PB2(1,MSLB2URL5) ,PB2(1,MSLB2VRL5) ,&
     &PB2(1,MSLB2WRL5) )
  ENDIF
ELSE
  IF(LNHDYN) THEN
    CALL GNHDYNTL(CDCONF,NPROMA,IST,IEND,NFPASS,ZDT &
     &,PUT0,PVT0,PTT0,PQT0,PVORT0,PDIVT0,PSVT0 &
     &,PUT0L,PVT0L,PTT0L,PQT0L,ZSPT0L,PSVT0L,POROGL,POROGM &
     &,PTT0M,PQT0M,ZSPT0M,PSVT0M,POROGLL,POROGMM,POROGLM &
     &,PSPD0,PSVD0,ZRRED0,ZLHU0,ZLHV0 &
     &,PSPD0L,PSPD0M,PSVD0L,PSVD0M &
     &,ZUT9,ZVT9,ZDIVT9,ZTT9,ZSPD9,ZSVD9,ZLHU9,ZLHV9 &
     &,ZTT9L,ZSPT9L,ZSPD9L,ZSVD9L,ZTT9M,ZSPT9M,ZSPD9M,ZSVD9M &
     &,PRCORI,PGM,PRATATH,PRATATX,ZSDIV0,ZKENE0,ZEVEL0,ZVVEL0 &
     &,ZSGRTL,ZSGRTM,ZGPHL,ZGPHM,ZGRAWL,ZGRAWM &
     &,ZPRE0,ZPRE0F,ZRDELP0,ZLNPR0,ZLNPR9,ZALPH0,ZRTR0,ZKAP0 &
     &,PB2(1,MSLB2U1) ,PB2(1,MSLB2V1) ,PB2(1,MSLB2T1)&
     &,PB2(1,MSLB2Q1)&
     &,PB2(1,MSLB2PD1),PB2(1,MSLB2VD1),PB2(1,MSLB2SP1)&
     &,PB2(1,MSLB2SV1)&
     &,ZD3Y &
     &,PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI)&
     &,PB2(1,MSLB2SPSI),PB2(1,MSLB2PDSI)&
     &,PB2(1,MSLB2VDSI)&
     &,PUT5,PVT5,PTT5,PQT5,PVORT5,PDIVT5,PSVT5 &
     &,PUT5L,PVT5L,PTT5L,PQT5L,PSVT5L &
     &,PTT5M,PQT5M,PSVT5M &
     &,PSPD5,PSVD5,ZRRED5,ZLHU5,ZLHV5 &
     &,PSPD5L,PSPD5M,PSVD5L,PSVD5M &
     &,ZUT95,ZVT95,ZDIVT95,ZTT95,ZSPD95,ZSVD95,ZLHU95,ZLHV95 &
     &,ZSDVBC5,ZEVEL5,ZVVEL5,ZGPHL5,ZGPHM5,ZGRAWL5,ZGRAWM5 &
     &,ZPRE5,ZPRE5F,ZRDELP5,ZLNPR5,ZLNPR95,ZALPH5,ZRTR5,ZKAP5 &
     &,ZD3Y5 )
  ELSE
    CALL CPDYNTL(CDCONF &
     &,NPROMA,IST,IEND,NFPASS,ZDT &
     &,PUT0,PVT0,PTT0,PQT0,PO3T0,PVORT0,PDIVT0,PSVT0 &
     &,PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M &
     &,ZSPT0L,ZSPT0M,PSVT0L,PSVT0M &
     &,ZUT9,ZVT9,ZDIVT9,ZTT9L,ZTT9M,ZSPT9L,ZSPT9M &
     &,PRCORI,PGM,PRATATH,PRATATX,ZSDIV0,ZKENE0,ZEVEL0,ZVVEL0,ZSGRTL,ZSGRTM &
     &,ZPRE0,ZRDELP0,ZKAP0 &
     &,PB2(1,MSLB2U1),PB2(1,MSLB2V1)&
     &,PB2(1,MSLB2T1),PB2(1,MSLB2Q1)&
     &,PB2(1,MSLB2O31),PB2(1,MSLB2SP1)&
     &,PB2(1,MSLB2SV1) &
     &,PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI)&
     &,PB2(1,MSLB2SPSI)&
     &,PUT5,PVT5,PTT5,PQT5,PO3T5,PVORT5,PDIVT5,PSVT5 &
     &,PUT5L,PVT5L,PTT5L,PTT5M,PQT5L,PQT5M,PO3T5L,PO3T5M &
     &,PSVT5L,PSVT5M,ZSDVBC5,ZEVEL5,ZVVEL5,ZPRE5,ZRDELP5,ZKAP5)
  ENDIF

!     7.3 SIMPLE PHYSICS.
!     -------------------


  IF (CDCONF /= 'E'.AND.CDCONF /= 'F'.AND.LSPHLC) THEN

    CALL VDIFLCZTL (IST,IEND,NPROMA,NFLEVG &
     &,ZDT &
     &,ZGP5CST(1,MVFITM5 )&
     &,ZPHI5 &
     &,ZPHIF5,ZCP5,ZR5,ZRDELP5 &
     &,PUT5,PVT5,PTT5,ZPRE5 &
     &,ZPHI0 &
     &,ZPHIF0,ZCP0,ZR0,ZRDELP0 &
     &,PUT0,PVT0,PTT0,ZPRE0 &
     &,ZUT9,ZVT9,ZTT9 &
     &,PB2(1,MSLB2U1),PB2(1,MSLB2V1),PB2(1,MSLB2T1))

  ENDIF

ENDIF

!*    7.4     FILL THE SL BUFFERS FOR T-DT
!     ------------------------------------

CALL GPINISLB9(IST,IEND,LLADNMI,LLNHSITER &
 &,PUT0   ,PVT0    ,PTT0   ,PQT0  ,PO3T0 ,ZDUM  ,ZDUM ,ZDUM &
 &,ZSPT0 &
 &,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9  ,ZAT9 &
 &,ZSPT9 &
 &,PB2(1,MSLB2U9) ,PB2(1,MSLB2V9) ,PB2(1,MSLB2T9)&
 &,PB2(1,MSLB2Q9) ,PB2(1,MSLB2O39),PB2(1,MSLB2L9)&
 &,PB2(1,MSLB2I9) ,PB2(1,MSLB2A9) ,PB2(1,MSLB2SP9)&
 &)

!     ------------------------------------------------------------------

!*       9.    Interface to global arrays.
!              ---------------------------


!*    9.1   Extension over the poles

!*    9.2   SURFACE FIELDS TIMESTEPPING
!*    9.4 PSEUDO HISTORICAL CLOUDINESS

!*    9.5   CUMUL OF FLUX DIAGNOSTICS

!*    9.6   MAP FACTOR

IF(.NOT.(RSTRET == _ONE_.AND.NSTTYP == 1)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PUT0  (JROF,JLEV) = PUT0  (JROF,JLEV)      / PGM(JROF)
      PVT0  (JROF,JLEV) = PVT0  (JROF,JLEV)      / PGM(JROF)
      IF (.NOT.LLNHSITER) THEN
        ZUT9  (JROF,JLEV) = ZUT9  (JROF,JLEV)      / PGM(JROF)
        ZVT9  (JROF,JLEV) = ZVT9  (JROF,JLEV)      / PGM(JROF)
      ENDIF
      PDIVT0(JROF,JLEV) = PDIVT0(JROF,JLEV)      /(PGM(JROF)**2)
      IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
        ZDIVT9(JROF,JLEV) = ZDIVT9(JROF,JLEV)      /(PGM(JROF)**2)
      ENDIF
      PTT0L (JROF,JLEV) = PTT0L (JROF,JLEV)      / PGM(JROF)
      PTT0M (JROF,JLEV) = PTT0M (JROF,JLEV)      / PGM(JROF)
      IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
        ZTT9L (JROF,JLEV) = ZTT9L (JROF,JLEV)      / PGM(JROF)
        ZTT9M (JROF,JLEV) = ZTT9M (JROF,JLEV)      / PGM(JROF)
      ENDIF
      ! trajectory
      PUT5  (JROF,JLEV) = PUT5  (JROF,JLEV)      / PGM(JROF)
      PVT5  (JROF,JLEV) = PVT5  (JROF,JLEV)      / PGM(JROF)
      PDIVT5(JROF,JLEV) = PDIVT5(JROF,JLEV)      /(PGM(JROF)**2)
      PTT5L (JROF,JLEV) = PTT5L (JROF,JLEV)      / PGM(JROF)
      PTT5M (JROF,JLEV) = PTT5M (JROF,JLEV)      / PGM(JROF)
      IF(LUVDER) THEN
        PUT0L (JROF,JLEV) = PUT0L (JROF,JLEV)   /(PGM(JROF)**2)
        PVT0L (JROF,JLEV) = PVT0L (JROF,JLEV)   /(PGM(JROF)**2)
        IF (.NOT.LTWOTL.AND.LVSLWBC.AND..NOT.LLNHSITER) THEN
          ZUT9L(JROF,JLEV) = ZUT9L(JROF,JLEV)   /(PGM(JROF)**2)
          ZVT9L(JROF,JLEV) = ZVT9L(JROF,JLEV)   /(PGM(JROF)**2)
        ENDIF
        ! trajectory
        PUT5L (JROF,JLEV) = PUT5L (JROF,JLEV)   /(PGM(JROF)**2)
        PVT5L (JROF,JLEV) = PVT5L (JROF,JLEV)   /(PGM(JROF)**2)
      ENDIF
      IF(LVOR) THEN
        PVORT0(JROF,JLEV) = PVORT0(JROF,JLEV)   /(PGM(JROF)**2)
        IF (.NOT.LTWOTL.AND.LVSLWBC.AND..NOT.LLNHSITER) THEN
          ZVORT9(JROF,JLEV) = ZVORT9(JROF,JLEV) /(PGM(JROF)**2)
        ENDIF
        ! trajectory
        PVORT5(JROF,JLEV) = PVORT5(JROF,JLEV)   /(PGM(JROF)**2)
      ENDIF
      IF(LGRAQ) THEN
        PQT0L (JROF,JLEV) = PQT0L (JROF,JLEV)   / PGM(JROF)
        PQT0M (JROF,JLEV) = PQT0M (JROF,JLEV)   / PGM(JROF)
        ! trajectory
        PQT5L (JROF,JLEV) = PQT5L (JROF,JLEV)   / PGM(JROF)
        PQT5M (JROF,JLEV) = PQT5M (JROF,JLEV)   / PGM(JROF)
      ENDIF
      IF(LSPO3) THEN
        PO3T0L(JROF,JLEV) = PO3T0L(JROF,JLEV)   / PGM(JROF)
        PO3T0M(JROF,JLEV) = PO3T0M(JROF,JLEV)   / PGM(JROF)
        ! trajectory
        PO3T5L(JROF,JLEV) = PO3T5L(JROF,JLEV)   / PGM(JROF)
        PO3T5M(JROF,JLEV) = PO3T5M(JROF,JLEV)   / PGM(JROF)
      ENDIF
      IF(LNHDYN) THEN
        PSPD0L(JROF,JLEV) = PSPD0L(JROF,JLEV)   / PGM(JROF)
        PSVD0L(JROF,JLEV) = PSVD0L(JROF,JLEV)   / PGM(JROF)
        PSPD0M(JROF,JLEV) = PSPD0M(JROF,JLEV)   / PGM(JROF)
        PSVD0M(JROF,JLEV) = PSVD0M(JROF,JLEV)   / PGM(JROF)
        IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
          ZSPD9L(JROF,JLEV) = ZSPD9L(JROF,JLEV)   / PGM(JROF)
          ZSPD9M(JROF,JLEV) = ZSPD9M(JROF,JLEV)   / PGM(JROF)
          ZSVD9L(JROF,JLEV) = ZSVD9L(JROF,JLEV)   / PGM(JROF)
          ZSVD9M(JROF,JLEV) = ZSVD9M(JROF,JLEV)   / PGM(JROF)
        ENDIF
        ! trajectory
        PSPD5L(JROF,JLEV) = PSPD5L(JROF,JLEV)   / PGM(JROF)
        PSVD5L(JROF,JLEV) = PSVD5L(JROF,JLEV)   / PGM(JROF)
        PSPD5M(JROF,JLEV) = PSPD5M(JROF,JLEV)   / PGM(JROF)
        PSVD5M(JROF,JLEV) = PSVD5M(JROF,JLEV)   / PGM(JROF)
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
ENDIF

!*       9.7   TIME FILTER (PART 1)

! switch off time filter at T if NHS iteration is on

IF (.NOT.LLNHSITER) THEN

  CALL GPTF1(LLFULLIMP,IST,IEND,LLLSTEP,&
   &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,&
   &PSPT0M,ZDUM,ZDUM,ZDUM,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,&
   &ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,&
   &ZZSPT9L,&
   &ZZSPT9M,ZDUM,ZDUM,ZDUM,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M,&
   &PVORT0,PUT0L,PVT0L,ZVORT9,ZUT9L,ZVT9L)

ENDIF

!*       9.8   WRITE TO WORK FILES

IF(.NOT.LLLSTEP.AND..NOT.LLNHSITER) THEN

  CALL SC2WRT9(.FALSE.,ISTC,IENDC,KSTGLO,IPCT&
   &,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZZSPT9 &
   &,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M &
   &,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M &
   &,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9 &
   &,ZDUM,ZDUM,ZDUM &
   &,ZVORT9,ZUT9L,ZVT9L &
   &,ZDUM,ZDUM)

ENDIF

!*  Save the intermediate "strangers" for the corrective NHS
!   iteration, if needed (arrays will be read in section 1)

IF(LLNHSFIRST) THEN
  DO JLEV=1, NFLEVG
    DO JROF=IST,IEND
      ZGPNH(JROF,IGPN3Y+JLEV-1) = ZD3Y  (JROF,JLEV  )
      ZGPNH(JROF,IGPNRR+JLEV-1) = ZRRED0(JROF,JLEV  )
      ZGPNH(JROF,IGPNGL+JLEV-1) = ZGPHL (JROF,JLEV-1)
      ZGPNH(JROF,IGPNGM+JLEV-1) = ZGPHM (JROF,JLEV-1)
      ZGPNH(JROF,IGPNWW+JLEV-1) = ZWW0  (JROF,JLEV  )
    ENDDO
  ENDDO
  CALL SC2WRG(GPNHBUF,IPCT,KSTGLO,ISTC,IENDC,ZGPNH)
ENDIF

!*       9.9   BOUNDARY CONDITIONS MAP FACTOR SCALING

DO JROF=IST,IEND
  POROGL (JROF)=POROGL (JROF)/PGM(JROF)
  POROGM (JROF)=POROGM (JROF)/PGM(JROF)
  IF(LNHDYN) THEN
    POROGLL(JROF)=POROGLL(JROF)/PGM(JROF)**2
    POROGMM(JROF)=POROGMM(JROF)/PGM(JROF)**2
    POROGLM(JROF)=POROGLM(JROF)/PGM(JROF)**2
  ENDIF
ENDDO

!     ------------------------------------------------------------------

IF (ALLOCATED(ZGPNH)) DEALLOCATE(ZGPNH)
IF (ALLOCATED(ZGPNH5)) DEALLOCATE(ZGPNH5)

RETURN
END SUBROUTINE CPGTL
