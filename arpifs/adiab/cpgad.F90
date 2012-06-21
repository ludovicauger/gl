SUBROUTINE CPGAD(CDCONF,LDRETCFOU,&
 &KGL3,KGL4,KOFF,&
 &KNUMB,KSTGLO,KNUMBE,KSLB1,KSLB2,PB1,PB2,&
 &PRCORI,PGM,PGEMU,PGELAM,PRATATH,PRATATX,&
 &POROG,POROGL,POROGM,POROGLL,POROGMM,POROGLM,&
 &PVORT0,PDIVT0,PUT0,PVT0,PTT0,PQT0,PO3T0,PSVT0,PSPT0,&
 &PSPDT0,PSVDT0,&
 &PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L,PSVT0L,PSPT0L,&
 &PSPDT0L,PSVDT0L,&
 &PTT0M,PQT0M,PO3T0M,PSVT0M,PSPT0M,&
 &PSPDT0M,PSVDT0M,&
 &PVORT5,PDIVT5,PUT5,PVT5,PTT5,PQT5,PO3T5,PSVT5,PSPT5,&
 &PSPDT5,PSVDT5,&
 &PUT5L,PVT5L,PTT5L,PQT5L,PO3T5L,PSVT5L,PSPT5L,&
 &PSPDT5L,PSVDT5L,&
 &PTT5M,PQT5M,PO3T5M,PSVT5M,PSPT5M,&
 &PSPDT5M,PSVDT5M)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,&
            &NPROMA   ,NPROMM   ,LVOR     ,&
            &LGRAQ    ,LUVDER   ,LSPO3    ,&
            &NPROMNH  ,NPROMVC  ,NFGPNH
USE YOMCT0   , ONLY : NSTART   ,LSLAG    ,LVERCOR  ,&
            &LRUBC    ,LTWOTL  ,LNHDYN   ,LVSLWBC  ,&
            &LSPRT    ,LPC_OLD  ,LPC_NOTR
USE YOMDIMT  , ONLY : NPROMT
USE YOMIOPNH , ONLY : NG3NH95  ,LTRAJNH
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV
USE YOMDYN   , ONLY : TDT      ,SITLAF   ,SITLAH   ,&
            &SIDPHI   ,NSITER  ,NCURRENT_ITER
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,&
            &NSTTYP   ,RSTRET
USE YOMCVER  , ONLY : LVERTFE
USE YOMNMIA  , ONLY : NITNMI
USE YOMLUN   , ONLY : NULOUT
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDSLB1
USE YOMPHY   , ONLY : LOZONE
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS
USE YOMIOP   , ONLY : NG3D95   ,NG2D95   ,NG2DS5
USE YOPHLC   , ONLY : LSPHLC
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,&
            &MSLB1Q9  ,MSLB1O39 ,MSLB1SV9 ,MSLB1C9  ,MSLB1U0  ,&
            &MSLB1V0  ,MSLB1T0  ,MSLB1SP9 ,MSLB1SP0 ,MSLB1C0  ,&
            &MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,&
            &MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1QP9 ,MSLB1O3P9
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2SV1 ,MSLB2SP1 ,MSLB2U9  ,MSLB2V9  ,&
            &MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,&
            &MSLB2A9  ,MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,&
            &MSLB2SPSI,MSLB2URL ,MSLB2VRL ,MSLB2WRL ,&
            &MSLB2PD1 ,MSLB2VD1 ,MSLB2PDSI,MSLB2VDSI,MSLB2VVEL
USE TRAJ_CONST, ONLY : MVFITM5
USE TRAJECTORY, ONLY : NGP5, NTRAJ_CST, GET_TRAJ_SFC

#ifdef DOC
!**** *CPGAD* - Adjoint grid point calculations.

!     Purpose.
!     --------
!           Adjoint grid point calculations.

!**   Interface.
!     ----------
!        *CALL* *CPGAD*

!        Explicit arguments :
!        --------------------

!        Remark: KSLB2 and KSLB1 are currently not used.

!        CDCONF    : configuration of work
!        LDRETCFOU : .T. -> CPPFTTCINV is called.
!        KGL3,KGL4 : DM-local first and last latitude of computations
!                    - bounds NPROMA-packets for SM and DM calculations.
!        KOFF      : index offset between NPROMM-arrays and NGPTOT-arrays.
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        KSLB1     : third dimension (number of buffers) for PB1 (I)
!        KSLB2     : third dimension (number of buffers) for PB2 (I)
!        KNUMBE    : number of elements of arrays for which buffer write/read
!                    are performed (used in message passing version)
!        PB1       : Semi-Lagrangian buffer 1
!        PB2       : Semi-Lagrangian buffer 2
!        PRCORI    : Coriolis force
!        PGM       : Weighting factor
!        PRATATH   : RA*TAN(THETA) on real sphere
!        PRATATX   : Curvature term for LAM (for u eq.)
!        PGOMVRL   : Zonal component of 2*Omega*vec*r
!        PGOMVRM   : Meridional component of 2*Omega*vec*r
!        POROG     : Orography
!        POROGL    : Zonal component of orography derivative
!        POROGM    : Meridian component of orography derivative
!        PVORT0    : vorticity  time t
!        PDIVT0    : divergence  time t
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : humidity time t
!        PO3T0     : ozone time t
!        PQIT0     : ice time t
!        PQLT0     : Liquid Water time t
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
!        PQIT5     : ice time t
!        PQLT5     : liquid water time t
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
!        Modified : 91-11-01 F.Rabier - UV formulation
!        Modified : 92-04-10 J.N. Thepaut - IO scheme.
!        Modified : 92-06-25 D.Dent - Remove event logic
!        Modified : 92-07-08 V.Ducrocq (introduction of a new curvature
!         term and modify the call to CPDYNAD)
!        Modified : 94-05-13 E.Bazile ( Modif CALL GPRCP,AD liquid water )
!      Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables pointers)
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified (OCT 1995) by K. YESSAD: redimensioning of Z(X)NLT9 for
!                          2TL SL scheme.
!      Modified 96-01-18 by M. Janiskova: call for simplified phys.param
!      Modified 96-02-20 by L.Isaksen (Message Passing option added)
!      Modified 97-02-25 by J.F. Mahfouf (initialisation SL buffers t-dt)
!      Modified 97-08-21 by J.M. Piriou (APLPARSAD*'s arguments locks).
!      Modified 98-01-14 by E. Holm (Included ozone)
!        R. El Khatib : 97-12-23 PEVT0 ,LRUBC in GPCTY
!      Modified 99-02-22 by M. Janiskova (Reading radiation coefficients)
!      Modified 98-07-31 by K. YESSAD: cleanings.
!        - No longer third dimension to 'NLT9' arrays (removal of VESLA).
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      Modified 99-07-27 by M.Janiskova (computation of vert.velocity perturb.)
!      Modified 99-09-17 by C. Temperton: change CPDYNAD call to enable
!                           the combination Eulerian + LIMPF
!      Modified 99-10-13 by C. Temperton: adjoint of semi-Lagrangian
!      Modified 98-11-24 by M.Charron (Nonhydrostatics)
!      Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!      Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!      Modified 00-02-08 by C. Temperton: MSLB1C0 included for SL TL/AD
!         (for improved vectorization in the "update loop" in LARCINAD)
!      Modified 99-11-15 by K. YESSAD:
!       - new "zsdvbc5" in "gpcty", use "zsdvbc5" in "cpdynad", "gnhdynad"
!         and the future "lacdynad".
!       - cleaning of "cpdynad".
!      Modified 00-02-04 by C. Fischer: add dummy KNUMBE
!      Modified 00-08-15 Y.Tremolet : use module TRAJECTORY
!      Modified 2000-12  A. Untch: vertical finite element scheme
!      Modified 00-10-02 C. Fischer : call gnhsimad (moved from scan2mad)
!      Modified 01-02-07 K. Yessad and F. Bouyssel:
!       - adapt MF_PHYSTL to SL2TL + cleaning of MF_PHYSTL.
!      Modified 01-07-11 by K. YESSAD: relaxation of thin layer hyp for SL2TL.
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        Modified 03-2002  J.Vivoda  interface to SC2...9 routines
!      Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!      Modified 02-07-09 by C. Fischer and K. Yessad (as supervisor):
!               make code more modular and reorder operations (before splitting)
!         1. scalar and local initializations
!         2. allocations
!         3. gridpoint computations for the trajectory (later cpg_gp5)
!         7. final gridpoint computations - adjoint
!         6. dynamics (+ Buizza's physics) - adjoint
!         5. physics - adjoint
!         4. perturbation computations prior to MF physics - adjoint
!         8. final operations on trajectory arrays: map factor ...
!         9. deallocations
!      Modified 02-09-30 P.Smolikova : interface to SC2...9 for d4 in NH
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


CHARACTER*1 CDCONF
LOGICAL,INTENT(IN) :: LDRETCFOU

!     DUMMY INTEGER SCALARS
INTEGER_M,INTENT(IN) :: KGL3
INTEGER_M,INTENT(IN) :: KGL4
INTEGER_M,INTENT(IN) :: KOFF
INTEGER_M :: KNUMB
INTEGER_M :: KNUMBE
INTEGER_M :: KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB1
INTEGER_M,INTENT(IN) ::  KSLB2


!     Control of parametrizations
!     ---------------------------

!     Simplified phys.param.switches
!     ------------------------------

!     ECMWF physics switches
!     ----------------------
!     Surface fields and geographical constants

REAL_B :: PB1    (NPROMA,NFLDSLB1)
REAL_B :: PB2    (NPROMA,NFLDSLB2)
REAL_B :: PRCORI (NPROMA)
REAL_B :: PGEMU  (NPROMA)
REAL_B :: PGELAM (NPROMA)
REAL_B :: PGM    (NPROMA )
REAL_B :: PRATATH(NPROMA )
REAL_B :: PRATATX(NPROMA)
REAL_B :: PGOMVRL(NPROMA)
REAL_B :: PGOMVRM(NPROMA)
REAL_B :: POROG  (NPROMA )
REAL_B :: POROGL (NPROMA )
REAL_B :: POROGM (NPROMA )
REAL_B :: POROGLL(NPROMA )
REAL_B :: POROGMM(NPROMA )
REAL_B :: POROGLM(NPROMA )
REAL_B :: PVORT0(NPROMA,NFLEVG)
REAL_B :: PDIVT0(NPROMA,NFLEVG)
REAL_B :: PUT0(NPROMA,NFLEVG)
REAL_B :: PVT0(NPROMA,NFLEVG)
REAL_B :: PTT0(NPROMA,NFLEVG)
REAL_B :: PQT0(NPROMA,NFLEVG)
REAL_B :: PO3T0(NPROMA,NFLEVG)
REAL_B :: PQIT0(NPROMA,NFLEVG)
REAL_B :: PQLT0(NPROMA,NFLEVG)
REAL_B :: PSVT0(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0(NPROMA)
REAL_B :: PSPDT0(NPROMA,NFLEVG)
REAL_B :: PSVDT0(NPROMA,NFLEVG)
REAL_B :: PUT0L(NPROMA,NFLEVG)
REAL_B :: PVT0L(NPROMA,NFLEVG)
REAL_B :: PTT0L(NPROMA,NFLEVG)
REAL_B :: PQT0L(NPROMA,NFLEVG)
REAL_B :: PO3T0L(NPROMA,NFLEVG)
REAL_B :: PSVT0L(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0L(NPROMA)
REAL_B :: PSPDT0L(NPROMA,NFLEVG)
REAL_B :: PSVDT0L(NPROMA,NFLEVG)
REAL_B :: PTT0M(NPROMA,NFLEVG)
REAL_B :: PQT0M(NPROMA,NFLEVG)
REAL_B :: PO3T0M(NPROMA,NFLEVG)
REAL_B :: PSVT0M(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0M(NPROMA)
REAL_B :: PSPDT0M(NPROMA,NFLEVG)
REAL_B :: PSVDT0M(NPROMA,NFLEVG)
REAL_B :: PVORT5(NPROMA,NFLEVG)
REAL_B :: PDIVT5(NPROMA,NFLEVG)
REAL_B :: PUT5(NPROMA,NFLEVG)
REAL_B :: PVT5(NPROMA,NFLEVG)
REAL_B :: PTT5(NPROMA,NFLEVG)
REAL_B :: PQT5(NPROMA,NFLEVG)
REAL_B :: PO3T5(NPROMA,NFLEVG)
REAL_B :: PQIT5(NPROMA,NFLEVG)
REAL_B :: PQLT5(NPROMA,NFLEVG)
REAL_B :: PSVT5(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT5(NPROMA)
REAL_B :: PSPDT5(NPROMA,NFLEVG)
REAL_B :: PSVDT5(NPROMA,NFLEVG)
REAL_B :: PUT5L(NPROMA,NFLEVG)
REAL_B :: PVT5L(NPROMA,NFLEVG)
REAL_B :: PTT5L(NPROMA,NFLEVG)
REAL_B :: PQT5L(NPROMA,NFLEVG)
REAL_B :: PO3T5L(NPROMA,NFLEVG)
REAL_B :: PSVT5L(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT5L(NPROMA)
REAL_B :: PSPDT5L(NPROMA,NFLEVG)
REAL_B :: PSVDT5L(NPROMA,NFLEVG)
REAL_B :: PTT5M(NPROMA,NFLEVG)
REAL_B :: PQT5M(NPROMA,NFLEVG)
REAL_B :: PO3T5M(NPROMA,NFLEVG)
REAL_B :: PSVT5M(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT5M(NPROMA)
REAL_B :: PSPDT5M(NPROMA,NFLEVG)
REAL_B :: PSVDT5M(NPROMA,NFLEVG)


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
REAL_B :: ZSPDT9   (NPROMA,NFLEVG)
REAL_B :: ZSVDT9   (NPROMA,NFLEVG)
REAL_B :: ZSPDT9L  (NPROMA,NFLEVG)
REAL_B :: ZSVDT9L  (NPROMA,NFLEVG)
REAL_B :: ZSPDT9M  (NPROMA,NFLEVG)
REAL_B :: ZSVDT9M  (NPROMA,NFLEVG)
REAL_B :: ZEDOTT9 (NPROMA,NFLEVG)
REAL_B :: ZUNLT9  (NPROMA,NFLEVG)
REAL_B :: ZVNLT9  (NPROMA,NFLEVG)
REAL_B :: ZTNLT9  (NPROMA,NFLEVG)
REAL_B :: ZSPNLT9 (NPROMA,NFLEVG)

REAL_B :: ZDIVT95 (NPROMA,NFLEVG)
REAL_B :: ZVORT95 (NPROMA,NFLEVG)
REAL_B :: ZUT95L  (NPROMA,NFLEVG)
REAL_B :: ZVT95L  (NPROMA,NFLEVG)

!     === COMPUTED BY GPPRE AND GPPREAD ===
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

!     ==== COMPUTED BY GPXYB AND GPXYBAD ===
! ZDELP0 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP0: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR0 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH0 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR0 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE0 : (NPROMA,  NFLEVG  )   ; INVERSE OF HALF LEVEL PRESSURE
! ZRPREF0: (NPROMA,  NFLEVG  )   ; INVERSE OF FULL LEVEL PRESSURE
! ZRPP0  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

REAL_B :: ZDELP0(NPROMA,0:NFLEVG+1),ZRDELP0(NPROMA,NFLEVG)
REAL_B :: ZLNPR0(NPROMA,  NFLEVG  ),ZALPH0 (NPROMA,NFLEVG)
REAL_B :: ZRTGR0(NPROMA,  NFLEVG  )
REAL_B :: ZRPRE0(NPROMA,  NFLEVG  ),ZRPP0(NPROMA,NFLEVG)
REAL_B :: ZRPREF0(NPROMA, NFLEVG  )
! ZDELP5 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP5: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR5 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH5 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR5 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE5 : (NPROMA,  NFLEVG  )   ; INVERSE OF HALF LEVEL PRESSURE
! ZRPREF5: (NPROMA,  NFLEVG  )   ; INVERSE OF FULL LEVEL PRESSURE
! ZRPP5  : (NPROMA,  NFLEVG  )   ; INVERSE OF P(j)*P(j-1)

REAL_B :: ZDELP5(NPROMA,0:NFLEVG+1),ZRDELP5(NPROMA,NFLEVG)
REAL_B :: ZLNPR5(NPROMA,  NFLEVG  ),ZALPH5 (NPROMA,NFLEVG)
REAL_B :: ZRTGR5(NPROMA,  NFLEVG  )
REAL_B :: ZRPRE5(NPROMA,  NFLEVG  ),ZRPP5  (NPROMA,NFLEVG)
REAL_B :: ZRPREF5(NPROMA, NFLEVG  )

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
REAL_B :: ZSPDT95(NPROMNH,  NFLEVG) ,ZSVDT95 (NPROMNH,  NFLEVG)
REAL_B :: ZRTR5 (NPROMNH,  NFLEVG) ,ZWW5   (NPROMNH,  NFLEVG)
REAL_B :: ZLHU5 (NPROMNH,0:NFLEVG) ,ZLHV5 (NPROMNH,0:NFLEVG)
REAL_B :: ZLHU95(NPROMNH,0:NFLEVG) ,ZLHV95(NPROMNH,0:NFLEVG)
REAL_B :: ZGPHL5(NPROMNH,0:NFLEVG) ,ZGPHM5(NPROMNH,0:NFLEVG)
REAL_B :: ZGRAWL5(NPROMNH,0:NFLEVG),ZGRAWM5(NPROMNH,0:NFLEVG)

! A rajouter: les termes en "5" (a voir)

!     ==== COMPUTED BY GPRCP AND GPRCPAD ===
! ZR0    : (NPROMA,NFLEVG)       ; R
! ZCP0   : (NPROMA,NFLEVG)       ; CP
! ZKAP0  : (NPROMA,NFLEVG)       ; R/CP

REAL_B :: ZR0(NPROMA,NFLEVG),ZCP0(NPROMA,NFLEVG),ZKAP0(NPROMA,NFLEVG)

! ZR5    : (NPROMA,NFLEVG)       ; R
! ZCP5   : (NPROMA,NFLEVG)       ; CP
! ZKAP5  : (NPROMA,NFLEVG)       ; R/CP

REAL_B :: ZR5(NPROMA,NFLEVG),ZCP5(NPROMA,NFLEVG),ZKAP5(NPROMA,NFLEVG)

REAL_B :: ZR95(NPROMM,NFLEVG),ZCP95(NPROMM,NFLEVG)
REAL_B :: ZKAP95(NPROMM,NFLEVG)

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP
! ZKAP9  : (NPROMA,NFLEVG)       ; R/CP

REAL_B :: ZR9(NPROMA,NFLEVG),ZCP9(NPROMA,NFLEVG),ZKAP9(NPROMA,NFLEVG)


!     ==== COMPUTED BY GPGRPAD ===

! ZSGRTL  :  (NPROMA,  NFLEVG  ) ; terme de force de pression
! ZSGRTM  :  (NPROMA,  NFLEVG  )

REAL_B :: ZSGRTL(NPROMA,  NFLEVG  ), ZSGRTM(NPROMA,  NFLEVG)
REAL_B :: ZSGRT5L(NPROMA,  NFLEVG  ), ZSGRT5M(NPROMA,  NFLEVG)

!     ==== COMPUTED BY GPGEO AND GPGEOAD ===
! ZPHI0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF0 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL_B :: ZPHI0(NPROMA,0:NFLEVG),ZPHIF0(NPROMA,NFLEVG)

! ZPHI9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL_B :: ZPHI9(NPROMA,0:NFLEVG),ZPHIF9(NPROMA,NFLEVG)

! ZPHI5  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF5 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL_B :: ZPHI5(NPROMA,0:NFLEVG),ZPHIF5(NPROMA,NFLEVG)
REAL_B :: ZPHI95(NPROMM,0:NFLEVG),ZPHIF95(NPROMM,NFLEVG)

!     ==== COMPUTED BY GPCTY AND GPCTYAD ===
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

!     ==== COMPUTED BY CPGAD ===
! ZKENE0 : (NPROMA,NFLEVG)      ; Kinetic energy by unit of mass time 0
! ZPRE0L  : (NPROMA)            ; E-O derivative of Ps ,time 0
! ZPRE0M  : (NPROMA)            ; N-S derivative of Ps ,time 0

REAL_B :: ZKENE0(NPROMA,NFLEVG)
REAL_B :: ZPRE0L(NPROMA),ZPRE0M(NPROMA)
REAL_B :: ZPRE5L(NPROMA),ZPRE5M(NPROMA)
REAL_B :: ZQIT9(NPROMM,NFLEVG),ZQLT9(NPROMM,NFLEVG)
REAL_B :: ZQIT95(NPROMM,NFLEVG),ZQLT95(NPROMM,NFLEVG)

REAL_B :: ZDUM(NPROMA,NFLEVG)
REAL_B :: ZDUMSPT(NPROMA)
REAL_B :: ZGP5(NPROMA,NGP5),ZGP5CST(NPROMA,NTRAJ_CST)

!     ==== FIELDS FOR SIMPL.PHYS.PARAM. ====

REAL_B :: ZUT95(NPROMT,NFLEVG),ZVT95(NPROMT,NFLEVG),&
     &ZTT95(NPROMT,NFLEVG),ZQT95(NPROMT,NFLEVG)
REAL_B :: ZPSPT95(NPROMT)

REAL_B :: ZQS (NPROMM),ZTS (NPROMM),ZSNS (NPROMM)
REAL_B :: ZQS1(NPROMM),ZTS1(NPROMM),ZSNS1(NPROMM)

!     GEOGRAPHICAL DERIVATIVES OF OROGRAPHY:
REAL_B :: ZOROGL (NPROMA )
REAL_B :: ZOROGM (NPROMA )
REAL_B :: ZOROGLL(NPROMA )
REAL_B :: ZOROGMM(NPROMA )
REAL_B :: ZOROGLM(NPROMA )

!     NON-HYDROSTATIC INTERMEDIATE STORAGE FOR CORRECTOR STEP

REAL_B ,ALLOCATABLE :: ZGPNH(:,:)
REAL_B ,ALLOCATABLE :: ZGPNH5(:,:)
REAL_B ,ALLOCATABLE :: ZGPUT5(:,:)
REAL_B ,ALLOCATABLE :: ZGPVT5(:,:)
REAL_B ,ALLOCATABLE :: ZGPTT5(:,:)
REAL_B ,ALLOCATABLE :: ZGPSVDT5(:,:)
REAL_B ,ALLOCATABLE :: ZGPVORT5(:,:)
REAL_B ,ALLOCATABLE :: ZGPDIVT5(:,:)
REAL_B ,ALLOCATABLE :: ZGPUT5L(:,:)
REAL_B ,ALLOCATABLE :: ZGPVT5L(:,:)
REAL_B ,ALLOCATABLE :: ZGPSPT5(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, IFIELDS, &
             &IOZONE, IPCT, IPROMVC, IST, ISTC, JLEV, &
             &JROF, KSTEP, INHFIELDS, &
             &ILVVEL, &
             &IGPN3Y, IGPNGL, IGPNGM, IGPNH, IGPNRR, IGPNWW, &
             &IGPN3Y5, IGPNGL5, IGPNGM5, IGPNH5, IGPNRR5, IGPNWW5, &
             &IITFIELDS, IBLK

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLADNMI, LLFSTEP, LLLSTEP, LLRSTEP, LLFULLIMP
LOGICAL :: LLVERCOR, LLNHSITER, LLNHSFIRST, LLNOTR
LOGICAL :: LLRDVCASRS9F
LOGICAL :: LLWRVCASRS9F

!     LOCAL REAL SCALARS
REAL_B :: ZDT, ZDTPHY, ZLS, ZTE
! * useless dummy arguments if "lvercor=.f.":
REAL_B :: ZVCRSSA5F,ZVCRSSA5H,ZVCASRS5F,ZVCASRS5H,ZVCRSSA5FL,ZVCRSSA5FM
REAL_B :: ZVCASRS9F_USELESS


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1.    Local scalar initializations.
!              -----------------------------

!*       1.1    Local control switches and array init.
!               --------------------------------------

! --- Relaxation of thin layer hypothesis not yet coded ----------------------
LLVERCOR=.FALSE.
IPROMVC=1
! ----------------------------------------------------------------------------

IPCT=1
IF(NSTEP > NSTART-NITNMI) THEN
  LLFSTEP=.FALSE.
ELSE
  LLFSTEP=.TRUE.
ENDIF
IF(NSTEP > 0) THEN
  LLRSTEP=.FALSE.
ELSE
  LLRSTEP=.TRUE.
ENDIF
IF(NSTEP < NSTOP2-1) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF
IF(CDCONF == 'F') THEN
  LLLSTEP=.TRUE.
ENDIF

LLFULLIMP=.FALSE.

! PC routines without trajectories reiteration
LLNOTR = (LNHDYN.AND.LPC_OLD).OR.LPC_NOTR
! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LLNOTR.AND.(.NOT.LLFULLIMP).AND.NSITER > 0.AND.NCURRENT_ITER == 0
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(NCURRENT_ITER >= 1).AND.(.NOT.LLFULLIMP).AND.&
 &LLNOTR.AND.(CDCONF == 'S')

! Adiabatic NNMI iteration
LLADNMI= CDCONF == 'E' .OR. CDCONF == 'F'

IST =1
IEND=KNUMB
ISTC =1
IENDC=KNUMBE

ZDUM(:,:)=_ZERO_
ZDUMSPT(:)=_ZERO_

!*       1.2    Non-hydrostatic array indexes (perturb.)
!               --------------------------------------

IF (LNHDYN) THEN

  IGPNH= 1
  IGPN3Y = IGPNH
  IGPNRR = IGPN3Y+NFLEVG
  IGPNGL = IGPNRR+NFLEVG
  IGPNGM = IGPNGL+NFLEVG
  IGPNWW = IGPNGM+NFLEVG

  IGPNH5= 1
  IGPN3Y5 = IGPNH5
  IGPNRR5 = IGPN3Y5+NFLEVG
  IGPNGL5 = IGPNRR5+NFLEVG
  IGPNGM5 = IGPNGL5+NFLEVG
  IGPNWW5 = IGPNGM5+NFLEVG

ENDIF

!*       1.3    Time dimension.
!               --------------------------------------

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

!     ------------------------------------------------------------------

!*       2.    Allocations.
!              -------------

!*       2.1    Non-hydrostatic array allocation (iteration)
!               --------------------------------------

IF (LNHDYN) THEN
  IF (.NOT.ALLOCATED(ZGPNH)) ALLOCATE(ZGPNH(NPROMA,NFGPNH))
  IF (.NOT.ALLOCATED(ZGPNH5)) ALLOCATE(ZGPNH5(NPROMA,NFGPNH))
ENDIF

!*       2.2    Allocation of local NHS arrays (iteration)
!               --------------------------------------

IF (LLNHSITER.AND.LTRAJNH) THEN

  IF (.NOT.ALLOCATED(ZGPUT5)) ALLOCATE(ZGPUT5(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZGPVT5)) ALLOCATE(ZGPVT5(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZGPTT5)) ALLOCATE(ZGPTT5(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZGPSVDT5)) ALLOCATE(ZGPSVDT5(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZGPVORT5)) ALLOCATE(ZGPVORT5(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZGPDIVT5)) ALLOCATE(ZGPDIVT5(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZGPUT5L)) ALLOCATE(ZGPUT5L(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZGPVT5L)) ALLOCATE(ZGPVT5L(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZGPSPT5)) ALLOCATE(ZGPSPT5(NPROMA))

!*       3.99    NHS iteration: local save
!               --------------------------------------
! this preliminary copy is done to avoid overwriting of the input P.T5 .
! the P.T5 should be kept when exiting cpgad at corrector step
! (needed since P.T5 are given through a global module array by scan2mad) .
!cf

  ZGPUT5=PUT5
  ZGPVT5=PVT5
  ZGPTT5=PTT5
  ZGPSVDT5=PSVDT5
  ZGPVORT5=PVORT5
  ZGPDIVT5=PDIVT5
  ZGPUT5L=PUT5L
  ZGPVT5L=PVT5L
  ZGPSPT5=PSPT5

ENDIF

!     ------------------------------------------------------------------

!*       3.    Gridpoint computations for the trajectory
!              -----------------------------------------

!*       3.0    Geographical derivatives of orography
!               --------------------------------------

DO JROF=IST,IEND
  ZOROGL (JROF)=POROGL (JROF)*PGM(JROF)
  ZOROGM (JROF)=POROGM (JROF)*PGM(JROF)
  IF(LNHDYN) THEN
    ZOROGLL(JROF)=POROGLL(JROF)*PGM(JROF)**2
    ZOROGMM(JROF)=POROGMM(JROF)*PGM(JROF)**2
    ZOROGLM(JROF)=POROGLM(JROF)*PGM(JROF)**2
  ENDIF
ENDDO

!*       3.1    Initialization of NHS traj array (iteration)
!               --------------------------------------

IF (LNHDYN)  ZGPNH5=_ONE_

!*       3.1.5    NHS iteration: corrective step: read trajectory
!               --------------------------------------

IF (LLNHSITER.AND.LTRAJNH) THEN

  IITFIELDS=13*NFLEVG+1
  CALL RDITTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IITFIELDS,&
   &PUT5,PVT5,PTT5,PSVDT5,ZGPNH5(1,IGPN3Y5),ZGPNH5(1,IGPNRR5),&
   &ZGPNH5(1,IGPNGL5),ZGPNH5(1,IGPNGM5),ZGPNH5(1,IGPNWW5),&
   &PVORT5,PDIVT5,PUT5L,PVT5L,PSPT5)

ENDIF

!*       3.2    Read stored model trajectory at t-dt
!               --------------------------------------

! switch off most of T-DT in case where we are in the NHS iteration

IF (.NOT.LLNHSITER) THEN

! simplified physics

  IF (LTRAJPS .AND. .NOT. LLADNMI) THEN
    IFIELDS=NG3D95*NFLEVG+NG2D95
    CALL RDPHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
     &ZUT95,ZVT95,ZTT95,ZQT95,ZPSPT95)
    CALL RDPHTRSF(NSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,ZQS,ZTS,ZSNS)
    KSTEP=NSTEP+1
    CALL RDPHTRSF(KSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,ZQS1,ZTS1,ZSNS1)

  ENDIF

! NHS predictive step

  IF (LNHDYN.AND.LTRAJNH) THEN
    INHFIELDS=NG3NH95*NFLEVG+1
    CALL RDNHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,INHFIELDS,&
     &ZSPDT95,ZSVDT95,ZVORT95,ZDIVT95,ZUT95L,ZVT95L,&
     &ZUT95,ZVT95,ZTT95,ZPSPT95)
  ENDIF

ENDIF

!*       3.3    Get surface variables from incore traj
!               --------------------------------------

IBLK=(KSTGLO-1)/NPROMA+1
IF (.NOT.LLNHSITER.AND.(LSIMPH.OR.LSPHLC)) THEN
  CALL GSTATS(15,0)
  CALL GET_TRAJ_SFC(ZGP5,ZGP5CST,NSTEP,IBLK,IST,IEND)
  CALL GSTATS(15,1)
ENDIF

!*       3.4    Map factor
!               --------------------------------------

IF(.NOT.(RSTRET == _ONE_.AND.NSTTYP == 1)) THEN

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   &LLNHSITER,IST,IEND,0,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   &PUT5,PVT5,PDIVT5,PTT5L,PTT5M,PSPDT5L,PSPDT5M,PSVDT5L,PSVDT5M,&
   &ZDUM,ZDUM,&
   &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
   &PUT5L,PVT5L,PVORT5,PQT5L,PQT5M,PO3T5L,PO3T5M,ZDUM,ZDUM,&
   &ZDUM,ZDUM,PSVT5L,PSVT5M,&
   &ZDUM,ZDUM,ZDUM,&
   ! --- INPUT-TEST ----------------------------------------------------
   &'GPMPFC')

ENDIF

!*       3.5    surface pressure variable and surface variables.
!               --------------------------------------

CALL GPSPV(CDCONF,LLFULLIMP,LLNHSITER,LLADNMI,.TRUE.,IST,IEND,PGM &
 &,PSPT5  ,PSPT5L,PSPT5M ,ZPSPT95,ZDUMSPT,ZDUMSPT &
 &,ZDUMSPT,ZPRE5 ,ZDUMSPT,ZPRE5L ,ZDUMSPT,ZPRE5M &
 &,ZDUMSPT,ZPRE95,ZDUMSPT,ZDUMSPT,ZDUMSPT,ZDUMSPT,'GPSPV')

! Initialize auxillary variables
! ------------------------------

!*       3.6    Compute pressure
!               --------------------------------------

CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE5)
IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
 &(LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN
  CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE95)
ENDIF

!*       3.7    Compute auxillary arrays related to the vertical
!               --------------------------------------

CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
          &,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5 &
          &,ZRPRE5,ZRPP5 &
          &)

!*       3.8    Compute pressure at full levels
!               --------------------------------------

CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPRE5,ZPRE5F)

!*       3.9    Case of finite elements
!               --------------------------------------

IF(LVERTFE) THEN
  DO JLEV = 1, NFLEVG
    DO JROF = IST,IEND
      ZRPREF5(JROF,JLEV)=_ONE_/ZPRE5F(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!*       3.10/3.11    t-dt auxillary arrays
!               --------------------------------------

IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
 &(LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN
  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
   &,ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZALPH95 &
   &,ZRTGR95,ZRPRE95,ZRPP95)
  CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH95,ZPRE95,ZPRE95F)
ENDIF

IF (.NOT.LLNHSITER) THEN

!*       3.12   Compute R, Cp and Kappa
!               --------------------------------------

  CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PQT5,PQIT5,PQLT5,ZCP5,ZR5,ZKAP5)
  IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
    CALL GPRCP(NPROMA,IST,IEND,NFLEVG,ZQT95,ZQIT95,ZQLT95,ZCP95,ZR95,ZKAP95)
  ENDIF

!*       3.13   Compute reduced NHS "R"
!               --------------------------------------

  IF(LNHDYN) THEN
    DO JLEV = 1, NFLEVG
      DO JROF = IST,IEND
        ZRRED5(JROF,JLEV) = ZR5(JROF,JLEV)/(_ONE_+PSPDT5(JROF,JLEV)*&
         &SITLAF(JLEV)/ZPRE5F(JROF,JLEV))
        IF(.NOT.LTWOTL.AND.LSIMPH) THEN
          ZRRED95(JROF,JLEV) = ZR95(JROF,JLEV)/(_ONE_+ZSPDT95(JROF,JLEV)&
           &*SITLAF(JLEV)/ZPRE95F(JROF,JLEV))
        ENDIF
        ZRTR5(JROF,JLEV)  = ZRRED5(JROF,JLEV)*PTT5(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

!*       3.14   Solve continuity equation
!               --------------------------------------

  CALL GPCTY(LLVERCOR,NPROMA,IPROMVC,IST,IEND,NFLEVG,VDELB,VBH &
          &,PUT5  ,PVT5  ,PDIVT5,ZEVT0,LRUBC &
          &,ZDELP5(1,1)  ,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,ZPRE5L,ZPRE5M &
          &,ZVCRSSA5F,ZVCRSSA5H,ZVCASRS5F,ZVCASRS5H,ZVCRSSA5FL,ZVCRSSA5FM &
          &,ZEVEL5,ZVVEL5,ZSDIV5,ZSDVBC5,ZDIVP5,ZRPREF5 &
          &,'GPCTY')

!*       3.15   Computations of RT and its derivatives
!               --------------------------------------

  CALL GPRT (LSPRT,NPROMA,IST,IEND,NFLEVG,RD,RV,&
   &ZR5,PTT5,PTT5L,PTT5M,PQT5L,PQT5M,ZRT5,ZRT5L,ZRT5M,'GPRT')

!*       3.16/3.17   Integrate Hydrostatics
!               --------------------------------------

  DO JROF=IST,IEND
    ZPHI5(JROF,NFLEVG)=POROG(JROF)
    IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
      ZPHI95(JROF,NFLEVG)=POROG(JROF)
    ENDIF
  ENDDO

  IF(LNHDYN) THEN
    CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI5,ZPHIF5,PTT5,ZRRED5,ZLNPR5,ZALPH5)
    IF(.NOT.LTWOTL.AND.LSIMPH) THEN
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG &
       &,ZPHI95,ZPHIF95,ZTT95,ZRRED95,ZLNPR95,ZALPH95)
    ENDIF
  ELSE
    CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI5,ZPHIF5,PTT5,ZR5,ZLNPR5,ZALPH5)
    IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG &
       &,ZPHI95,ZPHIF95,ZTT95,ZR95,ZLNPR95,ZALPH95)
    ENDIF
  ENDIF

! end of test on llnhsiter

ENDIF

!*       3.18/3.19   Compute half-level winds for non-hydrostatic
!               --------------------------------------

IF(LNHDYN) THEN
  IF (.NOT.LLNHSITER) THEN
    CALL GPHLWI(NPROMA,IST,IEND,ZLNPR5,ZALPH5,ZWW5,'GPHLWI')
    CALL GPHLUV(NPROMA,IST,IEND,PUT5,PVT5,ZLHU5,ZLHV5,ZWW5 &
     &,ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM &
     &,PVORT5,PDIVT5,PUT5L,PVT5L &
     &,ZALPH5,PTT5,ZRRED5,'GPHLUV')
    IF (.NOT.LTWOTL) THEN
      CALL GPHLUV(NPROMA,IST,IEND,ZUT95,ZVT95,ZLHU95,ZLHV95,ZWW5 &
       &,ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM &
       &,ZVORT95,ZDIVT95,ZUT95L,ZVT95L &
       &,ZALPH95,ZTT95,ZRRED95,'GPHLUV')
    ENDIF

  ELSE
    CALL GPHLUV(NPROMA,IST,IEND,PUT5,PVT5,ZLHU5,ZLHV5,ZGPNH5(1,IGPNWW5) &
     &,ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM &
     &,PVORT5,PDIVT5,PUT5L,PVT5L &
     &,ZALPH5,PTT5,ZGPNH5(1,IGPNRR5),'GPHLUV')
  ENDIF
ENDIF

!*       3.20   Computation of the pressure force
!               --------------------------------------

IF (.NOT.LLNHSITER) THEN

  IF(LNHDYN) THEN

    CALL GNHGRP(NPROMA ,IST    ,IEND   ,NFLEVG  ,VC ,VBH &
     &,ZRTR5  ,ZRT5L  ,ZRT5M  ,ZPRE5L ,ZPRE5M &
     &,ZRPP5  ,ZLNPR5 ,ZALPH5 ,ZPRE5  ,ZOROGL ,ZOROGM &
     &,ZPRE5F ,ZOROGLL,ZOROGMM,ZOROGLM &
     &,PSPDT5L ,PSPDT5M &
     &,PVORT5 ,PDIVT5 ,PSVDT5  ,PSVDT5L ,PSVDT5M &
     &,ZDUM   ,ZDUM   ,ZDUM &
     &,PUT5   ,PUT5L  ,PVT5   ,PVT5L  ,PSPDT5 &
     &,ZRDELP5,PTT5   ,PTT5L  ,PTT5M  ,ZRTGR5 &
     &,SITLAF ,SIDPHI ,SITLAH &
     &,ZDUM   ,ZDUM   ,ZGPHL5 ,ZGPHM5 ,ZGRAWL5,ZGRAWM5 &
     &,'GNHGRP')

  ELSE

    IF (LVERCOR) CALL ABOR1('CPGTL: LVERCOR NOT YET CODED !')
    CALL GPGRP(.FALSE.,.FALSE. &
     &,NPROMA,NPROMVC,IST,IEND,NFLEVG,VC,VBH &
     &,ZRT5  ,ZRT5L ,ZRT5M ,ZPRE5L,ZPRE5M &
     &,ZRPRE5,ZRPP5,ZLNPR5,ZDUM,ZDUM,ZALPH5,ZDUM,ZDUM &
     &,ZOROGL,ZOROGM &
     &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
     &,ZSGRT5L,ZSGRT5M,ZRPREF5 &
     &,'GPGRP')
  ENDIF

! end of test on llnhsiter

ENDIF

!     ------------------------------------------------------------------

!*       7.    Final part of vector gridpoint operations.
!              ------------------------------------------

!*       7.9    Initialization of NHS pert array (iteration)
!               --------------------------------------

IF (LNHDYN)  ZGPNH=_ZERO_

!*       7.8    Read NHS array from buffer
!               --------------------------------------

IF (LNHDYN) THEN
  IF (NCURRENT_ITER < NSITER) THEN
    CALL SC2RDG(GPNHBUF,IPCT,KSTGLO,ISTC,IENDC,ZGPNH)
  ENDIF
ENDIF

!*       7.7    Adjoint for setting the strangers in NHS
!               --------------------------------------

ZD3Y   = _ZERO_
ZRRED0 = _ZERO_
ZGPHL  = _ZERO_
ZGPHM  = _ZERO_
ZWW0   = _ZERO_

IF(LLNHSFIRST) THEN
  DO JLEV=NFLEVG,1,-1
    DO JROF=IEND,IST,-1
      ZD3Y  (JROF,JLEV  )=ZD3Y  (JROF,JLEV  )+ZGPNH(JROF,IGPN3Y+JLEV-1)
      ZGPNH(JROF,IGPN3Y+JLEV-1)=_ZERO_
      ZRRED0(JROF,JLEV  )=ZRRED0(JROF,JLEV  )+ZGPNH(JROF,IGPNRR+JLEV-1)
      ZGPNH(JROF,IGPNRR+JLEV-1)=_ZERO_
      ZGPHL (JROF,JLEV-1)=ZGPHL (JROF,JLEV-1)+ZGPNH(JROF,IGPNGL+JLEV-1)
      ZGPNH(JROF,IGPNGL+JLEV-1)=_ZERO_
      ZGPHM (JROF,JLEV-1)=ZGPHM (JROF,JLEV-1)+ZGPNH(JROF,IGPNGM+JLEV-1)
      ZGPNH(JROF,IGPNGM+JLEV-1)=_ZERO_
      ZWW0  (JROF,JLEV  )=ZWW0  (JROF,JLEV  )+ZGPNH(JROF,IGPNWW+JLEV-1)
      ZGPNH(JROF,IGPNWW+JLEV-1)=_ZERO_
    ENDDO
  ENDDO
ENDIF

! switch off most of T-DT in case where we are in the NHS iteration

IF (.NOT.LLNHSITER) THEN

!*       7.6    Read or Set initial t-dt increments/write to work files
!               --------------------------------------

  IF(.NOT.LLLSTEP) THEN
    LLRDVCASRS9F=.FALSE.
    CALL SC2RDT9(.FALSE.,LLRDVCASRS9F,ISTC,IENDC,KSTGLO &
     &,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZZSPT9 &
     &,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M &
     &,ZSPDT9,ZSVDT9,ZDUM,ZSPDT9L,ZSVDT9L,ZSPDT9M,ZSVDT9M &
     &,ZEDOTT9,ZVCASRS9F_USELESS,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9 &
     &,ZDUM,ZDUM,ZDUM &
     &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
     &,ZVORT9,ZUT9L,ZVT9L,ZDUM &
     &,'SC2RDT9')
  ELSE
    ZDIVT9(:,:)=_ZERO_
    ZUT9(:,:)=_ZERO_
    ZVT9(:,:)=_ZERO_
    ZTT9(:,:)=_ZERO_
    ZQT9(:,:)=_ZERO_
    ZO3T9(:,:)=_ZERO_
    ZZSPT9(:)=_ZERO_
    ZTT9L(:,:)=_ZERO_
    ZTT9M(:,:)=_ZERO_
    ZZSPT9L(:)=_ZERO_
    ZZSPT9M(:)=_ZERO_
    ZEDOTT9(:,:)=_ZERO_
    ZUNLT9(:,:)=_ZERO_
    ZVNLT9(:,:)=_ZERO_
    ZTNLT9(:,:)=_ZERO_
    ZSPNLT9(:,:)=_ZERO_
  ENDIF

!*       7.5    part 1 of time filter
!               --------------------------------------

  IF (LTWOTL) THEN
    PUT0(IST:IEND,:)=PUT0(IST:IEND,:)+ZUT9(IST:IEND,:)
    PVT0(IST:IEND,:)=PVT0(IST:IEND,:)+ZVT9(IST:IEND,:)
    ZUT9(IST:IEND,:)=_ZERO_
    ZVT9(IST:IEND,:)=_ZERO_
  ELSE
    CALL GPTF1AD(IST,IEND,LLLSTEP,&
     &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,&
     &PSPT0M,ZDUM,ZDUM,ZDUM,PSPDT0,PSVDT0,PSPDT0L,PSVDT0L,PSPDT0M,PSVDT0M,&
     &ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,&
     &ZZSPT9L,&
     &ZZSPT9M,ZDUM,ZDUM,ZDUM,ZSPDT9,ZSVDT9,ZSPDT9L,ZSVDT9L,ZSPDT9M,ZSVDT9M,&
     &PVORT0,PUT0L,PVT0L,ZVORT9,ZUT9L,ZVT9L)
  ENDIF

! end of test on llnhsiter

ENDIF

!*       7.4    Set local sensitivities to zero for the start
!               --------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    ZRT0  (JROF,JLEV)=_ZERO_
    ZRT0L (JROF,JLEV)=_ZERO_
    ZRT0M (JROF,JLEV)=_ZERO_
    ZPRE0F(JROF,JLEV)=_ZERO_
    ZRDELP0(JROF,JLEV)=_ZERO_
    ZLNPR0(JROF,JLEV)=_ZERO_
    ZALPH0(JROF,JLEV)=_ZERO_
    ZRTGR0(JROF,JLEV)=_ZERO_
    ZRPRE0(JROF,JLEV)=_ZERO_
    ZRPREF0(JROF,JLEV)=_ZERO_
    ZRPP0 (JROF,JLEV)=_ZERO_
    ZR0(JROF,JLEV)=_ZERO_
    ZCP0(JROF,JLEV)=_ZERO_
    ZKAP0(JROF,JLEV)=_ZERO_
    ZPHIF0(JROF,JLEV)=_ZERO_
    ZVVEL0(JROF,JLEV)=_ZERO_
    ZDIVP0(JROF,JLEV)=_ZERO_
    ZKENE0(JROF,JLEV)=_ZERO_
    ZPRE9F(JROF,JLEV)=_ZERO_
    ZRDELP9(JROF,JLEV)=_ZERO_
    ZLNPR9(JROF,JLEV)=_ZERO_
    ZALPH9(JROF,JLEV)=_ZERO_
    ZRTGR9(JROF,JLEV)=_ZERO_
    ZRPRE9(JROF,JLEV)=_ZERO_
    ZRPP9 (JROF,JLEV)=_ZERO_
    ZR9(JROF,JLEV)=_ZERO_
    ZCP9(JROF,JLEV)=_ZERO_
    ZKAP9(JROF,JLEV)=_ZERO_
    ZSGRTL(JROF,JLEV)=_ZERO_
    ZSGRTM(JROF,JLEV)=_ZERO_
    ZPHIF9(JROF,JLEV)=_ZERO_
    ZVORT9(JROF,JLEV)=_ZERO_
    ZUT9L(JROF,JLEV)=_ZERO_
    ZVT9L(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO
DO JLEV=0,NFLEVG
  DO JROF=IST,IEND
    ZPRE0(JROF,JLEV)=_ZERO_
    ZDELP0(JROF,JLEV)=_ZERO_
    ZPHI0(JROF,JLEV)=_ZERO_
    ZEVEL0(JROF,JLEV)=_ZERO_
    ZSDIV0(JROF,JLEV)=_ZERO_
    ZPRE9(JROF,JLEV)=_ZERO_
    ZDELP9(JROF,JLEV)=_ZERO_
    ZPHI9(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO

IF (LNHDYN) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZRTR0(JROF,JLEV)=_ZERO_
      ZRRED9(JROF,JLEV)=_ZERO_
    ENDDO
  ENDDO
  DO JLEV=0,NFLEVG
    DO JROF=IST,IEND
      ZGRAWL(JROF,JLEV)=_ZERO_
      ZGRAWM(JROF,JLEV)=_ZERO_
      ZLHU0(JROF,JLEV)=_ZERO_
      ZLHV0(JROF,JLEV)=_ZERO_
      ZLHU9(JROF,JLEV)=_ZERO_
      ZLHV9(JROF,JLEV)=_ZERO_
    ENDDO
  ENDDO
ENDIF


DO JROF=IST,IEND
  ZSPT0 (JROF)=_ZERO_
  ZSPT0L(JROF)=_ZERO_
  ZSPT0M(JROF)=_ZERO_
  ZPRE0L(JROF)=_ZERO_
  ZPRE0M(JROF)=_ZERO_
  ZSPT9 (JROF)=_ZERO_
  ZSPT9L(JROF)=_ZERO_
  ZSPT9M(JROF)=_ZERO_
ENDDO

IF (LSIMPH.AND..NOT.LLADNMI) THEN

  DO JLEV = 1, NFLEVG
    DO JROF = IST, IEND
      ZQIT9(JROF,JLEV)=_ZERO_
      ZQLT9(JROF,JLEV)=_ZERO_
    ENDDO
  ENDDO

ENDIF

!*       7.3    division by map factor: pert.
!               --------------------------------------

IF(.NOT.(RSTRET == _ONE_.AND.NSTTYP == 1)) THEN

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   &LLNHSITER,IST,IEND,1,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   &PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,&
   &ZDUM,ZDUM,&
   &ZUT9,ZVT9,ZDIVT9,ZTT9L,ZTT9M,ZSPDT9L,ZSPDT9M,ZSVDT9L,ZSVDT9M,&
   &PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,ZDUM,ZDUM,&
   &ZDUM,ZDUM,PSVT0L,PSVT0M,&
   &ZVORT9,ZUT9L,ZVT9L,&
   ! --- INPUT-TEST ----------------------------------------------------
   &'GPMPFC')

ENDIF

!*       7.1    Retrieve sensitivities from the SL buffer for t-dt
!               --------------------------------------

CALL GPINISLB9AD(IST,IEND,LLADNMI,LLNHSITER &
 &,PUT0   ,PVT0    ,PTT0   ,PQT0  ,PO3T0 ,ZDUM  ,ZDUM  ,ZDUM &
 &,ZSPT0 &
 &,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9  ,ZAT9 &
 &,ZSPT9 &
 &,PB2(1,MSLB2U9),PB2(1,MSLB2V9) ,PB2(1,MSLB2T9)&
 &,PB2(1,MSLB2Q9),PB2(1,MSLB2O39),PB2(1,MSLB2L9)&
 &,PB2(1,MSLB2I9),PB2(1,MSLB2A9) ,PB2(1,MSLB2SP9)&
 &)

!     ------------------------------------------------------------------

!*       6.    Dynamics.
!              ---------

!*       6.3    simplified physics.
!               --------------------------------------

IF (CDCONF /= 'E'.AND.CDCONF /= 'F'.AND.LSPHLC.AND..NOT.LLNHSITER) THEN

  IF (LTWOTL) THEN
    CALL VDIFLCZAD (IST,IEND,NPROMA,NFLEVG &
     &,ZDT &
     &,ZGP5CST(1,MVFITM5 )&
     &,ZPHI5 &
     &,ZPHIF5,ZCP5,ZR5,ZRDELP5 &
     &,PUT5,PVT5,PTT5,ZPRE5 &
     &,ZPHI0 &
     &,ZPHIF0,ZCP0,ZR0,ZRDELP0 &
     &,PUT0,PVT0,PTT0,ZPRE0 &
     &,PUT0,PVT0,PTT0 &
     &,PB2(1,MSLB2U1),PB2(1,MSLB2V1),PB2(1,MSLB2T1))
  ELSE
    CALL VDIFLCZAD (IST,IEND,NPROMA,NFLEVG &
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

IF(LLNHSITER) THEN

!*       6.1    NHS iteration: corrective step
!               --------------------------------------
!*             corrector computation

  CALL GNHSIMAD(IST,IEND,&
   &ZOROGL,ZOROGM,&
   &PUT0,PVT0,PTT0,PSVDT0,ZLHU0,ZLHV0,ZLNPR0,&
   &ZGPNH(1,IGPN3Y),ZGPNH(1,IGPNRR),ZGPNH(1,IGPNGL),ZGPNH(1,IGPNGM),&
   &PB2(1,MSLB2PD1),&
   &PUT5,PVT5,PTT5,PSVDT5,ZLHU5,ZLHV5,ZLNPR5,&
   &ZGPNH5(1,IGPN3Y5),ZGPNH5(1,IGPNRR5),ZGPNH5(1,IGPNGL5),ZGPNH5(1,IGPNGM5))

ELSEIF(LSLAG) THEN

!*       6.2   Semi-lagrangian scheme 
!              -----------------------

! First collapse the surface pressure increments to a 2-D field
! (C0 -> SP9) - from improved vectorization in LARCINAD
  PB1(IST:IEND,MSLB1SP9)=_ZERO_
  DO JLEV=1,NFLEVG
    PB1(IST:IEND,MSLB1SP9)=PB1(IST:IEND,MSLB1SP9)&
     &+PB1(IST:IEND,MSLB1C0+JLEV)
  ENDDO

  CALL LACDYNAD(CDCONF,NPROMA,IST,IEND,NFPASS,ZDT &
   &,ZUT9,ZVT9 &
   &,PUT0,PVT0,PTT0,PQT0,PO3T0,PSVT0 &
   &,PDIVT0,PSPT0,PTT0L,PTT0M,PSPT0L,PSPT0M &
   &,ZPRE0 &
   &,ZKAP0 &
   &,ZDELP0,ZRDELP0,ZEVEL0,ZVVEL0,ZSGRTL,ZSGRTM &
   &,PUT5,PVT5,PTT5,PQT5 &
   &,PDIVT5,PSPT5,PSPT5L,PSPT5M &
   &,ZPRE5,ZKAP5,ZDELP5,ZRDELP5,ZEVEL5,ZVVEL5 &
   &,PGM,PRCORI,PGOMVRL,PGOMVRM &
   &,POROG,ZOROGL,ZOROGM &
   &,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9 &
   &,PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9) &
   &,PB1(1,MSLB1Q9),PB1(1,MSLB1O39),PB1(1,MSLB1SV9) &
   &,PB1(1,MSLB1C9) &
   &,PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0) &
   &,PB1(1,MSLB1SP9) &
   &,PB2(1,MSLB2U1),PB2(1,MSLB2V1),PB2(1,MSLB2T1) &
   &,PB2(1,MSLB2SP1) &
   &,PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0) &
   &,PB1(1,MSLB1UR9),PB1(1,MSLB1VR9) &
   &,PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI) &
   &,PB2(1,MSLB2SPSI) &
   &,PB1(1,MSLB1UP9),PB1(1,MSLB1VP9),PB1(1,MSLB1TP9) &
   &,PB1(1,MSLB1QP9),PB1(1,MSLB1O3P9) &
   &,PB2(1,MSLB2URL),PB2(1,MSLB2VRL),PB2(1,MSLB2WRL) &
   &,'LACDYNAD')

ELSE

  IF(LNHDYN) THEN

!*       6.5   Eulerian scheme : NHS
!              -----------------------

    CALL GNHDYNAD(CDCONF,NPROMA,IST,IEND,NFPASS,ZDT &
     &,PUT0,PVT0,PTT0,PQT0,PVORT0,PDIVT0,PSVT0 &
     &,PUT0L,PVT0L,PTT0L,PQT0L,ZSPT0L,PSVT0L,ZOROGL,ZOROGM &
     &,PTT0M,PQT0M,ZSPT0M,PSVT0M,ZOROGLL,ZOROGMM,ZOROGLM &
     &,PSPDT0,PSVDT0,ZRRED0,ZLHU0,ZLHV0 &
     &,PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M &
     &,ZUT9,ZVT9,ZDIVT9,ZTT9,ZSPDT9,ZSVDT9,ZLHU9,ZLHV9 &
     &,ZTT9L,ZSPT9L,ZSPDT9L,ZSVDT9L,ZTT9M,ZSPT9M,ZSPDT9M,ZSVDT9M &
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
     &,PSPDT5,PSVDT5,ZRRED5,ZLHU5,ZLHV5 &
     &,PSPDT5L,PSPDT5M,PSVDT5L,PSVDT5M &
     &,ZUT95,ZVT95,ZDIVT95,ZTT95,ZSPDT95,ZSVDT95,ZLHU95,ZLHV95 &
     &,ZSDVBC5,ZEVEL5,ZVVEL5,ZGPHL5,ZGPHM5,ZGRAWL5,ZGRAWM5 &
     &,ZPRE5,ZPRE5F,ZRDELP5,ZLNPR5,ZLNPR95,ZALPH5,ZRTR5,ZKAP5 &
     &,ZD3Y5 )
  ELSE

!*       6.6   Eulerian scheme : Hydrostatic
!              -----------------------------

    CALL CPDYNAD(CDCONF &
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
ENDIF

!     ------------------------------------------------------------------

!*       5.    Call physics.
!              -------------

!*       5.1  Call simplified physics
!             -----------------------

IF (LSIMPH.AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN

  CALL MF_PHYSAD &
 & (IST,IEND,IPCT,KGL3,KGL4,KOFF,KSTGLO,LDRETCFOU,ZDTPHY, &
 & PGELAM,PGEMU,PGM,POROG, &
 & PUT0,PVT0,PTT0,PQT0,PQT0L,PQT0M, &
 & ZCP0,ZDELP0,ZRDELP0,ZPHI0,ZPHIF0,ZPRE0,ZPRE0F,ZEVEL0, &
 & ZUT9,ZVT9,ZTT9,ZQT9, &
 & ZCP9,ZDELP9,ZRDELP9,ZPHI9,ZPHIF9,ZPRE9,ZPRE9F, &
 & ZQS,ZQS1,ZSNS,ZTS,ZTS1, &
 & PB2, &
 & IFIELDS, &
 & PUT5,PVT5,PTT5,PQT5,PQT5L,PQT5M, &
 & ZCP5,ZDELP5,ZRDELP5,ZPHI5,ZPHIF5,ZPRE5,ZPRE5F,ZEVEL5, &
 & ZUT95,ZVT95,ZTT95,ZQT95, &
 & ZCP95,ZDELP95,ZRDELP95,ZPHI95,ZPHIF95,ZPRE95,ZPRE95F, &
 & ZGP5CST,'MF_PHYSAD')

ENDIF

!     ------------------------------------------------------------------

!*       4.    Gridpoint computations before physics for perturbations
!              at t-dt and t
!              -------------

!*       4.27   Initialization of indices for the scalar variables
!               which pass through physics
!               --------------------------------------

IOZONE=0
IF (LOZONE) THEN
!         IOZONE : Ozone number
  IOZONE=1
  IF (IOZONE > NFPASS) THEN
    WRITE(NULOUT,*)'*********ERROR ON OZONE INDEX'
    CALL ABOR1('CPGAD: ABOR1 CALLED')
  ENDIF
ENDIF

!*       4.26   Retrieve sensitivities from the PB2 buffer
!              -----------------------

IF (.NOT.LLNHSITER) THEN

  CALL GPINISLBAD(CDCONF,IST,IEND,.FALSE.,ZLS,ZLS,ZTE &
   &,PUT0    ,PVT0     ,PTT0     ,PQT0    ,PO3T0    ,ZDUM    ,ZDUM   &
   &,ZDUM    ,PSPDT0    ,PSVDT0    ,PSVT0   ,PSPT0  &
   &,ZUT9    ,ZVT9     ,ZTT9     ,ZQT9    ,ZO3T9    ,ZDUM    ,ZDUM   &
   &,ZDUM    ,ZSPDT9    ,ZSVDT9    ,ZSVT9   ,ZSPT9  &
   &,ZDUM    ,ZDUM     ,ZDUM &
   &,PB2(1,MSLB2U1)    ,PB2(1,MSLB2V1)    ,PB2(1,MSLB2T1)  &
   &,PB2(1,MSLB2Q1)    ,PB2(1,MSLB2O31)   ,ZDUM     ,ZDUM    ,ZDUM   &
   &,PB2(1,MSLB2PD1)   ,PB2(1,MSLB2VD1)   ,PB2(1,MSLB2SV1) &
   &,PB2(1,MSLB2SP1) &
   &,ZDUM    ,ZDUM     ,ZDUM     ,ZDUMSPT ,ZDUM    ,ZDUM     ,ZDUM)

ENDIF

IF (.NOT.LLNHSITER) THEN

!*       4.25   Computation of the pressure force
!              -----------------------

  IF(LNHDYN) THEN
    CALL GNHGRPAD(NPROMA ,IST    ,IEND   ,NFLEVG  ,VC ,VBH &
     &,ZRTR0  ,ZRT0L  ,ZRT0M  ,ZPRE0L ,ZPRE0M &
     &,ZRPP0  ,ZLNPR0 ,ZALPH0 ,ZPRE0  ,ZOROGL ,ZOROGM &
     &,ZPRE0F ,ZOROGLL,ZOROGMM,ZOROGLM &
     &,PSPDT0L ,PSPDT0M &
     &,PVORT0 ,PDIVT0 ,PSVDT0L ,PSVDT0M &
     &,PUT0   ,PUT0L  ,PVT0   ,PVT0L  ,PSPDT0 &
     &,ZRDELP0,ZRTGR0 ,SITLAF ,SIDPHI ,SITLAH &
     &,ZSGRTL ,ZSGRTM ,ZGPHL  ,ZGPHM  ,ZGRAWL ,ZGRAWM &
     &,ZRTR5  ,ZRT5L  ,ZRT5M  ,ZPRE5L ,ZPRE5M &
     &,ZRPP5  ,ZLNPR5 ,ZALPH5 ,ZPRE5  &
     &,ZPRE5F ,PSPDT5L ,PSPDT5M &
     &,PVORT5 ,PDIVT5 ,PSVDT5L ,PSVDT5M &
     &,PUT5   ,PUT5L  ,PVT5   ,PVT5L  ,PSPDT5 &
     &,ZRDELP5,ZRTGR5 &
     &,ZGPHL5 ,ZGPHM5 ,ZGRAWL5,ZGRAWM5,'GNHGRPAD')
  ELSE
    CALL GPGRPAD(NPROMA,IST,IEND,NFLEVG ,VC    ,VBH &
     &,ZRT5  ,ZRT5L ,ZRT5M ,ZPRE5L,ZPRE5M &
     &,ZRPRE5,ZRPREF5,ZRPP5 ,ZLNPR5,ZALPH5 &
     &,ZRT0  ,ZRT0L ,ZRT0M ,ZPRE0L,ZPRE0M &
     &,ZRPRE0,ZRPREF0,ZRPP0 ,ZLNPR0,ZALPH0 &
     &,ZSGRTL,ZSGRTM,'GPGRPAD')
  ENDIF

ENDIF

!*       4.24   Compute half-level winds for non-hydrostatic
!              -----------------------

IF(LNHDYN) THEN
  IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
    CALL GPHLUVAD(NPROMA,IST,IEND,ZUT95,ZVT95,ZLHU95,ZLHV95,ZWW5 &
     &,ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM &
     &,ZVORT95,ZDIVT95,ZUT95L,ZVT95L &
     &,ZALPH95,ZTT95,ZRRED95 &
     &,ZUT9,ZVT9,ZLHU9,ZLHV9,ZWW0 &
     &,ZVORT9,ZDIVT9,ZUT9L,ZVT9L &
     &,ZALPH9,ZTT9,ZRRED9,'GPHLUVAD')
    CALL GPHLUVAD(NPROMA,IST,IEND,PUT5,PVT5,ZLHU5,ZLHV5,ZWW5 &
     &,ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM &
     &,PVORT5,PDIVT5,PUT5L,PVT5L &
     &,ZALPH5,PTT5,ZRRED5 &
     &,PUT0,PVT0,ZLHU0,ZLHV0,ZWW0 &
     &,PVORT0,PDIVT0,PUT0L,PVT0L &
     &,ZALPH0,PTT0,ZRRED0,'GPHLUVAD')
    CALL GPHLWIAD(NPROMA,IST,IEND,ZLNPR5,ZALPH5,ZWW5,ZLNPR0,ZALPH0,ZWW0,'GPHLWIAD')
  ELSEIF (LTWOTL.AND..NOT.LLNHSITER) THEN
    CALL GPHLUVAD(NPROMA,IST,IEND,PUT5,PVT5,ZLHU5,ZLHV5,ZWW5 &
     &,ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM &
     &,PVORT5,PDIVT5,PUT5L,PVT5L &
     &,ZALPH5,PTT5,ZRRED5 &
     &,PUT0,PVT0,ZLHU0,ZLHV0,ZWW0 &
     &,PVORT0,PDIVT0,PUT0L,PVT0L &
     &,ZALPH0,PTT0,ZRRED0,'GPHLUVAD')
    CALL GPHLWIAD(NPROMA,IST,IEND,ZLNPR5,ZALPH5,ZWW5,ZLNPR0,ZALPH0,ZWW0,'GPHLWIAD')
  ELSE
    CALL GPHLUVAD(NPROMA,IST,IEND,PUT5,PVT5,ZLHU5,ZLHV5,ZGPNH5(1,IGPNWW5) &
     &,ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM &
     &,PVORT5,PDIVT5,PUT5L,PVT5L &
     &,ZALPH5,PTT5,ZGPNH5(1,IGPNRR5) &
     &,PUT0,PVT0,ZLHU0,ZLHV0,ZGPNH(1,IGPNWW) &
     &,PVORT0,PDIVT0,PUT0L,PVT0L &
     &,ZALPH0,PTT0,ZGPNH(1,IGPNRR),'GPHLUVAD')
  ENDIF
ENDIF

IF (.NOT.LLNHSITER) THEN

!*       4.23   Computes kinetic energy
!              -----------------------

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PUT0(JROF,JLEV)=PUT0(JROF,JLEV)+PUT5(JROF,JLEV)*ZKENE0(JROF,JLEV)
      PVT0(JROF,JLEV)=PVT0(JROF,JLEV)+PVT5(JROF,JLEV)*ZKENE0(JROF,JLEV)
      ZKENE0(JROF,JLEV)=_ZERO_
    ENDDO
  ENDDO

!*       4.21/4.22   Integrate Hydrostatics
!              -----------------------

  IF(LNHDYN) THEN
    IF(.NOT.LTWOTL.AND.LSIMPH) THEN
      CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG &
       &,ZPHI9,ZPHIF9,ZTT9,ZRRED9,ZLNPR9,ZALPH9 &
       &,ZTT95,ZRRED95,ZLNPR95,ZALPH95)
    ENDIF
    CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG &
     &,ZPHI0,ZPHIF0,PTT0,ZRRED0,ZLNPR0,ZALPH0 &
     &,PTT5,ZRRED5,ZLNPR5,ZALPH5)
  ELSE
    IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
      CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG &
       &,ZPHI9,ZPHIF9,ZTT9,ZR9,ZLNPR9,ZALPH9 &
       &,ZTT95,ZR95,ZLNPR95,ZALPH95)
    ENDIF
    CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG &
     &,ZPHI0,ZPHIF0,PTT0,ZR0,ZLNPR0,ZALPH0 &
     &,PTT5,ZR5,ZLNPR5,ZALPH5)
  ENDIF

  DO JROF=IST,IEND
    ZPHI0(JROF,NFLEVG)=_ZERO_
    ZPHI9(JROF,NFLEVG)=_ZERO_
  ENDDO

!*       4.20   Computations of RT and its derivatives
!              -----------------------

  CALL GPRTAD(.FALSE.,NPROMA,IST,IEND,NFLEVG,RD,RV,&
   &ZR5,PTT5,PTT5L,PTT5M,PQT5L,PQT5M,&
   &ZR0,PTT0,PTT0L,PTT0M,PQT0L,PQT0M,ZRT0,ZRT0L,ZRT0M,'GPRTAD')

!*       4.19   Compute perturbation of vertical velocity
!              -----------------------

  DO JLEV=1,NFLEVG
    ILVVEL=MSLB2VVEL+JLEV-1
    DO JROF=IST,IEND
      ZPRE0F(JROF,JLEV) = ZPRE0F(JROF,JLEV)&
       &+ZVVEL5(JROF,JLEV)*PB2(JROF,ILVVEL)
      ZVVEL0(JROF,JLEV) = ZVVEL0(JROF,JLEV)&
       &+ZPRE5F(JROF,JLEV)*PB2(JROF,ILVVEL)
      PB2(JROF,ILVVEL) = _ZERO_
    ENDDO
  ENDDO

!*       4.18   Solve continuity equation
!              -----------------------

  CALL GPCTYAD(NPROMA,IST,IEND,NFLEVG,VDELB,VBH &
          &,PUT0  ,PVT0  ,PDIVT0 &
          &,ZDELP0(1,1)  ,ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0 &
          &,ZPRE0L,ZPRE0M ,ZEVEL0,ZVVEL0,ZSDIV0 &
          &,ZDIVP0,ZRPREF0 &
          &,PUT5  ,PVT5  ,PDIVT5 &
          &,ZDELP5(1,1)  ,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5 &
          &,ZPRE5L,ZPRE5M,ZSDIV5,ZRPREF5 &
          &)

!*       4.17   Compute reduced NHS "R"
!              -----------------------

  IF(LNHDYN) THEN
    DO JLEV = 1, NFLEVG
      DO JROF = IST,IEND
        PTT0(JROF,JLEV)=PTT0(JROF,JLEV)+ZRRED5(JROF,JLEV)*ZRTR0(JROF,JLEV)
        ZRRED0(JROF,JLEV)=ZRRED0(JROF,JLEV)+PTT5(JROF,JLEV)*ZRTR0(JROF,JLEV)
        ZRTR0(JROF,JLEV)=_ZERO_
        IF(.NOT.LTWOTL.AND.LSIMPH) THEN
          ZR9(JROF,JLEV)=ZR9(JROF,JLEV)+ZRRED9(JROF,JLEV)&
           &/(_ONE_+ZSPDT95(JROF,JLEV)*SITLAF(JLEV)/ZPRE95F(JROF,JLEV))
          ZSPDT9(JROF,JLEV)=ZSPDT9(JROF,JLEV)-&
           &(SITLAF(JLEV)*ZR95(JROF,JLEV)/ZPRE95F(JROF,JLEV))/&
           &(_ONE_+SITLAF(JLEV)*ZSPDT95(JROF,JLEV)/ZPRE95F(JROF,JLEV))**2 &
           &* ZRRED9(JROF,JLEV)
          ZPRE9F(JROF,JLEV)=ZPRE9F(JROF,JLEV)+&
           &(SITLAF(JLEV)*ZR95(JROF,JLEV)/ZPRE95F(JROF,JLEV))/&
           &(_ONE_+SITLAF(JLEV)*ZSPDT95(JROF,JLEV)/ZPRE95F(JROF,JLEV))**2 &
           &* ZSPDT95(JROF,JLEV)/ZPRE95F(JROF,JLEV)*ZRRED9(JROF,JLEV)
          ZRRED9(JROF,JLEV)=_ZERO_
        ENDIF
        ZR0(JROF,JLEV)=ZR0(JROF,JLEV)+ZRRED0(JROF,JLEV)&
         &/(_ONE_+PSPDT5(JROF,JLEV)*SITLAF(JLEV)/ZPRE5F(JROF,JLEV))
        PSPDT0(JROF,JLEV)=PSPDT0(JROF,JLEV)-&
         &(SITLAF(JLEV)*ZR5(JROF,JLEV)/ZPRE5F(JROF,JLEV))/&
         &(_ONE_+SITLAF(JLEV)*PSPDT5(JROF,JLEV)/ZPRE5F(JROF,JLEV) )**2 *&
         &ZRRED0(JROF,JLEV)
        ZPRE0F(JROF,JLEV)=ZPRE0F(JROF,JLEV)+&
         &(SITLAF(JLEV)*ZR5(JROF,JLEV)/ZPRE5F(JROF,JLEV))/&
         &(_ONE_+SITLAF(JLEV)*PSPDT5(JROF,JLEV)/ZPRE5F(JROF,JLEV) )**2 *&
         &PSPDT5(JROF,JLEV)/ZPRE5F(JROF,JLEV) * ZRRED0(JROF,JLEV)
        ZRRED0(JROF,JLEV)=_ZERO_
      ENDDO
    ENDDO
  ENDIF

!*       4.16   Compute R, Cp and Kappa
!              -----------------------

  IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
    CALL GPRCPAD(NPROMA,IST,IEND,NFLEVG,ZQT9,ZQIT9,ZQLT9,ZCP9 &
     &,ZR9,ZKAP9,ZCP95,ZR95)
  ENDIF
  CALL GPRCPAD(NPROMA,IST,IEND,NFLEVG,PQT0,PQIT0,PQLT0,ZCP0,ZR0,ZKAP0,ZCP5,ZR5)

! end of test on llnhsiter

ENDIF

IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
 &(LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN

!*       4.14/4.15   t-dt auxillary arrays
!              -----------------------

  CALL GPPREFAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,ZPRE9 &
   &,ZPRE9F,ZALPH95,ZPRE95,ZPRE95F)

  CALL GPXYBAD(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
   &,ZPRE9,ZDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZRTGR9 &
   &,ZRPRE9,ZRPP9 &
   &,ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZRPRE95,ZRPP95)

ENDIF

!*       4.13   Case of finite elements
!              -----------------------

IF(LVERTFE) THEN
  DO JLEV = 1, NFLEVG
    DO JROF = IST,IEND
      ZPRE0F(JROF,JLEV)=ZPRE0F(JROF,JLEV)&
       &-ZRPREF0(JROF,JLEV)*ZRPREF5(JROF,JLEV)**2
    ENDDO
  ENDDO
ENDIF

!*       4.12   Compute pressure at full levels
!              -----------------------

CALL GPPREFAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH0,ZPRE0,ZPRE0F &
                                           &,ZALPH5,ZPRE5,ZPRE5F)

!*       4.11   Compute auxillary arrays related to the vertical
!              -----------------------

CALL GPXYBAD(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
          &,ZPRE0,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0 &
          &,ZRPRE0,ZRPP0 &
          &,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZRPRE5,ZRPP5)

!*       4.10   Compute pressure
!              -----------------------

IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
 &(LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN
  CALL GPPREHAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9)
ENDIF
CALL GPPREHAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE0)

!*       4.8   surface pressure variables and surface variables
!              -----------------------

CALL GPSPVAD(CDCONF,LLFULLIMP,LLNHSITER,LLADNMI,IST,IEND,PGM &
 &,PSPT5L,PSPT5M &
 &,ZPRE5 ,ZPRE95 &
 &,PSPT0 ,PSPT0L,PSPT0M,ZZSPT9,ZZSPT9L,ZZSPT9M &
 &,ZSPT0 ,ZPRE0 ,ZSPT0L,ZPRE0L,ZSPT0M ,ZPRE0M &
 &,ZSPT9 ,ZPRE9 ,ZSPT9L,ZSPT9M,'GPSPVAD')

!*       4.7   Map factor
!              -----------------------

IF(.NOT.(RSTRET == _ONE_.AND.NSTTYP == 1)) THEN

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   &LLNHSITER,IST,IEND,0,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   &PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,&
   &ZDUM,ZDUM,&
   &ZUT9,ZVT9,ZDIVT9,ZTT9L,ZTT9M,ZSPDT9L,ZSPDT9M,ZSVDT9L,ZSVDT9M,&
   &PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,ZDUM,ZDUM,&
   &ZDUM,ZDUM,PSVT0L,PSVT0M,&
   &ZVORT9,ZUT9L,ZVT9L,&
   ! --- INPUT-TEST ----------------------------------------------------
   &'GPMPFC')

ENDIF

IF (.NOT.LLNHSITER) THEN

!*       4.4   part 2 of time filter inluding t-dt
!              -----------------------

  IF (.NOT.LTWOTL) THEN
    CALL GPTF2AD(IST,IEND,LLRSTEP,&
      &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,&
      &PSPT0L,PSPT0M,ZDUM,ZDUM,ZDUM,PSPDT0,PSVDT0,PSPDT0L,PSVDT0L,PSPDT0M,&
      &PSVDT0M,&
      &ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,&
      &ZZSPT9L,ZZSPT9M,ZDUM,ZDUM,ZDUM,ZSPDT9,ZSVDT9,ZSPDT9L,ZSVDT9L,ZSPDT9M,&
      &ZSVDT9M,PVORT0,PUT0L,PVT0L,ZVORT9,ZUT9L,ZVT9L)
  ENDIF

!*       4.3   Save t-dt arrays to buffer
!              -----------------------

  IF(.NOT.LLFSTEP) THEN
    LLWRVCASRS9F=.FALSE.
    CALL SC2WRT9(.FALSE.,LLWRVCASRS9F,ISTC,IENDC,KSTGLO &
     &,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZZSPT9 &
     &,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M &
     &,ZSPDT9,ZSVDT9,ZDUM,ZSPDT9L,ZSVDT9L,ZSPDT9M,ZSVDT9M &
     &,ZEDOTT9,ZVCASRS9F_USELESS,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9 &
     &,ZDUM,ZDUM,ZDUM &
     &,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM &
     &,ZVORT9,ZUT9L,ZVT9L,ZDUM &
     &,'SC2WRT9')
  ENDIF

! end of test on llnhsiter

ENDIF

!*       4.2   Save pert array to buffer (iteration)
!              -----------------------
! Save the intermediate "strangers" sensitivity for the predictive adjoint NHS
! iteration, if needed (arrays will be read there)

IF (LLNHSITER) THEN
  CALL SC2WRG(GPNHBUF,IPCT,KSTGLO,ISTC,IENDC,ZGPNH)
ENDIF

!     ------------------------------------------------------------------

!*       8.    Division by M or M**2 for derivatives: trajectory
!              -------------------------------------------------

!*       8.1   division by map factor: traj.
!              -----------------------

!KY-CF could this call be needed for the adjoint in stretched geometry ?

IF(.NOT.(RSTRET == _ONE_.AND.NSTTYP == 1)) THEN

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   &LLNHSITER,IST,IEND,1,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   &PUT5,PVT5,PDIVT5,PTT5L,PTT5M,PSPDT5L,PSPDT5M,PSVDT5L,PSVDT5M,&
   &ZDUM,ZDUM,&
   &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
   &PUT5L,PVT5L,PVORT5,PQT5L,PQT5M,PO3T5L,PO3T5M,ZDUM,ZDUM,&
   &ZDUM,ZDUM,PSVT5L,PSVT5M,&
   &ZDUM,ZDUM,ZDUM,&
   ! --- INPUT-TEST ----------------------------------------------------
   &'GPMPFC')

ENDIF

!*       8.2   Saved trajectory at t for predictive step of adjoint
!              -----------------------

!*  Copy back the true T0 trajectory arrays previously overwritten
!   by the T1* arrays (end of the predictor step - traj)

IF (LLNHSITER.AND.LTRAJNH) THEN

  PUT5=ZGPUT5
  PVT5=ZGPVT5
  PTT5=ZGPTT5
  PSVDT5=ZGPSVDT5
  PVORT5=ZGPVORT5
  PDIVT5=ZGPDIVT5
  PUT5L=ZGPUT5L
  PVT5L=ZGPVT5L
  PSPT5=ZGPSPT5

ENDIF

!     ------------------------------------------------------------------

!*       9.    Deallocations
!              -------------

!*       9.1   deallocate saved local arrays (if iteration of NHS)
!              -----------------------

IF (ALLOCATED(ZGPUT5)) DEALLOCATE(ZGPUT5)
IF (ALLOCATED(ZGPVT5)) DEALLOCATE(ZGPVT5)
IF (ALLOCATED(ZGPTT5)) DEALLOCATE(ZGPTT5)
IF (ALLOCATED(ZGPSVDT5)) DEALLOCATE(ZGPSVDT5)
IF (ALLOCATED(ZGPVORT5)) DEALLOCATE(ZGPVORT5)
IF (ALLOCATED(ZGPDIVT5)) DEALLOCATE(ZGPDIVT5)
IF (ALLOCATED(ZGPUT5L)) DEALLOCATE(ZGPUT5L)
IF (ALLOCATED(ZGPVT5L)) DEALLOCATE(ZGPVT5L)
IF (ALLOCATED(ZGPSPT5)) DEALLOCATE(ZGPSPT5)

!*       9.2   deallocate NHS local arrays
!              -----------------------

IF (ALLOCATED(ZGPNH)) DEALLOCATE(ZGPNH)
IF (ALLOCATED(ZGPNH5)) DEALLOCATE(ZGPNH5)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPGAD
