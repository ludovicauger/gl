SUBROUTINE CPGAD(CDCONF,&
 & KOFF,&
 & KNUMB,KSTGLO,KNUMBE,&
 & PB1,PB2,&
 & PRCORI,PGM,PGEMU,PGELAM,&
 & PRATATH,PRATATX,POROG,POROGL,&
 & POROGM,POROGLL,POROGMM,POROGLM,&
 & PGMV,PGMVS,PGFL,&
 & PGMV5,PGMV5S,PGFL5,&
 & PGMVT1,PGMVT1S,PGFLT1,&
 ! - INPUT-TEST .
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLSA    ,NFLEVG   ,&
 & NPROMA   ,NPROMM   ,NPROMNH  ,NPROMVC  ,NFGPNH  
USE YOMCT0   , ONLY : NSTART   ,LSLAG    ,LVERCOR  ,&
 & LRUBC    ,LTWOTL  ,LNHDYN   ,&
 & LSPRT    ,LPC_OLD  ,LPC_NOTR ,LRETCFOU  
USE YOMDIMT  , ONLY : NPROMT
USE YOMIOPNH , ONLY : NG3NH95  ,LTRAJNH
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RD       ,RV
USE YOMDYN   , ONLY : TDT      ,SITLAF   ,SITLAH   ,&
 & SIDPHI   ,NSITER  ,NCURRENT_ITER  
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,&
 & NSTTYP   ,RSTRET  
USE YOMCVER  , ONLY : LVERTFE
USE YOMNMIA  , ONLY : NITNMI
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDSLB1
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS
USE YOMIOP   , ONLY : NG3D95   ,NG2D95   ,NG2DS5
USE YOPHLC   , ONLY : LSPHLC
USE YOMGC    , ONLY : NGPLAT
USE YOMMP    , ONLY : NFRSTLOFF
USE YOM_YGFL , ONLY : YGFL, YQ
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS,YT0,YT9,YT5,YT1
USE PTRSLB1  , ONLY :   MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,&
 & MSLB1GFL9 ,MSLB1C9  ,MSLB1U0  ,&
 & MSLB1V0  ,MSLB1T0  ,MSLB1SP9 ,MSLB1C0  ,&
 & MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,&
 & MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1GFLP9  
USE PTRSLB2  , ONLY : MSLB2USI ,MSLB2VSI ,MSLB2TSI ,&
 & MSLB2SPSI,MSLB2PDSI,MSLB2VDSI,MSLB2URL ,MSLB2VRL ,MSLB2WRL ,MSLB2VVEL  
USE PTRGPNH  , ONLY : MGPNH    ,&
 & MGPNH_Y  ,MGPNH_GL ,MGPNH_GM ,MGPNH_RR ,MGPNH_WW ,&
 & MGPNH_U  ,MGPNH_V  ,MGPNH_T  ,MGPNH_SPD ,MGPNH_SVD ,MGPNH_SP ,&
 & MGPNH5   ,&
 & MGPNH_Y5 ,MGPNH_GL5,MGPNH_GM5,MGPNH_RR5,MGPNH_WW5,&
 & MGPNH_U5 ,MGPNH_V5 ,MGPNH_T5 ,MGPNH_SPD5,MGPNH_SVD5,MGPNH_SP5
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

!        CDCONF    : configuration of work
!        KOFF      : index offset between NPROMM-arrays and NGPTOT-arrays.
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        KNUMBE    : number of elements of arrays for which buffer write/read
!                    are performed (used in message passing version)
!        PB1       : Semi-Lagrangian buffer 1
!        PB2       : Semi-Lagrangian buffer 2
!        PRCORI    : Coriolis force
!        PGM       : Weighting factor
!        PRATATH   : RA*TAN(THETA) on real sphere
!        PRATATX   : Curvature term for LAM (for u eq.)
!        POROG     : Orography
!        POROGL    : Zonal component of orography derivative
!        POROGM    : Meridian component of orography derivative

!   same thing but for trajectory.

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
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. YESSAD (Jan 2004): split GPSPV into GPSPV + GPMPFC_GMVS;
!       remove ZSPT.. arrays and use PGMVS instead.
!      K. YESSAD (Jan 2004): make the code valid for any value of NFLSA.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)                 :: CDCONF ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMBE 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(NPROMA,NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(NPROMA,NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5(NPROMA,NFLEVG,YT5%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5S(NPROMA,YT5%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
CHARACTER(LEN=5)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

!     time 0.

REAL(KIND=JPRB) :: ZRT0  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRT0L (NPROMA,NFLEVG),ZRT0M (NPROMA,NFLEVG)

!     time 5.

REAL(KIND=JPRB) :: ZRT5  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRT5L (NPROMA,NFLEVG),ZRT5M (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDIVT95 (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVORT95 (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUT95L  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVT95L  (NPROMA,NFLEVG)

!     === COMPUTED BY GPPRE AND GPPREAD ===
! ZPRE0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE0F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL(KIND=JPRB) :: ZPRE0(NPROMA,0:NFLEVG),ZPRE0F(NPROMA,NFLEVG)

! ZPRE5  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE5F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL(KIND=JPRB) :: ZPRE5(NPROMA,0:NFLEVG),ZPRE5F(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZPRE95(NPROMT,0:NFLEVG),ZPRE95F(NPROMT,NFLEVG)

! ZPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL(KIND=JPRB) :: ZPRE9(NPROMA,0:NFLEVG),ZPRE9F(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPXYB AND GPXYBAD ===
! ZDELP0 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP0: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR0 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH0 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR0 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE0 : (NPROMA,  NFLEVG  )   ; INVERSE OF HALF LEVEL PRESSURE
! ZRPREF0: (NPROMA,  NFLEVG  )   ; INVERSE OF FULL LEVEL PRESSURE
! ZRPP0  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

REAL(KIND=JPRB) :: ZDELP0(NPROMA,0:NFLEVG+1),ZRDELP0(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLNPR0(NPROMA,  NFLEVG  ),ZALPH0 (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRTGR0(NPROMA,  NFLEVG  )
REAL(KIND=JPRB) :: ZRPRE0(NPROMA,  NFLEVG  ),ZRPP0(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRPREF0(NPROMA, NFLEVG  )
! ZDELP5 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP5: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR5 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH5 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR5 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE5 : (NPROMA,  NFLEVG  )   ; INVERSE OF HALF LEVEL PRESSURE
! ZRPREF5: (NPROMA,  NFLEVG  )   ; INVERSE OF FULL LEVEL PRESSURE
! ZRPP5  : (NPROMA,  NFLEVG  )   ; INVERSE OF P(j)*P(j-1)

REAL(KIND=JPRB) :: ZDELP5(NPROMA,0:NFLEVG+1),ZRDELP5(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLNPR5(NPROMA,  NFLEVG  ),ZALPH5 (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRTGR5(NPROMA,  NFLEVG  )
REAL(KIND=JPRB) :: ZRPRE5(NPROMA,  NFLEVG  ),ZRPP5  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRPREF5(NPROMA, NFLEVG  )

REAL(KIND=JPRB) :: ZDELP95(NPROMT,0:NFLEVG+1),ZRDELP95(NPROMT,NFLEVG)
REAL(KIND=JPRB) :: ZLNPR95(NPROMT,  NFLEVG  ),ZALPH95 (NPROMT,NFLEVG)
REAL(KIND=JPRB) :: ZRTGR95(NPROMT,  NFLEVG  )
REAL(KIND=JPRB) :: ZRPRE95(NPROMT,  NFLEVG  ),ZRPP95  (NPROMT,NFLEVG)

! ZDELP9 : (NPROMA,0:NFLEVG+1)   ; PRESSURE DIFFERENCE ACROSS LAYERS
! ZRDELP9: (NPROMA,  NFLEVG  )   ; THEIR INVERSE
! ZLNPR9 : (NPROMA,  NFLEVG  )   ; LOGARITHM OF RATIO OF PRESSURE
! ZALPH9 : (NPROMA,  NFLEVG  )   ; COEFFICIENTS OF THE HYDROSTATICS
! ZRTGR9 : (NPROMA,  NFLEVG  )   ; FOR PRES.GRAD. TERM AND ENER. CONV. TERM
! ZRPRE9 : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE
! ZRPP9  : (NPROMA,  NFLEVG  )   ; INVERSE OF PRESSURE(J)*PRESSURE(J-1)

REAL(KIND=JPRB) :: ZDELP9(NPROMA,0:NFLEVG+1),ZRDELP9(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLNPR9(NPROMA,  NFLEVG  ),ZALPH9 (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRTGR9(NPROMA,  NFLEVG  )
REAL(KIND=JPRB) :: ZRPRE9(NPROMA,  NFLEVG  ),ZRPP9(NPROMA,NFLEVG)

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

REAL(KIND=JPRB) :: ZD3Y  (NPROMNH,  NFLEVG) ,ZWW0  (NPROMNH,  NFLEVG)
REAL(KIND=JPRB) :: ZRRED0(NPROMNH,  NFLEVG) ,ZRTR0 (NPROMNH,  NFLEVG)
REAL(KIND=JPRB) :: ZRRED9(NPROMNH,  NFLEVG)
REAL(KIND=JPRB) :: ZGPHL (NPROMNH,0:NFLEVG) ,ZGPHM (NPROMNH,0:NFLEVG)
REAL(KIND=JPRB) :: ZGRAWL(NPROMNH,0:NFLEVG) ,ZGRAWM(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB) :: ZLHU0 (NPROMNH,0:NFLEVG) ,ZLHV0 (NPROMNH,0:NFLEVG)
REAL(KIND=JPRB) :: ZLHU9 (NPROMNH,0:NFLEVG) ,ZLHV9 (NPROMNH,0:NFLEVG)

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

REAL(KIND=JPRB) :: ZD3Y5 (NPROMNH,  NFLEVG)
REAL(KIND=JPRB) :: ZRRED5(NPROMNH,  NFLEVG) ,ZRRED95(NPROMNH,  NFLEVG)
REAL(KIND=JPRB) :: ZSPDT95(NPROMNH,  NFLEVG) ,ZSVDT95 (NPROMNH,  NFLEVG)
REAL(KIND=JPRB) :: ZRTR5 (NPROMNH,  NFLEVG) ,ZWW5   (NPROMNH,  NFLEVG)
REAL(KIND=JPRB) :: ZLHU5 (NPROMNH,0:NFLEVG) ,ZLHV5 (NPROMNH,0:NFLEVG)
REAL(KIND=JPRB) :: ZLHU95(NPROMNH,0:NFLEVG) ,ZLHV95(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB) :: ZGPHL5(NPROMNH,0:NFLEVG) ,ZGPHM5(NPROMNH,0:NFLEVG)
REAL(KIND=JPRB) :: ZGRAWL5(NPROMNH,0:NFLEVG),ZGRAWM5(NPROMNH,0:NFLEVG)

! A rajouter: les termes en "5" (a voir)

!     ==== COMPUTED BY GPRCP AND GPRCPAD ===
! ZR0    : (NPROMA,NFLEVG)       ; R
! ZCP0   : (NPROMA,NFLEVG)       ; CP
! ZKAP0  : (NPROMA,NFLEVG)       ; R/CP

REAL(KIND=JPRB) :: ZR0(NPROMA,NFLEVG),ZCP0(NPROMA,NFLEVG),ZKAP0(NPROMA,NFLEVG)

! ZR5    : (NPROMA,NFLEVG)       ; R
! ZCP5   : (NPROMA,NFLEVG)       ; CP
! ZKAP5  : (NPROMA,NFLEVG)       ; R/CP

REAL(KIND=JPRB) :: ZR5(NPROMA,NFLEVG),ZCP5(NPROMA,NFLEVG),ZKAP5(NPROMA,NFLEVG)

REAL(KIND=JPRB) :: ZR95(NPROMM,NFLEVG),ZCP95(NPROMM,NFLEVG)
REAL(KIND=JPRB) :: ZKAP95(NPROMM,NFLEVG)

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP
! ZKAP9  : (NPROMA,NFLEVG)       ; R/CP

REAL(KIND=JPRB) :: ZR9(NPROMA,NFLEVG),ZCP9(NPROMA,NFLEVG),ZKAP9(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPGRPAD ===

! ZSGRTL  :  (NPROMA,  NFLEVG  ) ; terme de force de pression
! ZSGRTM  :  (NPROMA,  NFLEVG  )

REAL(KIND=JPRB) :: ZSGRTL(NPROMA,  NFLEVG  ), ZSGRTM(NPROMA,  NFLEVG)
REAL(KIND=JPRB) :: ZSGRT5L(NPROMA,  NFLEVG  ), ZSGRT5M(NPROMA,  NFLEVG)

!     ==== COMPUTED BY GPGEO AND GPGEOAD ===
! ZPHI0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF0 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL(KIND=JPRB) :: ZPHI0(NPROMA,0:NFLEVG),ZPHIF0(NPROMA,NFLEVG)

! ZPHI9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL(KIND=JPRB) :: ZPHI9(NPROMA,0:NFLEVG),ZPHIF9(NPROMA,NFLEVG)

! ZPHI5  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF5 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL(KIND=JPRB) :: ZPHI5(NPROMA,0:NFLEVG),ZPHIF5(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZPHI95(NPROMM,0:NFLEVG),ZPHIF95(NPROMM,NFLEVG)

!     ==== COMPUTED BY GPCTY AND GPCTYAD ===
! ZEVEL0 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL0 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV0 : (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
! ZDIVP0 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)
!     ==== COMPUTED BY GPCTY ONLY ===
! ZEVT0  : (NPROMA)              : ETA DOT D P/D ETA AT THE TOP

REAL(KIND=JPRB) :: ZEVEL0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZSDIV0(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZVVEL0(NPROMA,  NFLEVG)
REAL(KIND=JPRB) :: ZDIVP0(NPROMA,  NFLEVG)
REAL(KIND=JPRB) :: ZEVT0(NPROMA)

! ZEVEL5 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL5 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV5 : (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
!                                  without "lrubc" and "delta m=1".
! ZSDVBC5: (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
!                                  with "lrubc" and "delta m=1".
! ZDIVP5 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)

REAL(KIND=JPRB) :: ZEVEL5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZSDIV5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZSDVBC5(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZVVEL5(NPROMA,  NFLEVG)
REAL(KIND=JPRB) :: ZDIVP5(NPROMA,  NFLEVG)

!     ==== COMPUTED BY CPGAD ===
! ZKENE0 : (NPROMA,NFLEVG)      ; Kinetic energy by unit of mass time 0
! ZPRE0L  : (NPROMA)            ; E-O derivative of Ps ,time 0
! ZPRE0M  : (NPROMA)            ; N-S derivative of Ps ,time 0

REAL(KIND=JPRB) :: ZKENE0(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZPRE0L(NPROMA),ZPRE0M(NPROMA)
REAL(KIND=JPRB) :: ZPRE5L(NPROMA),ZPRE5M(NPROMA)
REAL(KIND=JPRB) :: ZQIT9(NPROMM,NFLEVG),ZQLT9(NPROMM,NFLEVG)
REAL(KIND=JPRB) :: ZQIT95(NPROMM,NFLEVG),ZQLT95(NPROMM,NFLEVG)

REAL(KIND=JPRB) :: ZDUM(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDUMSPT(NPROMA)
REAL(KIND=JPRB) :: ZGP5(NPROMA,NGP5),ZGP5CST(NPROMA,NTRAJ_CST)

!     ==== FIELDS FOR SIMPL.PHYS.PARAM. ====

REAL(KIND=JPRB) :: ZUT95(NPROMT,NFLEVG),ZVT95(NPROMT,NFLEVG),&
 & ZTT95(NPROMT,NFLEVG),ZQT95(NPROMT,NFLEVG)  
REAL(KIND=JPRB) :: ZPSPT95(NPROMT)

REAL(KIND=JPRB) :: ZQS (NPROMM),ZTS (NPROMM),ZSNS (NPROMM)
REAL(KIND=JPRB) :: ZQS1(NPROMM),ZTS1(NPROMM),ZSNS1(NPROMM)

!     GEOGRAPHICAL DERIVATIVES OF OROGRAPHY:
REAL(KIND=JPRB) :: ZOROGL (NPROMA )
REAL(KIND=JPRB) :: ZOROGM (NPROMA )
REAL(KIND=JPRB) :: ZOROGLL(NPROMA )
REAL(KIND=JPRB) :: ZOROGMM(NPROMA )
REAL(KIND=JPRB) :: ZOROGLM(NPROMA )

REAL(KIND=JPRB) :: ZGOMVRL(NPROMA)
REAL(KIND=JPRB) :: ZGOMVRM(NPROMA)

!     NON-HYDROSTATIC INTERMEDIATE STORAGE FOR CORRECTOR STEP

REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPNH(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPNH5(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPUT5(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPVT5(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPTT5(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPSVDT5(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPVORT5(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPDIVT5(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPUT5L(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPVT5L(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE :: ZGPSPT5(:)

INTEGER(KIND=JPIM) :: IEND, IENDC, IFIELDS, IPCT, IPROMVC, IST, ISTC, JLEV, &
 & JROF, I_KSTEP, INHFIELDS, &
 & ILVVEL, &
 & IITFIELDS, IBLK,IGL3,IGL4,IFLAG

LOGICAL :: LLADNMI, LLFSTEP, LLLSTEP, LLRSTEP, LLFULLIMP
LOGICAL :: LLVERCOR, LLNHSITER, LLNHSFIRST, LLNOTR
LOGICAL :: LLSTR
REAL(KIND=JPRB) :: ZDT, ZDTPHY, ZTE
REAL(KIND=JPRB) :: ZEPS
! * useless dummy arguments if "lvercor=.f.":
REAL(KIND=JPRB) :: ZVCRSSA5F(1),ZVCRSSA5H(1),ZVCASRS5F(1),ZVCASRS5H(1),ZVCRSSA5FL(1),ZVCRSSA5FM(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

#include "abor1.intfb.h"
#include "cpdynad.intfb.h"
#include "estr_pointers.intfb.h"
#include "gnhdynad.intfb.h"
#include "gnhgrp.intfb.h"
#include "gnhgrpad.intfb.h"
#include "gnhsimad.intfb.h"
#include "gpcty.intfb.h"
#include "gpctyad.intfb.h"
#include "gpgeo.intfb.h"
#include "gpgeoad.intfb.h"
#include "gpgrp.intfb.h"
#include "gpgrpad.intfb.h"
#include "gphluv.intfb.h"
#include "gphluvad.intfb.h"
#include "gphlwi.intfb.h"
#include "gphlwiad.intfb.h"
#include "gpinislbad.intfb.h"
#include "gpmpfc.intfb.h"
#include "gpmpfc_gmvs.intfb.h"
#include "gppref.intfb.h"
#include "gpprefad.intfb.h"
#include "gppreh.intfb.h"
#include "gpprehad.intfb.h"
#include "gprcp.intfb.h"
#include "gprcpad.intfb.h"
#include "gprt.intfb.h"
#include "gprtad.intfb.h"
#include "gpspv.intfb.h"
#include "gpspvad.intfb.h"
#include "gptf2ad.intfb.h"
#include "gpxyb.intfb.h"
#include "gpxybad.intfb.h"
#include "lacdynad.intfb.h"
#include "mf_physad.intfb.h"
#include "rdittrajm.intfb.h"
#include "rdnhtrajm.intfb.h"
#include "rdphtrajm.intfb.h"
#include "rdphtrsf.intfb.h"
#include "vdiflczad.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('CPGAD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'CPGAD') CALL ABOR1('CPGAD: BAD NUMBER OF ARGUMENTS!')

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
 & LLNOTR.AND.(CDCONF == 'S')  

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

! Adiabatic NNMI iteration
LLADNMI= CDCONF == 'E' .OR. CDCONF == 'F'

IST =1
IEND=KNUMB
ISTC =1
IENDC=KNUMBE

ZDUM(:,:)=0.0_JPRB
ZDUMSPT(:)=0.0_JPRB

!*       1.3    Time dimension.
!               ---------------

ZDT=0.0_JPRB
ZDTPHY=0.0_JPRB
ZTE=0.0_JPRB
IF    (CDCONF == 'A'.OR.CDCONF == 'S')THEN
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=1.0_JPRB
ELSEIF(CDCONF == 'E'.OR.CDCONF == 'F') THEN
  ZDT=1.0_JPRB
  ZDTPHY=0.0_JPRB
  ZTE=0.0_JPRB
ENDIF

!*       1.3    Non-hydrostatic array indexes (perturb.)
!               ----------------------------------------

!  * pointers for (ZP)GPNH buffer (jv 03/2002)

IF (LNHDYN) THEN
  ! * if lpc_notr=true, lpc_full=true or lpc_xidt=true:
  !   not yet coded for case lgwadv=true (in this case the
  !   buffer associated with MGPNH_VD contains interlayer data).
  !   Remark: ald/adiab/estr_pointers.F90 has to be renamed
  !   into arp/setup/sugpnh.F90 (called by SUSC2B at the same location
  !   as SUSLB) in the future, and a test has to be done that the
  !   pointers which are used are between 1 and NFGPNH.
  CALL ESTR_POINTERS(MGPNH,MGPNH_Y,MGPNH_RR,MGPNH_GL,MGPNH_GM,MGPNH_WW,&
   & MGPNH_U , MGPNH_V , MGPNH_T, MGPNH_SPD, MGPNH_SVD, MGPNH_SP &
   & )
  CALL ESTR_POINTERS(MGPNH5,MGPNH_Y5,MGPNH_RR5,MGPNH_GL5,MGPNH_GM5,MGPNH_WW5,&
   & MGPNH_U5,MGPNH_V5,MGPNH_T5,MGPNH_SPD5,MGPNH_SVD5,MGPNH_SP5 &
   & )
ENDIF

!     ------------------------------------------------------------------

!*       2.    Allocations.
!              ------------

!*       2.1    Non-hydrostatic array allocation (iteration)
!               --------------------------------------------

IF (LNHDYN) THEN
  IF (.NOT.ALLOCATED(ZGPNH)) ALLOCATE(ZGPNH(NPROMA,NFGPNH))
  IF (.NOT.ALLOCATED(ZGPNH5)) ALLOCATE(ZGPNH5(NPROMA,NFGPNH))
ENDIF

!*       2.2    Allocation of local NHS arrays (iteration)
!               ------------------------------------------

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

!*       2.3    NHS iteration: local save
!               -------------------------
! this preliminary copy is done to avoid overwriting of the input P.T5 .
! the P.T5 should be kept when exiting cpgad at corrector step
! (needed since P.T5 are given through a global module array by scan2mad) .
!cf

  ZGPUT5(:,:)=PGMV5(:,:,YT5%MU)
  ZGPVT5(:,:)=PGMV5(:,:,YT5%MV)
  ZGPTT5(:,:)=PGMV5(:,:,YT5%MT)
  ZGPSVDT5(:,:)=PGMV5(:,:,YT5%MSVD)
  ZGPVORT5(:,:)=PGMV5(:,:,YT5%MVOR)
  ZGPDIVT5(:,:)=PGMV5(:,:,YT5%MDIV)
  ZGPUT5L(:,:)=PGMV5(:,:,YT5%MUL)
  ZGPVT5L(:,:)=PGMV5(:,:,YT5%MVL)
  ZGPSPT5(:)=PGMV5S(:,YT5%MSP)

ENDIF

!     ------------------------------------------------------------------

!*       3.    Gridpoint computations for the trajectory
!              -----------------------------------------

! !!! Part 3 of cpgad.F90 must remain identical to part 3 of cpgtl.F90.
!     (must be put in a future cpg5_gp.F90 which will be called from
!     both cpgtl.F90 and cpgad.F90).

!*       3.0    Geographical derivatives of orography
!               -------------------------------------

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
!               --------------------------------------------

IF (LNHDYN)  ZGPNH5(:,:)=1.0_JPRB

!*       3.1.5    NHS iteration: corrective step: read trajectory
!                 -----------------------------------------------

IF (LLNHSITER.AND.LTRAJNH) THEN

  IITFIELDS=13*NFLEVG+1
  CALL RDITTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IITFIELDS,&
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MSVD),&
   & ZGPNH5(1,MGPNH_Y5),ZGPNH5(1,MGPNH_RR5),&
   & ZGPNH5(1,MGPNH_GL5),ZGPNH5(1,MGPNH_GM5),ZGPNH5(1,MGPNH_WW5),&
   & PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
   & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),PGMV5S(1,YT5%MSP))  

ENDIF

!*       3.2    Read stored model trajectory at t-dt
!               ------------------------------------

! switch off most of T-DT in case where we are in the NHS iteration

IF (.NOT.LLNHSITER) THEN

! simplified physics

  IF (LTRAJPS .AND. .NOT. LLADNMI) THEN
    IFIELDS=NG3D95*NFLEVG+NG2D95
    CALL RDPHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
     & ZUT95,ZVT95,ZTT95,ZQT95,ZPSPT95)  
    CALL RDPHTRSF(NSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,ZQS,ZTS,ZSNS)
    I_KSTEP=NSTEP+1
    CALL RDPHTRSF(I_KSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,ZQS1,ZTS1,ZSNS1)

  ENDIF

! NHS predictive step

  IF (LNHDYN.AND.LTRAJNH) THEN
    INHFIELDS=NG3NH95*NFLEVG+1
    CALL RDNHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,INHFIELDS,&
     & ZSPDT95,ZSVDT95,ZVORT95,ZDIVT95,ZUT95L,ZVT95L,&
     & ZUT95,ZVT95,ZTT95,ZPSPT95)  
  ENDIF

ENDIF

!*       3.3    Get surface variables from incore traj
!               --------------------------------------

IBLK=(KSTGLO-1)/NPROMA+1
IF (.NOT.LLNHSITER.AND.(LSIMPH.OR.LSPHLC)) THEN
  CALL GET_TRAJ_SFC(ZGP5,ZGP5CST,NSTEP,IBLK,IST,IEND)
ENDIF

!*       3.4    Map factor
!               ----------

IF(LLSTR) THEN

  IFLAG=0

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   & LLNHSITER,IST,IEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),&
   & PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),&
   & PGMV5(1,1,YT5%MSPDL),PGMV5(1,1,YT5%MSPDM),&
   & PGMV5(1,1,YT5%MSVDL),PGMV5(1,1,YT5%MSVDM),&
   & ZDUM,ZDUM,&
   & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
   & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),PGMV5(1,1,YT5%MVOR),&
   & ZDUM,ZDUM,ZDUM,&
   & PGFL5,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC')  

  CALL GPMPFC_GMVS(&
   ! --- INPUT ---------------------------------------------------------
   & CDCONF,LLNHSITER,IST,IEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
   & ZDUMSPT,ZDUMSPT,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC_GMVS')

ENDIF

!*       3.5    surface pressure variable and surface variables.
!               ------------------------------------------------

CALL GPSPV(CDCONF,LLNHSITER,LLADNMI,.TRUE.,IST,IEND,&
 & PGMV5S(1,YT5%MSP),PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
 & ZPSPT95,ZDUMSPT,ZDUMSPT,&
 & ZPRE5,ZPRE5L,ZPRE5M,&
 & ZPRE95,ZDUMSPT,ZDUMSPT,&
 & 'GPSPV')

! Initialize auxillary variables
! ------------------------------

!*       3.6    Compute pressure
!               ----------------

CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE5)
IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
   & (LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN  
  CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE95)
ENDIF

!*       3.7    Compute auxillary arrays related to the vertical
!               ------------------------------------------------

CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC,&
 & ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
 & ZRPRE5,ZRPP5)  

!*       3.8    Compute pressure at full levels
!               -------------------------------

CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPRE5,ZPRE5F)

!*       3.9    Case of finite elements
!               -----------------------

IF(LVERTFE) THEN
  DO JLEV = 1, NFLEVG
    DO JROF = IST,IEND
      ZRPREF5(JROF,JLEV)=1.0_JPRB/ZPRE5F(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!*       3.10/3.11    t-dt auxillary arrays
!                     ---------------------

IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
   & (LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN  
  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC,&
   & ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZALPH95,&
   & ZRTGR95,ZRPRE95,ZRPP95)  
  CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH95,ZPRE95,ZPRE95F)
ENDIF

IF (.NOT.LLNHSITER) THEN

!*       3.12   Compute R, Cp and Kappa
!               -----------------------

  CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PGFL5(1,1,YQ%MP5),ZDUM,ZDUM,ZCP5,ZR5,ZKAP5)
  IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
    CALL GPRCP(NPROMA,IST,IEND,NFLEVG,ZQT95,ZQIT95,ZQLT95,ZCP95,ZR95,ZKAP95)
  ENDIF

!*       3.13   Compute reduced NHS "R"
!               -----------------------

  IF(LNHDYN) THEN
    DO JLEV = 1, NFLEVG
      DO JROF = IST,IEND
        ZRRED5(JROF,JLEV) = ZR5(JROF,JLEV)/(1.0_JPRB+PGMV5(JROF,JLEV,YT5%MSPD)*&
         & SITLAF(JLEV)/ZPRE5F(JROF,JLEV))  

        IF(.NOT.LTWOTL.AND.LSIMPH) THEN
          ZRRED95(JROF,JLEV) = ZR95(JROF,JLEV)/(1.0_JPRB+ZSPDT95(JROF,JLEV)&
           & *SITLAF(JLEV)/ZPRE95F(JROF,JLEV))  

        ENDIF
        ZRTR5(JROF,JLEV)  = ZRRED5(JROF,JLEV)*PGMV5(JROF,JLEV,YT5%MT)
      ENDDO
    ENDDO
  ENDIF

!*       3.14   Solve continuity equation
!               -------------------------

  CALL GPCTY(LLVERCOR,NPROMA,IPROMVC,IST,IEND,NFLEVG,VDELB,VBH,&
   & PGMV5(1,1,YT5%MU)  ,PGMV5(1,1,YT5%MV),&
   & PGMV5(1,1,YT5%MDIV),ZEVT0,LRUBC,&
   & ZDELP5(1,1)  ,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,ZPRE5L,ZPRE5M,&
   & ZVCRSSA5F,ZVCRSSA5H,ZVCASRS5F,ZVCASRS5H,ZVCRSSA5FL,ZVCRSSA5FM,&
   & ZEVEL5,ZVVEL5,ZSDIV5,ZSDVBC5,ZDIVP5,ZRPREF5,&
   & 'GPCTY')  

!*       3.15   Computations of RT and its derivatives
!               --------------------------------------

  CALL GPRT(LSPRT,NPROMA,IST,IEND,NFLEVG,RD,RV,ZR5,&
   & PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MTL),&
   & PGMV5(1,1,YT5%MTM),PGFL5(1,1,YQ%MP5L),PGFL5(1,1,YQ%MP5M),&
   & ZRT5,ZRT5L,ZRT5M,'GPRT')  

!*       3.16/3.17   Integrate Hydrostatics
!                    ----------------------

  DO JROF=IST,IEND
    ZPHI5(JROF,NFLEVG)=POROG(JROF)
    IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
      ZPHI95(JROF,NFLEVG)=POROG(JROF)
    ENDIF
  ENDDO

  IF(LNHDYN) THEN
    CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI5,ZPHIF5,&
     & PGMV5(1,1,YT5%MT),ZRRED5,ZLNPR5,ZALPH5)  
    IF(.NOT.LTWOTL.AND.LSIMPH) THEN
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG,&
       & ZPHI95,ZPHIF95,ZTT95,ZRRED95,ZLNPR95,ZALPH95)  
    ENDIF
  ELSE
    CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI5,ZPHIF5,&
     & PGMV5(1,1,YT5%MT),ZR5,ZLNPR5,ZALPH5)  
    IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG,&
       & ZPHI95,ZPHIF95,ZTT95,ZR95,ZLNPR95,ZALPH95)  
    ENDIF
  ENDIF

! end of test on llnhsiter

ENDIF

!*       3.18/3.19   Compute half-level winds for non-hydrostatic
!                    --------------------------------------------

IF(LNHDYN) THEN
  IF (.NOT.LLNHSITER) THEN
    CALL GPHLWI(NPROMA,IST,IEND,ZLNPR5,ZALPH5,ZWW5,'GPHLWI')
    CALL GPHLUV(NPROMA,IST,IEND,PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),&
     & ZLHU5,ZLHV5,ZWW5, &
     & ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM, &
     & PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL), &
     & ZALPH5,PGMV5(1,1,YT5%MT),ZRRED5,'GPHLUV')  
    IF (.NOT.LTWOTL) THEN
      CALL GPHLUV(NPROMA,IST,IEND,ZUT95,ZVT95,ZLHU95,ZLHV95,ZWW5,&
       & ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM,&
       & ZVORT95,ZDIVT95,ZUT95L,ZVT95L,&
       & ZALPH95,ZTT95,ZRRED95,'GPHLUV')  
    ENDIF

  ELSE
    CALL GPHLUV(NPROMA,IST,IEND,PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),&
     & ZLHU5,ZLHV5,ZGPNH5(1,MGPNH_WW5), &
     & ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM, &
     & PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL), &
     & ZALPH5,PGMV5(1,1,YT5%MT),ZGPNH5(1,MGPNH_RR5),'GPHLUV')  
  ENDIF
ENDIF

!*       3.20   Computation of the pressure force
!               ---------------------------------

IF (.NOT.LLNHSITER) THEN

  IF(LNHDYN) THEN

    CALL GNHGRP(NPROMA ,IST    ,IEND   ,NFLEVG  ,VC ,VBH,&
     & ZRTR5  ,ZRT5L  ,ZRT5M  ,ZPRE5L ,ZPRE5M,&
     & ZRPP5  ,ZLNPR5 ,ZALPH5 ,ZPRE5  ,ZOROGL ,ZOROGM,&
     & ZPRE5F ,ZOROGLL,ZOROGMM,ZOROGLM,&
     & PGMV5(1,1,YT5%MSPDL) ,PGMV5(1,1,YT5%MSPDM),&
     & PGMV5(1,1,YT5%MVOR) ,PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MSVD)  ,PGMV5(1,1,YT5%MSVDL) ,PGMV5(1,1,YT5%MSVDM),&
     & ZDUM   ,ZDUM   ,ZDUM,&
     & PGMV5(1,1,YT5%MU)   ,PGMV5(1,1,YT5%MUL),&
     & PGMV5(1,1,YT5%MV)   ,PGMV5(1,1,YT5%MVL)  ,PGMV5(1,1,YT5%MSPD),&
     & ZRDELP5,PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),ZRTGR5,&
     & SITLAF ,SIDPHI ,SITLAH,&
     & ZDUM   ,ZDUM   ,ZGPHL5 ,ZGPHM5 ,ZGRAWL5,ZGRAWM5,&
     & 'GNHGRP')  

  ELSE

    IF (LVERCOR) CALL ABOR1('CPGTL: LVERCOR NOT YET CODED !')
    CALL GPGRP(.FALSE.,.FALSE.,&
     & NPROMA,NPROMVC,IST,IEND,NFLEVG,VC,VBH,&
     & ZRT5  ,ZRT5L ,ZRT5M ,ZPRE5L,ZPRE5M,&
     & ZRPRE5,ZRPP5,ZLNPR5,ZDUM,ZDUM,ZALPH5,ZDUM,ZDUM,&
     & ZOROGL,ZOROGM,&
     & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
     & ZSGRT5L,ZSGRT5M,ZRPREF5,&
     & 'GPGRP')  
  ENDIF

! end of test on llnhsiter

ENDIF

!     ------------------------------------------------------------------

!*       7.    Final part of vector gridpoint operations.
!              ------------------------------------------

! !!! Part 7 of cpgad.F90 will go in the new routine cpg_end_ad.F90 in the future.

!*       7.9    Initialization of NHS pert array (iteration)
!               --------------------------------------------

IF (LNHDYN)  ZGPNH(:,:)=0.0_JPRB

!*       7.8    Read NHS array from buffer
!               --------------------------

IF (LNHDYN) THEN
  IF (NCURRENT_ITER < NSITER) THEN
    CALL SC2RDG(GPNHBUF,IPCT,KSTGLO,ISTC,IENDC,ZGPNH)
  ENDIF
ENDIF

!*       7.7    Adjoint for setting the strangers in NHS
!               ----------------------------------------

IF (LNHDYN) THEN
  ZD3Y(:,:)   = 0.0_JPRB
  ZRRED0(:,:) = 0.0_JPRB
  ZGPHL(:,:)  = 0.0_JPRB
  ZGPHM (:,:) = 0.0_JPRB
  ZWW0(:,:)   = 0.0_JPRB
ENDIF

IF(LLNHSFIRST) THEN
  DO JLEV=NFLEVG,1,-1
    DO JROF=IEND,IST,-1
      ZD3Y  (JROF,JLEV  )=ZD3Y  (JROF,JLEV  )+ZGPNH(JROF,MGPNH_Y+JLEV-1)
      ZGPNH(JROF,MGPNH_Y+JLEV-1)=0.0_JPRB
      ZRRED0(JROF,JLEV  )=ZRRED0(JROF,JLEV  )+ZGPNH(JROF,MGPNH_RR+JLEV-1)
      ZGPNH(JROF,MGPNH_RR+JLEV-1)=0.0_JPRB
      ZGPHL (JROF,JLEV-1)=ZGPHL (JROF,JLEV-1)+ZGPNH(JROF,MGPNH_GL+JLEV-1)
      ZGPNH(JROF,MGPNH_GL+JLEV-1)=0.0_JPRB
      ZGPHM (JROF,JLEV-1)=ZGPHM (JROF,JLEV-1)+ZGPNH(JROF,MGPNH_GM+JLEV-1)
      ZGPNH(JROF,MGPNH_GM+JLEV-1)=0.0_JPRB
      ZWW0  (JROF,JLEV  )=ZWW0  (JROF,JLEV  )+ZGPNH(JROF,MGPNH_WW+JLEV-1)
      ZGPNH(JROF,MGPNH_WW+JLEV-1)=0.0_JPRB
    ENDDO
  ENDDO
ENDIF

! switch off most of T-DT in case where we are in the NHS iteration

IF (.NOT.LLNHSITER) THEN

!*       7.6    Read or Set initial t-dt increments/write to work files
!               -------------------------------------------------------

  IF(.NOT.LLLSTEP) THEN
  ELSE
! SET T9 PART OF GMV AND GFL TO ZERO ????    
  ENDIF

! end of test on llnhsiter

ENDIF

!*       7.4    Set local sensitivities to zero for the start
!               ---------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    ZRT0  (JROF,JLEV)=0.0_JPRB
    ZRT0L (JROF,JLEV)=0.0_JPRB
    ZRT0M (JROF,JLEV)=0.0_JPRB
    ZPRE0F(JROF,JLEV)=0.0_JPRB
    ZRDELP0(JROF,JLEV)=0.0_JPRB
    ZLNPR0(JROF,JLEV)=0.0_JPRB
    ZALPH0(JROF,JLEV)=0.0_JPRB
    ZRTGR0(JROF,JLEV)=0.0_JPRB
    ZRPRE0(JROF,JLEV)=0.0_JPRB
    ZRPREF0(JROF,JLEV)=0.0_JPRB
    ZRPP0 (JROF,JLEV)=0.0_JPRB
    ZR0(JROF,JLEV)=0.0_JPRB
    ZCP0(JROF,JLEV)=0.0_JPRB
    ZKAP0(JROF,JLEV)=0.0_JPRB
    ZPHIF0(JROF,JLEV)=0.0_JPRB
    ZVVEL0(JROF,JLEV)=0.0_JPRB
    ZDIVP0(JROF,JLEV)=0.0_JPRB
    ZKENE0(JROF,JLEV)=0.0_JPRB
    ZPRE9F(JROF,JLEV)=0.0_JPRB
    ZRDELP9(JROF,JLEV)=0.0_JPRB
    ZLNPR9(JROF,JLEV)=0.0_JPRB
    ZALPH9(JROF,JLEV)=0.0_JPRB
    ZRTGR9(JROF,JLEV)=0.0_JPRB
    ZRPRE9(JROF,JLEV)=0.0_JPRB
    ZRPP9 (JROF,JLEV)=0.0_JPRB
    ZR9(JROF,JLEV)=0.0_JPRB
    ZCP9(JROF,JLEV)=0.0_JPRB
    ZKAP9(JROF,JLEV)=0.0_JPRB
    ZSGRTL(JROF,JLEV)=0.0_JPRB
    ZSGRTM(JROF,JLEV)=0.0_JPRB
    ZPHIF9(JROF,JLEV)=0.0_JPRB
  ENDDO
ENDDO
DO JLEV=0,NFLEVG
  DO JROF=IST,IEND
    ZPRE0(JROF,JLEV)=0.0_JPRB
    ZDELP0(JROF,JLEV)=0.0_JPRB
    ZPHI0(JROF,JLEV)=0.0_JPRB
    ZEVEL0(JROF,JLEV)=0.0_JPRB
    ZSDIV0(JROF,JLEV)=0.0_JPRB
    ZPRE9(JROF,JLEV)=0.0_JPRB
    ZDELP9(JROF,JLEV)=0.0_JPRB
    ZPHI9(JROF,JLEV)=0.0_JPRB
  ENDDO
ENDDO

IF (LNHDYN) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZRTR0(JROF,JLEV)=0.0_JPRB
      ZRRED9(JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDDO
  DO JLEV=0,NFLEVG
    DO JROF=IST,IEND
      ZGRAWL(JROF,JLEV)=0.0_JPRB
      ZGRAWM(JROF,JLEV)=0.0_JPRB
      ZLHU0(JROF,JLEV)=0.0_JPRB
      ZLHV0(JROF,JLEV)=0.0_JPRB
      ZLHU9(JROF,JLEV)=0.0_JPRB
      ZLHV9(JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDDO
ENDIF

DO JROF=IST,IEND
  ZPRE0L(JROF)=0.0_JPRB
  ZPRE0M(JROF)=0.0_JPRB
ENDDO

IF (LSIMPH.AND..NOT.LLADNMI) THEN

  DO JLEV = 1, NFLEVG
    DO JROF = IST, IEND
      ZQIT9(JROF,JLEV)=0.0_JPRB
      ZQLT9(JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDDO

ENDIF

!*       7.3    division by map factor: pert.
!               -----------------------------

IF(LLSTR) THEN

  IFLAG=1

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   & LLNHSITER,IST,IEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),&
   & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
   & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),&
   & ZDUM,ZDUM,&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MDIV),&
   & PGMV(1,1,YT9%MTL),PGMV(1,1,YT9%MTM),&
   & PGMV(1,1,YT9%MSPDL),PGMV(1,1,YT9%MSPDM),&
   & PGMV(1,1,YT9%MSVDL),PGMV(1,1,YT9%MSVDM),&
   & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MVOR),&
   & PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),PGMV(1,1,YT9%MVOR),&
   & PGFL,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC')  

  CALL GPMPFC_GMVS(&
   ! --- INPUT ---------------------------------------------------------
   & CDCONF,LLNHSITER,IST,IEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
   & PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC_GMVS')

ENDIF

!     ------------------------------------------------------------------

!*       6.    Dynamics.
!              ---------

! !!! Part 6 of cpgad.F90 will go in the new routine cpg_dyn_ad.F90 in the future.

!*       6.3    simplified physics.
!               -------------------

IF (CDCONF /= 'E'.AND.CDCONF /= 'F'.AND.LSPHLC.AND..NOT.LLNHSITER) THEN

  IF (LTWOTL) THEN
    CALL VDIFLCZAD (IST,IEND,NPROMA,NFLEVG,&
     & ZDT,&
     & ZGP5CST(1,MVFITM5 ),&
     & ZPHI5,&
     & ZPHIF5,ZCP5,ZR5,ZRDELP5,&
     & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),ZPRE5,&
     & ZPHI0,&
     & ZPHIF0,ZCP0,ZR0,ZRDELP0,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),ZPRE0,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
  ELSE
    CALL VDIFLCZAD (IST,IEND,NPROMA,NFLEVG,&
     & ZDT,&
     & ZGP5CST(1,MVFITM5 ),&
     & ZPHI5,&
     & ZPHIF5,ZCP5,ZR5,ZRDELP5,&
     & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),ZPRE5,&
     & ZPHI0,&
     & ZPHIF0,ZCP0,ZR0,ZRDELP0,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),ZPRE0,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
  ENDIF
ENDIF

IF(LLNHSITER) THEN

!*       6.1    NHS iteration: corrective step
!               ------------------------------
!*             corrector computation

  CALL GNHSIMAD(IST,IEND,&
   & ZOROGL,ZOROGM,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MSVD),&
   & ZLHU0,ZLHV0,ZLNPR0,&
   & ZGPNH(1,MGPNH_Y),ZGPNH(1,MGPNH_RR),ZGPNH(1,MGPNH_GL),ZGPNH(1,MGPNH_GM),&
   & PGMVT1(1,1,YT1%MSPD),&
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MSVD),&
   & ZLHU5,ZLHV5,ZLNPR5,&
   & ZGPNH5(1,MGPNH_Y5),ZGPNH5(1,MGPNH_RR5),ZGPNH5(1,MGPNH_GL5),ZGPNH5(1,MGPNH_GM5))  

ELSEIF(LSLAG) THEN

!*       6.2   Semi-lagrangian scheme 
!              ----------------------

! First collapse the surface pressure increments to a 2-D field
! (C0 -> SP9) - from improved vectorization in LARCINAD
  PB1(IST:IEND,MSLB1SP9)=0.0_JPRB
  DO JLEV=1,NFLEVG
    PB1(IST:IEND,MSLB1SP9)=PB1(IST:IEND,MSLB1SP9)&
     & +PB1(IST:IEND,MSLB1C0-NFLSA+JLEV)  
  ENDDO

  CALL LACDYNAD(CDCONF,NPROMA,IST,IEND,ZDT,&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGFL,&
   & PGMV(1,1,YT0%MDIV),PGMVS(1,YT0%MSP),&
   & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
   & ZPRE0,&
   & ZKAP0,&
   & ZDELP0,ZRDELP0,ZEVEL0,ZVVEL0,ZSGRTL,ZSGRTM,&
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),PGFL5,&
   & PGMV5(1,1,YT5%MDIV),PGMV5S(1,YT5%MSP),PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
   & ZPRE5,ZKAP5,ZDELP5,ZRDELP5,ZEVEL5,ZVVEL5,&
   & PGM,PRCORI,ZGOMVRL,ZGOMVRM,&
   & POROG,ZOROGL,ZOROGM,&
   & PGMV(1,1,YT9%MEDOT),PGMV(1,1,YT9%MUNL),PGMV(1,1,YT9%MVNL),&
   & PGMV(1,1,YT9%MTNL),PGMV(1,1,YT9%MSPNL),&
   & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9),&
   & PB1(1,MSLB1GFL9),&
   & PB1(1,MSLB1C9),&
   & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0),&
   & PB1(1,MSLB1SP9),&
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
   & PGMVT1S(1,YT1%MSP),&
   & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),&
   & PB1(1,MSLB1UR9),PB1(1,MSLB1VR9),&
   & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
   & PB2(1,MSLB2SPSI),&
   & PB1(1,MSLB1UP9),PB1(1,MSLB1VP9),PB1(1,MSLB1TP9),&
   & PB1(1,MSLB1GFLP9),&
   & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),PB2(1,MSLB2WRL),&
   & 'LACDYNAD')  

ELSE

  IF(LNHDYN) THEN

!*       6.5   Eulerian scheme : NHS
!              ---------------------

    CALL GNHDYNAD(CDCONF,NPROMA,IST,IEND,ZDT,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
     & PGFL,PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MTL),&
     & PGMVS(1,YT0%MSPL),ZOROGL,ZOROGM,&
     & PGMV(1,1,YT0%MTM),PGMVS(1,YT0%MSPM),ZOROGLL,ZOROGMM,ZOROGLM,&
     & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT0%MSVD),ZRRED0,ZLHU0,ZLHV0,&
     & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
     & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MDIV),&
     & PGMV(1,1,YT9%MT),PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),ZLHU9,ZLHV9,&
     & PGMV(1,1,YT9%MTL),PGMVS(1,YT9%MSPL),&
     & PGMV(1,1,YT9%MSPDL),PGMV(1,1,YT9%MSVDL),&
     & PGMV(1,1,YT9%MTM),PGMVS(1,YT9%MSPM),&
     & PGMV(1,1,YT9%MSPDM),PGMV(1,1,YT9%MSVDM),&
     & PRCORI,PGM,PRATATH,PRATATX,ZSDIV0,ZKENE0,ZEVEL0,ZVVEL0,&
     & ZSGRTL,ZSGRTM,ZGPHL,ZGPHM,ZGRAWL,ZGRAWM,&
     & ZPRE0,ZPRE0F,ZRDELP0,ZLNPR0,ZLNPR9,ZALPH0,ZRTR0,ZKAP0,&
     & PGMVT1(1,1,YT1%MU) ,PGMVT1(1,1,YT1%MV) ,PGMVT1(1,1,YT1%MT),&
     & PGFLT1,&
     & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),PGMVT1S(1,YT1%MSP),&
     & ZD3Y,&
     & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
     & PB2(1,MSLB2SPSI),PB2(1,MSLB2PDSI),&
     & PB2(1,MSLB2VDSI),&
     & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),&
     & PGFL5,PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),PGMV5(1,1,YT5%MTL),&
     & PGMV5(1,1,YT5%MTM),&
     & PGMV5(1,1,YT5%MSPD),PGMV5(1,1,YT5%MSVD),ZRRED5,ZLHU5,ZLHV5,&
     & PGMV5(1,1,YT5%MSPDL),PGMV5(1,1,YT5%MSPDM),&
     & PGMV5(1,1,YT5%MSVDL),PGMV5(1,1,YT5%MSVDM),&
     & ZUT95,ZVT95,ZDIVT95,ZTT95,ZSPDT95,ZSVDT95,ZLHU95,ZLHV95,&
     & ZSDVBC5,ZEVEL5,ZVVEL5,ZGPHL5,ZGPHM5,ZGRAWL5,ZGRAWM5,&
     & ZPRE5,ZPRE5F,ZRDELP5,ZLNPR5,ZLNPR95,ZALPH5,ZRTR5,ZKAP5,&
     & ZD3Y5 )  
  ELSE

!*       6.6   Eulerian scheme : Hydrostatic
!              -----------------------------

    CALL CPDYNAD(CDCONF,&
     & IST,IEND,ZDT,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
     & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
     & PGFL,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
     & PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MTL),PGMV(1,1,YT9%MTM),&
     & PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
     & PRCORI,PGM,PRATATH,PRATATX,ZSDIV0,ZKENE0,ZEVEL0,ZVVEL0,ZSGRTL,ZSGRTM,&
     & ZPRE0,ZRDELP0,ZKAP0,&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),&
     & PGMVT1(1,1,YT1%MT),PGMVT1S(1,YT1%MSP),&
     & PGFLT1,&
     & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
     & PB2(1,MSLB2SPSI),&
     & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),&
     & PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),&
     & PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),&
     & PGFL5,&
     & ZSDVBC5,ZEVEL5,ZVVEL5,ZPRE5,ZRDELP5,ZKAP5,&
     & 'CPDYNAD')  
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    Call physics.
!              -------------

!*       5.1  Call simplified physics
!             -----------------------

IF (LSIMPH.AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN
!       * IGL3: first DM-local lat index of the current NPROMA-packet.
  IGL3=NGPLAT(KOFF)-NFRSTLOFF
  
!       * IGL4: last DM-local lat index of the current NPROMA-packet.
  IGL4=NGPLAT(IEND+KSTGLO-1)-NFRSTLOFF

  CALL MF_PHYSAD &
   & (IST,IEND,IPCT,IGL3,IGL4,KOFF,KSTGLO,LRETCFOU,ZDTPHY, &
   & PGELAM,PGEMU,PGM,POROG, &
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
   & PGFL(1,1,YQ%MP),PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM), &
   & ZCP0,ZDELP0,ZRDELP0,ZPHI0,ZPHIF0,ZPRE0,ZPRE0F,ZEVEL0, &
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),PGFL(1,1,YQ%MP9), &
   & ZCP9,ZDELP9,ZRDELP9,ZPHI9,ZPHIF9,ZPRE9,ZPRE9F, &
   & ZQS,ZQS1,ZSNS,ZTS,ZTS1, &
   & PB1,PGMVT1,PGFLT1, &
   & IFIELDS, &
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MT),&
   & PGFL5(1,1,YQ%MP5),PGFL5(1,1,YQ%MP5L),PGFL5(1,1,YQ%MP5M), &
   & ZCP5,ZDELP5,ZRDELP5,ZPHI5,ZPHIF5,ZPRE5,ZPRE5F,ZEVEL5, &
   & ZUT95,ZVT95,ZTT95,ZQT95, &
   & ZCP95,ZDELP95,ZRDELP95,ZPHI95,ZPHIF95,ZPRE95,ZPRE95F, &
   & ZGP5CST,'MF_PHYSAD')  

ENDIF

!     ------------------------------------------------------------------

!*       4.    Gridpoint computations before physics for perturbations
!              at t-dt and t
!              -------------------------------------------------------

! !!! Part 4 of cpgad.F90 will go in the new routine cpg_gp_ad.F90 in the future.

!*       4.26   Retrieve sensitivities from the PB2 buffer
!               ------------------------------------------

IF (.NOT.LLNHSITER) THEN

  CALL GPINISLBAD(CDCONF,IST,IEND,ZTE,&
   & PGMV(1,1,YT0%MU)    ,PGMV(1,1,YT0%MV)     ,PGMV(1,1,YT0%MT)     ,PGFL,&
   & PGMV(1,1,YT0%MSPD)  ,PGMV(1,1,YT0%MSVD)   ,PGMVS(1,YT0%MSP),&
   & PGMV(1,1,YT9%MU)    ,PGMV(1,1,YT9%MV)     ,PGMV(1,1,YT9%MT),&
   & PGMV(1,1,YT9%MSPD)  ,PGMV(1,1,YT9%MSVD)   ,PGMVS(1,YT9%MSP),&
   & ZDUM    ,ZDUM     ,ZDUM,&
   & PGMVT1(1,1,YT1%MU)  ,PGMVT1(1,1,YT1%MV)   ,PGMVT1(1,1,YT1%MT)  ,PGFLT1,&
   & PGMVT1(1,1,YT1%MSPD)  ,PGMVT1(1,1,YT1%MSVD),&
   & PGMVT1S(1,YT1%MSP),&
   & ZDUM    ,ZDUM     ,ZDUM,&
   & 'GPINISLBAD')  

ENDIF

IF (.NOT.LLNHSITER) THEN

!*       4.25   Computation of the pressure force
!              ----------------------------------

  IF(LNHDYN) THEN
    CALL GNHGRPAD(NPROMA ,IST    ,IEND   ,NFLEVG  ,VC ,VBH,&
     & ZRTR0  ,ZRT0L  ,ZRT0M  ,ZPRE0L ,ZPRE0M,&
     & ZRPP0  ,ZLNPR0 ,ZALPH0 ,ZPRE0  ,ZOROGL ,ZOROGM,&
     & ZPRE0F ,ZOROGLL,ZOROGMM,ZOROGLM,&
     & PGMV(1,1,YT0%MSPDL) ,PGMV(1,1,YT0%MSPDM),&
     & PGMV(1,1,YT0%MVOR) ,PGMV(1,1,YT0%MDIV),&
     & PGMV(1,1,YT0%MSVDL) ,PGMV(1,1,YT0%MSVDM),&
     & PGMV(1,1,YT0%MU)   ,PGMV(1,1,YT0%MUL),&
     & PGMV(1,1,YT0%MV)   ,PGMV(1,1,YT0%MVL)  ,PGMV(1,1,YT0%MSPD),&
     & ZRDELP0,ZRTGR0 ,SITLAF ,SIDPHI ,SITLAH,&
     & ZSGRTL ,ZSGRTM ,ZGPHL  ,ZGPHM  ,ZGRAWL ,ZGRAWM,&
     & ZRTR5  ,ZRT5L  ,ZRT5M  ,ZPRE5L ,ZPRE5M,&
     & ZRPP5  ,ZLNPR5 ,ZALPH5 ,ZPRE5,&
     & ZPRE5F ,PGMV5(1,1,YT5%MSPDL) ,PGMV5(1,1,YT5%MSPDM),&
     & PGMV5(1,1,YT5%MVOR) ,PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MSVDL) ,PGMV5(1,1,YT5%MSVDM),&
     & PGMV5(1,1,YT5%MU)   ,PGMV5(1,1,YT5%MUL),&
     & PGMV5(1,1,YT5%MV)   ,PGMV5(1,1,YT5%MVL)  ,PGMV5(1,1,YT5%MSPD),&
     & ZRDELP5,ZRTGR5,&
     & ZGPHL5 ,ZGPHM5 ,ZGRAWL5,ZGRAWM5,'GNHGRPAD')  
  ELSE
    CALL GPGRPAD(NPROMA,IST,IEND,NFLEVG ,VC    ,VBH,&
     & ZRT5  ,ZRT5L ,ZRT5M ,ZPRE5L,ZPRE5M,&
     & ZRPRE5,ZRPREF5,ZRPP5 ,ZLNPR5,ZALPH5,&
     & ZRT0  ,ZRT0L ,ZRT0M ,ZPRE0L,ZPRE0M,&
     & ZRPRE0,ZRPREF0,ZRPP0 ,ZLNPR0,ZALPH0,&
     & ZSGRTL,ZSGRTM,'GPGRPAD')  
  ENDIF

ENDIF

!*       4.24   Compute half-level winds for non-hydrostatic
!               --------------------------------------------

IF(LNHDYN) THEN
  IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
    CALL GPHLUVAD(NPROMA,IST,IEND,ZUT95,ZVT95,ZLHU95,ZLHV95,ZWW5,&
     & ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM,&
     & ZVORT95,ZDIVT95,ZUT95L,ZVT95L,&
     & ZALPH95,ZTT95,ZRRED95,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),ZLHU9,ZLHV9,ZWW0,&
     & PGMV(1,1,YT9%MVOR),PGMV(1,1,YT9%MDIV),PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),&
     & ZALPH9,PGMV(1,1,YT9%MT),ZRRED9,'GPHLUVAD')  
    CALL GPHLUVAD(NPROMA,IST,IEND,PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),&
     & ZLHU5,ZLHV5,ZWW5,&
     & ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM,&
     & PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),&
     & ZALPH5,PGMV5(1,1,YT5%MT),ZRRED5,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),ZLHU0,ZLHV0,ZWW0,&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),&
     & ZALPH0,PGMV(1,1,YT0%MT),ZRRED0,'GPHLUVAD')  
    CALL GPHLWIAD(NPROMA,IST,IEND,ZLNPR5,ZALPH5,ZWW5,ZLNPR0,ZALPH0,ZWW0,'GPHLWIAD')
  ELSEIF (LTWOTL.AND..NOT.LLNHSITER) THEN
    CALL GPHLUVAD(NPROMA,IST,IEND,PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),&
     & ZLHU5,ZLHV5,ZWW5,&
     & ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM,&
     & PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),&
     & ZALPH5,PGMV5(1,1,YT5%MT),ZRRED5,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),ZLHU0,ZLHV0,ZWW0,&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),&
     & ZALPH0,PGMV(1,1,YT0%MT),ZRRED0,'GPHLUVAD')  
    CALL GPHLWIAD(NPROMA,IST,IEND,ZLNPR5,ZALPH5,ZWW5,ZLNPR0,ZALPH0,ZWW0,'GPHLWIAD')
  ELSE
    CALL GPHLUVAD(NPROMA,IST,IEND,PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),&
     & ZLHU5,ZLHV5,ZGPNH5(1,MGPNH_WW5),&
     & ZOROGL,ZOROGM,ZOROGLL,ZOROGMM,ZOROGLM,&
     & PGMV5(1,1,YT5%MVOR),PGMV5(1,1,YT5%MDIV),&
     & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),&
     & ZALPH5,PGMV5(1,1,YT5%MT),ZGPNH5(1,MGPNH_RR5),&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),ZLHU0,ZLHV0,ZGPNH(1,MGPNH_WW),&
     & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
     & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),&
     & ZALPH0,PGMV(1,1,YT0%MT),ZGPNH(1,MGPNH_RR),'GPHLUVAD')  
  ENDIF
ENDIF

IF (.NOT.LLNHSITER) THEN

!*       4.23   Computes kinetic energy
!               -----------------------

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PGMV(JROF,JLEV,YT0%MU)=PGMV(JROF,JLEV,YT0%MU)+&
       & PGMV5(JROF,JLEV,YT5%MU)*ZKENE0(JROF,JLEV)  
      PGMV(JROF,JLEV,YT0%MV)=PGMV(JROF,JLEV,YT0%MV)+&
       & PGMV5(JROF,JLEV,YT5%MV)*ZKENE0(JROF,JLEV)  
      ZKENE0(JROF,JLEV)=0.0_JPRB
    ENDDO
  ENDDO

!*       4.21/4.22   Integrate Hydrostatics
!                    ----------------------

  IF(LNHDYN) THEN
    IF(.NOT.LTWOTL.AND.LSIMPH) THEN
      CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG,&
       & ZPHI9,ZPHIF9,PGMV(1,1,YT9%MT),ZRRED9,ZLNPR9,ZALPH9,&
       & ZTT95,ZRRED95,ZLNPR95,ZALPH95)  
    ENDIF
    CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG,&
     & ZPHI0,ZPHIF0,PGMV(1,1,YT0%MT),ZRRED0,ZLNPR0,ZALPH0,&
     & PGMV5(1,1,YT5%MT),ZRRED5,ZLNPR5,ZALPH5)  
  ELSE
    IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
      CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG,&
       & ZPHI9,ZPHIF9,PGMV(1,1,YT9%MT),ZR9,ZLNPR9,ZALPH9,&
       & ZTT95,ZR95,ZLNPR95,ZALPH95)  
    ENDIF
    CALL GPGEOAD(NPROMA,IST,IEND,NFLEVG,&
     & ZPHI0,ZPHIF0,PGMV(1,1,YT0%MT),ZR0,ZLNPR0,ZALPH0,&
     & PGMV5(1,1,YT5%MT),ZR5,ZLNPR5,ZALPH5)  
  ENDIF

  DO JROF=IST,IEND
    ZPHI0(JROF,NFLEVG)=0.0_JPRB
    ZPHI9(JROF,NFLEVG)=0.0_JPRB
  ENDDO

!*       4.20   Computations of RT and its derivatives
!               --------------------------------------

  CALL GPRTAD(.FALSE.,NPROMA,IST,IEND,NFLEVG,RD,RV,&
   & ZR5,PGMV5(1,1,YT5%MT),PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),&
   & PGFL5(1,1,YQ%MP5L),PGFL5(1,1,YQ%MP5M),&
   & ZR0,PGMV(1,1,YT0%MT),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGFL(1,1,YQ%MPL),PGFL(1,1,YQ%MPM),ZRT0,ZRT0L,ZRT0M,'GPRTAD')  

!*       4.19   Compute perturbation of vertical velocity
!               -----------------------------------------

  DO JLEV=1,NFLEVG
    ILVVEL=MSLB2VVEL+JLEV-1
    DO JROF=IST,IEND
      ZPRE0F(JROF,JLEV) = ZPRE0F(JROF,JLEV)&
       & +ZVVEL5(JROF,JLEV)*PB2(JROF,ILVVEL)  
      ZVVEL0(JROF,JLEV) = ZVVEL0(JROF,JLEV)&
       & +ZPRE5F(JROF,JLEV)*PB2(JROF,ILVVEL)  
      PB2(JROF,ILVVEL) = 0.0_JPRB
    ENDDO
  ENDDO

!*       4.18   Solve continuity equation
!               -------------------------

  CALL GPCTYAD(NPROMA,IST,IEND,NFLEVG,VDELB,VBH,&
   & PGMV(1,1,YT0%MU)  ,PGMV(1,1,YT0%MV)  ,PGMV(1,1,YT0%MDIV),&
   & ZDELP0(1,1)  ,ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0,&
   & ZPRE0L,ZPRE0M ,ZEVEL0,ZVVEL0,ZSDIV0,&
   & ZDIVP0,ZRPREF0,&
   & PGMV5(1,1,YT5%MU)  ,PGMV5(1,1,YT5%MV)  ,PGMV5(1,1,YT5%MDIV),&
   & ZDELP5(1,1)  ,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
   & ZPRE5L,ZPRE5M,ZSDIV5,ZRPREF5 &
   & )  

!*       4.17   Compute reduced NHS "R"
!               -----------------------

  IF(LNHDYN) THEN
    DO JLEV = 1, NFLEVG
      DO JROF = IST,IEND
        PGMV(JROF,JLEV,YT0%MT)=PGMV(JROF,JLEV,YT0%MT)+&
         & ZRRED5(JROF,JLEV)*ZRTR0(JROF,JLEV)  
        ZRRED0(JROF,JLEV)=ZRRED0(JROF,JLEV)+&
         & PGMV5(JROF,JLEV,YT5%MT)*ZRTR0(JROF,JLEV)  
        ZRTR0(JROF,JLEV)=0.0_JPRB
        IF(.NOT.LTWOTL.AND.LSIMPH) THEN
          ZR9(JROF,JLEV)=ZR9(JROF,JLEV)+ZRRED9(JROF,JLEV)&
           & /(1.0_JPRB+ZSPDT95(JROF,JLEV)*SITLAF(JLEV)/ZPRE95F(JROF,JLEV))  
          PGMV(JROF,JLEV,YT9%MSPD)=PGMV(JROF,JLEV,YT9%MSPD)-&
           & (SITLAF(JLEV)*ZR95(JROF,JLEV)/ZPRE95F(JROF,JLEV))/&
           & (1.0_JPRB+SITLAF(JLEV)*ZSPDT95(JROF,JLEV)/ZPRE95F(JROF,JLEV))**2 &
           & * ZRRED9(JROF,JLEV)  
          ZPRE9F(JROF,JLEV)=ZPRE9F(JROF,JLEV)+&
           & (SITLAF(JLEV)*ZR95(JROF,JLEV)/ZPRE95F(JROF,JLEV))/&
           & (1.0_JPRB+SITLAF(JLEV)*ZSPDT95(JROF,JLEV)/ZPRE95F(JROF,JLEV))**2 &
           & * ZSPDT95(JROF,JLEV)/ZPRE95F(JROF,JLEV)*ZRRED9(JROF,JLEV)  
          ZRRED9(JROF,JLEV)=0.0_JPRB
        ENDIF
        ZR0(JROF,JLEV)=ZR0(JROF,JLEV)+ZRRED0(JROF,JLEV)&
         & /(1.0_JPRB+PGMV5(JROF,JLEV,YT5%MSPD)*SITLAF(JLEV)/ZPRE5F(JROF,JLEV))  
        PGMV(JROF,JLEV,YT0%MSPD)=PGMV(JROF,JLEV,YT0%MSPD)-&
         & (SITLAF(JLEV)*ZR5(JROF,JLEV)/ZPRE5F(JROF,JLEV))/&
         & (1.0_JPRB+SITLAF(JLEV)*PGMV5(JROF,JLEV,YT5%MSPD)/ZPRE5F(JROF,JLEV) )**2 *&
         & ZRRED0(JROF,JLEV)  
        ZPRE0F(JROF,JLEV)=ZPRE0F(JROF,JLEV)+&
         & (SITLAF(JLEV)*ZR5(JROF,JLEV)/ZPRE5F(JROF,JLEV))/&
         & (1.0_JPRB+SITLAF(JLEV)*PGMV5(JROF,JLEV,YT5%MSPD)/ZPRE5F(JROF,JLEV) )**2 *&
         & PGMV5(JROF,JLEV,YT5%MSPD)/ZPRE5F(JROF,JLEV) * ZRRED0(JROF,JLEV)  
        ZRRED0(JROF,JLEV)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

!*       4.16   Compute R, Cp and Kappa
!               -----------------------

  IF (.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI) THEN
    CALL GPRCPAD(NPROMA,IST,IEND,NFLEVG,PGFL(1,1,YQ%MP9),ZQIT9,ZQLT9,ZCP9,&
     & ZR9,ZKAP9,ZCP95,ZR95)  
  ENDIF
  CALL GPRCPAD(NPROMA,IST,IEND,NFLEVG,PGFL(1,1,YQ%MP),ZDUM,ZDUM,&
   & ZCP0,ZR0,ZKAP0,ZCP5,ZR5)  

! end of test on llnhsiter

ENDIF

IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
   & (LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN  

!*       4.14/4.15   t-dt auxillary arrays
!                    ---------------------

  CALL GPPREFAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,ZPRE9,&
   & ZPRE9F,ZALPH95,ZPRE95,ZPRE95F)  

  CALL GPXYBAD(NPROMA,IST,IEND,NFLEVG,VDELB,VC,&
   & ZPRE9,ZDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZRTGR9,&
   & ZRPRE9,ZRPP9,&
   & ZPRE95,ZDELP95(1,1),ZRDELP95,ZLNPR95,ZRPRE95,ZRPP95)  

ENDIF

!*       4.13   Case of finite elements
!               -----------------------

IF(LVERTFE) THEN
  DO JLEV = 1, NFLEVG
    DO JROF = IST,IEND
      ZPRE0F(JROF,JLEV)=ZPRE0F(JROF,JLEV)&
       & -ZRPREF0(JROF,JLEV)*ZRPREF5(JROF,JLEV)**2  
    ENDDO
  ENDDO
ENDIF

!*       4.12   Compute pressure at full levels
!               -------------------------------

CALL GPPREFAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH0,ZPRE0,ZPRE0F,&
 & ZALPH5,ZPRE5,ZPRE5F)  

!*       4.11   Compute auxillary arrays related to the vertical
!               ------------------------------------------------

CALL GPXYBAD(NPROMA,IST,IEND,NFLEVG,VDELB,VC,&
 & ZPRE0,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0,&
 & ZRPRE0,ZRPP0,&
 & ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZRPRE5,ZRPP5)  

!*       4.10   Compute pressure
!               ----------------

IF ((.NOT.LTWOTL.AND.LSIMPH.AND..NOT.LLADNMI).OR.&
   & (LNHDYN.AND..NOT.LLNHSITER.AND..NOT.LTWOTL)) THEN  
  CALL GPPREHAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9)
ENDIF
CALL GPPREHAD(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE0)

!*       4.8   surface pressure variables and surface variables
!              ------------------------------------------------

CALL GPSPVAD(CDCONF,LLNHSITER,LLADNMI,IST,IEND,&
 & PGMVS(1,YT0%MSP),PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),PGMVS(1,YT9%MSP),&
 & ZPRE0,ZPRE0L,ZPRE0M,ZPRE9,&
 & PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),ZPRE5,ZPRE95,&
 & 'GPSPVAD')

!*       4.7   Map factor
!              ----------

IF(LLSTR) THEN

  IFLAG=0

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   & LLNHSITER,IST,IEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),&
   & PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
   & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),ZDUM,ZDUM,&
   & PGMV(1,1,YT9%MU)   ,PGMV(1,1,YT9%MV)   ,PGMV(1,1,YT9%MDIV),&
   & PGMV(1,1,YT9%MTL)  ,PGMV(1,1,YT9%MTM)  ,PGMV(1,1,YT9%MSPDL),&
   & PGMV(1,1,YT9%MSPDM),PGMV(1,1,YT9%MSVDL),PGMV(1,1,YT9%MSVDM),&
   & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MVOR),&
   & PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),PGMV(1,1,YT9%MVOR),&
   & PGFL,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC')  

  CALL GPMPFC_GMVS(&
   ! --- INPUT ---------------------------------------------------------
   & CDCONF,LLNHSITER,IST,IEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
   & PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC_GMVS')

ENDIF

IF (.NOT.LLNHSITER) THEN

!*       4.4   part 2 of time filter inluding t-dt
!              -----------------------------------

  IF (.NOT.LTWOTL) THEN
    CALL GPTF2AD(IST,IEND,LLRSTEP,&
     & PGMV,PGMVS,PGFL,&
     & 'GPTF2AD')  
  ENDIF

! end of test on llnhsiter

ENDIF

!*       4.2   Save pert array to buffer (iteration)
!              -------------------------------------
! Save the intermediate "strangers" sensitivity for the predictive adjoint NHS
! iteration, if needed (arrays will be read there)

IF (LLNHSITER) THEN
  CALL SC2WRG(GPNHBUF,IPCT,KSTGLO,ISTC,IENDC,ZGPNH)
ENDIF

!     ------------------------------------------------------------------

!*       8.    Division by M or M**2 for derivatives: trajectory
!              -------------------------------------------------

!*       8.1   division by map factor: traj.
!              -----------------------------

!KY-CF could this call be needed for the adjoint in stretched geometry ?

IF(LLSTR) THEN

  IFLAG=1

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   & LLNHSITER,IST,IEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV5(1,1,YT5%MU),PGMV5(1,1,YT5%MV),PGMV5(1,1,YT5%MDIV),&
   & PGMV5(1,1,YT5%MTL),PGMV5(1,1,YT5%MTM),&
   & PGMV5(1,1,YT5%MSPDL),PGMV5(1,1,YT5%MSPDM),&
   & PGMV5(1,1,YT5%MSVDL),PGMV5(1,1,YT5%MSVDM),&
   & ZDUM,ZDUM,&
   & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
   & PGMV5(1,1,YT5%MUL),PGMV5(1,1,YT5%MVL),PGMV5(1,1,YT5%MVOR),&
   & ZDUM,ZDUM,ZDUM,&
   & PGFL5,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC')  

  CALL GPMPFC_GMVS(&
   ! --- INPUT ---------------------------------------------------------
   & CDCONF,LLNHSITER,IST,IEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV5S(1,YT5%MSPL),PGMV5S(1,YT5%MSPM),&
   & ZDUMSPT,ZDUMSPT,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC_GMVS')

ENDIF

!*       8.2   Saved trajectory at t for predictive step of adjoint
!              ----------------------------------------------------

!*  Copy back the true T0 trajectory arrays previously overwritten
!   by the T1* arrays (end of the predictor step - traj)

IF (LLNHSITER.AND.LTRAJNH) THEN

  PGMV5(:,:,YT5%MU)=ZGPUT5(:,:)
  PGMV5(:,:,YT5%MV)=ZGPVT5(:,:)
  PGMV5(:,:,YT5%MT)=ZGPTT5(:,:)
  PGMV5(:,:,YT5%MSVD)=ZGPSVDT5(:,:)
  PGMV5(:,:,YT5%MVOR)=ZGPVORT5(:,:)
  PGMV5(:,:,YT5%MDIV)=ZGPDIVT5(:,:)
  PGMV5(:,:,YT5%MUL)=ZGPUT5L(:,:)
  PGMV5(:,:,YT5%MVL)=ZGPVT5L(:,:)
  PGMV5S(:,YT5%MSP)=ZGPSPT5(:)

ENDIF

!     ------------------------------------------------------------------

!*       9.    Deallocations
!              -------------

!*       9.1   deallocate saved local arrays (if iteration of NHS)
!              ---------------------------------------------------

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
!              ---------------------------

IF (ALLOCATED(ZGPNH)) DEALLOCATE(ZGPNH)
IF (ALLOCATED(ZGPNH5)) DEALLOCATE(ZGPNH5)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPGAD',1,ZHOOK_HANDLE)
END SUBROUTINE CPGAD
