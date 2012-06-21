SUBROUTINE CPG(&
!---------------------------------------------------------------------
! - INPUT .
 &CDCONF,LDRETCFOU,LDWRTCFOU0,KMAXFLDS,KAUXFLDS,KFLDSIN,KGPCOMP, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 &PGPP,PGPPAUX, &
!---------------------------------------------------------------------
! - OUTPUT .
 &PSLBUF1, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 &CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPROMM   ,NPROMNH  ,&
          &LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
          &LSPO3    ,LSPL     ,LSPI     ,LSPA     ,&
          &NTCMAX   ,NPROMVC  ,NSLEVW   ,&
          &NFGPNH   ,NGPBLKS  ,NDGENL   ,NFTHER
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : LFULLIMP ,NSTART   ,NSTOP    ,NFRCO    ,&
          &LSLAG    ,LTWOTL   ,LSPRT    ,LVSLWBC  ,&
          &LNHDYN   ,LALLOPR  ,LRUBC    ,&
          &NCONF    ,NPROC    ,LVERCOR  ,LPC_XIDT ,LPC_OLD  ,&
          &LPC_NOTR ,LPC_FULL ,LPC_NESC, LTENC
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RG       ,RD       ,RV
USE YOMDYN   , ONLY : SITLAH   ,SITLAF   ,SIDPHI   ,&
          &TSTEP    ,TDT      ,LFREIN   ,LADVAMV ,&
          &LADVF    ,L2TLFF   ,NSITER   ,NCURRENT_ITER
USE YOMDYNA  , ONLY : NVDVAR
USE YOMGC    , ONLY : RCORI    ,GEMU     ,GSQM2    ,GELAM    ,&
          &GECLO    ,GESLO    ,GM       ,GOMVRL   ,GOMVRM   ,&
          &GNORDL   ,GNORDM   ,OROG     ,OROGL    ,OROGM    ,&
          &OROGLL   ,OROGMM   ,OROGLM   ,&
          &NGPLAT   ,RCORIC   ,GNORDLCL ,GNORDMCL ,GNORDMCM
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,&
          &VDELB    ,NSTTYP   ,RSTRET  ,NGPTOT   ,&
          &RATATH   ,RATATX   ,NGPTOTMX 
USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : RTACUMT  ,LACUMTND
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NSLCORE  ,NFRSTLOFF,NASLB1
USE YOMSC2   , ONLY : NSLB1    ,NSLB2    ,NFLDSLB1 ,NFLDSLB2
USE YOMGPPB  , ONLY : GPPBUF
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMPPC   , ONLY : LMOVPH
USE YOMRIP   , ONLY : RIP0
USE YOERIP   , ONLY : RIP0M
USE YOMRIP15 , ONLY : RIP0M15
USE YOMNUD   , ONLY : NFNUDG   ,LNUDG
USE YOMSNU   , ONLY : XPNUDG
USE YOMMASS  , ONLY : XMSPT0   ,LMASCOR
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS   ,LOZONE   ,&
            &LRAYFM   ,LRAYFM15 ,LSOLV
USE YOMPHY2  , ONLY : TSPHY
USE YOMSIMPHL, ONLY : LSIMPH   ,LRAYSP
USE YOMRCOEF , ONLY : LRCOEF   ,LTLADDIA ,NGMTR
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY   ,LEO3CH
USE YOPHLC   , ONLY : LSPHLC
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NCSS     ,NVCLIV   ,&
            &NVCLIN   ,NVCLIA   ,NVCLIG   ,&
            &NVCLIS   ,NTOZ1D   ,NTOZ2D   ,NTOZ3D   ,NTSSG
USE YOMLDDH  , ONLY : LSDDH
USE YOMMDDH  , ONLY : NDHCSSU  ,NDHCVSUN ,HDSF
USE YOMCFU   , ONLY : LCUMFU
USE YOMXFU   , ONLY : LXFU     ,LRESET
USE YOMCVER  , ONLY : LVERTFE
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOMVX    , ONLY : VMAX
USE YOMAUX   , ONLY : LVDAUX, MSLB1VDAUX9, MSLB2VDAUX1 ,MSVDAUXT1, &
            &MFLDSGT0AUX, MSVDAUXT0, MSVDAUXT0L, MSVDAUXT0M
USE PTRGP0   , ONLY : MGP0     ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,&
            &MTRENU0  ,MWRENU0
USE PTRGPD   , ONLY : MVFITM
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,&
            &MSLB1T9  ,MSLB1Q9  ,MSLB1O39 ,MSLB1O3SP9 ,MSLB1L9  ,&
            &MSLB1I9  ,MSLB1A9  ,MSLB1SV9 ,MSLB1PD9 ,MSLB1VD9 ,&
            &MSLB1Y9  ,MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,&
            &MSLB1VR9 ,MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,&
            &MSLB1PD0 ,MSLB1VD0 ,MSLB1C9  ,MSLB1SP9 ,&
            &MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1QP9 ,MSLB1O3P9,&
            &MSLB1LP9 ,MSLB1IP9 ,MSLB1AP9 ,MSLB1RSSA9,&
            &MSLB1PCU9,MSLB1PCV9,MSLB1PCT9,&
            &MSLB1PCPD9,MSLB1PCVD9,MSLB1PCSP9
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2PD1 ,&
            &MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,&
            &MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2PDSI,MSLB2VDSI,&
            &MSLB2SPSI,MSLB2VVEL,MSLB2URL ,MSLB2VRL ,MSLB2WRL ,MSLB2VCVWEI,&
            &MSLB2PCU1,MSLB2PCV1,MSLB2PCT1,&
            &MSLB2PCPD1,MSLB2PCVD1,MSLB2PCSP1
!JV NOT USED
USE YOMFIMP  , ONLY : &
            &MSLB2UP9,MSLB2VP9,MSLB2TP9,MSLB2QP9,MSLB2LP9,MSLB2IP9,MSLB2AP9, &
            &MSLB2O3P9,MSLB2SPP9, &
            &MSLB1UVD,MSLB1VVD,MSLB1TVD,MSLB1QVD,MSLB1LVD,MSLB1IVD,MSLB1AVD,&
            &GPDUP9, GPDVP9, GPDTP9,GPDQP9,GPDLP9, GPDIP9, GPDAP9
USE PTRGPP   , ONLY : &
            & MVORT0,MDIVT0,MUT0,MVT0,MUT0L,MVT0L,&
            & MTT0,MQT0,MO3T0,MLT0,MIT0,MSPDT0,MSVDT0,&
            & MTT0L,MQT0L,MO3T0L,MLT0L,MIT0L,MSPDT0L,MSVDT0L,&
            & MTT0M,MQT0M,MO3T0M,MLT0M,MIT0M,MSPDT0M,MSVDT0M,&
            & MSVT0,MSVT0L,MSVT0M,MSPT0,MSPT0L,MSPT0M,MEVT0,MAT0  

#ifdef DOC
!**** *CPG* - Grid point calculations.

!     Purpose.
!     --------
!           Grid point calculations.

!           The current stage of CPG is rewritten in order to be
!           put in the future routine "GP_MODEL", which will directly
!           call CPG_GP, MF_PHYS, etc...
!           The unlagged physics is now in a separate "jkglo"-loop.

!           Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *CPG(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        CDCONF       : configuration of work
!        LDRETCFOU    : .T. -> CPPFTTCINV is called under MF_PHYS.
!        LDWRTCFOU0   : .T. -> CPPFTTCDIR is called under MF_PHYS.
!        KMAXFLDS     : second dimension of PGPP.
!        KAUXFLDS     : second dimension of PGPPAUX.
!        KFLDSIN      : actual number of fields in buffer PGPP.
!        KGPCOMP      : total number of grid points:
!                       ndglg*ndlon in global / ndguxg*ndlon in LAM
!                       used for model computations.

!     INPUT/OUTPUT:
!     -------------
!        PGPP         : "SLBUF2" buffer.
!        PGPPAUX      : "SLB2AUX" buffer.

!     OUTPUT:
!     -------
!        PSLBUF1      : "SLBUF1" buffer for interpolations in SL scheme.

!     INPUT-TEST
!     ----------
!        CDLOCK       : contains the name of the current subroutine;
!                       is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        Philippe Courtier  *DMN*

!     Modifications.
!     --------------
!      Original : 90-03-19
!      Alain Joly, pour l introduction de l'interface physique
!      Modified 91-02-28 by Michel Deque (Relaxation of deep soil values)
!      Modified 91-03-15 by Michel Deque (Ozone parameterization)
!      P. Marquet (91-04-01) : ACUMTND1 and ACUMTND2.
!      Modified 91-04-01 by Michel Deque (pseudo-historical cloudiness)
!      Implantation des cumuls diagnostics DDH, A.Joly, 1-3/91
!      Modified 91-06-05 by Michel Deque (Loops 121 and 941)
!      Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!      Modified 91-06-10 by A.Lasserre-Bigorry (middle atmosphere model)
!      Modified 91-06-25 by A.Lasserre-Bigorry (ozone chemistry)
!      Modified 91-10-01 by Michel Deque (Anisotropic orography variance)
!      Modified 91-11-01 by F Rabier (U V Formulation)
!      Modified 91-11-12 by J.J. Morcrette (ECMWF Physics)
!      Modified 92-01-03 by E.Bazile ( CPTEND and CPUTQY )
!      Modified 92-02-01 by M.H. Hamrud (IO scheme)
!      Modified 92-03-01 by M. Janousek (entropy diagnosis).
!      Modified 92-03-25 by V. Ducrocq and L. Spacek (Cpdyn calls)
!      Modified 92-02-01 by J.M. Piriou (relative humidity diagnosis).
!      Modified 92-04-08 by L. Labbe (ajout de ZQICE).
!      Modified 92-05-02 by H. Giordani P Lemoigne W Maurel
!      Soil and vegetation parametrization.
!      Modified 92-05-10 by M. Deque : update of ozone and cloudiness to cycle 9
!      Modified 92-05-05 by J.M. Piriou (internal areas DDH).
!      Modified 92-05-25 by C. Dreveton (diagnostics)
!      Modified 92-06-01 by M. Janousek (angular momentum diagnosis).
!      Modified 92-05-22 by D. Giard (NNMI for semi-lag. scheme)
!      Modified 92-05-25 by D. Giard (NNMI with deltam, acc. of diab. tend.)
!      Modified 06/92 by O.Clary (ACCUMULATED AND INSTANTANEOUS FLUX)
!      Modified 92-06-18 by C. Dreveton (call of subroutine for diagnostic)
!      Modified 92-07-08 by V. Ducrocq (introduction of a new curvature term
!       and modification of the calls to CPDYN and CPDYDDH)
!      Modified 92-09-16 by D. Giard (NNMI with dm, with physics skipped now)
!      Modified 92-10-28 by D. Giard (no cumul of flux diagnostics during NNMI)
!      Modified 92-10-30 by D. Giard (CDCONF='M' for the last NNMI iteration
!         with the diabatic EMERAUDE scheme --> total tendencies are computed )
!      Modified 92-11-19 by J.J. Morcrette (ECMWF Physics Diagnostics)
!      K. Yessad: 18/12/1992. Non interpolating vertical semi-lag scheme.
!      Modified 92-12-23 by D. Giard (correction of CDCONF='M',time-step)
!      Modified 93-04-08 by D. Giard (time-step for dynamical tendencies)
!      Modified 93-03-29 by C. Dreveton (call ZODIFI and CPCFU)
!      Modified 93-05-10 BY R. EL Khatib : Spectral "brake"
!      Modified 93-05-17 by D. Giard (LLDIAB,LLADNMI)
!      Modified 93-05-24 by D. Giard (ACUMTNDx --> CPACTNDx)
!      Modified 93-06-01 by M. Hortal (prep. for extra diffusion in
!                                      Eulerian model)
!      Modified 93-05-24 by M. Deque (subgrid surface temperature and fluxes)
!      Modified 94-02-14 by E.Bazile ( Surface Fluxes CPCFU )
!      Modified 93-11-17 by Ph. Dandin : FMR scheme with MF physics
!      Modified 94-01-24 by D.Giard (conditions for zonal diagnostics)
!      Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!      Modified by K. YESSAD  93-12-31 (adding map factor and CFL in ZDI).
!      Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!      Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equations.
!      Modified by K. YESSAD and R. EL KHATIB: 18/02/1994:
!                       Harmonisation of enhanced diffusions (LFREIN).
!      Modified 94-07-08 by M. Deque (additional diagnostics for sea-ice)
!      Modified 94-09-05 by M. Deque (aerosols and thermal roughness)
!      Modified 94-10-17 by M. Deque (4-layer soil temperature)
!      Modified 94-05-11 by C. Temperton: spectral RT option
!      Modified 94-06-20 by M.Hamrud : upper air grid-point file

!      Modified 93-09-04 by E. Bazile (Liquid Water )
!      Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!      Modified 94-10-16 by M. Tolstykh: CUD-5 interpolation
!      Modified 94-10-07 by EB and DG (Surface Fluxes CPXFU )
!      K. YESSAD (JAN 1995):
!            - Modification in call to LACUDL for optimisations.
!      Modified 95-01-18 by M.Hamrud (cleaning and splitting)
!      Modified 95-02-06 by C. Temperton: two-time-level scheme
!      Modified 95-03-07 by E. Bazile : Cleaning and the call to CPFHPFS
!                                       and CPUTQY
!      Modified 95-06-06 by D. Giard : time-step for semi-lag. tendencies
!      Modified 95-10-12 by C. Temperton: treatment of orography
!                                         in continuity equation
!      Modified OCT 1995 by K. YESSAD:
!        - Update dimension of Z(X)NLT9 and dummy arguments of LACDYN
!          for accurate 2TL SL scheme and Tanguay/Ritchie modification.
!      Modified 95-11-23 by M. Deque : double call to APLPAR for land/sea.
!      Modified 95-12-07 by M. Janiskova: call for simplified phys.param.
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified APRIL 1996 by K. YESSAD: call to INIPEX.
!      Modified 96-05-29 by D. Giard : CDCONF='X' for initial fluxes
!      Modified 96-06-01 by Th. Lagarde : double physics for land/sea (update)
!      Modified 96-07-03 by M. Deque :  nudging for surface variables
!      Modified 96-11    by M. Janiskova: transmission coef. for simpl.
!                                         radiation scheme
!      Modified 97-02    by J.M. Piriou: soil inertia to diagnostics.
!      Modified 97-03-10 by JPh. Piedelievre : call to CPCFU
!      Modified 97-05-10 by M. Deque : frozen FMR
!      Modified 97-07-11 by P. Le Moigne :
!        - Dimensioning of OROGLL, OROGLM and OROGMM to NPROMNH
!      Modified 97-08    by J.M. Piriou: APLPAR's arguments lock.
!      Modified 97-11-19 By E. Bazile: Soil freezing (LFGEL IF LSOLV)
!      Modified 97-11-07 by R. EL Khatib (RT+derivatives computed in GPRT)
!      Modified 98-01-05 by E. Holm: Ozone in Eulerian model (for assimilation)
!      Modified 98-01-07 by M. Deque : nudging and PRCORI to APLPAR
!      Modified 98-05-26 by E. Holm: Order of ozone in call to LACDYN changed
!      Modified 98-07-31 by K. YESSAD: cleanings.
!        - Bug correction in CALL CPUTQY for liquid water/ice in SL.
!        - Removal of 2TLSL options requiring an anterior point.
!        - Removal of the useless dummy argument PSQM2.
!        - No longer third dimension to 'NLT9' arrays (removal of VESLA).
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!       - LRPOLE removed from YOMCT0 and 'CALL INIPEX'.
!      Modified 98-09-01 by N. Wedi: split physics in semi-lagrangian mode
!      Modified 98-09-01 by P. Le Moigne : LAM case, land sea mask value
!                           in the extension zone (op only).
!      Modified 99-02-21 by M. Janiskova: reading and writting radiation
!                           coefficients in the level of cpg
!      Modified 98-10-21 by Z. Bencetic Klaic: control on NTOZ1D
!      Modified 98-12-04 by K. YESSAD: option 'lradvtoro'.
!      Modified 99-01-04 By E. Bazile: Surface Soil freezing.
!      Modified 99-01-04 by P. Le Moigne : LAM case, land sea mask value
!                           in the extension zone (op only).
!      Modified 99-08-20 by C. Temperton: write semi-Lagrangian trajectory
!      Modified 99-09-17 by C. Temperton: change CPDYN call to enable
!                           the combination Eulerian + LIMPF
!      Modified 99-10-06 by C. Temperton: VDIFLCZ for semi-Lagrangian
!      Modified 99-02-01 by M. Charron : non-hydrostatic
!      Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!      Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!      Modified 99-04-19 by J.M. Piriou: Moon radiation.
!      Modified 99-06-04 by J.Vivoda: Sponge for 2D plane model (LEPONGE)
!      Modified 99-07-19 by D. Giard : LINITER moved from YOMNMIA to YOMINI
!      Modified 00-02-14 by C. Temperton: LSLAG for NCONF=601
!      Modified 99-11-15 by K. YESSAD: cleanings.
!       - 'lrubc' and 'delta m=1' cases rewritten in a more consistent manner.
!       - avoid duplication of the same calculation of divergence integral
!         in "gpcty" and "lattes".
!      Modified 2000-04-03 E. Bazile (t'aurais pu signer) & R. El Khatib - CAPE etc.
!      Modified 2000-08-16 K.YESSAD: relaxation of thin layer hypothesis in
!       the Eulerian hydrostatic model (adiabatic part) and in the DDH.
!      Modified 2000-06-13 R. El Khatib - Height of PBL & gusts
!      Modified 2000-07-07 E. Bazile (j'ai signe !) and R. El Khatib - MOCON
!      Modified 2000-10-02 C. Fischer : call gnhsim (moved from scan2m)
!      Modified 2000-10-10 R. El Khatib No large scale precip. contrib. for mocon.
!      Modified 00-10-10 by C. Temperton: LSLAG for NCONF=801
!      Modified 2000-12-04 F. Bouyssel & J.M. Piriou: move away APLPAR from CPG
!      Modified 01-01-16 R. El Khatib Interface for CPXFU
!      Modified 2001-02-08 K. YESSAD and F. BOUYSSEL: debug code for SL2TL.
!      Modified 2001-02-08 K. YESSAD and F. BOUYSSEL: debug code for SL2TL.
!      Modified 2001-08-20 K. YESSAD: complete rewriting and cleaning.
!      Modified 01-09-24 R. El Khatib : no loop index while calling mf_phys
!      Modified 01-06-22 by K. YESSAD:
!       - relaxation of thin layer hypothesis for SL3TL.
!      Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!      Modified 2001-08-07 R. El Khatib - pruning options
!      Modified 15-10-01 D.Salmond FULLIMP mods
!      Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!      Modified 10-2002  C.Moussy : Allocation under the key LTENC
!      Modified 30-09-02  P.Smolikova : variable d4 in NH
!      Modified 12-10-2002 J.Masek: PC bugfix, removed YOMPONG
!      Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!      Modified 31-01-03  P.Smolikova : variable d4 in 2tl PC NH
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
LOGICAL,INTENT(IN)     :: LDRETCFOU
LOGICAL,INTENT(IN)     :: LDWRTCFOU0
INTEGER_M,INTENT(IN)   :: KMAXFLDS
INTEGER_M,INTENT(IN)   :: KAUXFLDS
INTEGER_M,INTENT(IN)   :: KFLDSIN
INTEGER_M,INTENT(IN)   :: KGPCOMP

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)   :: PGPP(NPROMA,KMAXFLDS,NGPBLKS)
REAL_B,INTENT(INOUT)   :: PGPPAUX(NPROMA,KAUXFLDS,NGPBLKS)

! * OUTPUT:
REAL_B,INTENT(OUT)     :: PSLBUF1(NASLB1,NFLDSLB1)

! * INPUT-TEST:
CHARACTER*3,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
! - semi-reduced derivatives of orography.
REAL_B :: ZOROGL(NPROMA,NGPBLKS)                   ! cf. POROGL in CPG_GP.
REAL_B :: ZOROGM(NPROMA,NGPBLKS)                   ! cf. POROGM in CPG_GP.
REAL_B :: ZOROGLL(NPROMNH,NGPBLKS)                 ! cf. POROGLL in CPG_GP.
REAL_B :: ZOROGMM(NPROMNH,NGPBLKS)                 ! cf. POROGMM in CPG_GP.
REAL_B :: ZOROGLM(NPROMNH,NGPBLKS)                 ! cf. POROGLM in CPG_GP.
! - prognostic variables and derivatives at time 0.
REAL_B :: ZSPT0(NPROMA,NGPBLKS)                    ! cf. PZSPT0 in CPG_GP.
REAL_B :: ZSPT0L(NPROMA,NGPBLKS)                   ! cf. PZSPT0L in CPG_GP.
REAL_B :: ZSPT0M(NPROMA,NGPBLKS)                   ! cf. PZSPT0M in CPG_GP.
! - other auxiliary quantities at time 0.
REAL_B :: ZPRE0(NPROMA,0:NFLEVG,NGPBLKS)           ! cf. PRE0 in CPG_GP.
REAL_B :: ZPRE0F(NPROMA,NFLEVG,NGPBLKS)            ! cf. PRE0F in CPG_GP.
REAL_B :: ZPRE0L(NPROMA,NGPBLKS)                   ! cf. PRE0L in CPG_GP.
REAL_B :: ZPRE0M(NPROMA,NGPBLKS)                   ! cf. PRE0M in CPG_GP.
REAL_B :: ZRT0L(NPROMA,NFLEVG,NGPBLKS)             ! cf. PRT0L in CPG_GP.
REAL_B :: ZRT0M(NPROMA,NFLEVG,NGPBLKS)             ! cf. PRT0M in CPG_GP.
REAL_B :: ZDELP0(NPROMA,0:NFLEVG+1,NGPBLKS)        ! cf. PDELP0 in CPG_GP.
REAL_B :: ZRDELP0(NPROMA,NFLEVG,NGPBLKS)           ! cf. PRDELP0 in CPG_GP.
REAL_B :: ZLNPR0(NPROMA,NFLEVG,NGPBLKS)            ! cf. PLNPR0 in CPG_GP.
REAL_B :: ZALPH0(NPROMA,NFLEVG,NGPBLKS)            ! cf. PALPH0 in CPG_GP.
REAL_B :: ZRTGR0(NPROMA,NFLEVG,NGPBLKS)            ! cf. PRTGR0 in CPG_GP.
REAL_B :: ZWW0(NPROMNH,NFLEVG,NGPBLKS)             ! cf. PWW0 in CPG_GP.
REAL_B :: ZRRED0(NPROMNH,NFLEVG,NGPBLKS)           ! cf. PRRED0 in CPG_GP.
REAL_B :: ZRTR0(NPROMNH,NFLEVG,NGPBLKS)            ! cf. PRTR0 in CPG_GP.
REAL_B :: ZSGRTL(NPROMA,NFLEVG,NGPBLKS)            ! cf. PSGRTL in CPG_GP.
REAL_B :: ZSGRTM(NPROMA,NFLEVG,NGPBLKS)            ! cf. PSGRTM in CPG_GP.
REAL_B :: ZGPHL(NPROMNH,0:NFLEVG,NGPBLKS)          ! cf. PGPHL in CPG_GP.
REAL_B :: ZGPHM(NPROMNH,0:NFLEVG,NGPBLKS)          ! cf. PGPHM in CPG_GP.
REAL_B :: ZGRAWL(NPROMNH,0:NFLEVG,NGPBLKS)         ! cf. PGRAWL in CPG_GP.
REAL_B :: ZGRAWM(NPROMNH,0:NFLEVG,NGPBLKS)         ! cf. PGRAWM in CPG_GP.
REAL_B :: ZLHU0(NPROMNH,0:NFLEVG,NGPBLKS)          ! cf. PLHU0 in CPG_GP.
REAL_B :: ZLHV0(NPROMNH,0:NFLEVG,NGPBLKS)          ! cf. PLHV0 in CPG_GP.
REAL_B :: ZR0(NPROMA,NFLEVG,NGPBLKS)               ! cf. PR0 in CPG_GP.
REAL_B :: ZCP0(NPROMA,NFLEVG,NGPBLKS)              ! cf. PCP0 in CPG_GP. 
REAL_B :: ZKAP0(NPROMA,NFLEVG,NGPBLKS)             ! cf. PKAP0 in CPG_GP.
REAL_B :: ZPHI0(NPROMA,0:NFLEVG,NGPBLKS)           ! cf. PHI0 in CPG_GP.
REAL_B :: ZPHIF0(NPROMA,NFLEVG,NGPBLKS)            ! cf. PHIF0 in CPG_GP.
REAL_B :: ZPHI0FL(NPROMA,NFLEVG,NGPBLKS)           ! cf. PHI0FL in CPG_GP.
REAL_B :: ZPHI0FM(NPROMA,NFLEVG,NGPBLKS)           ! cf. PHI0FM in CPG_GP.
REAL_B :: ZEVEL0(NPROMA,0:NFLEVG,NGPBLKS)          ! cf. PEVEL0 in CPG_GP.
REAL_B :: ZSDIV0(NPROMA,0:NFLEVG,NGPBLKS)          ! cf. PSDIV0 in CPG_GP.
REAL_B :: ZSDVBC0(NPROMA,0:NFLEVG,NGPBLKS)         ! cf. PSDVBC0 in CPG_GP.
REAL_B :: ZVVEL0(NPROMA,NFLEVG,NGPBLKS)            ! cf. PVVEL0 in CPG_GP.
REAL_B :: ZSDFI0(NPROMA,0:NFLEVG,NGPBLKS)          ! cf. PSDFI0 in CPG_GP.
REAL_B :: ZDIVP0(NPROMA,NFLEVG,NGPBLKS)            ! cf. PDIVP0 in CPG_GP.
REAL_B :: ZKENE0(NPROMA,NFLEVG,NGPBLKS)            ! cf. PKENE0 in CPG_GP.
REAL_B :: ZVCTS0F(NPROMVC,NFLEVG,NGPBLKS)          ! cf. PVCTS0F in CPG_GP.
REAL_B :: ZVCRSSA0F(NPROMVC,NFLEVG,NGPBLKS)        ! cf. PVCRSSA0F in CPG_GP.
REAL_B :: ZVCRSSA0H(NPROMVC,0:NFLEVG,NGPBLKS)      ! cf. PVCRSSA0H in CPG_GP.
REAL_B :: ZVCASRS0F(NPROMVC,NFLEVG,NGPBLKS)        ! cf. PVCASRS0F in CPG_GP.
REAL_B :: ZVCASRS0H(NPROMVC,0:NFLEVG,NGPBLKS)      ! cf. PVCASRS0H in CPG_GP.
REAL_B :: ZVCRSSA0FL(NPROMVC,NFLEVG,NGPBLKS)       ! cf. PVCASRS0FL in CPG_GP.
REAL_B :: ZVCRSSA0FM(NPROMVC,NFLEVG,NGPBLKS)       ! cf. PVCASRS0FM in CPG_GP.
REAL_B :: ZVCMUS0F(NPROMVC,NFLEVG,NGPBLKS)         ! cf. PVCMUS0F in CPG_GP.
REAL_B :: ZVCW0F(NPROMVC,NFLEVG,NGPBLKS)           ! cf. PVCW0F in CPG_GP.
! - miscellaneous.
REAL_B :: ZKOZO(NPROMA,NFLEVG*NVCLIS+1,NGPBLKS)    ! cf. PKOZO in CPG_GP.
REAL_B :: ZNEB(NPROMA,NFLEVG)                      ! cf. PNEB in MF_PHYS,CPG_DIA.
REAL_B :: ZQLI(NPROMA,NFLEVG,NGPBLKS)              ! cf. PQLI in CPG_GP.
REAL_B :: ZQICE(NPROMA,NFLEVG,NGPBLKS)             ! cf. PQICE in CPG_GP.
REAL_B :: ZGP1(NPROMM,NGPP,NGPBLKS)                ! cf. PGP1 in CPG_GP.
REAL_B :: ZD3Y(NPROMNH,NFLEVG)                     ! cf. PD3Y in CPG_DYN.
! - quantities for physics.
REAL_B :: ZDIFCQ(NPROMM,0:NFLEVG)                  ! cf. PDIFCQ in MF_PHYS.
REAL_B :: ZDIFCQL(NPROMM,0:NFLEVG)                 ! cf. PDIFCQL in MF_PHYS.
REAL_B :: ZDIFCQN(NPROMM,0:NFLEVG)                 ! cf. PDIFCQN in MF_PHYS.
REAL_B :: ZDIFCS(NPROMM,0:NFLEVG)                  ! cf. PDIFCS in MF_PHYS.
REAL_B :: ZDIFTQ(NPROMM,0:NFLEVG)                  ! cf. PDIFTQ in MF_PHYS.
REAL_B :: ZDIFTQL(NPROMM,0:NFLEVG)                 ! cf. PDIFTQL in MF_PHYS.
REAL_B :: ZDIFTQN(NPROMM,0:NFLEVG)                 ! cf. PDIFTQN in MF_PHYS.
REAL_B :: ZDIFTS(NPROMM,0:NFLEVG)                  ! cf. PDIFTS in MF_PHYS.
REAL_B :: ZFCCQL(NPROMM,0:NFLEVG)                  ! cf. PFCCQL in MF_PHYS.
REAL_B :: ZFCCQN(NPROMM,0:NFLEVG)                  ! cf. PFCCQN in MF_PHYS.
REAL_B :: ZFCSQL(NPROMM,0:NFLEVG)                  ! cf. PFCSQL in MF_PHYS.
REAL_B :: ZFCSQN(NPROMM,0:NFLEVG)                  ! cf. PFCSQN in MF_PHYS.
REAL_B :: ZFCQLNG(NPROMM,0:NFLEVG)                 ! cf. PFCQLNG in MF_PHYS.
REAL_B :: ZFCQNNG(NPROMM,0:NFLEVG)                 ! cf. PFCQNNG in MF_PHYS.
REAL_B :: ZFCQNG(NPROMM,0:NFLEVG)                  ! cf. PFCQNG in MF_PHYS.
REAL_B :: ZFPLCL(NPROMM,0:NFLEVG)                  ! cf. PFPLCL in MF_PHYS.
REAL_B :: ZFPLCN(NPROMM,0:NFLEVG)                  ! cf. PFPLCN in MF_PHYS.
REAL_B :: ZFPLSL(NPROMM,0:NFLEVG)                  ! cf. PFPLSL in MF_PHYS.
REAL_B :: ZFPLSN(NPROMM,0:NFLEVG)                  ! cf. PFPLSN in MF_PHYS.
REAL_B :: ZFRSO(NPROMM,0:NFLEVG,NTSSG+1)           ! cf. PFRSO in MF_PHYS.
REAL_B :: ZFRTH(NPROMM,0:NFLEVG,NTSSG+1)           ! cf. PFRTH in MF_PHYS.
REAL_B :: ZSTRCU(NPROMM,0:NFLEVG)                  ! cf. PSTRCU in MF_PHYS.
REAL_B :: ZSTRCV(NPROMM,0:NFLEVG)                  ! cf. PSTRCV in MF_PHYS.
REAL_B :: ZSTRDU(NPROMM,0:NFLEVG)                  ! cf. PSTRDU in MF_PHYS.
REAL_B :: ZSTRDV(NPROMM,0:NFLEVG)                  ! cf. PSTRDV in MF_PHYS.
REAL_B :: ZSTRTU(NPROMM,0:NFLEVG)                  ! cf. PSTRTU in MF_PHYS.
REAL_B :: ZSTRTV(NPROMM,0:NFLEVG)                  ! cf. PSTRTV in MF_PHYS.
REAL_B :: ZSTRMU(NPROMM,0:NFLEVG)                  ! cf. PSTRMU in MF_PHYS.
REAL_B :: ZSTRMV(NPROMM,0:NFLEVG)                  ! cf. PSTRMV in MF_PHYS.
REAL_B :: ZFRMH(NPROMM,0:NFLEVG)                   ! cf. PFRMH in MF_PHYS.
REAL_B :: ZFCHOZ(NPROMM,0:NFLEVG)                  ! cf. PFCHOZ in MF_PHYS.
REAL_B :: ZFDIS (NPROMM,0:NFLEVG)                  ! cf. PFDIS in MF_PHYS.
REAL_B :: ZFHPSL(NPROMM,0:NFLEVG)                  ! cf. PFHPSL in MF_PHYS.
REAL_B :: ZFHPSN(NPROMM,0:NFLEVG)                  ! cf. PFHPSN in MF_PHYS.
REAL_B :: ZFHPCL(NPROMM,0:NFLEVG)                  ! cf. PFHPCL in MF_PHYS.
REAL_B :: ZFHPCN(NPROMM,0:NFLEVG)                  ! cf. PFHPCN in MF_PHYS.
REAL_B :: ZFHSCL(NPROMM,0:NFLEVG)                  ! cf. PFHSCL in MF_PHYS.
REAL_B :: ZFHSCN(NPROMM,0:NFLEVG)                  ! cf. PFHSCN in MF_PHYS.
REAL_B :: ZFHSSL(NPROMM,0:NFLEVG)                  ! cf. PFHSSL in MF_PHYS.
REAL_B :: ZFHSSN(NPROMM,0:NFLEVG)                  ! cf. PFHSSN in MF_PHYS.
REAL_B :: ZRH(NPROMA,NFLEVG)                       ! cf. PRH in MF_PHYS.
REAL_B :: ZFRSOC(NPROMM,0:1)                       ! cf. PFRSOC in MF_PHYS.
REAL_B :: ZFRTHC(NPROMM,0:1)                       ! cf. PFRTHC in MF_PHYS.
REAL_B :: ZFCHSP(NPROMM,NCSS)                      ! cf. PFCHSP in MF_PHYS.
REAL_B :: ZFCLL(NPROMM,NTSSG+1)                    ! cf. PFCLL in MF_PHYS.
REAL_B :: ZFCLN(NPROMM,NTSSG+1)                    ! cf. PFCLN in MF_PHYS.
REAL_B :: ZFCS(NPROMM,NTSSG+1)                     ! cf. PFCS in MF_PHYS.
REAL_B :: ZFEVL(NPROMM,NTSSG+1)                    ! cf. PFEVL in MF_PHYS.
REAL_B :: ZFEVN(NPROMM,NTSSG+1)                    ! cf. PFEVN in MF_PHYS.
REAL_B :: ZFEVV(NPROMM)                            ! cf. PFEVV in MF_PHYS.
REAL_B :: ZFLWSP(NPROMM)                           ! cf. PFLWSP in MF_PHYS.
REAL_B :: ZFTR(NPROMM)                             ! cf. PFTR in MF_PHYS.
REAL_B :: ZFRSODS(NPROMM)                          ! cf. PFRSODS in MF_PHYS.
REAL_B :: ZFRSOPS(NPROMM)                          ! cf. PFRSOPS in MF_PHYS.
REAL_B :: ZFRTHDS(NPROMM)                          ! cf. PFRTHDS in MF_PHYS.
REAL_B :: ZFONTE(NPROMM)                           ! cf. PFONTE in MF_PHYS.
REAL_B :: ZFGEL(NPROMM)                            ! cf. PFGEL in MF_PHYS.
REAL_B :: ZFGELS(NPROMM)                           ! cf. PFGELS in MF_PHYS.
REAL_B :: ZRUISL(NPROMM)                           ! cf. PRUISL in MF_PHYS.
REAL_B :: ZRUISP(NPROMM)                           ! cf. PRUISP in MF_PHYS.
REAL_B :: ZRUISS(NPROMM)                           ! cf. PRUISS in MF_PHYS.
REAL_B :: ZFRSOPT(NPROMM)                          ! cf. PFRSOPT in MF_PHYS.
REAL_B :: ZFRSOLU(NPROMM)                          ! cf. PFRSOLU in MF_PHYS.
REAL_B :: ZQS(NPROMA,NGPBLKS)                      ! cf. PQS in CPG_GP, MF_PHYS.
REAL_B :: ZQCLS(NPROMM)                            ! cf. PQCLS in MF_PHYS.
REAL_B :: ZTCLS(NPROMM)                            ! cf. PTCLS in MF_PHYS.
REAL_B :: ZUCLS(NPROMM)                            ! cf. PUCLS in MF_PHYS.
REAL_B :: ZVCLS(NPROMM)                            ! cf. PVCLS in MF_PHYS.
REAL_B :: ZRHCLS(NPROMM)                           ! cf. PRHCLS in MF_PHYS.
REAL_B :: ZCLCT(NPROMA)                            ! cf. PCLCT in MF_PHYS
REAL_B :: ZCLCH(NPROMM)                            ! cf. PCLCH in MF_PHYS.
REAL_B :: ZCLCM(NPROMM)                            ! cf. PCLCM in MF_PHYS.
REAL_B :: ZCLCL(NPROMM)                            ! cf. PCLCL in MF_PHYS.
REAL_B :: ZCLCC(NPROMM)                            ! cf. PCLCC in MF_PHYS.
REAL_B :: ZCLPH(NPROMM)                            ! cf. PCLPH in MF_PHYS.
REAL_B :: ZCAPE(NPROMM)                            ! cf. PCAPE in MF_PHYS.
REAL_B :: ZMOCON(NPROMM)                           ! cf. PMOCON in MF_PHYS.
REAL_B :: ZUGST(NPROMM)                            ! cf. PUGST in MF_PHYS.
REAL_B :: ZVGST(NPROMM)                            ! cf. PVGST in MF_PHYS.
REAL_B :: ZCT(NPROMA)                              ! cf. PCT in MF_PHYS.
REAL_B :: ZQSOL(NPROMA,NGPBLKS)                    ! cf. PQSOL in MF_PHYS.
REAL_B :: ZDHSF(NPROMA)                            ! cf. PDHSF in CPG_DIA.
REAL_B :: ZDHCV(NPROMA,0:NFLEVG,NDHCVSUN)          ! cf. PDHCV in CPG_DIA.
REAL_B :: ZTENDU(NPROMM,NFLEVG)                    ! cf. PTENDU in MF_PHYS.
REAL_B :: ZTENDV(NPROMM,NFLEVG)                    ! cf. PTENDV in MF_PHYS.

! * LOCAL REAL ALLOCATABLE ARRAYS:
! - prognostic variables and derivatives at time 9.
REAL_B,ALLOCATABLE :: ZUT9(:,:,:)                  ! cf. PUT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZVT9(:,:,:)                  ! cf. PVT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZTT9(:,:,:)                  ! cf. PTT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZQT9(:,:,:)                  ! cf. PQT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZO3T9(:,:,:)                 ! cf. PO3T9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZLT9(:,:,:)                  ! cf. PLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZIT9(:,:,:)                  ! cf. PIT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZAT9(:,:,:)                  ! cf. PAT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZSVT9(:,:,:,:)               ! cf. PSVT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZSPDT9(:,:,:)                ! cf. PSPDT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZSVDT9(:,:,:)                ! cf. PSVDT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZSVDAUXT9(:,:,:)             ! cf. PSVDAUXT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZSPT9(:,:)                   ! cf. PZSPT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZZSPT9(:,:)                  ! cf. PSPT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZDIVT9(:,:,:)                ! cf. PDIVT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZVORT9(:,:,:)                ! cf. PVORT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZUT9L(:,:,:)                 ! cf. PUT9L in CPG_GP.
REAL_B,ALLOCATABLE :: ZVT9L(:,:,:)                 ! cf. PVT9L in CPG_GP.
REAL_B,ALLOCATABLE :: ZTT9L(:,:,:)                 ! cf. PTT9L in CPG_GP.
REAL_B,ALLOCATABLE :: ZTT9M(:,:,:)                 ! cf. PTT9M in CPG_GP.
REAL_B,ALLOCATABLE :: ZSPDT9L(:,:,:)               ! cf. PSPDT9L in CPG_GP.
REAL_B,ALLOCATABLE :: ZSPDT9M(:,:,:)               ! cf. PSPDT9M in CPG_GP.
REAL_B,ALLOCATABLE :: ZSVDT9L(:,:,:)               ! cf. PSVDT9L in CPG_GP.
REAL_B,ALLOCATABLE :: ZSVDT9M(:,:,:)               ! cf. PSVDT9M in CPG_GP.
REAL_B,ALLOCATABLE :: ZSPT9L(:,:)                  ! cf. PZSPT9L in CPG_GP.
REAL_B,ALLOCATABLE :: ZSPT9M(:,:)                  ! cf. PZSPT9M in CPG_GP.
REAL_B,ALLOCATABLE :: ZZSPT9L(:,:)                 ! cf. PSPT9L in CPG_GP.
REAL_B,ALLOCATABLE :: ZZSPT9M(:,:)                 ! cf. PSPT9M in CPG_GP.
! - non-linear terms to be saved for SL2TL extrapolations.
REAL_B,ALLOCATABLE :: ZEDOTT9(:,:,:)               ! cf. PEDOTT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZUNLT9(:,:,:)                ! cf. PUNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZVNLT9(:,:,:)                ! cf. PVNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZTNLT9(:,:,:)                ! cf. PTNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZSPNLT9(:,:,:)               ! cf. PSPNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZVWVNLT9(:,:,:)              ! cf. PVWVNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZSPDNLT9(:,:,:)              ! cf. PSPDNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZYNLT9(:,:,:)                ! cf. PYNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZNHXT9(:,:,:)                ! cf. PNHXT9 in CPG_GP.

REAL_B,ALLOCATABLE :: ZCUNLT9(:,:,:)               ! cf. PCUNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZCVNLT9(:,:,:)               ! cf. PCVNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZCTNLT9(:,:,:)               ! cf. PCTNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZCSPNLT9(:,:,:)              ! cf. PCSPNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZCVWVNLT9(:,:,:)             ! cf. PCVWVNLT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZCSVDAUXT9(:,:,:)            ! cf. PCSVDAUXT9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZCSPDNLT9(:,:,:)             ! cf. PCSPDNLT9 in CPG_GP.

! - other auxiliary quantities at time 9.
REAL_B,ALLOCATABLE :: ZPRE9(:,:,:)                 ! cf. PRE9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZPRE9F(:,:,:)                ! cf. PRE9F in CPG_GP.
REAL_B,ALLOCATABLE :: ZDELP9(:,:,:)                ! cf. PDELP9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZRDELP9(:,:,:)               ! cf. PRDELP9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZLNPR9(:,:,:)                ! cf. PLNPR9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZALPH9(:,:,:)                ! cf. PALPH9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZLHU9(:,:,:)                 ! cf. PLHU9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZLHV9(:,:,:)                 ! cf. PLHV9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZR9(:,:,:)                   ! cf. PR9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZCP9(:,:,:)                  ! cf. PCP9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZPHI9(:,:,:)                 ! cf. PHI9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZPHIF9(:,:,:)                ! cf. PHIF9 in CPG_GP.
REAL_B,ALLOCATABLE :: ZVCRSSA9F(:,:,:)             ! cf. PVCRSSA9F in CPG_GP.
REAL_B,ALLOCATABLE :: ZVCASRS9F(:,:,:)             ! cf. PVCASRS9F in CPG_GP.
! - other quantities.
REAL_B,ALLOCATABLE :: ZGP (:,:,:)                  ! cf. PGP in CPG_GP.
REAL_B,ALLOCATABLE :: ZGPIN(:,:,:)                 ! contains g.p. "t" data.
REAL_B,ALLOCATABLE :: ZGPINAUX(:,:,:)              ! contains aux. g.p. "t" data.
REAL_B,ALLOCATABLE :: ZGPNH(:,:,:)                 ! cf. PGPNH in CPG_GP.
REAL_B,ALLOCATABLE :: ZSLBUF1AU(:,:)               ! local version of "SLBUF1" 
REAL_B,ALLOCATABLE :: ZVMX(:,:)                    ! max of | |hor. wind|/rs |.
REAL_B,ALLOCATABLE :: ZSTOBUF(:)                   ! aux buf to store "prehyds"

! * LOCAL REAL SCALARS:
REAL_B :: ZDT, ZDTPHY, ZLS, ZLSAMV, ZTE

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IDDHI(NPROMA)                         ! cf. KDDHI in CPG_GP.

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JBLK,JLEV,JROF,JKGLO,JFLD
INTEGER_M :: IEND, IENDC, IPCT, IST, ISTC, &
             &IGPN3Y, IGPNGL, IGPNGM, IGPNH, IGPNRR, IGPNWW
INTEGER_M :: IGPNH_U , IGPNH_V , IGPNH_T, IGPNH_PD, IGPNH_VD, IGPNH_SP
INTEGER_M :: IBL
INTEGER_M :: ICEND
INTEGER_M :: ICENDE
INTEGER_M :: IFLDSIN
INTEGER_M :: IGL1
INTEGER_M :: IGL2
INTEGER_M :: IGL3
INTEGER_M :: IGL4
INTEGER_M :: IGPCOMP
INTEGER_M :: IOFF
INTEGER_M :: IMLAT
INTEGER_M :: ISTGLO

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLADNMI, LLDIAB, LLADVL, LLADVI, LLFSTEP, LLLSTEP,&
           &LLRESET, LLSLPHY, LLNHSITER, LLNHSFIRST, LLUSEPB1,&
           &LLNOTR , LLPC_FULL_C 

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG') CALL ABOR1('CPG: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!
!*       1.    PRELIMINARY INITIALISATION OF SOME SCALARS.
!              -------------------------------------------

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

! corrector of full iterative process 
LLPC_FULL_C=LPC_FULL.AND.CDCONF == 'S'
! PC routines without trajectories reiteration
LLNOTR = (LNHDYN.AND.LPC_OLD).OR.LPC_NOTR
! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LLNOTR.AND.NSITER > 0.AND.NCURRENT_ITER == 0.AND.(.NOT.LFULLIMP)
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=LLNOTR.AND.(NCURRENT_ITER >= 1).AND.(CDCONF == 'S')&
 &.AND.(.NOT.LFULLIMP)
! Physics is called in CPG
LLDIAB= (LMPHYS.OR.LEPHYS) .AND. .NOT.LAGPHY .AND..NOT.LLNHSITER.AND..NOT.LLPC_FULL_C
! Adiabatic NNMI iteration
LLADNMI= CDCONF == 'E' .OR. CDCONF == 'F'
LLSLPHY = LSLPHY.AND.LSLAG.AND..NOT.LLADNMI.AND..NOT.LLNHSITER.AND..NOT.LLPC_FULL_C
! NNMI iteration or initial fluxes
IF (LLADNMI .OR. CDCONF == 'M' .OR. CDCONF == 'X') THEN
  LLFSTEP=.TRUE.
  LLLSTEP=.TRUE.
ENDIF
LLRESET=LLFSTEP.OR.LRESET
! Advection of cloud variables
LLADVL=.FALSE.
LLADVI=.FALSE.
IF(LADVAMV) THEN
  IF(LSPL.OR.LGPL) LLADVL=.TRUE.
  IF(LSPI.OR.LGPI) LLADVI=.TRUE.
ENDIF

IF (LSLAG.AND.(.NOT.LLNHSITER)) THEN
  LLUSEPB1=.TRUE.
ELSE
  LLUSEPB1=.FALSE.
ENDIF

IF(LSLAG) THEN
  ZLS=_ZERO_
  IF(LADVAMV) THEN
    ZLSAMV=_ZERO_
  ELSE
    ZLSAMV=_ONE_
  ENDIF
ELSE
  ZLS=_ONE_
  ZLSAMV=_ONE_
ENDIF
IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'X'.OR.CDCONF == 'S') THEN
! usual time-step
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=_ONE_
ELSEIF (LFULLIMP) THEN
! usual time-step
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=_ONE_
ELSEIF (LLADNMI) THEN
! dynamical tendencies (adiabatic NNMI iteration : CDCONF='E' or 'F')
  IF (LSLAG) THEN
    ZDT=RTACUMT
  ELSE
    ZDT=TSTEP
  ENDIF
  ZDTPHY=_ZERO_
  IF (LSPRT) THEN
    ZTE=_ONE_
  ELSE
    ZTE=_ZERO_
  ENDIF
ELSEIF (CDCONF == 'M') THEN
! total tendencies (last iteration of diabatic NNMI with EMERAUDE scheme)
  ZDT=RTACUMT
  ZDTPHY=RTACUMT
  IF (LSPRT) THEN
    ZTE=_ONE_
  ELSE
    ZTE=_ZERO_
  ENDIF
ELSE
  ZTE=0
  WRITE(NULOUT,*)'*********ERROR ON CDCONF'
  CALL ABOR1('CPG: ABOR1 CALLED')
ENDIF

!
!  * pointers for (ZP)GPNH buffer (jv 03/2002)
!
IF ((LNHDYN.AND.LPC_OLD).OR.LPC_NOTR.OR.(LPC_FULL.AND.LPC_XIDT)) THEN
  ! * if lpc_notr=true, lpc_full=true or lpc_xidt=true:
  !   not yet coded for case lgwadv=true (in this case the
  !   buffer associated with IGPNH_VD contains interlayer data).
  CALL ESTR_POINTERS(IGPNH,IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW &
    &,IGPNH_U , IGPNH_V , IGPNH_T, IGPNH_PD, IGPNH_VD, IGPNH_SP &
    &)      
ENDIF

IGPCOMP=KGPCOMP

!     ------------------------------------------------------------------

!
!*       2.    PRELIMINARY ALLOCATIONS AND MEMORY TRANSFERS.
!              ---------------------------------------------

! * Allocate "T9" arrays when useful.
!   Tests of allocations must be consistent with the tests used
!   in SC2RDT9 and SC2WRT9.

IF (.NOT.ALLOCATED(ZUT9)) ALLOCATE(ZUT9(NPROMA,NFLEVG,NGPBLKS))
IF (LALLOPR) WRITE(NULOUT,9990) 'ZUT9     ',SIZE(ZUT9),SHAPE(ZUT9)

IF (.NOT.ALLOCATED(ZVT9)) ALLOCATE(ZVT9(NPROMA,NFLEVG,NGPBLKS))
IF (LALLOPR) WRITE(NULOUT,9990) 'ZVT9     ',SIZE(ZVT9),SHAPE(ZVT9)

IF (((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL)).OR.(.NOT.LTWOTL)).AND.(NFTHER>0)) THEN
  IF (.NOT.ALLOCATED(ZTT9)) ALLOCATE(ZTT9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZTT9     ',SIZE(ZTT9),SHAPE(ZTT9) 
  IF (.NOT.ALLOCATED(ZTT9L)) ALLOCATE(ZTT9L(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZTT9L    ',SIZE(ZTT9L),SHAPE(ZTT9L) 
  IF (.NOT.ALLOCATED(ZTT9M)) ALLOCATE(ZTT9M(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZTT9M    ',SIZE(ZTT9M),SHAPE(ZTT9M) 
  IF (.NOT.ALLOCATED(ZQT9)) ALLOCATE(ZQT9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZQT9     ',SIZE(ZQT9),SHAPE(ZQT9) 
ENDIF

IF (((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL)).OR.(.NOT.LTWOTL)).AND.(LSPO3.OR.LGPO3)) THEN
  IF (.NOT.ALLOCATED(ZO3T9)) ALLOCATE(ZO3T9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZO3T9    ',SIZE(ZO3T9),SHAPE(ZO3T9)
ENDIF

IF (((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL)).OR.(.NOT.LTWOTL)).AND.(LSPL.OR.LGPL)) THEN
  IF (.NOT.ALLOCATED(ZLT9)) ALLOCATE(ZLT9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZLT9     ',SIZE(ZLT9),SHAPE(ZLT9)
ENDIF

IF (((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL)).OR.(.NOT.LTWOTL)).AND.(LSPI.OR.LGPI)) THEN
  IF (.NOT.ALLOCATED(ZIT9)) ALLOCATE(ZIT9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZIT9     ',SIZE(ZIT9),SHAPE(ZIT9)
ENDIF

IF (((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL)).OR.(.NOT.LTWOTL)).AND.(LSPA.OR.LGPA)) THEN
  IF (.NOT.ALLOCATED(ZAT9)) ALLOCATE(ZAT9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZAT9     ',SIZE(ZAT9),SHAPE(ZAT9)
ENDIF

IF (((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL)).OR.(.NOT.LTWOTL)).AND.(NFPASS>0)) THEN
  IF (.NOT.ALLOCATED(ZSVT9)) ALLOCATE(ZSVT9(NPROMA,NFLEVG,NFPASS,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSVT9    ',SIZE(ZSVT9),SHAPE(ZSVT9)
ENDIF

IF (((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL)).OR.(.NOT.LTWOTL)).AND.LNHDYN) THEN
  ! case ltwotl+lfullimp not yet coded. 
  IF (.NOT.ALLOCATED(ZSPDT9)) ALLOCATE(ZSPDT9(NPROMNH,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSPDT9   ',SIZE(ZSPDT9),SHAPE(ZSPDT9)
  IF (.NOT.ALLOCATED(ZSPDT9L)) ALLOCATE(ZSPDT9L(NPROMNH,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSPDT9L  ',SIZE(ZSPDT9L),SHAPE(ZSPDT9L)
  IF (.NOT.ALLOCATED(ZSPDT9M)) ALLOCATE(ZSPDT9M(NPROMNH,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSPDT9M  ',SIZE(ZSPDT9M),SHAPE(ZSPDT9M)
  IF (.NOT.ALLOCATED(ZSVDT9)) ALLOCATE(ZSVDT9(NPROMNH,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSVDT9   ',SIZE(ZSVDT9),SHAPE(ZSVDT9)
  IF (.NOT.ALLOCATED(ZSVDAUXT9)) ALLOCATE(ZSVDAUXT9(NPROMNH,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSVDAUXT9 ',SIZE(ZSVDAUXT9),SHAPE(ZSVDAUXT9)
  IF (.NOT.ALLOCATED(ZSVDT9L)) ALLOCATE(ZSVDT9L(NPROMNH,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSVDT9L  ',SIZE(ZSVDT9L),SHAPE(ZSVDT9L)
  IF (.NOT.ALLOCATED(ZSVDT9M)) ALLOCATE(ZSVDT9M(NPROMNH,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSVDT9M  ',SIZE(ZSVDT9M),SHAPE(ZSVDT9M)
ENDIF

IF ((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL.OR.LTENC)).OR.(.NOT.LTWOTL)) THEN
  IF (.NOT.ALLOCATED(ZSPT9)) ALLOCATE(ZSPT9(NPROMA,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSPT9    ',SIZE(ZSPT9),SHAPE(ZSPT9)
  IF (.NOT.ALLOCATED(ZSPT9L)) ALLOCATE(ZSPT9L(NPROMA,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSPT9L   ',SIZE(ZSPT9L),SHAPE(ZSPT9L)
  IF (.NOT.ALLOCATED(ZSPT9M)) ALLOCATE(ZSPT9M(NPROMA,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZSPT9M   ',SIZE(ZSPT9M),SHAPE(ZSPT9M)
  IF (.NOT.ALLOCATED(ZZSPT9)) ALLOCATE(ZZSPT9(NPROMA,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZZSPT9   ',SIZE(ZZSPT9),SHAPE(ZZSPT9)
  IF (.NOT.ALLOCATED(ZZSPT9L)) ALLOCATE(ZZSPT9L(NPROMA,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZZSPT9L  ',SIZE(ZZSPT9L),SHAPE(ZZSPT9L)
  IF (.NOT.ALLOCATED(ZZSPT9M)) ALLOCATE(ZZSPT9M(NPROMA,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZZSPT9M  ',SIZE(ZZSPT9M),SHAPE(ZZSPT9M)
ENDIF

IF (.NOT.LTWOTL) THEN
  IF (.NOT.ALLOCATED(ZDIVT9)) ALLOCATE(ZDIVT9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZDIVT9   ',SIZE(ZDIVT9),SHAPE(ZDIVT9)
ENDIF

IF ((.NOT.LTWOTL).AND.LVSLWBC) THEN
  IF (.NOT.ALLOCATED(ZVORT9)) ALLOCATE(ZVORT9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZVORT9   ',SIZE(ZVORT9),SHAPE(ZVORT9)
  IF (.NOT.ALLOCATED(ZUT9L)) ALLOCATE(ZUT9L(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZUT9L    ',SIZE(ZUT9L),SHAPE(ZUT9L)
  IF (.NOT.ALLOCATED(ZVT9L)) ALLOCATE(ZVT9L(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZVT9L    ',SIZE(ZVT9L),SHAPE(ZVT9L)
ENDIF

! * Allocate "NLT9" arrays when useful (SL2TL only).
!   Tests of allocations must be consistent with the tests used
!   in SC2RDT9 and SC2WRT9.

IF (LTWOTL.AND.(NFLEVG>1)) THEN
  IF (.NOT.ALLOCATED(ZEDOTT9)) ALLOCATE(ZEDOTT9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZEDOTT9  ',SIZE(ZEDOTT9),SHAPE(ZEDOTT9)

  IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
    IF (.NOT.ALLOCATED(ZUNLT9)) ALLOCATE(ZUNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZUNLT9   ',SIZE(ZUNLT9),SHAPE(ZUNLT9)
    IF (.NOT.ALLOCATED(ZVNLT9)) ALLOCATE(ZVNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZVNLT9   ',SIZE(ZVNLT9),SHAPE(ZVNLT9)
  ENDIF

  IF( LPC_FULL.OR.LPC_NOTR )THEN
    IF (.NOT.ALLOCATED(ZCUNLT9)) ALLOCATE(ZCUNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZCUNLT9   ',SIZE(ZCUNLT9),SHAPE(ZCUNLT9)
    IF (.NOT.ALLOCATED(ZCVNLT9)) ALLOCATE(ZCVNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZCVNLT9   ',SIZE(ZCVNLT9),SHAPE(ZCVNLT9)

  ENDIF
ENDIF

IF (LTWOTL.AND.(NFTHER>0)) THEN

  IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
    IF (.NOT.ALLOCATED(ZTNLT9)) ALLOCATE(ZTNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZTNLT9   ',SIZE(ZTNLT9),SHAPE(ZTNLT9)
  ENDIF

  IF( LPC_FULL.OR.LPC_NOTR )THEN
    IF (.NOT.ALLOCATED(ZCTNLT9)) ALLOCATE(ZCTNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZCTNLT9   ',SIZE(ZCTNLT9),SHAPE(ZCTNLT9)
  ENDIF
ENDIF

IF (LTWOTL) THEN

  IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
    IF (.NOT.ALLOCATED(ZSPNLT9)) ALLOCATE(ZSPNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZSPNLT9  ',SIZE(ZSPNLT9),SHAPE(ZSPNLT9)
  ENDIF

  IF( LPC_FULL.OR.LPC_NOTR )THEN
    IF (.NOT.ALLOCATED(ZCSPNLT9)) ALLOCATE(ZCSPNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZCSPNLT9   ',SIZE(ZCSPNLT9),SHAPE(ZCSPNLT9)

  ENDIF
ENDIF

IF (LTWOTL.AND.LNHDYN) THEN

  IF( (LPC_NESC.AND.LPC_XIDT).OR..NOT.LPC_NESC )THEN
    IF (.NOT.ALLOCATED(ZSPDNLT9)) ALLOCATE(ZSPDNLT9(NPROMNH,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZSPDNLT9 ',SIZE(ZSPDNLT9),SHAPE(ZSPDNLT9)
    IF (.NOT.ALLOCATED(ZVWVNLT9)) ALLOCATE(ZVWVNLT9(NPROMNH,NSLEVW:NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZVWVNLT9 ',SIZE(ZVWVNLT9),SHAPE(ZVWVNLT9)
  ENDIF

  IF( LPC_OLD)THEN
    IF (.NOT.ALLOCATED(ZYNLT9)) ALLOCATE(ZYNLT9(NPROMNH,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZYNLT9   ',SIZE(ZYNLT9),SHAPE(ZYNLT9)
  ENDIF

  IF( LPC_FULL.OR.LPC_NOTR )THEN
    IF (.NOT.ALLOCATED(ZCSPDNLT9)) ALLOCATE(ZCSPDNLT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZCSPDNLT9   ',SIZE(ZCSPDNLT9),SHAPE(ZCSPDNLT9)
    IF (.NOT.ALLOCATED(ZCVWVNLT9)) ALLOCATE(ZCVWVNLT9(NPROMA,NSLEVW:NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZCVWVNLT9   ',SIZE(ZCVWVNLT9),SHAPE(ZCVWVNLT9)
    IF (.NOT.ALLOCATED(ZCSVDAUXT9)) ALLOCATE(ZCSVDAUXT9(NPROMA,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZCSVDAUXT9   ',SIZE(ZCSVDAUXT9),SHAPE(ZCSVDAUXT9)
  ENDIF
   
  IF (NVDVAR==4) THEN
    IF (.NOT.ALLOCATED(ZNHXT9)) ALLOCATE(ZNHXT9(NPROMNH,NFLEVG,NGPBLKS))
    IF (LALLOPR) WRITE(NULOUT,9990) 'ZNHXT9   ',SIZE(ZNHXT9),SHAPE(ZNHXT9)
  ENDIF
ENDIF

! * Allocate other "9" variables (leap-frog scheme only).

IF ((LTWOTL.AND.(LFULLIMP.OR.LPC_FULL)).OR.(.NOT.LTWOTL)) THEN
  IF (.NOT.ALLOCATED(ZPRE9)) ALLOCATE(ZPRE9(NPROMA,0:NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZPRE9    ',SIZE(ZPRE9),SHAPE(ZPRE9)
ENDIF

IF (.NOT.LTWOTL) THEN
  IF (.NOT.ALLOCATED(ZPRE9F)) ALLOCATE(ZPRE9F(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZPRE9F   ',SIZE(ZPRE9F),SHAPE(ZPRE9F)
  IF (.NOT.ALLOCATED(ZDELP9)) ALLOCATE(ZDELP9(NPROMA,0:NFLEVG+1,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZDELP9   ',SIZE(ZDELP9),SHAPE(ZDELP9)
  IF (.NOT.ALLOCATED(ZRDELP9)) ALLOCATE(ZRDELP9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZRDELP9  ',SIZE(ZRDELP9),SHAPE(ZRDELP9)
  IF (.NOT.ALLOCATED(ZLNPR9)) ALLOCATE(ZLNPR9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZLNPR9   ',SIZE(ZLNPR9),SHAPE(ZLNPR9)
  IF (.NOT.ALLOCATED(ZALPH9)) ALLOCATE(ZALPH9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZALPH9   ',SIZE(ZALPH9),SHAPE(ZALPH9)
ENDIF

IF ((.NOT.LTWOTL).AND.LNHDYN) THEN
  IF (.NOT.ALLOCATED(ZLHU9)) ALLOCATE(ZLHU9(NPROMNH,0:NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZLHU9    ',SIZE(ZLHU9),SHAPE(ZLHU9)
  IF (.NOT.ALLOCATED(ZLHV9)) ALLOCATE(ZLHV9(NPROMNH,0:NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZLHV9    ',SIZE(ZLHV9),SHAPE(ZLHV9)
ENDIF

IF ((.NOT.LTWOTL).AND.(LLDIAB.OR.LSIMPH)) THEN
  IF (.NOT.ALLOCATED(ZR9)) ALLOCATE(ZR9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZR9      ',SIZE(ZR9),SHAPE(ZR9)
  IF (.NOT.ALLOCATED(ZCP9)) ALLOCATE(ZCP9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZCP9     ',SIZE(ZCP9),SHAPE(ZCP9)
  IF (.NOT.ALLOCATED(ZPHI9)) ALLOCATE(ZPHI9(NPROMA,0:NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZPHI9    ',SIZE(ZPHI9),SHAPE(ZPHI9)
  IF (.NOT.ALLOCATED(ZPHIF9)) ALLOCATE(ZPHIF9(NPROMA,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZPHIF9   ',SIZE(ZPHIF9),SHAPE(ZPHIF9)
ENDIF

IF (LSLAG) THEN
  IF (.NOT.ALLOCATED(ZVCASRS9F)) ALLOCATE(ZVCASRS9F(NPROMVC,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZVCASRS9F',SIZE(ZVCASRS9F),SHAPE(ZVCASRS9F)
ENDIF

IF ((.NOT.LTWOTL).AND.LSLAG) THEN
  IF (.NOT.ALLOCATED(ZVCRSSA9F)) ALLOCATE(ZVCRSSA9F(NPROMVC,NFLEVG,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZVCRSSA9F',SIZE(ZVCRSSA9F),SHAPE(ZVCRSSA9F)
ENDIF

! * Allocate some other arrays.

IF ((LLDIAB.OR.LSPHLC.OR.LSIMPH.OR.LLSLPHY).AND..NOT.LLADNMI.AND.&
 &.NOT.LLNHSITER) THEN
  IF (.NOT.ALLOCATED(ZGP)) ALLOCATE(ZGP(NPROMA,NGP,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZGP      ',SIZE(ZGP),SHAPE(ZGP)
ENDIF

IF ( (LNHDYN.AND.LPC_OLD).OR.LPC_NOTR.OR.(LPC_FULL.AND.LPC_XIDT) ) THEN
  IF (.NOT.ALLOCATED(ZGPNH)) ALLOCATE(ZGPNH(NPROMA,NFGPNH,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZGPNH    ',SIZE(ZGPNH),SHAPE(ZGPNH)
ENDIF

IF (.NOT.ALLOCATED(ZGPIN)) ALLOCATE(ZGPIN(NPROMA,KFLDSIN,NGPBLKS))
IF (LALLOPR) WRITE(NULOUT,9990) 'ZGPIN    ',SIZE(ZGPIN),SHAPE(ZGPIN)

IF ( LNHDYN.AND.LVDAUX ) THEN
  IF (.NOT.ALLOCATED(ZGPINAUX)) ALLOCATE(ZGPINAUX(NPROMA,MFLDSGT0AUX,NGPBLKS))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZGPINAUX ',SIZE(ZGPINAUX),SHAPE(ZGPINAUX)
ENDIF

IF (.NOT.ALLOCATED(ZVMX)) ALLOCATE(ZVMX(NFLEVG,NGPBLKS))
IF (LALLOPR) WRITE(NULOUT,9990) 'ZVMX     ',SIZE(ZVMX),SHAPE(ZVMX)
ZVMX(:,:)=-999999._JPRB

IF (.NOT.ALLOCATED(ZSTOBUF)) ALLOCATE(ZSTOBUF(NGPTOTMX))
IF (LALLOPR) WRITE(NULOUT,9990) 'ZSTOBUF  ',SIZE(ZSTOBUF),SHAPE(ZSTOBUF)

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!
!*       3.    READ BUFFERS, COMPUTE AUXILIARY QUANTITIES.
!              -------------------------------------------

IST=1
ISTC=1

IFLDSIN=KFLDSIN
CALL GSTATS(1025,0)
!$OMP PARALLEL PRIVATE(JKGLO,IOFF,ISTGLO,IBL,ICEND,ICENDE,IEND,IENDC)
!$OMP DO SCHEDULE(DYNAMIC,1)
DO JKGLO=1,IGPCOMP,NPROMA

  IOFF=JKGLO
  ISTGLO=JKGLO
  IBL=(JKGLO-1)/NPROMA+1
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
  IEND=ICEND
  IENDC=ICENDE
! * Move data from PGPP buffer to aux buffer.
  ZGPIN(1:NPROMA,1:IFLDSIN,IBL)=PGPP(1:NPROMA,1:IFLDSIN,IBL)
  ZGPINAUX(1:NPROMA,1:MFLDSGT0AUX,IBL)=PGPPAUX(1:NPROMA,1:MFLDSGT0AUX,IBL)

  CALL CPG_GP(&
   & CDCONF, &
   & IST,IEND,ISTC,IENDC,IPCT,ISTGLO, &
   & IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW, &
   & LLNHSITER,LFULLIMP,LLFSTEP,LLDIAB,LLSLPHY,LLADNMI, &
   & ZLS,ZLSAMV,ZTE, &
   & GM(IOFF),GNORDL(IOFF),GNORDM(IOFF),RCORIC(IOFF), &
   & GNORDLCL(IOFF),GNORDMCL(IOFF),GNORDMCM(IOFF), &
   & RATATX(IOFF),RATATH(IOFF),OROG(IOFF), &
   & OROGL(IOFF),OROGM(IOFF),OROGLL(IOFF),OROGMM(IOFF),OROGLM(IOFF), &
   & ZGPIN(1,MEVT0,IBL), &
   & ZGPIN(1,MTT0,IBL),ZGPIN(1,MQT0,IBL),ZGPIN(1,MO3T0,IBL), &
   & ZGPIN(1,MLT0,IBL),ZGPIN(1,MIT0,IBL),ZGPIN(1,MAT0,IBL), &
   & ZGPIN(1,MSVT0,IBL),ZGPIN(1,MSPDT0,IBL),ZGPIN(1,MSVDT0,IBL), &
   & ZGPINAUX(1,MSVDAUXT0,IBL), &
   & ZGPIN(1,MSPT0,IBL),ZGPIN(1,MSPT0L,IBL),ZGPIN(1,MSPT0M,IBL), &
   & ZVMX(1,IBL), &
   & ZGPIN(1,MUT0,IBL),ZGPIN(1,MVT0,IBL), &
   & ZGPIN(1,MDIVT0,IBL),ZGPIN(1,MVORT0,IBL), &
   & ZGPIN(1,MUT0L,IBL),ZGPIN(1,MVT0L,IBL), &
   & ZGPIN(1,MTT0L,IBL),ZGPIN(1,MTT0M,IBL), &
   & ZGPIN(1,MQT0L,IBL),ZGPIN(1,MQT0M,IBL), &
   & ZGPIN(1,MO3T0L,IBL),ZGPIN(1,MO3T0M,IBL), &
   & ZGPIN(1,MLT0L,IBL),ZGPIN(1,MLT0M,IBL), &
   & ZGPIN(1,MIT0L,IBL),ZGPIN(1,MIT0M,IBL), &
   & ZGPIN(1,MSVT0L,IBL),ZGPIN(1,MSVT0M,IBL), &
   & ZGPIN(1,MSPDT0L,IBL),ZGPIN(1,MSPDT0M,IBL), &
   & ZGPIN(1,MSVDT0L,IBL),ZGPIN(1,MSVDT0M,IBL), &
   & ZGPINAUX(1,MSVDAUXT0L,IBL),ZGPINAUX(1,MSVDAUXT0M,IBL), &
   & ZOROGL(1,IBL),ZOROGM(1,IBL), &
   & ZOROGLL(1,IBL),ZOROGMM(1,IBL),ZOROGLM(1,IBL), &
   & ZSPT0(1,IBL),ZSPT0L(1,IBL),ZSPT0M(1,IBL), &
   & ZPRE0(1,0,IBL),ZPRE0L(1,IBL),ZPRE0M(1,IBL),ZPRE0F(1,1,IBL), &
   & ZDELP0(1,0,IBL),ZRDELP0(1,1,IBL),ZLNPR0(1,1,IBL),ZALPH0(1,1,IBL), &
   & ZLHU0(1,0,IBL),ZLHV0(1,0,IBL), &
   & ZPHI0(1,0,IBL),ZPHIF0(1,1,IBL),ZPHI0FL(1,1,IBL),ZPHI0FM(1,1,IBL), &
   & ZCP0(1,1,IBL),ZR0(1,1,IBL),ZRTGR0(1,1,IBL), &
   & ZKAP0(1,1,IBL),ZRRED0(1,1,IBL),ZRTR0(1,1,IBL), &
   & ZEVEL0(1,0,IBL),ZVVEL0(1,1,IBL),ZSDVBC0(1,0,IBL),ZKENE0(1,1,IBL), &
   & ZSGRTL(1,1,IBL),ZSGRTM(1,1,IBL),ZGPHL(1,0,IBL),ZGPHM(1,0,IBL), &
   & ZGRAWL(1,0,IBL),ZGRAWM(1,0,IBL), &
   & ZSDIV0(1,0,IBL),ZDIVP0(1,1,IBL),ZSDFI0(1,0,IBL), &
   & ZRT0L(1,1,IBL),ZRT0M(1,1,IBL),ZWW0(1,1,IBL), &
   & ZVCRSSA0F(1,1,IBL),ZVCRSSA0FL(1,1,IBL),ZVCRSSA0FM(1,1,IBL), &
   & ZVCRSSA0H(1,0,IBL), ZVCASRS0F(1,1,IBL),ZVCASRS0H(1,0,IBL), &
   & ZVCTS0F(1,1,IBL),ZVCMUS0F(1,1,IBL),ZVCW0F(1,1,IBL), &
   & ZUT9(1,1,IBL),ZVT9(1,1,IBL),ZTT9(1,1,IBL),ZQT9(1,1,IBL), &
   & ZO3T9(1,1,IBL),ZLT9(1,1,IBL),ZIT9(1,1,IBL),ZAT9(1,1,IBL), &
   & ZSVT9(1,1,1,IBL),ZSPDT9(1,1,IBL),ZSVDT9(1,1,IBL),ZSVDAUXT9(1,1,IBL), &
   & ZZSPT9(1,IBL),ZSPT9(1,IBL), &
   & ZDIVT9(1,1,IBL),ZVORT9(1,1,IBL),ZUT9L(1,1,IBL),ZVT9L(1,1,IBL), &
   & ZTT9L(1,1,IBL),ZTT9M(1,1,IBL), &
   & ZZSPT9L(1,IBL),ZZSPT9M(1,IBL),ZSPT9L(1,IBL),ZSPT9M(1,IBL), &
   & ZSPDT9L(1,1,IBL),ZSPDT9M(1,1,IBL),ZSVDT9L(1,1,IBL),ZSVDT9M(1,1,IBL), &
   & ZPRE9(1,0,IBL),ZPRE9F(1,1,IBL), &
   & ZDELP9(1,0,IBL),ZRDELP9(1,1,IBL),ZLNPR9(1,1,IBL),ZALPH9(1,1,IBL), &
   & ZLHU9(1,0,IBL),ZLHV9(1,0,IBL), &
   & ZPHI9(1,0,IBL),ZPHIF9(1,1,IBL),ZCP9(1,1,IBL),ZR9(1,1,IBL), &
   & ZVCRSSA9F(1,1,IBL),ZVCASRS9F(1,1,IBL), &
   & ZEDOTT9(1,1,IBL),ZUNLT9(1,1,IBL),ZVNLT9(1,1,IBL),ZTNLT9(1,1,IBL), &
   & ZSPNLT9(1,1,IBL),ZSPDNLT9(1,1,IBL),ZVWVNLT9(1,NSLEVW,IBL),ZYNLT9(1,1,IBL), &
   & ZNHXT9(1,1,IBL), &
   !--- corrector buffers ---
   & ZCUNLT9(1,1,IBL),ZCVNLT9(1,1,IBL) ,ZCTNLT9(1,1,IBL), &
   & ZCSPNLT9(1,1,IBL),ZCSPDNLT9(1,1,IBL), &
   & ZCVWVNLT9(1,NSLEVW,IBL),ZCSVDAUXT9(1,1,IBL), &
   !-------------------------
   & ZGP(1,1,IBL),ZSTOBUF(IOFF),ZGPNH(1,1,IBL),ZGP1(1,1,IBL), &
   & PGPP(1,1,IBL),PGPPAUX(1,1,IBL), &
   & ZKOZO(1,1,IBL), &
   & ZQS(1,IBL),ZQICE(1,1,IBL),ZQLI(1,1,IBL), &
   & 'CPG_GP')


ENDDO
!$OMP END DO
!$OMP END PARALLEL
CALL GSTATS(1025,1)

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!
!*       4.    PHYSICS + DIAGNOSTICS.
!              ----------------------

IMLAT=1
IGL1=1
IGL2=NDGENL
IST=1
ISTC=1

CALL GSTATS(1026,0)
!$OMP PARALLEL PRIVATE(JKGLO,IOFF,ISTGLO,IBL,ICEND,ICENDE,IEND,IENDC,IGL3,IGL4)&
!$OMP&         PRIVATE(JROF,JFLD,ZSLBUF1AU)&
!$OMP& PRIVATE (ZDHSF) &
!$OMP& PRIVATE (ZCAPE,ZCLCC,ZCLCH,ZCLCL,ZCLCM,ZCLCT,ZCLPH,ZCT) &
!$OMP& PRIVATE (ZDIFCQ,ZDIFCQN,ZDIFCQL,ZDIFCS,ZDIFTQ,ZDIFTQN,ZDIFTQL,ZDIFTS) &
!$OMP& PRIVATE (ZFCCQL,ZFCCQN,ZFCHOZ,ZFCHSP,ZFCLL,ZFCLN,ZFCQNNG,ZFCQLNG,ZFCQNG)&
!$OMP& PRIVATE (ZFCS) &
!$OMP& PRIVATE (ZFCSQL,ZFCSQN,ZFEVL,ZFEVN,ZFEVV,ZFGEL,ZFGELS,ZFLWSP,ZFONTE) &
!$OMP& PRIVATE (ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRMH,ZFRSO,ZFRSOC,ZFRSODS,ZFRSOLU)&
!$OMP& PRIVATE (ZFRSOPS,ZFRSOPT,ZFRTH,ZFRTHC,ZFRTHDS,ZFTR,ZNEB) &
!$OMP& PRIVATE (ZQCLS) &
!$OMP& PRIVATE (ZRH,ZRHCLS,ZRUISL,ZRUISP,ZRUISS) &
!$OMP& PRIVATE (ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRMU,ZSTRMV,ZSTRTU,ZSTRTV) &
!$OMP& PRIVATE (ZUCLS,ZVCLS,ZTCLS,ZUGST,ZVGST) &
!$OMP& PRIVATE (ZMOCON,ZFDIS) &
!$OMP& PRIVATE (ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN) &
!$OMP& PRIVATE (ZTENDU,ZTENDV)  

IF(ALLOCATED(ZSLBUF1AU))DEALLOCATE(ZSLBUF1AU)
IF (.NOT.ALLOCATED(ZSLBUF1AU)) ALLOCATE(ZSLBUF1AU(NPROMA,NFLDSLB1))

!$OMP DO SCHEDULE(GUIDED)
DO JKGLO=1,IGPCOMP,NPROMA

  IOFF=JKGLO
  ISTGLO=JKGLO
  IBL=(JKGLO-1)/NPROMA+1
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
  IEND=ICEND
  IENDC=ICENDE
  ! * IGL3: first DM-local lat index of the current NPROMA-packet.
  IGL3=NGPLAT(IOFF)-NFRSTLOFF
  ! * IGL4: last DM-local lat index of the current NPROMA-packet.
  IGL4=NGPLAT(ICEND+JKGLO-1)-NFRSTLOFF

!     ------------------------------------------------------------------

!*       4.1    Fill ZSLBUF1AU.

  IF (LLUSEPB1) THEN
    DO JFLD=1,NFLDSLB1
      DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,IGPCOMP)
        ZSLBUF1AU(JROF-ISTGLO+1,JFLD)= _ZERO_
      ENDDO
    ENDDO
  ENDIF

!     ------------------------------------------------------------------

!*       4.2    Sets-up some quantities for DDH.
!               A subset of these quantities may be modified by the MF-physics.

  IF((.NOT.LFULLIMP.OR.CDCONF.NE.'T').AND..NOT.LLPC_FULL_C)THEN

    IF (LSDDH.AND.(.NOT.LLNHSITER)) THEN
      CALL GPINIDDH(IST,IEND &
       &,IDDHI,ZDHSF,ZDHCV,ZNEB,ZCLCT &
       &,ISTGLO)
    ENDIF

  ENDIF

!     ------------------------------------------------------------------
! -- need probably a test on LEPHYS here.

!*       4.3    ECMWF-PHYSICS.

!*       4.3.1   Call ECMWF unlagged physics.

!   CALL EC_PHYS(...) to plug here.

!*       4.3.2   Call ECMWF split physics.

  IF (LLSLPHY) THEN
    CALL EC_PHYS_LSLPHY(&
     & IST,IEND,LLFSTEP,ZDTPHY,IBL, &
     & ZSLBUF1AU(1,MSLB1UP9),ZSLBUF1AU(1,MSLB1VP9), &
     & ZSLBUF1AU(1,MSLB1TP9),ZSLBUF1AU(1,MSLB1QP9), &
     & ZSLBUF1AU(1,MSLB1O3P9),ZSLBUF1AU(1,MSLB1LP9), &
     & ZSLBUF1AU(1,MSLB1IP9),ZSLBUF1AU(1,MSLB1AP9), &
     & 'EC_PHYS_LSLPHY')
  ENDIF

  IF(LFULLIMP.AND.CDCONF.EQ.'T')THEN
    CALL GPTOPB1(IST,IEND &
     &,GPDUP9(1,1,IBL),GPDVP9(1,1,IBL),GPDTP9(1,1,IBL),GPDQP9(1,1,IBL)&
     &,GPDLP9(1,1,IBL),GPDIP9(1,1,IBL),GPDAP9(1,1,IBL) &
     &,ZSLBUF1AU(1,MSLB1UVD+1),ZSLBUF1AU(1,MSLB1VVD+1)&
     &,ZSLBUF1AU(1,MSLB1TVD+1),ZSLBUF1AU(1,MSLB1QVD+1)&
     &,ZSLBUF1AU(1,MSLB1LVD+1),ZSLBUF1AU(1,MSLB1IVD+1)&
     &,ZSLBUF1AU(1,MSLB1AVD+1))
  ENDIF

!     ------------------------------------------------------------------

!*       4.4    MF-PHYSICS.

  IF((LMPHYS.OR.LSIMPH) .AND. (.NOT.LFULLIMP.OR.CDCONF.NE.'T').AND..NOT.LLPC_FULL_C)THEN

!*       4.4.1   Call MF unlagged physics.

    CALL MF_PHYS &
     & (IST,IEND,IPCT,IGL1,IGL2,IGL3,IGL4,IOFF,ISTGLO, &
     & LDRETCFOU,LDWRTCFOU0,LLADNMI,LLADVI,LLADVL,LLDIAB,LLNHSITER, &
     & ZDTPHY, &
     & GECLO(IOFF),GESLO(IOFF),GELAM(IOFF),GEMU(IOFF),GM(IOFF),OROG(IOFF), &
     & RCORI(IOFF), &
     & ZGPIN(1,MUT0,IBL),ZGPIN(1,MVT0,IBL),ZGPIN(1,MTT0,IBL), &
     & ZGPIN(1,MQT0,IBL),ZGPIN(1,MQT0L,IBL),ZGPIN(1,MQT0M,IBL), &
     & ZGPIN(1,MLT0,IBL),ZGPIN(1,MIT0,IBL),ZGPIN(1,MSVT0,IBL), &
     & ZGPIN(1,MDIVT0,IBL),ZGPIN(1,MVORT0,IBL),  &
     & ZCP0(1,1,IBL),ZR0(1,1,IBL),ZDELP0(1,0,IBL),ZRDELP0(1,1,IBL), &
     & ZPHI0(1,0,IBL),ZPHIF0(1,1,IBL),ZPRE0(1,0,IBL),ZPRE0F(1,1,IBL), &
     & ZALPH0(1,1,IBL),ZLNPR0(1,1,IBL), &
     & ZVCASRS0F(1,1,IBL),ZVCASRS0H(1,0,IBL),ZVCTS0F(1,1,IBL), &
     & ZUT9(1,1,IBL),ZVT9(1,1,IBL),&
     & ZTT9(1,1,IBL),ZQT9(1,1,IBL),ZLT9(1,1,IBL),ZIT9(1,1,IBL), &
     & ZSVT9(1,1,1,IBL),ZSPT9(1,IBL), &
     & ZCP9(1,1,IBL),ZR9(1,1,IBL),ZDELP9(1,0,IBL),ZRDELP9(1,1,IBL), &
     & ZPHI9(1,0,IBL),ZPHIF9(1,1,IBL),ZPRE9(1,0,IBL),ZPRE9F(1,1,IBL), &
     & ZALPH9(1,1,IBL),ZLNPR9(1,1,IBL), &
     & ZKOZO(1,1,IBL), &
     & ZEVEL0(1,0,IBL),ZVVEL0(1,1,IBL), &
     & ZSDFI0(1,0,IBL),ZSDVBC0(1,0,IBL),ZVCW0F(1,1,IBL), &
     & ZSLBUF1AU,PGPP(1,1,IBL), &
     & ZGP(1,1,IBL),ZGP1(1,1,IBL), &
     & ZDHSF, &
     & ZCAPE,ZCLCC,ZCLCH,ZCLCL,ZCLCM,ZCLCT,ZCLPH,ZCT, &
     & ZDIFCQ,ZDIFCQN,ZDIFCQL,ZDIFCS,ZDIFTQ,ZDIFTQN,ZDIFTQL,ZDIFTS, &
     & ZFCCQL,ZFCCQN,ZFCHOZ,ZFCHSP,ZFCLL,ZFCLN,ZFCQNNG,ZFCQLNG,ZFCQNG,ZFCS, &
     & ZFCSQL,ZFCSQN,ZFEVL,ZFEVN,ZFEVV,ZFGEL,ZFGELS,ZFLWSP,ZFONTE, &
     & ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRMH,ZFRSO,ZFRSOC,ZFRSODS,ZFRSOLU, &
     & ZFRSOPS,ZFRSOPT,ZFRTH,ZFRTHC,ZFRTHDS,ZFTR,ZNEB, &
     & ZQCLS,ZQICE(1,1,IBL),ZQLI(1,1,IBL),ZQS(1,IBL), &
     & ZRH,ZRHCLS,ZRUISL,ZRUISP,ZRUISS, &
     & ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRMU,ZSTRMV,ZSTRTU,ZSTRTV, &
     & ZUCLS,ZVCLS,ZTCLS,ZUGST,ZVGST, &
     & ZMOCON,ZFDIS, &
     & ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN, &
     & ZTENDU,ZTENDV, &
     & ZQSOL(1,IBL), &
     & 'MF_')

!*       4.4.2   Cumul des tendances physiques (NMI diabatique)
!*               (Accumulation of diabatic tendencies, for diab. NMI)

    CALL CPG_ATP &
     & (IST,IEND,LLDIAB,LLADNMI,LADVAMV,ZTE,ZLS,ZLSAMV,&
     & ZGPIN(1,MUT0,IBL),ZGPIN(1,MVT0,IBL),ZGPIN(1,MTT0,IBL),&
     & ZGPIN(1,MQT0,IBL),ZGPIN(1,MLT0,IBL),ZGPIN(1,MIT0,IBL),&
     & ZUT9(1,1,IBL),ZVT9(1,1,IBL),ZTT9(1,1,IBL),ZQT9(1,1,IBL),&
     & ZLT9(1,1,IBL),ZIT9(1,1,IBL),&
     & ZPRE0(1,0,IBL),ZSDFI0(1,0,IBL),ZSDIV0(1,0,IBL),ZSLBUF1AU,&
     & ZTENDU,ZTENDV,PGPP(1,1,IBL),&
     & 'CPG_ATP')

  ENDIF

!     ------------------------------------------------------------------

!*       4.5    DIAGNOSTICS.
!*              - for dynamics, uses outputs of CPG_GP (MF and ECMWF).
!*              - for physics, uses outputs of MF_PHYS (MF only).

  IF((.NOT.LFULLIMP.OR.CDCONF.NE.'T').AND..NOT.LLPC_FULL_C)THEN

    CALL CPG_DIA( &
     & CDCONF, &
     & IST,IEND,ISTC,IENDC,IPCT,ISTGLO,IMLAT, &
     & IDDHI, &
     & LLNHSITER,LFULLIMP,LLDIAB,LLADNMI,LLFSTEP,LLRESET, &
     & GM(IOFF),GEMU(IOFF),GSQM2(IOFF),GELAM(IOFF), &
     & GNORDL(IOFF),GNORDM(IOFF), &
     & RCORI(IOFF),RCORIC(IOFF),RATATX(IOFF),RATATH(IOFF), &
     & ZOROGL(1,IBL),ZOROGM(1,IBL), &
     & ZGPIN(1,MUT0,IBL),ZGPIN(1,MVT0,IBL),ZGPIN(1,MTT0,IBL), &
     & ZGPIN(1,MQT0,IBL),ZGPIN(1,MAT0,IBL),ZGPIN(1,MSVT0,IBL), &
     & ZGPIN(1,MDIVT0,IBL),ZGPIN(1,MVORT0,IBL), &
     & ZGPIN(1,MUT0L,IBL),ZGPIN(1,MVT0L,IBL), &
     & ZGPIN(1,MTT0L,IBL),ZGPIN(1,MTT0M,IBL), &
     & ZGPIN(1,MQT0L,IBL),ZGPIN(1,MQT0M,IBL), &
     & ZGPIN(1,MLT0L,IBL),ZGPIN(1,MLT0M,IBL), &
     & ZGPIN(1,MIT0L,IBL),ZGPIN(1,MIT0M,IBL), &
     & ZPRE0(1,0,IBL),ZPRE0F(1,1,IBL),ZDELP0(1,0,IBL),ZRDELP0(1,1,IBL), &
     & ZLNPR0(1,1,IBL),ZRTGR0(1,1,IBL), &
     & ZPHI0(1,0,IBL),ZPHIF0(1,1,IBL),ZPHI0FL(1,1,IBL),ZPHI0FM(1,1,IBL), &
     & ZCP0(1,1,IBL),ZR0(1,1,IBL), &
     & ZEVEL0(1,0,IBL),ZVVEL0(1,1,IBL), &
     & PGPP(1,MSLB2VVEL,IBL),ZKENE0(1,1,IBL), &
     & ZSDIV0(1,0,IBL),ZDIVP0(1,1,IBL), &
     & ZRT0L(1,1,IBL),ZRT0M(1,1,IBL),ZPRE0L(1,IBL),ZPRE0M(1,IBL), &
     & ZSGRTL(1,1,IBL),ZSGRTM(1,1,IBL), &
     & ZVCRSSA0F(1,1,IBL),ZVCRSSA0FL(1,1,IBL),ZVCRSSA0FM(1,1,IBL), &
     & ZVCRSSA0H(1,0,IBL), ZVCASRS0F(1,1,IBL),ZVCASRS0H(1,0,IBL), &
     & ZVCW0F(1,1,IBL),ZVCMUS0F(1,1,IBL), &
     & ZGP(1,MVFITM,IBL),ZGP(1,MFSNNU0,IBL), &
     & ZGP(1,MTSLNU0,IBL),ZGP(1,MTRENU0,IBL), &
     & ZGP(1,MQLINU0,IBL),ZGP(1,MWRENU0,IBL), &
     & ZDHSF, &
     & ZCAPE,ZCLCC,ZCLCH,ZCLCL,ZCLCM,ZCLCT,ZCLPH,ZCT, &
     & ZDIFCQ,ZDIFCQN,ZDIFCQL,ZDIFCS,ZDIFTQ,ZDIFTQN,ZDIFTQL,ZDIFTS, &
     & ZFCCQL,ZFCCQN,ZFCHSP,ZFCLL,ZFCLN,ZFCQNNG,ZFCQLNG,ZFCQNG,ZFCS, &
     & ZFCSQL,ZFCSQN,ZFEVL,ZFEVN,ZFEVV,ZFGEL,ZFGELS,ZFLWSP,ZFONTE, &
     & ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRMH,ZFRSO,ZFRSOC,ZFRSODS,ZFRSOLU, &
     & ZFRSOPS,ZFRSOPT,ZFRTH,ZFRTHC,ZFRTHDS,ZFTR,ZNEB, &
     & ZQICE(1,1,IBL),ZQLI(1,1,IBL),ZQS(1,IBL), &
     & ZRH,ZRHCLS,ZRUISL,ZRUISP,ZRUISS, &
     & ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV, &
     & ZUCLS,ZVCLS,ZTCLS,ZQCLS,ZUGST,ZVGST, &
     & ZMOCON,ZFDIS, &
     & ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN, &
     & ZDHCV, &
     & 'CPG_DIA')

  ENDIF

!     ------------------------------------------------------------------

!*       4.6    Update PSLBUF1.

  IF (LLUSEPB1) THEN
    DO JFLD=1,NFLDSLB1
      DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,IGPCOMP)
        PSLBUF1(NSLCORE(JROF),JFLD)=ZSLBUF1AU(JROF-ISTGLO+1,JFLD)
      ENDDO
    ENDDO
  ENDIF

ENDDO
!$OMP END DO
IF (ALLOCATED(ZSLBUF1AU)) THEN
  DEALLOCATE(ZSLBUF1AU)
ENDIF
!$OMP END PARALLEL
CALL GSTATS(1026,1)

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

IMLAT=1
IST=1
ISTC=1

CALL GSTATS(1027,0)
!$OMP PARALLEL PRIVATE(JKGLO,IOFF,ISTGLO,IBL,ICEND,ICENDE,IEND,IENDC) &
!$OMP&         PRIVATE(ZSLBUF1AU)

IF(ALLOCATED(ZSLBUF1AU))DEALLOCATE(ZSLBUF1AU)
IF (.NOT.ALLOCATED(ZSLBUF1AU)) ALLOCATE(ZSLBUF1AU(NPROMA,NFLDSLB1))

!$OMP DO SCHEDULE(GUIDED)
DO JKGLO=1,IGPCOMP,NPROMA

  IOFF=JKGLO
  ISTGLO=JKGLO
  IBL=(JKGLO-1)/NPROMA+1
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
  IEND=ICEND
  IENDC=ICENDE

!     ------------------------------------------------------------------

!
!*       5.    DYNAMICS.
!              ---------

!*       5.1   Fill ZSLBUF1AU.

  IF (LLUSEPB1) THEN
    DO JFLD=1,NFLDSLB1
      DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,IGPCOMP)
        ZSLBUF1AU(JROF-ISTGLO+1,JFLD)=PSLBUF1(NSLCORE(JROF),JFLD)
      ENDDO
    ENDDO
  ENDIF

!*       5.2   Call dynamics.

  CALL CPG_DYN( &
   & CDCONF, &
   & IST,IEND,ISTGLO, &
   & LLNHSITER,LFULLIMP,LLADNMI, &
   & ZDT, &
   & GM(IOFF),GNORDL(IOFF),GNORDM(IOFF),RCORI(IOFF),RCORIC(IOFF), &
   & GOMVRL(IOFF),GOMVRM(IOFF),RATATX(IOFF),RATATH(IOFF), &
   & OROG(IOFF), &
   & ZOROGL(1,IBL),ZOROGM(1,IBL), &
   & ZOROGLL(1,IBL),ZOROGMM(1,IBL),ZOROGLM(1,IBL), &
   & ZGPIN(1,MUT0,IBL),ZGPIN(1,MVT0,IBL), &
   & ZGPIN(1,MTT0,IBL),ZGPIN(1,MQT0,IBL),ZGPIN(1,MO3T0,IBL), &
   & ZGPIN(1,MLT0,IBL),ZGPIN(1,MIT0,IBL),ZGPIN(1,MAT0,IBL), &
   & ZGPIN(1,MSVT0,IBL),ZGPIN(1,MSPDT0,IBL), &
   & ZGPIN(1,MSVDT0,IBL),ZGPINAUX(1,MSVDAUXT0,IBL),ZGPIN(1,MSPT0,IBL), &
   & ZGPIN(1,MDIVT0,IBL),ZGPIN(1,MVORT0,IBL), &
   & ZGPIN(1,MUT0L,IBL),ZGPIN(1,MVT0L,IBL), &
   & ZGPIN(1,MTT0L,IBL),ZGPIN(1,MTT0M,IBL), &
   & ZGPIN(1,MQT0L,IBL),ZGPIN(1,MQT0M,IBL), &
   & ZGPIN(1,MO3T0L,IBL),ZGPIN(1,MO3T0M,IBL), &
   & ZGPIN(1,MLT0L,IBL),ZGPIN(1,MLT0M,IBL), &
   & ZGPIN(1,MIT0L,IBL),ZGPIN(1,MIT0M,IBL), &
   & ZGPIN(1,MSVT0L,IBL),ZGPIN(1,MSVT0M,IBL), &
   & ZGPIN(1,MSPDT0L,IBL),ZGPIN(1,MSPDT0M,IBL), &
   & ZGPIN(1,MSVDT0L,IBL),ZGPIN(1,MSVDT0M,IBL), &
   & ZSPT0L(1,IBL),ZSPT0M(1,IBL), &
   & ZPRE0(1,0,IBL),ZPRE0F(1,1,IBL), &
   & ZRDELP0(1,1,IBL),ZLNPR0(1,1,IBL),ZALPH0(1,1,IBL), &
   & ZLHU0(1,0,IBL),ZLHV0(1,0,IBL), &
   & ZPHI0(1,0,IBL),ZPHIF0(1,1,IBL),ZCP0(1,1,IBL),ZR0(1,1,IBL), &
   & ZKAP0(1,1,IBL),ZRRED0(1,1,IBL),ZRTR0(1,1,IBL), &
   & ZEVEL0(1,0,IBL),ZVVEL0(1,1,IBL),ZSDVBC0(1,0,IBL),ZKENE0(1,1,IBL), &
   & ZSGRTL(1,1,IBL),ZSGRTM(1,1,IBL), &
   & ZGPHL(1,0,IBL),ZGPHM(1,0,IBL),ZGRAWL(1,0,IBL),ZGRAWM(1,0,IBL), &
   & ZGPNH(1,IGPN3Y,IBL),ZGPNH(1,IGPNRR,IBL), &
   & ZGPNH(1,IGPNGL,IBL),ZGPNH(1,IGPNGM,IBL), &
   & ZVCRSSA0F(1,1,IBL), &
   & ZVCASRS0F(1,1,IBL),ZVCASRS0H(1,0,IBL),ZVCW0F(1,1,IBL), &
   & ZUT9(1,1,IBL),ZVT9(1,1,IBL),ZTT9(1,1,IBL),ZQT9(1,1,IBL),ZO3T9(1,1,IBL),&
   & ZLT9(1,1,IBL),ZIT9(1,1,IBL),ZAT9(1,1,IBL),ZSVT9(1,1,1,IBL), &
   & ZSPDT9(1,1,IBL),ZSVDT9(1,1,IBL),ZSVDAUXT9(1,1,IBL), &
   & ZDIVT9(1,1,IBL),ZSPT9(1,IBL),ZTT9L(1,1,IBL),ZTT9M(1,1,IBL), &
   & ZSPDT9L(1,1,IBL),ZSPDT9M(1,1,IBL), &
   & ZSPT9L(1,IBL),ZSPT9M(1,IBL), &
   & ZPRE9F(1,1,IBL),ZLNPR9(1,1,IBL), &
   & ZLHU9(1,0,IBL),ZLHV9(1,0,IBL), &
   & ZVCRSSA9F(1,1,IBL),ZVCASRS9F(1,1,IBL), &
   & ZGP(1,MVFITM,IBL),ZGP(1,MTRENU0,IBL),ZQSOL(1,IBL), &
   & ZSLBUF1AU(1,MSLB1U9),ZSLBUF1AU(1,MSLB1V9),ZSLBUF1AU(1,MSLB1T9), &
   & ZSLBUF1AU(1,MSLB1Q9),ZSLBUF1AU(1,MSLB1O39),ZSLBUF1AU(1,MSLB1O3SP9), &
   & ZSLBUF1AU(1,MSLB1L9),ZSLBUF1AU(1,MSLB1I9),ZSLBUF1AU(1,MSLB1A9), &
   & ZSLBUF1AU(1,MSLB1SV9),ZSLBUF1AU(1,MSLB1C9), &
   & ZSLBUF1AU(1,MSLB1VD9),ZSLBUF1AU(1,MSLB1VDAUX9),ZSLBUF1AU(1,MSLB1PD9), &
   & ZSLBUF1AU(1,MSLB1U0),ZSLBUF1AU(1,MSLB1V0),ZSLBUF1AU(1,MSLB1T0), &
   & ZSLBUF1AU(1,MSLB1SP9), &
   & ZSLBUF1AU(1,MSLB1VD0),ZSLBUF1AU(1,MSLB1PD0),ZSLBUF1AU(1,MSLB1Y9), &
   ! -  PC_NOTR arrays (jv 03/2002) ----------
   & ZSLBUF1AU(1,MSLB1PCU9) ,ZSLBUF1AU(1,MSLB1PCV9) ,ZSLBUF1AU(1,MSLB1PCT9),&
   & ZSLBUF1AU(1,MSLB1PCPD9),ZSLBUF1AU(1,MSLB1PCVD9),ZSLBUF1AU(1,MSLB1PCSP9),&
   !------------------------------------------
   & ZSLBUF1AU(1,MSLB1UP9),ZSLBUF1AU(1,MSLB1VP9),ZSLBUF1AU(1,MSLB1TP9), &
   & ZSLBUF1AU(1,MSLB1QP9),ZSLBUF1AU(1,MSLB1O3P9),ZSLBUF1AU(1,MSLB1LP9), &
   & ZSLBUF1AU(1,MSLB1IP9),ZSLBUF1AU(1,MSLB1AP9), &
   & ZSLBUF1AU(1,MSLB1RSSA9), &
   & PGPP(1,MSLB2U1,IBL),PGPP(1,MSLB2V1,IBL),PGPP(1,MSLB2T1,IBL), &
   & PGPP(1,MSLB2Q1,IBL),PGPP(1,MSLB2O31,IBL),PGPP(1,MSLB2L1,IBL), &
   & PGPP(1,MSLB2I1,IBL),PGPP(1,MSLB2A1,IBL), &
   & PGPP(1,MSLB2SP1,IBL),PGPP(1,MSLB2SV1,IBL), &
   & PGPP(1,MSLB2PD1,IBL),PGPP(1,MSLB2VD1,IBL), &
   & PGPPAUX(1,MSLB2VDAUX1,IBL),PGPP(1,MSLB2Y1,IBL), &
   ! - PC_NOTR arrays (jv 03/2002) ----------
   & PGPP(1,MSLB2PCU1,IBL) , PGPP(1,MSLB2PCV1,IBL) , PGPP(1,MSLB2PCT1,IBL), & 
   & PGPP(1,MSLB2PCPD1,IBL), PGPP(1,MSLB2PCVD1,IBL), PGPP(1,MSLB2PCSP1,IBL), &
   !-----------------------------------------
   & PGPP(1,MSLB2VCVWEI,IBL), &
   & ZEDOTT9(1,1,IBL),ZUNLT9(1,1,IBL),ZVNLT9(1,1,IBL),ZTNLT9(1,1,IBL), &
   & ZSPNLT9(1,1,IBL),ZSPDNLT9(1,1,IBL),ZVWVNLT9(1,NSLEVW,IBL),ZYNLT9(1,1,IBL), &
   & ZNHXT9(1,1,IBL), &
   !--- corrector buffers (jv 03/2002) ---
   & ZCUNLT9(1,1,IBL),ZCVNLT9(1,1,IBL) ,ZCTNLT9(1,1,IBL), &
   & ZCSPDNLT9(1,1,IBL),ZCVWVNLT9(1,NSLEVW,IBL),ZCSVDAUXT9(1,1,IBL), &
   & ZCSPNLT9(1,1,IBL), &
   & ZGPNH(1,IGPNH_U ,IBL) ,ZGPNH(1,IGPNH_V ,IBL),ZGPNH(1,IGPNH_T ,IBL), &
   & ZGPNH(1,IGPNH_PD,IBL) ,ZGPNH(1,IGPNH_VD,IBL),ZGPNH(1,IGPNH_SP,IBL), &
   !--------------------------------------
   & ZSLBUF1AU(1,MSLB1UR0),ZSLBUF1AU(1,MSLB1VR0),ZSLBUF1AU(1,MSLB1WR0), &
   & ZSLBUF1AU(1,MSLB1UR9),ZSLBUF1AU(1,MSLB1VR9), &
   & PGPP(1,MSLB2USI,IBL),PGPP(1,MSLB2VSI,IBL),PGPP(1,MSLB2TSI,IBL), &
   & PGPP(1,MSLB2SPSI,IBL), &
   & PGPP(1,MSLB2PDSI,IBL),PGPP(1,MSLB2VDSI,IBL), &
   & PGPP(1,MSLB2URL,IBL),PGPP(1,MSLB2VRL,IBL),PGPP(1,MSLB2WRL,IBL), &
   & ZD3Y, &
   & 'CPG_DYN')

!*       5.3   Update PSLBUF1.

  IF (LLUSEPB1) THEN
    DO JFLD=1,NFLDSLB1
      DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,IGPCOMP)
        PSLBUF1(NSLCORE(JROF),JFLD)=ZSLBUF1AU(JROF-ISTGLO+1,JFLD)
      ENDDO
    ENDDO
  ENDIF

!     ------------------------------------------------------------------

!
!*       6.    FINAL PART OF NON-LAGGED GRID-POINT COMPUTATIONS.
!              -------------------------------------------------

  CALL CPG_END( &
   & CDCONF, &
   & IST,IEND,ISTC,IENDC,IPCT,ISTGLO, &
   & IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW, &
   & LLNHSITER,LFULLIMP,LLADNMI,LLDIAB,LLLSTEP,LLNHSFIRST, &
   & GM(IOFF), &
   & ZGPIN(1,MTT0,IBL),ZGPIN(1,MQT0,IBL), &
   & ZGPIN(1,MO3T0,IBL),ZGPIN(1,MLT0,IBL), &
   & ZGPIN(1,MIT0,IBL),ZGPIN(1,MAT0,IBL), &
   & ZGPIN(1,MSVT0,IBL),ZGPIN(1,MSPDT0,IBL), &
   & ZGPIN(1,MSVDT0,IBL),ZGPINAUX(1,MSVDAUXT0,IBL), &
   & ZGPIN(1,MSPT0,IBL),ZSPT0(1,IBL), &
   & ZGPIN(1,MSPT0L,IBL),ZGPIN(1,MSPT0M,IBL), &
   & ZD3Y,ZRRED0(1,1,IBL), &
   & ZGPHL(1,0,IBL),ZGPHM(1,0,IBL),ZWW0(1,1,IBL), &
   & ZQS(1,IBL), &
   & ZTT9(1,1,IBL),ZQT9(1,1,IBL),ZO3T9(1,1,IBL), &
   & ZLT9(1,1,IBL),ZIT9(1,1,IBL),ZAT9(1,1,IBL),ZSVT9(1,1,1,IBL), &
   & ZSPDT9(1,1,IBL),ZSVDT9(1,1,IBL),ZSVDAUXT9(1,1,IBL), &
   & ZZSPT9(1,IBL),ZSPT9(1,IBL), &
   & ZVCASRS9F(1,1,IBL), &
   & ZEDOTT9(1,1,IBL),ZUNLT9(1,1,IBL),ZVNLT9(1,1,IBL),ZTNLT9(1,1,IBL), &
   & ZSPNLT9(1,1,IBL),ZSPDNLT9(1,1,IBL),ZVWVNLT9(1,NSLEVW,IBL),ZYNLT9(1,1,IBL), &
   & ZNHXT9(1,1,IBL), &
   !-- corrector buffers ---
   & ZCUNLT9(1,1,IBL),ZCVNLT9(1,1,IBL) ,ZCTNLT9(1,1,IBL), &
   & ZCSPNLT9(1,1,IBL),ZCSPDNLT9(1,1,IBL), &
   & ZCVWVNLT9(1,NSLEVW,IBL),ZCSVDAUXT9(1,1,IBL), &
   !------------------------
   & ZGP1(1,1,IBL), &
   & ZGPIN(1,MUT0,IBL),ZGPIN(1,MVT0,IBL), &
   & ZGPIN(1,MDIVT0,IBL),ZGPIN(1,MVORT0,IBL), &
   & ZGPIN(1,MUT0L,IBL),ZGPIN(1,MVT0L,IBL), &
   & ZGPIN(1,MTT0L,IBL),ZGPIN(1,MTT0M,IBL), &
   & ZGPIN(1,MQT0L,IBL),ZGPIN(1,MQT0M,IBL), &
   & ZGPIN(1,MO3T0L,IBL),ZGPIN(1,MO3T0M,IBL), &
   & ZGPIN(1,MLT0L,IBL),ZGPIN(1,MLT0M,IBL), &
   & ZGPIN(1,MIT0L,IBL),ZGPIN(1,MIT0M,IBL), &
   & ZGPIN(1,MSVT0L,IBL),ZGPIN(1,MSVT0M,IBL), &
   & ZGPIN(1,MSPDT0L,IBL),ZGPIN(1,MSPDT0M,IBL), &
   & ZGPIN(1,MSVDT0L,IBL),ZGPIN(1,MSVDT0M,IBL), &
   & ZGPINAUX(1,MSVDAUXT0L,IBL),ZGPINAUX(1,MSVDAUXT0M,IBL), &
   & ZUT9(1,1,IBL),ZVT9(1,1,IBL), &
   & ZDIVT9(1,1,IBL),ZVORT9(1,1,IBL), &
   & ZUT9L(1,1,IBL),ZVT9L(1,1,IBL),ZTT9L(1,1,IBL),ZTT9M(1,1,IBL), &
   & ZSPDT9L(1,1,IBL),ZSPDT9M(1,1,IBL),ZSVDT9L(1,1,IBL),ZSVDT9M(1,1,IBL), &
   & ZZSPT9L(1,IBL),ZZSPT9M(1,IBL), &
   & PGPP(1,1,IBL),ZGP(1,1,IBL),ZGPNH(1,1,IBL), &
   & 'CPG_END')

!     ------------------------------------------------------------------

ENDDO
!$OMP END DO
IF (ALLOCATED(ZSLBUF1AU)) THEN
  DEALLOCATE(ZSLBUF1AU)
ENDIF
!$OMP END PARALLEL
CALL GSTATS(1027,1)

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!
!*       7.    FINAL CALCULATIONS.
!              -------------------

! * update vmax for Eulerian CFL criterion.
IF(.NOT.LSLAG) THEN
  DO JBLK=1,NGPBLKS
    DO JLEV=1,NFLEVG
      VMAX(JLEV)=MAX(VMAX(JLEV),ZVMX(JLEV,JBLK))
    ENDDO
  ENDDO
ENDIF

! * Semi-Lagrangian mass fix.
IF (LMASCOR) THEN
  CALL GAVGE(XMSPT0,ZSTOBUF)
ENDIF

!     ------------------------------------------------------------------

!
!*       8.    FINAL DEALLOCATIONS.
!              --------------------

! * Deallocate "T9" arrays.

IF (ALLOCATED(ZUT9)) THEN
  DEALLOCATE(ZUT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZUT9     '
ENDIF
IF (ALLOCATED(ZVT9)) THEN
  DEALLOCATE(ZVT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZVT9     '
ENDIF
IF (ALLOCATED(ZTT9)) THEN
  DEALLOCATE(ZTT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZTT9     '
ENDIF
IF (ALLOCATED(ZTT9L)) THEN
  DEALLOCATE(ZTT9L)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZTT9L    '
ENDIF
IF (ALLOCATED(ZTT9M)) THEN
  DEALLOCATE(ZTT9M)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZTT9M    '
ENDIF
IF (ALLOCATED(ZQT9)) THEN
  DEALLOCATE(ZQT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZQT9     '
ENDIF
IF (ALLOCATED(ZO3T9)) THEN
  DEALLOCATE(ZO3T9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZO3T9    '
ENDIF
IF (ALLOCATED(ZLT9)) THEN
  DEALLOCATE(ZLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZLT9     '
ENDIF
IF (ALLOCATED(ZIT9)) THEN
  DEALLOCATE(ZIT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZIT9     '
ENDIF
IF (ALLOCATED(ZAT9)) THEN
  DEALLOCATE(ZAT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZAT9     '
ENDIF
IF (ALLOCATED(ZSVT9)) THEN
  DEALLOCATE(ZSVT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSVT9    '
ENDIF
IF (ALLOCATED(ZSPDT9)) THEN
  DEALLOCATE(ZSPDT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSPDT9   '
ENDIF
IF (ALLOCATED(ZSPDT9L)) THEN
  DEALLOCATE(ZSPDT9L)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSPDT9L  '
ENDIF
IF (ALLOCATED(ZSPDT9M)) THEN
  DEALLOCATE(ZSPDT9M)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSPDT9M  '
ENDIF
IF (ALLOCATED(ZSVDT9)) THEN
  DEALLOCATE(ZSVDT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSVDT9   '
ENDIF
IF (ALLOCATED(ZSVDAUXT9)) THEN
  DEALLOCATE(ZSVDAUXT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSVDAUXT9   '
ENDIF
IF (ALLOCATED(ZSVDT9L)) THEN
  DEALLOCATE(ZSVDT9L)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSVDT9L  '
ENDIF
IF (ALLOCATED(ZSVDT9M)) THEN
  DEALLOCATE(ZSVDT9M)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSVDT9M  '
ENDIF
IF (ALLOCATED(ZSPT9)) THEN
  DEALLOCATE(ZSPT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSPT9    '
ENDIF
IF (ALLOCATED(ZSPT9L)) THEN
  DEALLOCATE(ZSPT9L)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSPT9L   '
ENDIF
IF (ALLOCATED(ZSPT9M)) THEN
  DEALLOCATE(ZSPT9M)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSPT9M   '
ENDIF
IF (ALLOCATED(ZZSPT9)) THEN
  DEALLOCATE(ZZSPT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZZSPT9   '
ENDIF
IF (ALLOCATED(ZZSPT9L)) THEN
  DEALLOCATE(ZZSPT9L)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZZSPT9L  '
ENDIF
IF (ALLOCATED(ZZSPT9M)) THEN
  DEALLOCATE(ZZSPT9M)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZZSPT9M  '
ENDIF
IF (ALLOCATED(ZDIVT9)) THEN
  DEALLOCATE(ZDIVT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZDIVT9   '
ENDIF
IF (ALLOCATED(ZVORT9)) THEN
  DEALLOCATE(ZVORT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZVORT9   '
ENDIF
IF (ALLOCATED(ZUT9L)) THEN
  DEALLOCATE(ZUT9L)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZUT9L    '
ENDIF
IF (ALLOCATED(ZVT9L)) THEN
  DEALLOCATE(ZVT9L)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZVT9L    '
ENDIF

! * Deallocate "NLT9" arrays.

IF (ALLOCATED(ZEDOTT9)) THEN
  DEALLOCATE(ZEDOTT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZEDOTT9  '
ENDIF
IF (ALLOCATED(ZUNLT9)) THEN
  DEALLOCATE(ZUNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZUNLT9   '
ENDIF
IF (ALLOCATED(ZVNLT9)) THEN
  DEALLOCATE(ZVNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZVNLT9   '
ENDIF
IF (ALLOCATED(ZTNLT9)) THEN
  DEALLOCATE(ZTNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZTNLT9   '
ENDIF
IF (ALLOCATED(ZSPNLT9)) THEN
  DEALLOCATE(ZSPNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSPNLT9  '
ENDIF
IF (ALLOCATED(ZSPDNLT9)) THEN
  DEALLOCATE(ZSPDNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSPDNLT9 '
ENDIF
IF (ALLOCATED(ZVWVNLT9)) THEN
  DEALLOCATE(ZVWVNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZVWVNLT9 '
ENDIF
IF (ALLOCATED(ZYNLT9)) THEN
  DEALLOCATE(ZYNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZYNLT9   '
ENDIF
IF (ALLOCATED(ZNHXT9)) THEN
  DEALLOCATE(ZNHXT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZNHXT9   '
ENDIF

! * deallocate corrector arrays

! arrays CXNLT9
IF (ALLOCATED(ZCUNLT9)) THEN
  DEALLOCATE(ZCUNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZCUNLT9   '
ENDIF
IF (ALLOCATED(ZCVNLT9)) THEN
  DEALLOCATE(ZCVNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZCVNLT9   '
ENDIF
IF (ALLOCATED(ZCTNLT9)) THEN
  DEALLOCATE(ZCTNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZCTNLT9   '
ENDIF
IF (ALLOCATED(ZCSPNLT9)) THEN
  DEALLOCATE(ZCSPNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZCSPNLT9  '
ENDIF
IF (ALLOCATED(ZCSPDNLT9)) THEN
  DEALLOCATE(ZCSPDNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZCSPDNLT9 '
ENDIF
IF (ALLOCATED(ZCVWVNLT9)) THEN
  DEALLOCATE(ZCVWVNLT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZCVWVNLT9 '
ENDIF
IF (ALLOCATED(ZCSVDAUXT9)) THEN
  DEALLOCATE(ZCSVDAUXT9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZCSVDAUXT9 '
ENDIF

! * Deallocate the other "9" variables.

IF (ALLOCATED(ZPRE9)) THEN
  DEALLOCATE(ZPRE9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZPRE9    '
ENDIF
IF (ALLOCATED(ZPRE9F)) THEN
  DEALLOCATE(ZPRE9F)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZPRE9F   '
ENDIF
IF (ALLOCATED(ZDELP9)) THEN
  DEALLOCATE(ZDELP9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZDELP9   '
ENDIF
IF (ALLOCATED(ZRDELP9)) THEN
  DEALLOCATE(ZRDELP9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZRDELP9  '
ENDIF
IF (ALLOCATED(ZLNPR9)) THEN
  DEALLOCATE(ZLNPR9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZLNPR9   '
ENDIF
IF (ALLOCATED(ZALPH9)) THEN
  DEALLOCATE(ZALPH9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZALPH9   '
ENDIF
IF (ALLOCATED(ZLHU9)) THEN
  DEALLOCATE(ZLHU9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZLHU9    '
ENDIF
IF (ALLOCATED(ZLHV9)) THEN
  DEALLOCATE(ZLHV9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZLHV9    '
ENDIF
IF (ALLOCATED(ZR9)) THEN
  DEALLOCATE(ZR9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZR9      '
ENDIF
IF (ALLOCATED(ZCP9)) THEN
  DEALLOCATE(ZCP9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZCP9     '
ENDIF
IF (ALLOCATED(ZPHI9)) THEN
  DEALLOCATE(ZPHI9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZPHI9    '
ENDIF
IF (ALLOCATED(ZPHIF9)) THEN
  DEALLOCATE(ZPHIF9)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZPHIF9   '
ENDIF
IF (ALLOCATED(ZVCRSSA9F)) THEN
  DEALLOCATE(ZVCRSSA9F)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZVCRSSA9F'
ENDIF
IF (ALLOCATED(ZVCASRS9F)) THEN
  DEALLOCATE(ZVCASRS9F)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZVCASRS9F'
ENDIF

! * Deallocate the other variables.

IF (ALLOCATED(ZGP)) THEN
  DEALLOCATE(ZGP)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZGP      '
ENDIF
IF (ALLOCATED(ZGPNH)) THEN
  DEALLOCATE(ZGPNH)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZGPNH    '
ENDIF
IF (ALLOCATED(ZGPIN)) THEN
  DEALLOCATE(ZGPIN)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZGPIN    '
ENDIF
IF (ALLOCATED(ZGPINAUX)) THEN
  DEALLOCATE(ZGPINAUX)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZGPINAUX '
ENDIF
IF (ALLOCATED(ZVMX)) THEN
  DEALLOCATE(ZVMX)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZVMX     '
ENDIF
IF (ALLOCATED(ZSTOBUF)) THEN
  DEALLOCATE(ZSTOBUF)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZSTOBUF  '
ENDIF

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG
