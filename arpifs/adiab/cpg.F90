SUBROUTINE CPG(KCURRENT_ITER,LDFULLIMP,LDNHDYN,CDCONF,&
 &LDRETCFOU,LDWRTCFOU0,LDRETC,&
 &KGL1,KGL2,KGL3,KGL4,KOFF,&
 &KNUMB,KSTGLO,KNUMBE,KWORK,PWORK,KPROC,&
 &PB1,PB2,PRCORI,PRCORIC,PGEMU,PGSQM2,PGELAM,PGESLO,PGECLO,PGM,PRATATH,&
 &PRATATX,PGOMVRL,PGOMVRM,PGNORDL,PGNORDM,PGNORDLCL,PGNORDMCL,PGNORDMCM,&
 &POROG,POROGL,&
 &POROGM,POROGLL,POROGMM,POROGLM,&
 &PBASCOTC,PBASSITC,&
 &PVORT0,PDIVT0,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PSPD0,PSVD0,&
 &PSVT0,PSPT0,&
 &PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L,PLT0L,PIT0L,PSPD0L,PSVD0L,PSVT0L,&
 &PSPT0L,&
 &PTT0M,PQT0M,PO3T0M,PLT0M,PIT0M,PSPD0M,PSVD0M,PSVT0M,PSPT0M,PAT0,&
 &PEVT0,&
 &PACM,&
 &PFORAB3C,PFORAB4C,PFORAB6C,PFORAB3N,PFORAB4N,PFORAB6N,&
 &PFORAT1C,PFORAT2C,PFORAT3C,PFORAT4C,PFORAT5C,&
 &PFORAT1N,PFORAT2N,PFORAT3N,PFORAT4N,PFORAT5N,&
 &PFOCOR,PFOAC,&
 &PRAB3C,PRAB4C,PRAB6C,PRAB3N,PRAB4N,PRAB6N,&
 &PRAT1C,PRAT2C,PRAT3C,PRAT4C,PRAT5C,&
 &PRAT1N,PRAT2N,PRAT3N,PRAT4N,PRAT5N,&
 &PCOR,PAC,&
 &PVMX,PGPNAUX,PSTOBUF,&
 &CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSUR   ,NDGSA    ,NDGEN    ,&
            &NDLSUR   ,NFLEVG   ,NFPASS   ,NPROMA   ,NG2D9    ,&
            &NG3D9    ,NPROMB   ,NPROMM   ,NPROMNH  ,LVOR     ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPL     ,LSPI     ,&
            &LSPA     ,LGPO3    ,LSPO3    ,NTCMAX   ,NPROMVC  ,&
            &NFGPNH
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : NSTART   ,NSTOP    ,NFRCO    ,LMLTSK   ,&
            &LSLAG    ,LTWOTL   ,LSPRT    ,&
            &LNHDYN   ,LCUD     ,LMESSP   ,LALLOPR  ,LRUBC   ,&
            &NCONF    ,LRADVTORO,NPROC    ,LVERCOR
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RG       ,RD       ,RV
USE YOMDYN   , ONLY : SITLAH   ,SITLAF   ,SIDPHI   ,RCUDWL   ,&
            &NLOSP    ,TSTEP    ,TDT      ,LFREIN   ,LADVAMV ,&
            &NVLAG    ,LADVF    ,L2TLFF   ,NSITER
USE YOMGEM   , ONLY : NLOEN    ,VBH      ,VAH      ,VC       ,&
            &VDELB    ,NSTTYP   ,RSTRET  ,NGPTOTG  ,NGPTOT
USE YOMZDI   , ONLY : NFRZFI   ,NFRZDY   ,NFRZGI   ,LZDIFI   ,&
            &LZDIDY   ,LZDIGI   ,LZDIFF
USE YOMINI   , ONLY : LINITER
USE YOMNMIA  , ONLY : RTACUMT  ,LACUMTND
USE YOMLUN   , ONLY : NULOUT
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NDIST    ,NDIEND   ,&
            &NCIST    ,NCIEND   ,NBFPSL1  ,NBFPSL2  ,NLATPBF  ,&
            &NLOCKSL1 ,NLOCKSL2 ,NSLB1    ,NSLB2    ,NFLDSLB1 ,&
            &NFLDSLB2 ,NSLB1EV  ,NSLB2EV  ,NBFLDA
USE YOMGPPB  , ONLY : GPPBUF
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMPPC   , ONLY : LMOVPH
USE YOMRIP   , ONLY : RIP0
USE YOERIP   , ONLY : RIP0M
USE YOMRIP15 , ONLY : RIP0M15
USE YOMNUD   , ONLY : NFNUDG   ,LNUDG
USE YOMSNU   , ONLY : XPNUDG
USE YOMIOP   , ONLY : NG3D95   ,NG2D95   ,NG2DS5
USE YOMIOPNH , ONLY : NG3NH95  ,LTRAJNH
USE YOMMASS  , ONLY : LMASCOR
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS   ,L2PHYS   ,LOZONE   ,&
            &LRAYFM   ,LRAYFM15 ,LSOLV
USE YOMPHY2  , ONLY : TSPHY
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LRAYSP
USE YOMRCOEF , ONLY : LRCOEF   ,LTLADDIA ,NG3SR    ,NGMTR
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY   ,LEO3CH
USE YOPHLC   , ONLY : LSPHLC
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NCSS     ,NVCLIV   ,&
            &NVCLIN   ,NVCLIA   ,NVCLIG   ,NVTEND   ,&
            &NVCLIS   ,NTOZ1D   ,NTOZ2D   ,NTOZ3D   ,NTSSG
USE YOMLDDH  , ONLY : LSDDH    ,LHDREP
USE YOMMDDH  , ONLY : NDHCSSU  ,NDHCVSUN
USE YOMCFU   , ONLY : LCUMFU
USE YOMXFU   , ONLY : LXFU     ,LRESET
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOMPONG  , ONLY : LEPONGE
USE PTRGP0   , ONLY : MGP0     ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,&
            &MTRENU0  ,MWRENU0
USE PTRGP9   , ONLY : MGP9     ,MTSLNU9  ,MQLINU9  ,MFSNNU9  ,&
            &MTRENU9  ,MWRENU9
USE PTRGP1   , ONLY : MTSLNU1  ,MQLINU1  ,MFSNNU1  ,MTRENU1  ,MWRENU1
USE PTRGPD   , ONLY : MVTEND   ,MVFZ0F   ,MVFZ0RLF ,MVFALBF  ,&
            &MVFALBSF ,MVFCONT  ,MVFEMISF ,MVFGETRL ,MVFITM   ,&
            &MVFSST   ,MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVVIVEG  ,&
            &MVVRSMIN ,MVVARG   ,MVVSAB   ,MVVD2    ,MVVLAI   ,&
            &MVVHV    ,MVVZ0H   ,MVPTPC   ,MVPWPC   ,MVNNEBH  ,&
            &MVAESEA  ,MVAELAN  ,MVAEURB  ,MVAEDES  ,MVGICFR  ,&
            &MVGSOUP  ,MVGIRUP  ,MVGCHSS  ,MVGEVAP  ,MVGTAUX  ,&
            &MVGTAUY  ,MVUST    ,MVUSM    ,MVURM    ,MVUSD    ,&
            &MVREMTD  ,MVREMTU  ,MVRTRSW
USE PTRSLB1  , ONLY : RPARSL1  ,MSLBUF1  ,MSLB1U9  ,MSLB1V9  ,&
            &MSLB1T9  ,MSLB1DAT9,MSLB1Q9  ,MSLB1O39 ,MSLB1L9  ,&
            &MSLB1I9  ,MSLB1A9  ,MSLB1SV9 ,MSLB1PD9 ,MSLB1VD9 ,&
            &MSLB1Y9  ,MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,&
            &MSLB1VR9 ,MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,MSLB1Q0  ,&
            &MSLB1PD0 ,MSLB1VD0 ,MSLB1C9  ,MSLB1DAC9,MSLB1SP9 ,&
            &MSLB1SP0 ,MSLB1C0  ,MSLB1UZ9 ,MSLB1VZ9 ,MSLB1TZ9 ,&
            &MSLB1QZ9 ,MSLB1O3Z9,MSLB1LZ9 ,MSLB1IZ9 ,MSLB1AZ9 ,&
            &MSLB1SVZ9,MSLB1DER ,&
            &MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1QP9 ,MSLB1O3P9,&
            &MSLB1LP9 ,MSLB1IP9 ,MSLB1AP9
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,&
            &MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2PD1 ,&
            &MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,MSLB2U0  ,&
            &MSLB2V0  ,MSLB2T0  ,MSLB2SP0 ,MSLB2U9  ,MSLB2V9  ,&
            &MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,&
            &MSLB2A9  ,MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,&
            &MSLB2PDSI,MSLB2VDSI,MSLB2SPSI,MSLB2VVEL,MSLB2URL ,&
            &MSLB2VRL ,MSLB2WRL ,&
            &MSLB2XU0L,MSLB2XV0L,MSLB2XT0L,MSLB2XQ0L,MSLB2XO30L,&
            &MSLB2XL0L,MSLB2XI0L,MSLB2XSV0L,&
            &MSLB2XSPD0L,MSLB2XSVD0L,MSLB2XSP0L,&
            &MSLB2XU0M,MSLB2XV0M,MSLB2XT0M,MSLB2XQ0M,MSLB2XO30M,&
            &MSLB2XL0M,MSLB2XI0M,MSLB2XSV0M,&
            &MSLB2XSPD0M,MSLB2XSVD0M,MSLB2XSP0M

#ifdef DOC
!**** *CPG* - Grid point calculations.

!     Purpose.
!     --------
!           Grid point calculations.

!**   Interface.
!     ----------
!        *CALL* *CPG(...)*

!        Explicit arguments :
!        --------------------
!        CDCONF    : configuration of work
!        LDRETCFOU : .T. -> CPPFTTCINV is called.
!        LDWRTCFOU0: .T. -> CPPFTTCDIR is called.
!        LDRETC    : .T. -> FFT are called to get transmission
!                    coefficients from spectral space.
!        KGL1,KGL2 : first and last latitude of computations
!                    - bounds NPROMA-packets for SM calculations.
!                    - bounds NGPTOT-packets for DM calculations.
!        KGL3,KGL4 : DM-local first and last latitude of computations
!                    - bounds NPROMA-packets for SM and DM calculations.
!        KOFF      : index offset between NPROMM-arrays and NBDYSZ-arrays.
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        KPROC     : packet number
!        ! missing comments for some geometrical arrays.
!        PBASCOTC  : basis of cosinus for slow Fourier transforms.
!        PBASSITC  : basis of sinus for slow Fourier transforms.
!        PVORT0    : vorticity  time t
!        PDIVT0    : divergence  time t
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : specific humidity time t
!        PO3T0     : ozone mixing ratio time t (EC)
!        PLT0      : liquid water time t
!        PIT0      : ice water time t
!        PSPD0     : Scaled Pressure Departure time t
!        PSVD0     : Scaled Vertical Divergence time t
!        PSVT0     : passiv scalars time t
!        PSPT0     : surface pressure variable time t
!        PAT0      : cloud fraction time t
!        PEVT0     : eta dot  dp/d eta at the top time t
!   --  longitudinal derivatives ---
!        PUT0L     : zonal wind time t
!        PVT0L     : meridional wind time t
!        PTT0L     : temperature time t
!        PQT0L     : humidity time t
!        PO3T0L    : ozone mixing ratio time t (EC)
!        PLT0L     : water time t
!        PIT0L     : solid water (ice) time t
!        PSPD0L    : Scaled Pressure Departure time t
!        PSVD0L    : Scaled Vertical Divergence time t
!        PSVT0L    : passiv scalars time t
!        PSPT0L    : surface pressure variable time t
!   --  meridional derivatives ---
!        PTT0M     : temperature time t
!        PQT0M     : humidity time t
!        PO3T0M    : ozone mixing ratio time t (EC)
!        PLT0M     : water time t
!        PIT0M     : solid water (ice) time t
!        PSPD0M    : Scaled Pressure Departure time t
!        PSVD0M    : Scaled Vertical Divergence time t
!        PSVT0M    : passiv scalars time t
!        PSPT0M    : surface pressure variable time t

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

!     INPUT-TEST
!     ----------
!        CDLOCK    : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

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
!      Modified 00-04-03 E. Bazile (t'aurais pu signer) & R. El Khatib - CAPE etc.
!      Modified 00-08-16 K.YESSAD: relaxation of thin layer hypothesis in
!       the Eulerian hydrostatic model (adiabatic part) and in the DDH.
!      Modified 00-06-13 R. El Khatib - Height of PBL & gusts
!      Modified 00-07-07 E. Bazile (j'ai signe !) and R. El Khatib - MOCON
!      Modified 00-10-02 C. Fischer : call gnhsim (moved from scan2m)
!      Modified 00-10-10 R. El Khatib No large scale precip. contrib. for mocon.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MGETBUF


CHARACTER*1 CDCONF
LOGICAL,INTENT(IN)   :: LDFULLIMP
LOGICAL,INTENT(IN)   :: LDNHDYN
LOGICAL,INTENT(IN)   :: LDRETCFOU
LOGICAL,INTENT(IN)   :: LDWRTCFOU0
LOGICAL,INTENT(IN)   :: LDRETC

!     DUMMY INTEGER SCALARS
INTEGER_M :: KCURRENT_ITER
INTEGER_M :: KGL1
INTEGER_M :: KGL2
INTEGER_M,INTENT(IN) :: KGL3
INTEGER_M,INTENT(IN) :: KGL4
INTEGER_M,INTENT(IN) :: KOFF
INTEGER_M :: KNUMB
INTEGER_M :: KNUMBE
INTEGER_M :: KPROC
INTEGER_M :: KSTGLO
INTEGER_M :: KWORK



!     Control of parameterisations Meteo-France
!     ------------------------------------------
!     ECMWF physics switches
!     ----------------------
!     Surface fields and geographical constants
!     Diagnostics DDH
!     ---------------
!     ACCUMULATED AND INSTANTANEOUS FLUX
!     ----------------------------------

REAL_B :: PWORK(KWORK)
REAL_B :: PB1  (NPROMA,NFLDSLB1,NSLB1)
REAL_B :: PB2  (NPROMA,NFLDSLB2,NSLB2)
REAL_B :: PRCORI (NPROMA )
REAL_B :: PRCORIC(NPROMA )
REAL_B :: PGEMU  (NPROMA )
REAL_B :: PGSQM2 (NPROMA )
REAL_B :: PGELAM (NPROMA )
REAL_B :: PGESLO (NPROMA )
REAL_B :: PGECLO (NPROMA )
REAL_B :: PGM    (NPROMA )
REAL_B :: PRATATH(NPROMA )
REAL_B :: PRATATX(NPROMA)
REAL_B :: PGOMVRL(NPROMA )
REAL_B :: PGOMVRM(NPROMA )
REAL_B :: PGNORDL(NPROMA )
REAL_B :: PGNORDM(NPROMA )
REAL_B :: PGNORDLCL(NPROMA )
REAL_B :: PGNORDMCL(NPROMA )
REAL_B :: PGNORDMCM(NPROMA )
REAL_B :: POROG  (NPROMA )
REAL_B :: POROGL (NPROMA )
REAL_B :: POROGM (NPROMA )
REAL_B :: POROGLL(NPROMNH )
REAL_B :: POROGMM(NPROMNH )
REAL_B :: POROGLM(NPROMNH )
REAL_B,INTENT(IN) :: PBASCOTC(NTCMAX,NPROMM)
REAL_B,INTENT(IN) :: PBASSITC(NTCMAX,NPROMM)
REAL_B :: PVORT0(NPROMA,NFLEVG)
REAL_B :: PDIVT0(NPROMA,NFLEVG)
REAL_B :: PUT0  (NPROMA,NFLEVG)
REAL_B :: PVT0  (NPROMA,NFLEVG)
REAL_B :: PTT0  (NPROMA,NFLEVG)
REAL_B :: PQT0  (NPROMA,NFLEVG)
REAL_B :: PO3T0 (NPROMA,NFLEVG)
REAL_B :: PLT0  (NPROMA,NFLEVG)
REAL_B :: PIT0  (NPROMA,NFLEVG)
REAL_B :: PSPD0 (NPROMA,NFLEVG)
REAL_B :: PSVD0 (NPROMA,NFLEVG)
REAL_B :: PSVT0 (NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0 (NPROMA)
REAL_B :: PUT0L (NPROMA,NFLEVG)
REAL_B :: PVT0L (NPROMA,NFLEVG)
REAL_B :: PTT0L (NPROMA,NFLEVG)
REAL_B :: PQT0L (NPROMA,NFLEVG)
REAL_B :: PO3T0L(NPROMA,NFLEVG)
REAL_B :: PLT0L (NPROMA,NFLEVG)
REAL_B :: PIT0L (NPROMA,NFLEVG)
REAL_B :: PSPD0L(NPROMA,NFLEVG)
REAL_B :: PSVD0L(NPROMA,NFLEVG)
REAL_B :: PSVT0L(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0L(NPROMA)
REAL_B :: PTT0M (NPROMA,NFLEVG)
REAL_B :: PQT0M (NPROMA,NFLEVG)
REAL_B :: PO3T0M(NPROMA,NFLEVG)
REAL_B :: PLT0M (NPROMA,NFLEVG)
REAL_B :: PIT0M (NPROMA,NFLEVG)
REAL_B :: PSPD0M(NPROMA,NFLEVG)
REAL_B :: PSVD0M(NPROMA,NFLEVG)
REAL_B :: PSVT0M(NPROMA,NFLEVG,NFPASS)
REAL_B :: PSPT0M(NPROMA)
REAL_B :: PAT0  (NPROMA,NFLEVG)
REAL_B :: PEVT0(NPROMA)
REAL_B :: PSTOBUF (NPROMA)
REAL_B :: PGPNAUX (NGPTOTG)

REAL_B,INTENT(IN) :: PACM(NFLEVG+1,NFLEVG+1)

REAL_B,INTENT(INOUT) :: PFORAB3C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAB4C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAB6C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAB3N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAB4N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAB6N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT1C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT2C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT3C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT4C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT5C(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT1N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT2N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT3N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT4N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFORAT5N(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFOCOR(NFLEVG,0:2*NTCMAX,KGL3:KGL4)
REAL_B,INTENT(INOUT) :: PFOAC((NFLEVG+1)*(NFLEVG+1),0:2*NTCMAX,KGL3:KGL4)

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

REAL_B :: PVMX(NFLEVG)

! * INPUT-TEST
CHARACTER*3,INTENT(IN) :: CDLOCK

!     Pointer blocks.
!     ---------------


!     Local arrays.
!     -------------

!     time 0.

REAL_B :: ZRT0  (NPROMA,NFLEVG)
REAL_B :: ZRT0L (NPROMA,NFLEVG),ZRT0M (NPROMA,NFLEVG)

REAL_B :: ZSPT0 (NPROMA),ZSPT0L(NPROMA),ZSPT0M(NPROMA)
REAL_B :: ZSPT9 (NPROMA),ZSPT9L(NPROMA),ZSPT9M(NPROMA)

!     --- PHYSICS TENDENCIES TO BE INTERPOLATED AT THE ORIGIN POINT ---

REAL_B, ALLOCATABLE :: ZPBUP9(:,:), ZPBVP9(:,:), ZPBTP9(:,:),&
 &ZPBQP9(:,:),ZPBLP9(:,:), ZPBIP9(:,:), ZPBAP9(:,:),ZPBO3P9(:,:)

REAL_B :: ZTENDH (NPROMM,NFLEVG), ZTENDQ(NPROMM,NFLEVG)
REAL_B :: ZTENDU (NPROMM,NFLEVG), ZTENDV(NPROMM,NFLEVG)
REAL_B :: ZTENDQI(NPROMM,NFLEVG), ZTENDQL(NPROMM,NFLEVG)

REAL_B :: ZTENDT (NPROMM,NFLEVG), ZTNDPS(NPROMM)
REAL_B :: ZTDTS (NPROMM),ZTDTP (NPROMM,NCSS),ZTDWS (NPROMM)
REAL_B :: ZTDWP (NPROMM),ZTDWL (NPROMM),ZTDSNS(NPROMM)
REAL_B :: ZTDWPI(NPROMM),ZTDWSI(NPROMM)
REAL_B :: ZTDALBNS(NPROMA), ZTDRHONS(NPROMA)

REAL_B :: ZDIVT9  (NPROMA,NFLEVG)
REAL_B :: ZUT9    (NPROMA,NFLEVG)
REAL_B :: ZVT9    (NPROMA,NFLEVG)
REAL_B :: ZTT9    (NPROMA,NFLEVG)
REAL_B :: ZQT9    (NPROMA,NFLEVG)
REAL_B :: ZO3T9   (NPROMA,NFLEVG)
REAL_B :: ZLT9    (NPROMA,NFLEVG)
REAL_B :: ZIT9    (NPROMA,NFLEVG)
REAL_B :: ZAT9    (NPROMA,NFLEVG)
REAL_B :: ZSVT9   (NPROMA,NFLEVG,NFPASS)
REAL_B :: ZZSPT9   (NPROMA)
REAL_B :: ZTT9L   (NPROMA,NFLEVG)
REAL_B :: ZTT9M   (NPROMA,NFLEVG)
REAL_B :: ZZSPT9L  (NPROMA)
REAL_B :: ZZSPT9M  (NPROMA)
REAL_B :: ZSPD9   (NPROMNH,NFLEVG)
REAL_B :: ZSVD9   (NPROMNH,NFLEVG)
REAL_B :: ZSPD9L  (NPROMNH,NFLEVG)
REAL_B :: ZSVD9L  (NPROMNH,NFLEVG)
REAL_B :: ZSPD9M  (NPROMNH,NFLEVG)
REAL_B :: ZSVD9M  (NPROMNH,NFLEVG)
REAL_B :: ZEDOTT9 (NPROMA,NFLEVG)
REAL_B :: ZUNLT9  (NPROMA,NFLEVG)
REAL_B :: ZVNLT9  (NPROMA,NFLEVG)
REAL_B :: ZTNLT9  (NPROMA,NFLEVG)
REAL_B :: ZSPNLT9 (NPROMA,NFLEVG)
REAL_B :: ZSVDNLT9(NPROMNH,NFLEVG)
REAL_B :: ZSPDNLT9(NPROMNH,NFLEVG)
REAL_B :: ZYNLT9  (NPROMNH,NFLEVG)
REAL_B :: ZVORT9(NPROMA,NFLEVG)
REAL_B :: ZUT9L(NPROMA,NFLEVG)
REAL_B :: ZVT9L(NPROMA,NFLEVG)

!     Doubly spatially averaged orography in SLAG 
REAL_B :: ZDATT99 (NPROMA,NFLEVG)
REAL_B :: ZDACT99 (NPROMA,NFLEVG)

!     === COMPUTED BY GPPRE ===
! ZPRE0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE0F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL_B :: ZPRE0(NPROMA,0:NFLEVG),ZPRE0F(NPROMA,NFLEVG)

! ZPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

REAL_B :: ZPRE9(NPROMA,0:NFLEVG),ZPRE9F(NPROMA,NFLEVG)

REAL_B :: ZPREHYDSPRE0(NPROMA,NFLEVG) ! "prehyd/pre" on layers.

!     ==== COMPUTED BY GPXYB ===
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

!     ==== COMPUTED BY GPGRXYB ===

REAL_B :: ZLNPR0L(NPROMA,NFLEVG) ! zonal comp of "rssavnabla delta" on layers.
REAL_B :: ZLNPR0M(NPROMA,NFLEVG) ! merid comp of "rssavnabla delta" on layers.
REAL_B :: ZALPH0L(NPROMA,NFLEVG) ! zonal comp of "rssavnabla alpha" on layers.
REAL_B :: ZALPH0M(NPROMA,NFLEVG) ! merid comp of "rssavnabla alpha" on layers.

! zonal and merid comp of "rssavnabla alpha + log(prehyd)" on layers.
REAL_B :: ZALPHPL0L(NPROMA,NFLEVG)
REAL_B :: ZALPHPL0M(NPROMA,NFLEVG)


!     ==== USED IN NON HYDROSTATIC ===

! ZD3Y   : (NPROMNH,  NFLEVG  )   ; EXPLICIT PART OF THE Y-TERM: Y9 -2* Y0
! ZWW0   : (NPROMNH,  NFLEVG  )   ; WEIGHTS FOR HALF-LEVEL WIND CALCULATION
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

REAL_B :: ZNHPRE0L(NPROMNH,NFLEVG)     ! zon comp of "rssavnabla pre" on lay.
REAL_B :: ZNHPRE0M(NPROMNH,NFLEVG)     ! mer comp of "rssavnabla pre" on lay.

!     ==== COMPUTED BY GPRCP ===
! ZR0    : (NPROMA,NFLEVG)       ; R
! ZCP0   : (NPROMA,NFLEVG)       ; CP
! ZKAP0  : (NPROMA,NFLEVG)       ; R/CP

REAL_B :: ZR0(NPROMA,NFLEVG),ZCP0(NPROMA,NFLEVG),ZKAP0(NPROMA,NFLEVG)

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP
! ZKAP9  : (NPROMA,NFLEVG)       ; R/CP

REAL_B :: ZR9(NPROMM,NFLEVG),ZCP9(NPROMM,NFLEVG),ZKAP9(NPROMM,NFLEVG)

!     ==== COMPUTED BY GPGEO ===
! ZPHI0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL HEIGHT
! ZPHIF0 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL HEIGHT

REAL_B :: ZPHI0(NPROMA,0:NFLEVG),ZPHIF0(NPROMA,NFLEVG)

! ZPHI9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

REAL_B :: ZPHI9(NPROMM,0:NFLEVG),ZPHIF9(NPROMM,NFLEVG)

!     ==== COMPUTED BY GPGRGEO ===

REAL_B :: ZPHI0HL(NPROMA,0:NFLEVG) ! zon comp of "rssavnabla (gz)" on interlay.
REAL_B :: ZPHI0HM(NPROMA,0:NFLEVG) ! mer comp of "rssavnabla (gz)" on interlay.
REAL_B :: ZPHI0FL(NPROMA,NFLEVG)   ! zon comp of "rssavnabla (gz)" on layers.
REAL_B :: ZPHI0FM(NPROMA,NFLEVG)   ! mer comp of "rssavnabla (gz)" on layers.

!     ==== COMPUTED BY GPGRP ===

! ZSGRTL  :  (NPROMA,  NFLEVG  ) ; terme de force de pression
! ZSGRTM  :  (NPROMA,  NFLEVG  )

REAL_B :: ZSGRTL(NPROMA,  NFLEVG  ), ZSGRTM(NPROMA,  NFLEVG)

!     ==== COMPUTED BY GPCTY ===
! ZEVEL0 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL0 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV0 : (NPROMA,0:NFLEVG)     ; Vertical integral of divergence without
!                                  "lrubc" and "delta m=1" contributions.
! ZSDVBC0: (NPROMA,0:NFLEVG)     ; Vertical integral of divergence with
!                                  "lrubc" and with "delta m=1" contributions
!                                  for (ETADOT DP/DETA), but without the
!                                  physics of "delta m=1".
! ZSDFI0 : (NPROMA,0:NFLEVG)     : Vertical integral of divergence with
!                                  "lrubc" and with "delta m=1" contributions
!                                  for (ETADOT DP/DETA), and with the
!                                  physics of "delta m=1".
! ZDIVP0 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)

REAL_B :: ZEVEL0(NPROMA,0:NFLEVG)
REAL_B :: ZSDIV0(NPROMA,0:NFLEVG)
REAL_B :: ZSDVBC0(NPROMA,0:NFLEVG)
REAL_B :: ZVVEL0(NPROMA,  NFLEVG)
REAL_B :: ZSDFI0(NPROMA,0:NFLEVG)
REAL_B :: ZDIVP0(NPROMA,  NFLEVG)

!     ==== COMPUTED IN GPPVO ===
! ZTETA0 : (NPROMA,NFLEVG)       ; POTENTIAL TEMPERATURE
! ZPVO0  : (NPROMA,NFLEVG)       ; POTENTIAL VORTICITY

REAL_B :: ZPVO0(NPROMA,NFLEVG), ZTETA0(NPROMA,NFLEVG)

!     ==== SPECIFIC "LVERCOR=T" QUANTITIES ===
!     ==== COMPUTED IN GPVC... ROUTINES ===

REAL_B :: ZVCTS0F(NPROMVC,NFLEVG)     ! "Ts" on layers.
REAL_B :: ZVCTS0FL(NPROMVC,NFLEVG)    ! zonal comp of "rssavnabla Ts" on lay.
REAL_B :: ZVCTS0FM(NPROMVC,NFLEVG)    ! merid comp of "rssavnabla Ts" on lay.
REAL_B :: ZVCRSSA0F(NPROMVC,NFLEVG)   ! "rs/a" on layers.
REAL_B :: ZVCRSSA0H(NPROMVC,0:NFLEVG) ! "rs/a" on interlayers.
REAL_B :: ZVCASRS0F(NPROMVC,NFLEVG)   ! "a/rs" on layers.
REAL_B :: ZVCASRS0H(NPROMVC,0:NFLEVG) ! "a/rs" on interlayers.
REAL_B :: ZVCRSSA0FL(NPROMVC,NFLEVG)  ! zon comp of "rssavnabla (rs/a)" on lay.
REAL_B :: ZVCRSSA0FM(NPROMVC,NFLEVG)  ! mer comp of "rssavnabla (rs/a)" on lay.
REAL_B :: ZVCMUS0F(NPROMVC,NFLEVG)    ! "mu_s" on layers.
REAL_B :: ZVCMUS0FL(NPROMVC,NFLEVG)   ! zonal comp of "rssavnabla mu_s" on lay.
REAL_B :: ZVCMUS0FM(NPROMVC,NFLEVG)   ! merid comp of "rssavnabla mu_s" on lay.
REAL_B :: ZVCW0F(NPROMVC,NFLEVG)      ! "W" on layers.

!     ==== COMPUTED BY CPG   ===
! ZMU0   : (NPROMA)         ; SOLAR ANGLE
! ZMU0M  : (NPROMA)         ; SOLAR ANGLE (mean between radiation steps)
! ZMMU0  : (NPROMA)         ; MEAN SOLAR ANGLE (for given day for simpl.
!                             radiation scheme)
! ZCVGQ : (NPROMA,NFLEVG)      ; CONVERGENCE of humidity
! ZLCVQ : (NPROMA,NFLEVG)      ; Limited physical contribution to the diagnostic 
!                                of moisture convergence 
!                                (remove large scale precipitations contribution)
! ZKENE0 : (NPROMA,NFLEVG)      ; Kinetic energy by unit of mass time 0
! ZPRE0L  : (NPROMA)            ; E-O derivative of Ps ,time 0
! ZPRE0M  : (NPROMA)            ; N-S derivative of Ps ,time 0
! ZPRE9L  : (NPROMA)            ; E-O derivative of Ps ,time9
! ZPRE9M  : (NPROMA)            ; N-S derivative of Ps ,time 0

REAL_B :: ZMU0(NPROMA),ZCVGQ(NPROMM,NFLEVG),ZLCVQ(NPROMA,NFLEVG)
REAL_B :: ZMU0M(NPROMA)
REAL_B :: ZKENE0(NPROMA,NFLEVG)
REAL_B :: ZPRE0L(NPROMA),ZPRE0M(NPROMA)
REAL_B :: ZPRE9L(NPROMA),ZPRE9M(NPROMA)
REAL_B :: ZMMU0(NPROMA)


!     TABLEAUX LOCAUX POUR LES PARAMETRISATIONS PHYSIQUES
!     LOCAL ARRAYS FOR PHYSICAL PARAMETERISATIONS
!     ------------------------------------------------------------------
!     ** POUR L IDENTIFICATION DES TABLEAUX, VOIR LES COMMENTAIRES
!     DES ROUTINES LES UTILISANT, EN PARTICULIER APLPAR **
!     ** FOR ARRAYS IDENTIFICATIONS SEE COMMENTS IN ROUTINES
!     USING THEM SPECIALLY IN APLPAR **

!     --- CHAMPS DE CONSTANTES EN ALTITUDE ---
!     --- UPPER AIR CONSTANTS FIELDS ---
REAL_B :: ZKOZO(NPROMA,NFLEVG*NVCLIS+1)
!     --- CHAMPS DE CONSTANTES EN SUFACE ---
!     --- SURFACE CONSTANT FIELDS ---
REAL_B :: ZTSSG(NPROMA,NTSSG)

!     --- FLUXES FROM PARAMETERISATIONS ---
REAL_B :: ZDIFCQ(NPROMM,0:NFLEVG), ZDIFCS(NPROMM,0:NFLEVG)
REAL_B :: ZDIFCQI(NPROMM,0:NFLEVG), ZDIFCQL(NPROMM,0:NFLEVG)
REAL_B :: ZDIFTQ(NPROMM,0:NFLEVG), ZDIFTS(NPROMM,0:NFLEVG)
REAL_B :: ZDIFTQI(NPROMM,0:NFLEVG), ZDIFTQL(NPROMM,0:NFLEVG)
REAL_B :: ZFCCQN(NPROMM,0:NFLEVG), ZFCCQL(NPROMM,0:NFLEVG)
REAL_B :: ZFCSQN(NPROMM,0:NFLEVG), ZFCSQL(NPROMM,0:NFLEVG)
REAL_B :: ZFCQLNG(NPROMM,0:NFLEVG),ZFCQING(NPROMM,0:NFLEVG)
REAL_B :: ZFCQNG(NPROMM,0:NFLEVG), ZFPLCL(NPROMM,0:NFLEVG)
REAL_B :: ZFPLCN(NPROMM,0:NFLEVG), ZFPLSL(NPROMM,0:NFLEVG)
REAL_B :: ZFPLSN(NPROMM,0:NFLEVG), ZFRSO (NPROMM,0:NFLEVG,NTSSG+1)
REAL_B :: ZFRTH (NPROMM,0:NFLEVG,NTSSG+1), ZSTRCU(NPROMM,0:NFLEVG)
REAL_B :: ZSTRCV(NPROMM,0:NFLEVG), ZSTRDU(NPROMM,0:NFLEVG)
REAL_B :: ZSTRDV(NPROMM,0:NFLEVG), ZSTRTU(NPROMM,0:NFLEVG)
REAL_B :: ZSTRTV(NPROMM,0:NFLEVG)
REAL_B :: ZSTRMU(NPROMM,0:NFLEVG)
REAL_B :: ZSTRMV(NPROMM,0:NFLEVG)
REAL_B :: ZFRMH (NPROMM,0:NFLEVG)
REAL_B :: ZFCHOZ(NPROMM,0:NFLEVG)

!     --- FLUXES FROM PARAMETERISATIONS AND TENDENCIES COMP.
REAL_B :: ZFP(NPROMM,0:NFLEVG),ZFEPFP(NPROMM,0:NFLEVG)
REAL_B :: ZFDIS (NPROMM,0:NFLEVG), ZFHP(NPROMM,0:NFLEVG)
REAL_B :: ZFHPSL(NPROMM,0:NFLEVG), ZFHPSN(NPROMM,0:NFLEVG)
REAL_B :: ZFHPCL(NPROMM,0:NFLEVG), ZFHPCN(NPROMM,0:NFLEVG)
REAL_B :: ZFHSCL(NPROMM,0:NFLEVG), ZFHSCN(NPROMM,0:NFLEVG)
REAL_B :: ZFHSSL(NPROMM,0:NFLEVG), ZFHSSN(NPROMM,0:NFLEVG)

!     --- MISCELLANEOUS PARAMETERISATIONS, 2D ARRAYS ---
REAL_B :: ZLSCPE (NPROMM,NFLEVG), ZLH    (NPROMM,NFLEVG)
REAL_B :: ZNEB   (NPROMA,NFLEVG), ZQLI   (NPROMA,NFLEVG)
REAL_B :: ZQICE  (NPROMA,NFLEVG), ZRH    (NPROMA,NFLEVG)
REAL_B :: ZQSAT  (NPROMA,NFLEVG), ZQW    (NPROMM,NFLEVG)
REAL_B :: ZTW    (NPROMM,NFLEVG)
REAL_B :: ZFRSOC(NPROMM,0:1),ZFRTHC(NPROMM,0:1)

!     --- 1D DIAGNOSTIC FIELDS, SURFACE FLUXES
REAL_B :: ZALB  (NPROMM), ZCD   (NPROMM), ZCDN  (NPROMM)
REAL_B :: ZCH   (NPROMM), ZEMIS (NPROMM)
REAL_B :: ZFCHSP(NPROMM,NCSS), ZFCLL (NPROMM,NTSSG+1)
REAL_B :: ZFCLN (NPROMM,NTSSG+1), ZFCS  (NPROMM,NTSSG+1)
REAL_B :: ZFEVL (NPROMM,NTSSG+1), ZFEVN (NPROMM,NTSSG+1)
REAL_B :: ZFEVI (NPROMM,NTSSG+1)
REAL_B :: ZFEVV (NPROMM), ZFLWSP(NPROMM), ZFTR  (NPROMM)
REAL_B :: ZFRSODS(NPROMM),ZFRSOPS(NPROMM), ZFRTHDS(NPROMM)
REAL_B :: ZFONTE(NPROMM), ZGZ0  (NPROMM) , ZFGEL(NPROMM)
REAL_B :: ZFGELS(NPROMM)
REAL_B :: ZNEIJ(NPROMM),  ZVEG(NPROMM)
REAL_B :: ZQSATS(NPROMA), ZRUISL(NPROMM), ZRUISP(NPROMM)
REAL_B :: ZRUISS(NPROMM), ZQS   (NPROMA), ZQS1  (NPROMM)

!     --- 1D DIAGNOSTIC FIELDS, TOP FLUXES
REAL_B :: ZFRSOPT(NPROMM)

!     --- 1D DIAGNOSTIC FIELDS, MOON RADIATION.
! ZFRSOLU  : (NPROMM)         ; DOWNWARD LUNAR FLUX AT SURFACE.
REAL_B :: ZFRSOLU(NPROMM)
! ZMU0LU   : (NPROMM)         ; LUNAR ANGLE.
REAL_B :: ZMU0LU(NPROMM)

!     --- DIAGNOSTIC FIELDS STATE OF SURFACE BOUNDARY LAYER ---
REAL_B :: ZQCLS (NPROMM), ZTCLS (NPROMM)
REAL_B :: ZUCLS (NPROMM), ZVCLS (NPROMM)
REAL_B :: ZRHCLS(NPROMM)

!     --- DIAGNOSTIC FIELDS CLOUDINESS (Total, High, Medium, Low, Conv.)
REAL_B :: ZCLCT (NPROMA), ZCLCH (NPROMM), ZCLCM (NPROMM)
REAL_B :: ZCLCL (NPROMM), ZCLCC (NPROMM)
REAL_B :: ZCAPE (NPROMM), ZMOCON(NPROMM)
REAL_B :: ZCLPH(NPROMM), ZGCLP(NPROMM), ZUGST(NPROMM), ZVGST(NPROMM)

!     --- DIAGNOSTIC FIELDS STATE OF SURFACE AIR ---
REAL_B :: ZC1 (NPROMM),ZC2 (NPROMM),ZCT(NPROMM)
REAL_B :: ZCPS(NPROMM),ZLHS(NPROMM),ZRS(NPROMM)

!     --- DIAGNOSTICS DDH ---
!     IDDHI(NPROMA) : DISTRIBUTION OF INTERNAL AREAS INDEXES
!     ZDHSF(NPROMA) : DISTRIBUTION OF HORIZONTAL MEANS WEIGHTS
!     ZDHCV(NPROMA,0:NFLEVG,NDHCVSU): VERTICAL FIELDS FOR ACCUMULATION
!     ZDHCS(NPROMA,NDHCSSU): SURFACE FIELDS FOR ACCUMULATION
! **  FOR INCREASED EFFICIENCY OF BOTH ACCUMULATION VECTORISATION
!     AND COMPUTATIONS,  USE AN ODD VALUE OF NPROMA
!                        --------------------------
!     ZUZGEO, ZVMGEO : GEOGRAPHICAL ZONAL AND MERIDIAN WIND
!                    (INITIALISED IF LHDHKS OR LHDMCI TRUE)

INTEGER_M :: IDDHI(NPROMA),ICLPH(NPROMA)
REAL_B :: ZDHSF(NPROMA)
REAL_B :: ZDHCV(NPROMA,0:NFLEVG,NDHCVSUN)
REAL_B :: ZDHCS(NPROMM,NDHCSSU)
REAL_B :: ZUZGEO(NPROMA,NFLEVG), ZVMGEO(NPROMA,NFLEVG)
REAL_B :: ZENTRA(NPROMA,NFLEVG), ZENTRV(NPROMA,NFLEVG)

!      Surface variables necessary to compute vertical advections
!      in the case "delta m=1".
REAL_B :: ZQSOL(NPROMA)
REAL_B :: ZDUM1(NPROMA)

!     RADIATION COEFFICIENTS (for preliminary solution)

REAL_B :: ZAC(NFLEVG+1,NFLEVG+1)

!       P2PHYS OUTPUT FOR SURFACE VARIABLES

REAL_B :: Z1FPLCL(NPROMB,0:NFLEVG),Z1FPLCN(NPROMB,0:NFLEVG)
REAL_B :: Z1FPLSL(NPROMB,0:NFLEVG),Z1FPLSN(NPROMB,0:NFLEVG)
REAL_B :: Z1FRSO(NPROMB,0:NFLEVG,NTSSG+1)
REAL_B :: Z1FRTH(NPROMB,0:NFLEVG,NTSSG+1)
REAL_B :: Z1C1(NPROMB),Z1C2(NPROMB)
REAL_B :: Z1CT(NPROMB),Z1FCHSP(NPROMB,NCSS)
REAL_B :: Z1FCLL(NPROMB,NTSSG+1),Z1FCLN(NPROMB,NTSSG+1)
REAL_B :: Z1FCS(NPROMB,NTSSG+1),Z1FEVL(NPROMB,NTSSG+1)
REAL_B :: Z1FEVI(NPROMB,NTSSG+1)
REAL_B :: Z1FEVN(NPROMB,NTSSG+1),Z1FEVV(NPROMB)
REAL_B :: Z1FTR(NPROMB),Z1FLWSP(NPROMB)
REAL_B :: Z1FONTE(NPROMB),Z1VEG(NPROMB),Z1FGEL(NPROMB)
REAL_B :: Z1FGELS(NPROMB)
REAL_B :: Z1RUISL(NPROMB),Z1RUISP(NPROMB),Z1RUISS(NPROMB)

!       APLPAR OUTPUT FOR OCEAN (PRELIMINARY CALL)

REAL_B :: Z2FCLL(NPROMB,NTSSG+1),Z2FCLN(NPROMB,NTSSG+1)
REAL_B :: Z2FCS(NPROMB,NTSSG+1)
REAL_B :: Z2FEVL(NPROMB,NTSSG+1),Z2FEVN(NPROMB,NTSSG+1)
REAL_B :: Z2FPLCL(NPROMB),Z2FPLCN(NPROMB)
REAL_B :: Z2FPLSL(NPROMB),Z2FPLSN(NPROMB)
REAL_B :: Z2FRSO(NPROMB,NTSSG+1)
REAL_B :: Z2FRTH(NPROMB,NTSSG+1),Z2FRTHDS(NPROMB)
REAL_B :: Z2RUISP(NPROMB),Z2RUISS(NPROMB)
REAL_B :: Z2STRDU(NPROMB),Z2STRDV(NPROMB)
REAL_B :: Z2STRTU(NPROMB),Z2STRTV(NPROMB)
REAL_B :: Z2TCLS(NPROMB)

REAL_B,ALLOCATABLE :: ZGP (:,:)
REAL_B :: ZGP1(NPROMM,NGPP)
REAL_B ,ALLOCATABLE :: ZGPNH(:,:)

!     For converting Ln(Ps) to Ps
REAL_B :: ZPSTMP(NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IB1, IB1Y, IB2, IBFLB, IDEBOZ, IDEBOZ1, IEND,&
             &IENDC, IFIELDS, IFIELDSS, IFIELDST, IFLAG, &
             &IFLD0, IFLD9, IGPTSK, IJL, ILEVCO, ILI1, &
             &ILI2, ILL1, ILL2, ILQ1, ILQ2, ILT1, ILT2, &
             &ILU1, ILU2, ILV1, ILV2, INHFIELDS, IOZONE, &
             &IPCT, IPCTY, IPROC, IST, ISTC, ITASK, ISTP,IENDP, &
             &IUSE, IUSEY, IVDHGO, IVDHJ, IX, IY, J, JFLD, &
             &JGL, JL1, JL2, JLEV, JROF, ISTEP, IFLDSLB1, &
             &INHD, IGPN3Y, IGPNGL, IGPNGM, IGPNH, IGPNRR, IGPNWW, &
             &IITFIELDS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLADNMI, LLADVA, LLADVI, LLADVL, LLDIAB,&
           &LLDYN, LLFSTEP, LLLSTEP, LLNEWB, LLNEWGRP, LLPHY,&
           &LLRESET, LLSLPHY, LLTEND, LLNHSITER, LLNHSFIRST

!     LOCAL REAL SCALARS
REAL_B :: ZDT, ZDTPHY, ZLS, ZLSAMV, ZTE, ZVSQR, ZDUM

INTEGER_M :: IOFF
SAVE IOFF
DATA IOFF/0/

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG') CALL ABOR1('CPG: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------


!*       1.    Interface to global arrays/work files.
!              --------------------------------------

CALL TSKVAL(ITASK,IGPTSK)
IPCT=NLATPBF(KGL1)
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
! Initial predictive step in the case of NHS iterations to come afterwards
LLNHSFIRST=LDNHDYN.AND.(.NOT.LDFULLIMP).AND.NSITER > 0.AND.KCURRENT_ITER == 0
! Non-hydrostatic iteration after Bubnova et al. (1995) for LAM
LLNHSITER=(KCURRENT_ITER >= 1).AND.(.NOT.LDFULLIMP).AND.&
 &(LDNHDYN).AND.(CDCONF == 'S')
! Physics is called in CPG
LLDIAB= (LMPHYS.OR.LEPHYS) .AND. .NOT.LAGPHY .AND. .NOT.LLNHSITER
! Adiabatic NNMI iteration
LLADNMI= CDCONF == 'E' .OR. CDCONF == 'F'
LLSLPHY = LSLPHY.AND.LSLAG.AND..NOT.LLADNMI.AND..NOT.LLNHSITER
! NNMI iteration or initial fluxes
IF (LLADNMI .OR. CDCONF == 'M' .OR. CDCONF == 'X') THEN
  LLFSTEP=.TRUE.
  LLLSTEP=.TRUE.
ENDIF
LLRESET=LLFSTEP.OR.LRESET
! Advection of cloud variables
LLADVL=.FALSE.
LLADVI=.FALSE.
LLADVA=.FALSE.
IF(LADVAMV) THEN
  IF(LSPL.OR.LGPL) LLADVL=.TRUE.
  IF(LSPI.OR.LGPI) LLADVI=.TRUE.
  IF(LSPA.OR.LGPA) LLADVA=.TRUE.
ENDIF

IF (LMESSP) THEN
  IST =1
  IEND=KNUMB
  ISTC =1
  IENDC=KNUMBE
ELSE
  IST =NDIST(KGL1)
  IEND=NDIEND(KGL2)
  ISTC =NCIST(KGL1)
  IENDC=NCIEND(KGL2)
ENDIF

!*     1.0  NHS iteration: bufr + trajectory
INHD=0
IF (LNHDYN) THEN
  ALLOCATE(ZGPNH(NPROMA,NFGPNH))
  IGPNH= 1
  IGPN3Y = IGPNH
  IGPNRR = IGPN3Y+NFLEVG
  IGPNGL = IGPNRR+NFLEVG
  IGPNGM = IGPNGL+NFLEVG
  IGPNWW = IGPNGM+NFLEVG
  ZGPNH=_ONE_
  INHD=1
  IF (LLNHSITER) THEN
    CALL SC2RDG(GPNHBUF,IPCT,KSTGLO,ISTC,IENDC,ZGPNH)
!*           write trajectory
    IF (LTRAJNH) THEN
      IITFIELDS=13*NFLEVG+1
      CALL WRITTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IITFIELDS,&
       &PUT0,PVT0,PTT0,PSVD0,ZGPNH(1,IGPN3Y),ZGPNH(1,IGPNRR),&
       &ZGPNH(1,IGPNGL),ZGPNH(1,IGPNGM),ZGPNH(1,IGPNWW),&
       &PVORT0,PDIVT0,PUT0L,PVT0L,PSPT0)
    ENDIF
  ENDIF
ENDIF

IF (LLSLPHY) THEN
  ALLOCATE (ZPBUP9(NPROMA,NFLEVG))
  ALLOCATE (ZPBVP9(NPROMA,NFLEVG))
  ALLOCATE (ZPBTP9(NPROMA,NFLEVG))
  ALLOCATE (ZPBQP9(NPROMA,NFLEVG))
  IF(LSPL.OR.LGPL) ALLOCATE (ZPBLP9(NPROMA,NFLEVG))
  IF(LSPI.OR.LGPI) ALLOCATE (ZPBIP9(NPROMA,NFLEVG))
  IF(LSPA.OR.LGPA) ALLOCATE (ZPBAP9(NPROMA,NFLEVG))
  IF(LSPO3.OR.LGPO3) ALLOCATE (ZPBO3P9(NPROMA,NFLEVG))
ENDIF

! switch off most of T-DT in case where we are in the NHS iteration

IF (.NOT.LLNHSITER) THEN

!*       1.1   T-DT INCLUDING PART 2 OF TIME FILTER

  IF(.NOT.LLFSTEP.OR.(LDFULLIMP.AND.CDCONF == 'T')) THEN
    CALL SC2RDT9(LDFULLIMP,ISTC,IENDC,KSTGLO,IPCT&
     &,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9 &
     &,ZSVT9,ZZSPT9 &
     &,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M &
     &,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M &
     &,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZSVDNLT9,ZSPDNLT9,ZYNLT9 &
     &,ZVORT9,ZUT9L,ZVT9L,ZDATT99,ZDACT99)
  ENDIF
!
!*      1.1.1. SPONGE AT THE TOP OF THE MODEL (ACADEMIC SIMULATIONS)
!
  IF(LEPONGE) THEN
    CALL GPSPNG(IST,IEND &
     &,PUT0,PUT0L,PVT0,PVT0L,PDIVT0,PVORT0 &
     &,PTT0,PTT0L,PTT0M,PQT0,PQT0L,PQT0M &
     &,PO3T0,PO3T0L,PO3T0M &
     &,PLT0,PLT0L,PLT0M &
     &,PIT0,PIT0L,PIT0M &
     &,PAT0 &
     &,PSPD0,PSPD0L,PSPD0M &
     &,PSVD0,PSVD0L,PSVD0M &
     &,PSVT0,PSVT0L,PSVT0M &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,SIDPHI)
  ENDIF

  IF(.NOT.LDFULLIMP.OR.CDCONF.NE.'T') THEN
    CALL GPTF2(IST,IEND,LLFSTEP,&
     &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,&
     &PSPT0M,PLT0,PIT0,PAT0,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,&
     &ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,&
     &ZZSPT9L,&
     &ZZSPT9M,ZLT9,ZIT9,ZAT9,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M,&
     &PVORT0,PUT0L,PVT0L,ZVORT9,ZUT9L,ZVT9L)
  ENDIF

! end of test on llnhsiter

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

CALL GPSPV(CDCONF,LDFULLIMP,LLNHSITER,IST,IEND,PGM &
          &,PSPT0 ,PSPT0L,PSPT0M ,ZZSPT9 ,ZZSPT9L,ZZSPT9M &
          &,ZSPT0 ,ZPRE0 ,ZSPT0L ,ZPRE0L ,ZSPT0M ,ZPRE0M &
          &,ZSPT9 ,ZPRE9 ,ZSPT9L ,ZPRE9L ,ZSPT9M ,ZPRE9M)

!    SURFACE VARIABLES
IF ((LLDIAB.OR.LSPHLC.OR.LSIMPH.OR.LLSLPHY).AND..NOT.LLADNMI.AND.&
 &.NOT.LLNHSITER) THEN
  ALLOCATE(ZGP(NPROMA,NGP))
  IF (LALLOPR) WRITE(NULOUT,9990) 'ZGP      ',SIZE(ZGP),SHAPE(ZGP)
  CALL SC2RDG(GPPBUF,IPCT,KSTGLO,ISTC,IENDC,ZGP)
  DO JROF=IST,IEND
    ZQS(JROF)=_ZERO_
    ZQSATS(JROF)=_ZERO_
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
ENDIF

IF (.NOT.LLNHSITER) THEN

!     Semi-Lagrangian mass fix, 
!       store data for now, 
!       call gavge after all calls to cpg complete and set XMSPT0

  IF (LMASCOR.AND.NLOSP == 0) THEN
    DO JROF=IST,IEND
      ZPSTMP(JROF)=EXP(PSPT0(JROF))
    ENDDO
    IF (NPROC == 1) THEN
!       Serial
      IF (LMESSP) THEN
        DO JROF=KSTGLO,MIN(KSTGLO+NPROMA-1,NGPTOT)
          PGPNAUX(JROF)=ZPSTMP(JROF-KSTGLO+1)
        ENDDO
      ELSE
        DO JGL=KGL1,KGL2
          ISTP=NSTABUF(JGL)+1
          IENDP=ISTP+NLOEN(JGL)-1
          DO JROF=ISTP,IENDP
            IOFF=IOFF+1
            PGPNAUX(IOFF)=ZPSTMP(JROF)
          ENDDO
        ENDDO
      ENDIF
    ELSE
!       Parallel
      DO JROF=IST,IEND
        PSTOBUF(JROF)=ZPSTMP(JROF)
      ENDDO
    ENDIF
  ENDIF

!*       1.4   OZONE PHYSICO-CHEMICAL PROPERTIES
!               AND SUBGRID SURFACE TEMPERATURE

  IF(NTOZ3D > 0.OR.NTOZ2D > 0.OR.NTOZ1D > 0.AND..NOT.LEO3CH) THEN
    IF (LMESSP) THEN
      CALL GPINOZSTDM(IST,IEND,KSTGLO,ZKOZO)
    ELSE
      CALL GPINOZSTSM(IST,IEND,KSTGLO,KGL1,KGL2,ZKOZO,ZTSSG)
    ENDIF
  ENDIF

!*       1.5  INFORMATION ON INTERNAL AREAS - DIAGNOSTICS DDH

  IF ( LSDDH ) THEN
    CALL GPINIDDH(KGL1,KGL2,IST,IEND &
     &,IDDHI,ZDHSF,ZDHCV,ZNEB,ZCLCT &
     &,IVDHGO,IVDHJ,KSTGLO)
  ENDIF

! end of test on llnhsiter

ENDIF

!*       1.6   MAP FACTOR

IF(.NOT.(ABS(RSTRET-_ONE_) < 1.E-14_JPRB.AND.NSTTYP == 1)) THEN
  IFLAG=0
  CALL GPMPFC(LLNHSITER,IST,IEND,IFLAG,PGM,&
   &PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPD0L,PSPD0M,PSVD0L,PSVD0M,&
   &ZUT9,ZVT9,ZDIVT9,ZTT9L,ZTT9M,ZSPD9L,ZSPD9M,ZSVD9L,ZSVD9M,&
   &PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M,&
   &PIT0L,PIT0M,PSVT0L,PSVT0M,&
   &ZVORT9,ZUT9L,ZVT9L)
ENDIF

IF (.NOT.LLNHSITER) THEN

!*       1.7 NUDGING
  IF(LNUDG)THEN
    CALL UPDSST ( NPROMA, IST,IEND, NFNUDG, NCSS,&
     &XPNUDG,&
     &ZGP(1,MVUST),&
     &ZGP(1,MTRENU0),ZGP(1,MTSLNU0),ZGP(1,MWRENU0),&
     &ZGP(1,MQLINU0),ZGP(1,MFSNNU0),&
     &ZGP(1,MVFITM) ,ZGP(1,MVFALBF),ZGP(1,MVFEMISF),&
     &ZGP(1,MVFZ0F) ,ZGP(1,MVVZ0H) ,ZGP(1,MVVD2),&
     &ZGP(1,MVVIVEG))
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       2.    Initialize auxiliary variables
!              ------------------------------


!*    2.1   Compute pressure

CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE0)
IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
  CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9)
ENDIF

!*    2.2   Compute auxiliary arrays related to the vertical

CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
          &,ZPRE0,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0 &
          &,ZRPRE0,ZRPP0 &
          &)
CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH0,ZPRE0,ZPRE0F)
CALL GPGRXYB(NPROMA,IST,IEND,NFLEVG,VC,VBH &
 & ,ZPRE0L,ZPRE0M,ZRDELP0,ZRPRE0,ZRPP0,ZLNPR0,ZALPH0,ZRTGR0 &
 & ,ZLNPR0L,ZLNPR0M,ZALPH0L,ZALPH0M,ZALPHPL0L,ZALPHPL0M &
 & ,'GPGRXYB')
IF (.NOT.LTWOTL.AND..NOT.LLNHSITER) THEN
  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
   &,ZPRE9,ZDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZRTGR9 &
   &,ZRPRE9,ZRPP9 &
   &)
  CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,ZPRE9,ZPRE9F)
ENDIF

IF (.NOT.LLNHSITER) THEN

!*    2.3   Compute R, Cp and Kappa

  CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PQT0,PIT0,PLT0,ZCP0,ZR0,ZKAP0)
  IF((LLDIAB.AND..NOT.LTWOTL).OR.(LSIMPH.AND..NOT.LTWOTL)) THEN
    CALL GPRCP(NPROMA,IST,IEND,NFLEVG,ZQT9,ZIT9,ZLT9,ZCP9,ZR9,ZKAP9)
  ENDIF

  IF (LVERCOR) THEN
    CALL GPVCTS(NPROMVC,IST,IEND,NFLEVG &
     & ,ZRTGR0,ZPRE0F,ZPRE0L,ZPRE0M &
     & ,ZVCTS0F,ZVCTS0FL,ZVCTS0FM &
     & ,'GPVCTS')
    CALL GPVCRS(NPROMVC,IST,IEND,NFLEVG &
     & ,ZPRE0F,ZPRE0,ZVCRSSA0F,ZVCRSSA0H,ZVCASRS0F,ZVCASRS0H &
     & ,'GPVCRS')
    CALL GPGRVCRS(NPROMVC,IST,IEND,NFLEVG &
     & ,ZRTGR0,ZPRE0F,ZPRE0L,ZPRE0M &
     & ,ZVCRSSA0FL,ZVCRSSA0FM &
     & ,'GPGRVCRS') 
    CALL GPVCMUS(NPROMVC,IST,IEND,NFLEVG &
     & ,PRCORIC,PGNORDL,PGNORDM,ZVCASRS0F,PUT0,PVT0 &
     & ,ZVCMUS0F &
     & ,'GPVCMUS')
    CALL GPGRVCMUS(NPROMVC,IST,IEND,NFLEVG &
     & ,PRCORIC,PGNORDL,PGNORDM,PGNORDLCL,PGNORDMCL,PGNORDMCM,PRATATH,PRATATX &
     & ,PUT0,PVT0,PUT0L,PVT0L,PDIVT0,PVORT0 &
     & ,ZVCASRS0F,ZVCRSSA0FL,ZVCRSSA0FM &
     & ,ZVCMUS0FL,ZVCMUS0FM &
     & ,'GPGRVCMUS')
  ELSE
    ZVCTS0F(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCTS0FL(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCTS0FM(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCRSSA0F(1:NPROMVC,1:NFLEVG)=_ONE_
    ZVCRSSA0FL(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCRSSA0FM(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCRSSA0H(1:NPROMVC,0:NFLEVG)=_ONE_
    ZVCASRS0F(1:NPROMVC,1:NFLEVG)=_ONE_
    ZVCASRS0H(1:NPROMVC,0:NFLEVG)=_ONE_
    ZVCMUS0F(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCMUS0FL(1:NPROMVC,1:NFLEVG)=_ZERO_
    ZVCMUS0FM(1:NPROMVC,1:NFLEVG)=_ZERO_
  ENDIF

  IF(LNHDYN) THEN
    DO JLEV = 1, NFLEVG
      DO JROF = IST,IEND
        ZRRED0(JROF,JLEV) = ZR0(JROF,JLEV)/(_ONE_+PSPD0(JROF,JLEV)*&
         &SITLAF(JLEV)/ZPRE0F(JROF,JLEV))
        IF((LLDIAB.AND..NOT.LTWOTL).OR.(LSIMPH.AND..NOT.LTWOTL)) THEN
          ZRRED9(JROF,JLEV) = ZR9(JROF,JLEV)/(_ONE_+ZSPD9(JROF,JLEV)*&
           &SITLAF(JLEV)/ZPRE9F(JROF,JLEV))
        ENDIF
        ZRTR0(JROF,JLEV)  = ZRRED0(JROF,JLEV)*PTT0(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF


!*    2.4   Solve continuity equation
!           Computation of the vertical velocities "etapt (d prehyd / d eta)"
!           "omega/prehyd" and "W".

  CALL GPCTY(LVERCOR,NPROMA,NPROMVC,IST,IEND,NFLEVG,VDELB,VBH &
   &,PUT0  ,PVT0  ,PDIVT0 ,PEVT0 ,LRUBC &
   &,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0,ZPRE0L,ZPRE0M &
   &,ZVCRSSA0F,ZVCRSSA0H,ZVCASRS0F,ZVCASRS0H,ZVCRSSA0FL,ZVCRSSA0FM &
   &,ZEVEL0,ZVVEL0,ZSDIV0,ZSDVBC0,ZDIVP0 &
   &,'GPCTY')
  ZSDFI0(IST:IEND,0:NFLEVG)=ZSDVBC0(IST:IEND,0:NFLEVG)
  IF (LVERCOR) THEN
    CALL GPVCW(NPROMVC,IST,IEND,NFLEVG,ZVCTS0F,ZVVEL0,ZVCW0F,'GPVCW')
  ELSE
    ZVCW0F(1:NPROMVC,1:NFLEVG)=_ZERO_
  ENDIF

!*    2.5   Integrate Hydrostatics

  DO JROF=IST,IEND
    ZPHI0(JROF,NFLEVG)=POROG(JROF)
    IF((LLDIAB.AND..NOT.LTWOTL).OR.(LSIMPH.AND..NOT.LTWOTL)) THEN
      ZPHI9(JROF,NFLEVG)=POROG(JROF)
    ENDIF
  ENDDO

  IF(LNHDYN) THEN
    CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI0,ZPHIF0,PTT0,ZRRED0,ZLNPR0,ZALPH0)
    IF((LLDIAB.AND..NOT.LTWOTL).OR.(LSIMPH.AND..NOT.LTWOTL)) THEN
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI9,ZPHIF9,ZTT9,ZRRED9,ZLNPR9,ZALPH9)
    ENDIF
  ELSE
    CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI0,ZPHIF0,PTT0,ZR0,ZLNPR0,ZALPH0)
    IF((LLDIAB.AND..NOT.LTWOTL).OR.(LSIMPH.AND..NOT.LTWOTL)) THEN
      CALL GPGEO(NPROMA,IST,IEND,NFLEVG,ZPHI9,ZPHIF9,ZTT9,ZR9,ZLNPR9,ZALPH9)
    ENDIF
  ENDIF

!*    2.6   Computes kinetic energy (and maximum wind)0

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZVSQR=PUT0(JROF,JLEV)**2+PVT0(JROF,JLEV)**2
      ZKENE0(JROF,JLEV)=_HALF_*ZVSQR
    ENDDO
  ENDDO

! end of test on llnhsiter

ENDIF

!*    2.6.2 Compute half-level winds for non-hydrostatic

IF(LNHDYN) THEN
  IF (.NOT.LLNHSITER) THEN
    CALL GPHLWI(NPROMA,IST,IEND,ZLNPR0,ZALPH0,ZWW0)

    CALL GPHLUV(NPROMA,IST,IEND,PUT0,PVT0,ZLHU0,ZLHV0,ZWW0 &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,PVORT0,PDIVT0,PUT0L,PVT0L &
     &,ZALPH0,PTT0,ZRRED0)
    IF (.NOT.LTWOTL) THEN
      CALL GPHLUV(NPROMA,IST,IEND,ZUT9,ZVT9,ZLHU9,ZLHV9,ZWW0 &
       &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
       &,ZVORT9,ZDIVT9,ZUT9L,ZVT9L &
       &,ZALPH9,ZTT9,ZRRED9)
    ENDIF
  ELSE
    CALL GPHLUV(NPROMA,IST,IEND,PUT0,PVT0,ZLHU0,ZLHV0,ZGPNH(1,IGPNWW) &
     &,POROGL,POROGM,POROGLL,POROGMM,POROGLM &
     &,PVORT0,PDIVT0,PUT0L,PVT0L &
     &,ZALPH0,PTT0,ZGPNH(1,IGPNRR))
  ENDIF
ENDIF

IF (.NOT.LLNHSITER) THEN

!*    2.6.6 Compute max "(real wind)*(map factor)*(a/rs)".

  IF(.NOT.LSLAG) THEN
    IF (LVERCOR) THEN
      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          PVMX(JLEV)=MAX(PVMX(JLEV),ZKENE0(JROF,JLEV)*PGM(JROF)*PGM(JROF)&
           & *ZVCASRS0F(JROF,JLEV))
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          PVMX(JLEV)=MAX(PVMX(JLEV),ZKENE0(JROF,JLEV)*PGM(JROF)*PGM(JROF))
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*    2.7   Computation of the pressure force

!*    2.7.1 Computations of RT and its derivatives

  CALL GPRT (LSPRT,NPROMA,IST,IEND,NFLEVG,RD,RV,&
     &ZR0,PTT0,PTT0L,PTT0M,PQT0L,PQT0M,ZRT0,ZRT0L,ZRT0M)

!*    2.7.2 Computation of "rssavnabla (gz)" on interlayers and layers.
!           For hydrostatic model, is used in the DDH package.

  IF (LNHDYN) THEN
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        ZPREHYDSPRE0(JROF,JLEV)=_ONE_/(_ONE_+PSPD0(JROF,JLEV)*&
         &SITLAF(JLEV)/ZPRE0F(JROF,JLEV))
!     not yet coded for ZNHPRE0L and ZNHPRE0M. 
      ENDDO
    ENDDO
  ELSE
    ZPREHYDSPRE0(1:NPROMA,1:NFLEVG)=_ONE_
    ZNHPRE0L(1:NPROMNH,1:NFLEVG)=_ZERO_
    ZNHPRE0M(1:NPROMNH,1:NFLEVG)=_ZERO_
  ENDIF

  IF (.NOT.LNHDYN) THEN
! To be used later also for non hydrostatic model; currently coded and called
! for hydrostatic model only. For NH model there is probably a subset of the
! "gpgrgeo" code in "gnhgrp" with storage in (ZGPHL,ZGPHM) => to be merged
! later. For hyd model, output is needed in "cpdyddh".
    CALL GPGRGEO(LNHDYN &
     & ,NPROMA,IST,IEND,NFLEVG &
     & ,ZPREHYDSPRE0,PTT0,ZR0,ZRT0L,ZRT0M,ZPRE0L,ZPRE0M &
     & ,ZLNPR0,ZLNPR0L,ZLNPR0M,ZALPH0,ZALPH0L,ZALPH0M &
     & ,ZRTGR0,ZNHPRE0L,ZNHPRE0M &
     & ,POROGL,POROGM &
     & ,ZPHI0FL,ZPHI0FM,ZPHI0HL,ZPHI0HM &
     & ,'GPGRGEO')
  ENDIF

!*    2.7.3 Computation of the pressure gradient term.

  IF(LNHDYN) THEN

    CALL GNHGRP(NPROMA ,IST    ,IEND   ,NFLEVG  ,VC &
     &,ZRTR0  ,ZRT0L  ,ZRT0M  ,ZPRE0L ,ZPRE0M &
     &,ZRPP0  ,ZLNPR0 ,ZALPH0 ,POROGL ,POROGM &
     &,ZPRE0F ,POROGLL,POROGMM,POROGLM &
     &,PSPD0L ,PSPD0M &
     &,PVORT0 ,PDIVT0 ,PSVD0L ,PSVD0M &
     &,PUT0   ,PUT0L  ,PVT0   ,PVT0L  ,PSPD0 &
     &,ZRDELP0,ZRTGR0 ,SITLAF ,SIDPHI ,SITLAH &
     &,ZSGRTL ,ZSGRTM ,ZGPHL  ,ZGPHM  ,ZGRAWL ,ZGRAWM)

  ELSE

    LLNEWGRP=LVERCOR 
    CALL GPGRP(LLNEWGRP, LVERCOR &
     &,NPROMA,NPROMVC,IST   ,IEND  ,NFLEVG ,VC    ,VBH &
     &,ZRT0  ,ZRT0L ,ZRT0M ,ZPRE0L,ZPRE0M &
     &,ZRPRE0,ZRPP0 ,ZLNPR0,ZLNPR0L,ZLNPR0M,ZALPH0,ZALPHPL0L,ZALPHPL0M &
     &,POROGL,POROGM &
     &,ZVCTS0F,ZVCTS0FL,ZVCTS0FM,ZVCMUS0F,ZVCMUS0FL,ZVCMUS0FM &
     &,ZSGRTL,ZSGRTM &
     &,'GPGRP')
  ENDIF

! end of test on llnhsiter

ENDIF

!*       2.8   SEMI-LAGRANGIAN BUFFERS

IF (LMESSP) THEN
  IB2= 1
ELSE
  IUSE = NSLBCT(6,IPCT)
  IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK,LLNEWB)
ENDIF

IF(LSLAG.AND..NOT.LLNHSITER) THEN
  IF (LMESSP) THEN
    IB1 = 1
  ELSE
    IUSE = NSLBCT(5,IPCT)
    IB1  = MGETBUF(IPCT,IUSE,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
  ENDIF
ELSE
  IB1=1
ENDIF

!     ------------------------------------------------------------------

!*       3.    Time dimension.
!              --------------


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
ELSEIF (LDFULLIMP) THEN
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

IF (.NOT.LLNHSITER) THEN

  CALL GPINISLB(CDCONF,IST,IEND,LLADNMI,ZLS,ZLSAMV,ZTE &
   &,PUT0   ,PVT0    ,PTT0   ,PQT0  ,PO3T0 ,PLT0  ,PIT0  ,PAT0 &
   &,PSPD0  ,PSVD0   ,PSVT0  ,ZSPT0 &
   &,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9  ,ZAT9 &
   &,ZSPD9  ,ZSVD9   ,ZSVT9  ,ZSPT9 &
   &,ZRT0   ,ZVVEL0  ,ZPRE0F &
   &,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)&
   &,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2)&
   &,PB2(1,MSLB2I1,IB2), PB2(1,MSLB2A1,IB2)&
   &,PB2(1,MSLB2PD1,IB2),PB2(1,MSLB2VD1,IB2),PB2(1,MSLB2SV1,IB2)&
   &,PB2(1,MSLB2SP1,IB2)&
   &,PB2(1,MSLB2U0,IB2) ,PB2(1,MSLB2V0,IB2) ,PB2(1,MSLB2T0,IB2)&
   &,PB2(1,MSLB2SP0,IB2)&
   &,PB1(1,MSLBUF1,IB1) ,PB2(1,MSLB2VVEL,IB2),ZQICE  ,ZQLI)

ENDIF

IF (LRADVTORO.AND..NOT.LLNHSITER) THEN
  CALL GPINISLB2X0L(IST,IEND,&
   &PB2(1,MSLB2XU0L,IB2),PB2(1,MSLB2XV0L,IB2),&
   &PB2(1,MSLB2XT0L,IB2),PB2(1,MSLB2XQ0L,IB2),&
   &PB2(1,MSLB2XO30L,IB2),&
   &PB2(1,MSLB2XL0L,IB2),PB2(1,MSLB2XI0L,IB2),&
   &PB2(1,MSLB2XSV0L,IB2),&
   &PB2(1,MSLB2XSPD0L,IB2),PB2(1,MSLB2XSVD0L,IB2),&
   &PB2(1,MSLB2XSP0L,IB2))
  CALL GPINISLB2X0L(IST,IEND,&
   &PB2(1,MSLB2XU0M,IB2),PB2(1,MSLB2XV0M,IB2),&
   &PB2(1,MSLB2XT0M,IB2),PB2(1,MSLB2XQ0M,IB2),&
   &PB2(1,MSLB2XO30M,IB2),&
   &PB2(1,MSLB2XL0M,IB2),PB2(1,MSLB2XI0M,IB2),&
   &PB2(1,MSLB2XSV0M,IB2),&
   &PB2(1,MSLB2XSPD0M,IB2),PB2(1,MSLB2XSVD0M,IB2),&
   &PB2(1,MSLB2XSP0M,IB2))
ENDIF

IF ((LLDIAB.OR.LSIMPH).AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN
  DO JFLD=1,NGPP
    IFLD9 = MGP9+JFLD-1
    IFLD0 = MGP0+JFLD-1
    DO JROF=IST,IEND
      IF (LTWOTL) THEN
        ZGP1(JROF,JFLD) = ZGP(JROF,IFLD0)*ZTE
      ELSE
        ZGP1(JROF,JFLD) = ZGP(JROF,IFLD9)*ZTE
      ENDIF
    ENDDO
  ENDDO
ENDIF

IF(.NOT.LDFULLIMP.OR.CDCONF.NE.'T')THEN
!*    3.2   Initialization of indices for the scalar variables
!           which pass through physics

IOZONE=0
IF (LOZONE) THEN
!         IOZONE : Ozone number
  IOZONE=1
  IF (IOZONE > NFPASS) THEN
    WRITE(NULOUT,*)'*********ERROR ON OZONE INDEX'
    CALL ABOR1('CPG: ABOR1 CALLED')
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       4.    Compute input to physics.
!              -------------------------

IF (LRAYSP .AND.(NSTEP == 1).AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN
  CALL CPPSOLAN(IST,IEND,PGEMU,PGELAM,ZMMU0)
  IF (.NOT.LSDDH) THEN
    CALL GPINITHER(KGL1,KGL2,IST,IEND,ZDHSF,KSTGLO)
  ENDIF
ENDIF

IF ((LLDIAB.OR.LSIMPH) .AND. .NOT.LLADNMI.AND..NOT.LLNHSITER) THEN

  CALL CPPHINP(IST,IEND &
   &,PGEMU,PGELAM &
   &,PUT0,PVT0,PQT0,PQT0L,PQT0M,ZRDELP0,ZEVEL0 &
   &,ZMU0,ZMU0LU,ZMU0M,ZCVGQ)
  ZLCVQ(IST:IEND,1:NFLEVG)=ZCVGQ(IST:IEND,1:NFLEVG)

ENDIF

! * transforms Fourier into grid-point transmission coefficients
!   for simplified physics.

IF (LDRETCFOU.AND..NOT.LLNHSITER) THEN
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

IF (LDRETC.AND..NOT.LLNHSITER) THEN
! * Simplified physics now reads a horizontally-constant field for PAC:
!   take PACM to initialize ZAC.
  ZAC=PACM
ENDIF


!    -------------------------------------------------------------------

!*       5.    Call physics.
!              -------------


!        5. 1 The full physics parametrization
!             --------------------------------
IF (LLDIAB .AND. .NOT.LLADNMI) THEN

!     PAS DE TEMPS DE LA PHYSIQUE (/YOMPHY2/)
!      Dans le cas des iterations de l'initialisation par modes normaux,
!      le pas de temps pour la physique ne peux pas etre nul pour APLPAR et
!      CPATY (par contre c'est bien ZDTPHY qui est passe en argument aux autres
!      sous-prog. de la physique). Ceci est du a l'impossibilite de prendre en
!      compte des flux qui deviennent infinis pour TSPHY=0 (flux de masse du au
!      reajustement des sursaturations par exemple...). Mais les tendances phys.
!      sont bien nulles dans le cas de la configuration 'E' (Modes Normaux).
!     PHYSICS TIME STEP (/YOMPHY2/)
!      In case of normal mode initialisation iterations, the physics time
!      step cannot be zero for APLPAR and CPATY (nevertheless it is ZDTPHY
!      which is passed to other physics subroutines). This is due to the
!      impossibility to take into account fluxes which are infinite for TSPHY=0
!      (e.g.: mass flux due to oversaturation...). But the physical tendencies
!      are indeed zero in configuration 'E' (NMI).

  TSPHY = MAX(ZDTPHY,_ONE_)


!     CALL PARAMETERISATIONS

  DO J=IST,IEND
    ZGP(J,MVFITM)=REAL(NINT(ZGP(J,MVFITM)),JPRB)
  ENDDO

  IF (LTWOTL) THEN

    CALL APLPAR ( IST    , IEND   , NPROMA ,&
     &1      , NFLEVG  , KGL1   , KGL2   , NFPASS , NVCLIA ,&
     &NVCLIG , NVCLIS , NVCLIV , IOZONE , NVCLIN , NSTART ,&
     &NSTEP  ,&
     &NTSSG  , NCSS   , KWORK  ,&
     &ZPHI0  , ZPRE0  , ZPHIF0 , ZPRE0F , ZALPH0 , ZGP(1,&
     &MVVARG)   ,&
     &ZGP(1,MVVD2)    ,&
     &ZDELP0(1,1),ZGP(1,MVVIVEG),ZGP(1,MVVLAI)   , ZLNPR0 ,&
     &ZRDELP0,&
     &ZGP(1,MVVRSMIN) , ZGP(1,MVVSAB  ) ,&
     &ZGP(1,MVVZ0H  ) , ZGP(1,MVAESEA ) , ZGP(1,MVAELAN ) ,&
     &ZGP(1,MVAEURB ) , ZGP(1,MVAEDES ) , PRCORI          ,&
     &ZGP(1,MVGCHSS ) , ZGP(1,MVGEVAP ) , ZGP(1,MVGICFR ) ,&
     &ZGP(1,MVGIRUP ) , ZGP(1,MVGSOUP ) , ZGP(1,MVGTAUX ) ,&
     &ZGP(1,MVGTAUY ) ,&
     &PUT0   , PVT0   , PTT0   , PQT0   , PIT0   , PLT0   ,&
     &PSVT0  ,&
     &ZCP0   , ZCVGQ  , ZR0    , ZKOZO  , ZTSSG  ,&
     &ZGP(1,MVNNEBH ) , ZGP(1,MFSNNU0 ) ,&
     &ZGP(1,MFSNNU0+1), ZGP(1,MFSNNU0+2),&
     &ZGP(1,MTSLNU0 ) , ZGP(1,MTRENU0 ) , ZGP(1,MWRENU0+1) ,&
     &ZGP(1,MQLINU0 ) , ZGP(1,MQLINU0+NCSS), ZGP(1,MWRENU0 )  ,&
     &ZGP(1,MWRENU0+2),&
     &ZGP(1,MVVHV)    , ZGP(1,MVPTPC),&
     &ZGP(1,MVPWPC  ) , PB2(1,MSLB2VVEL,IB2),&
     &ZGP(1,MVREMTD ) , ZGP(1,MVREMTU ) , ZGP(1,MVRTRSW ) ,&
     &PGECLO , PGESLO ,&
     &ZGP(1,MVFALBF ) , ZGP(1,MVFALBSF) , ZGP(1,MVFEMISF) ,&
     &ZGP(1,MVFGETRL) , ZGP(1,MVFITM  ) , ZGP(1,MVFVEG  ) ,&
     &ZGP(1,MVFZ0F  ) , ZGP(1,MVFZ0RLF ),&
     &ZGP(1,MVFVRLAN) , ZGP(1,MVFVRLDI) ,&
     &ZMU0   , ZMU0LU , ZMU0M  , PGELAM, PGEMU  , PWORK  , PGM    ,&
     &PAC    , ZAC    , PCOR   , ZMMU0  , ZDHSF  ,&
     &PRAB3C , PRAB3N , PRAB4C , PRAB4N , PRAB6C , PRAB6N ,&
     &PRAT1C , PRAT1N , PRAT2C , PRAT2N , PRAT3C , PRAT3N ,&
     &PRAT4C , PRAT4N , PRAT5C , PRAT5N ,&
     &ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS , ZDIFTQ , ZDIFTQI,&
     &ZDIFTQL,&
     &ZDIFTS , ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN , ZFCQNG ,&
     &ZFCQING,&
     &ZFCQLNG, ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN , ZFRSO  ,&
     &ZFRSOC ,&
     &ZFRTH  , ZFRTHC , ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV ,&
     &ZSTRTU ,&
     &ZSTRTV , ZSTRMU , ZSTRMV , ZFRMH  , ZFCHOZ , ZCPS   ,&
     &ZLHS   ,&
     &ZRS    , ZLH    , ZLSCPE , ZNEB   , ZQICE  , ZQLI   ,&
     &ZQSAT  ,&
     &ZQW    , ZRH    , ZTW    , ZALB   , ZCD    , ZCDN   ,&
     &ZCH    ,&
     &ZC1    , ZC2    , ZCT    , ZEMIS  , ZFCHSP , ZFCLL  ,&
     &ZFCLN  ,&
     &ZFCS   , ZFEVI  , ZFEVL  , ZFEVN  , ZFEVV  , ZFTR   ,&
     &ZFLWSP , ZFONTE , ZFGEL  , ZFGELS ,&
     &ZFRSODS, ZFRSOPS, ZFRSOPT, ZFRSOLU, ZFRTHDS, &
     &ZGZ0   , ZNEIJ  , ZVEG   , ZQS    ,&
     &ZQSATS , ZRUISL , ZRUISP , ZRUISS , ZUCLS  , ZVCLS  ,&
     &ZTCLS  ,&
     &ZQCLS  , ZRHCLS , ZCLCT  , ZCLCH  , ZCLCM  , ZCLCL  ,&
     &ZCLCC  , ZCAPE  , ICLPH  , ZCLPH  , ZUGST  , ZVGST  ,&
     &'APLPAR ' )

  ELSE

    IF (L2PHYS)THEN

!              CALL TO PHYSICS TWICE FOR MIXED LAND/SEA POINTS

      CALL APL2PHY(IST   , IEND   , NPROMA ,&
       &1      , NFLEVG  , KPROC  , KGL1   , KGL2   , NFPASS ,&
       &NVCLIA ,&
       &NVCLIG , NVCLIS  , NVCLIV , IOZONE , NVCLIN , NSTART ,&
       &NSTEP  ,&
       &NTSSG  , NCSS    , KWORK  ,&
!---------------------------------------------------------------------
       &ZGP(1,MVFCONT)  , ZGP(1,MVFSST)   ,&
!---------------------------------------------------------------------
       &ZPHI9  , ZPRE9  , ZPHIF9 , ZPRE9F , ZALPH9 , ZGP(1,&
       &MVVARG)   ,&
       &ZGP(1,MVVD2)    ,&
       &ZDELP9(1,1),ZGP(1,MVVIVEG),ZGP(1,MVVLAI)   , ZLNPR9 ,&
       &ZRDELP9,&
       &ZGP(1,MVVRSMIN) , ZGP(1,MVVSAB  ) ,&
       &ZGP(1,MVVZ0H )  , ZGP(1,MVAESEA ) , ZGP(1,MVAELAN ) ,&
       &ZGP(1,MVAEURB ) , ZGP(1,MVAEDES ) , PRCORI          ,&
       &ZGP(1,MVGCHSS ) , ZGP(1,MVGEVAP ) , ZGP(1,MVGICFR ) ,&
       &ZGP(1,MVGIRUP ) , ZGP(1,MVGSOUP ) , ZGP(1,MVGTAUX ) ,&
       &ZGP(1,MVGTAUY ) ,&
       &ZUT9   , ZVT9   , ZTT9   , ZQT9   , ZIT9   , ZLT9   ,&
       &ZSVT9  ,&
       &ZCP9   , ZCVGQ  , ZR9    , ZKOZO  , ZTSSG  ,&
       &ZGP(1,MVNNEBH)  , ZGP(1,MFSNNU9)  ,&
       &ZGP(1,MFSNNU9+1), ZGP(1,MFSNNU9+2),&
       &ZGP(1,MTSLNU9)  , ZGP(1,MTRENU9)  ,ZGP(1,MWRENU9+1),&
       &ZGP(1,MQLINU9)  , ZGP(1,MQLINU9+NCSS), ZGP(1,MWRENU9)  ,&
       &ZGP(1,MWRENU9+2),&
       &ZGP(1,MVVHV),ZGP(1,MVPTPC) ,&
       &ZGP(1,MVPWPC)   , PB2(1,MSLB2VVEL,IB2),&
       &ZGP(1,MVREMTD)  , ZGP(1,MVREMTU)  , ZGP(1,MVRTRSW)  ,&
       &PGECLO , PGESLO ,&
       &ZGP(1,MVFALBF)  , ZGP(1,MVFALBSF) , ZGP(1,MVFEMISF) ,&
       &ZGP(1,MVFGETRL) , ZGP(1,MVFITM )  , ZGP(1,MVFVEG )  ,&
       &ZGP(1,MVFZ0F)   , ZGP(1,MVFZ0RLF ),&
       &ZGP(1,MVFVRLAN) , ZGP(1,MVFVRLDI) ,&
       &ZMU0   , ZMU0LU , ZMU0M  , PGEMU  , PWORK  , PGM    ,&
       &PAC    , ZAC    , PCOR   , ZMMU0  , ZDHSF  ,&
       &PRAB3C , PRAB3N , PRAB4C , PRAB4N , PRAB6C , PRAB6N ,&
       &PRAT1C , PRAT1N , PRAT2C , PRAT2N , PRAT3C , PRAT3N ,&
       &PRAT4C , PRAT4N , PRAT5C , PRAT5N ,&
!---------------------------------------------------------------------
       &ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS , ZDIFTQ , ZDIFTQI,&
       &ZDIFTQL,&
       &ZDIFTS , ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN , ZFCQNG ,&
       &ZFCQING,&
       &ZFCQLNG, ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN , ZFRSO  ,&
       &ZFRSOC ,&
       &ZFRTH  , ZFRTHC , ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV ,&
       &ZSTRTU ,&
       &ZSTRTV , ZSTRMU , ZSTRMV , ZFRMH  , ZFCHOZ , ZCPS   ,&
       &ZLHS   ,&
       &ZRS    , ZLH    , ZLSCPE , ZNEB   , ZQICE  , ZQLI   ,&
       &ZQSAT  ,&
       &ZQW    , ZRH    , ZTW    , ZALB   , ZCD    , ZCDN   ,&
       &ZCH    ,&
       &ZC1    , ZC2    , ZCT    , ZEMIS  , ZFCHSP , ZFCLL  ,&
       &ZFCLN  ,&
       &ZFCS   , ZFEVI  , ZFEVL  , ZFEVN  , ZFEVV  , ZFTR   ,&
       &ZFLWSP , ZFONTE , ZFGEL  , ZFGELS ,&
       &ZFRSODS, ZFRSOPS, ZFRSOPT, ZFRSOLU, ZFRTHDS, ZGZ0   , &
       &ZNEIJ  , ZVEG   , ZQS    ,&
       &ZQSATS , ZRUISL , ZRUISP , ZRUISS , ZUCLS  , ZVCLS  , &
       &ZTCLS  ,&
       &ZQCLS  , ZRHCLS , ZCLCT  , ZCLCH  , ZCLCM  , ZCLCL  ,&
       &ZCLCC  ,&
!---------------------------------------------------------------------
!   OCEAN COUPLING
       &Z2FPLCL ,Z2FPLCN ,Z2FPLSL ,Z2FPLSN ,&
       &Z2FRSO  ,Z2FRTH  ,&
       &Z2STRDU ,Z2STRDV ,Z2STRTU ,Z2STRTV ,&
       &Z2FCLL  ,Z2FCLN  ,Z2FCS   ,Z2FEVL  ,Z2FEVN  ,&
       &Z2FRTHDS,&
       &Z2RUISP ,Z2RUISS ,&
       &Z2TCLS  ,&
!---------------------------------------------------------------------
!   LAND SURFACE
       &Z1FPLCL ,Z1FPLCN ,Z1FPLSL ,Z1FPLSN ,Z1FRSO  ,Z1FRTH  ,&
       &Z1C1    ,Z1C2    ,Z1CT    ,Z1FCHSP ,Z1FCLL  ,Z1FCLN  ,&
       &Z1FCS   ,&
       &Z1FEVI  ,Z1FEVL  ,Z1FEVN  ,Z1FEVV  ,Z1FTR   ,Z1FLWSP ,&
       &Z1FONTE , Z1FGEL , Z1FGELS,Z1VEG   ,&
       &Z1RUISL ,Z1RUISP ,Z1RUISS ,'APL2PHY')

    ELSE

!              STANDARD CALL

      CALL APLPAR ( IST    , IEND   , NPROMA ,&
       &1      , NFLEVG  , KGL1   , KGL2   , NFPASS , NVCLIA ,&
       &NVCLIG , NVCLIS , NVCLIV , IOZONE , NVCLIN , NSTART , NSTEP  ,&
       &NTSSG  , NCSS   , KWORK  ,&
       &ZPHI9  , ZPRE9  , ZPHIF9 , ZPRE9F , ZALPH9 , ZGP(1,MVVARG)   ,&
       &ZGP(1,MVVD2)    ,&
       &ZDELP9(1,1),ZGP(1,MVVIVEG),ZGP(1,MVVLAI)   , ZLNPR9 , ZRDELP9,&
       &ZGP(1,MVVRSMIN) , ZGP(1,MVVSAB  ) ,&
       &ZGP(1,MVVZ0H )  , ZGP(1,MVAESEA ) , ZGP(1,MVAELAN ) ,&
       &ZGP(1,MVAEURB ) , ZGP(1,MVAEDES ) , PRCORI          ,&
       &ZGP(1,MVGCHSS ) , ZGP(1,MVGEVAP ) , ZGP(1,MVGICFR ) ,&
       &ZGP(1,MVGIRUP ) , ZGP(1,MVGSOUP ) , ZGP(1,MVGTAUX ) ,&
       &ZGP(1,MVGTAUY ) ,&
       &ZUT9   , ZVT9   , ZTT9   , ZQT9   , ZIT9   , ZLT9   , ZSVT9  ,&
       &ZCP9   , ZCVGQ  , ZR9    , ZKOZO  , ZTSSG  ,&
       &ZGP(1,MVNNEBH)  , ZGP(1,MFSNNU9)  ,&
       &ZGP(1,MFSNNU9+1), ZGP(1,MFSNNU9+2),&
       &ZGP(1,MTSLNU9)  , ZGP(1,MTRENU9)  , ZGP(1,MWRENU9+1),&
       &ZGP(1,MQLINU9)  , ZGP(1,MQLINU9+NCSS), ZGP(1,MWRENU9)  ,&
       &ZGP(1,MWRENU9+2),&
       &ZGP(1,MVVHV),ZGP(1,MVPTPC) ,&
       &ZGP(1,MVPWPC)   , PB2(1,MSLB2VVEL,IB2),&
       &ZGP(1,MVREMTD)  , ZGP(1,MVREMTU)  , ZGP(1,MVRTRSW)  ,&
       &PGECLO , PGESLO ,&
       &ZGP(1,MVFALBF)  , ZGP(1,MVFALBSF) , ZGP(1,MVFEMISF) ,&
       &ZGP(1,MVFGETRL) , ZGP(1,MVFITM )  , ZGP(1,MVFVEG )  ,&
       &ZGP(1,MVFZ0F)   , ZGP(1,MVFZ0RLF ),&
       &ZGP(1,MVFVRLAN) , ZGP(1,MVFVRLDI) ,&
       &ZMU0   , ZMU0LU , ZMU0M  , PGELAM, PGEMU  , PWORK  , PGM    ,&
       &PAC    , ZAC    , PCOR   , ZMMU0  , ZDHSF  ,&
       &PRAB3C , PRAB3N , PRAB4C , PRAB4N , PRAB6C , PRAB6N ,&
       &PRAT1C , PRAT1N , PRAT2C , PRAT2N , PRAT3C , PRAT3N ,&
       &PRAT4C , PRAT4N , PRAT5C , PRAT5N,&
       &ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS , ZDIFTQ , ZDIFTQI, ZDIFTQL,&
       &ZDIFTS , ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN , ZFCQNG , ZFCQING,&
       &ZFCQLNG, ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN , ZFRSO  , ZFRSOC ,&
       &ZFRTH  , ZFRTHC , ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV , ZSTRTU ,&
       &ZSTRTV , ZSTRMU , ZSTRMV , ZFRMH  , ZFCHOZ , ZCPS   , ZLHS   ,&
       &ZRS    , ZLH    , ZLSCPE , ZNEB   , ZQICE  , ZQLI   , ZQSAT  ,&
       &ZQW    , ZRH    , ZTW    , ZALB   , ZCD    , ZCDN   , ZCH    ,&
       &ZC1    , ZC2    , ZCT    , ZEMIS  , ZFCHSP , ZFCLL  , ZFCLN  ,&
       &ZFCS   , ZFEVI  , ZFEVL  , ZFEVN  , ZFEVV  , ZFTR   , ZFLWSP ,&
       &ZFONTE ,&
       &ZFGEL  , ZFGELS , ZFRSODS, ZFRSOPS, ZFRSOPT, ZFRSOLU, ZFRTHDS,&
       &ZGZ0   , ZNEIJ  , ZVEG   , ZQS    ,&
       &ZQSATS , ZRUISL , ZRUISP , ZRUISS , ZUCLS  , ZVCLS  , ZTCLS  ,&
       &ZQCLS  , ZRHCLS , ZCLCT  , ZCLCH  , ZCLCM  , ZCLCL  , ZCLCC  ,&
       &ZCAPE  , ICLPH  , ZCLPH  , ZUGST  , ZVGST  , &
       &'APLPAR ' )

    ENDIF
  ENDIF
!*       5.2   Computes MOCON in the CLP
!              -------------------------

  ZMOCON(IST:IEND)=_ZERO_
  IF (LTWOTL) THEN
    DO JLEV=1,NFLEVG
      DO JROF = IST, IEND 
         ZMOCON(JROF) = ZMOCON(JROF)+(ZLCVQ(JROF,JLEV)-PQT0(JROF,JLEV)*&
          &PDIVT0(JROF,JLEV))*ZDELP0(JROF,JLEV)&
          &*MAX(0,SIGN(1,JLEV-ICLPH(JROF)))
      ENDDO
    ENDDO
    DO JROF = IST, IEND
      ZMOCON(JROF) = ZMOCON(JROF)/(ZPRE0(JROF,NFLEVG)-ZPRE0(JROF,ICLPH(JROF)-1))
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF = IST, IEND 
         ZMOCON(JROF) = ZMOCON(JROF)+(ZLCVQ(JROF,JLEV)-ZQT9(JROF,JLEV)*&
          &PDIVT0(JROF,JLEV))*ZDELP9(JROF,JLEV)&
          &*MAX(0,SIGN(1,JLEV-ICLPH(JROF)))
      ENDDO
    ENDDO
    DO JROF = IST, IEND
      ZMOCON(JROF) = ZMOCON(JROF)/(ZPRE9(JROF,NFLEVG)-ZPRE9(JROF,ICLPH(JROF)-1))
    ENDDO
  ENDIF
ENDIF



IF (LRCOEF .AND. (NSTEP == 1).AND.LLDIAB.AND..NOT.LLADNMI) THEN
  IFIELDSS=NG3SR*NFLEVG
  IFIELDST=NGMTR*(NFLEVG+1)
  CALL WRRADCOEF(IST,IEND,KSTGLO,IPCT,IFIELDSS,IFIELDST,&
   &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
   &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
   &PRAT4C,PRAT4N,PRAT5C,PRAT5N,PCOR,ZAC)
ENDIF



!     ------------------------------------------------------------------

!*       6.    Computes right hand side of the equations.
!              ------------------------------------------

IF (LLDIAB.AND. .NOT.LLADNMI.AND. .NOT.LSIMPH) THEN

  TSPHY = MAX(ZDTPHY,_ONE_)

!*    6.1   CPTEND+CPUTQY = Old( CPATY + CPDUP + CPDTHP )
!           Calcul des tendances de T , U et de Q et modifications
!        eventuelles de W et de OMEGA/P

  IF (LTWOTL) THEN

    CALL CPFHPFS( NPROMA, IST, IEND, NFLEVG,&
     &ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN ,&
     &ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN ,&
     &ZCP0   , PTT0   ,&
     &ZCPS   , ZGP(1,MTRENU0)  ,&
     &ZFHSCL , ZFHSCN , ZFHSSL , ZFHSSN ,&
     &ZFHPCL , ZFHPCN , ZFHPSL , ZFHPSN ,&
     &ZFHP   , ZFP    , ZFEPFP )

    CALL CPTEND( NPROMA, IST, IEND, NFLEVG,&
     &ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS ,&
     &ZDIFTQ , ZDIFTQI, ZDIFTQL, ZDIFTS ,&
     &ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN ,&
     &ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN ,&
     &ZFRMH  , ZFRSO  , ZFRTH  ,&
     &ZFHP   , ZFP    ,&
     &ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV ,&
     &ZSTRTU , ZSTRTV , ZSTRMU , ZSTRMV ,&
     &ZRDELP0, ZPHIF0 , ZCP0   ,&
     &PUT0   , PVT0   , PTT0   ,&
     &PQT0   , PIT0   , PLT0   ,&
     &ZGP(1,MTRENU0 ) , ZQS    , POROG  ,&
     &ZTENDU , ZTENDV , ZTENDH ,&
     &ZTENDQ , ZTENDQI, ZTENDQL )

  ELSE

    CALL CPFHPFS( NPROMA, IST, IEND, NFLEVG,&
     &ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN ,&
     &ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN ,&
     &ZCP9   , ZTT9   ,&
     &ZCPS   , ZGP(1,MTRENU9 ) ,&
     &ZFHSCL , ZFHSCN , ZFHSSL , ZFHSSN ,&
     &ZFHPCL , ZFHPCN , ZFHPSL , ZFHPSN ,&
     &ZFHP   , ZFP    , ZFEPFP )

    CALL CPTEND( NPROMA, IST, IEND, NFLEVG,&
     &ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS ,&
     &ZDIFTQ , ZDIFTQI, ZDIFTQL, ZDIFTS ,&
     &ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN ,&
     &ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN ,&
     &ZFRMH  , ZFRSO  , ZFRTH  ,&
     &ZFHP   , ZFP    ,&
     &ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV ,&
     &ZSTRTU , ZSTRTV , ZSTRMU , ZSTRMV ,&
     &ZRDELP9, ZPHIF9 , ZCP9   ,&
     &ZUT9   , ZVT9   , ZTT9   ,&
     &ZQT9   , ZIT9   , ZLT9   ,&
     &ZGP(1,MTRENU9)  , ZQS    , POROG  ,&
     &ZTENDU , ZTENDV , ZTENDH ,&
     &ZTENDQ , ZTENDQI, ZTENDQL )

  ENDIF

! * MODIFICATION DE LA VITESSE VERTICALE ET DE LA TENDANCE DE
!   PRESSION DE SURFACE SI NDPSFI=1 ( MASSE VARIABLE ).
!   Ajout de la physique dans l'equation de continuite/Add physics
!    in continuity equation.

  IF (NDPSFI == 1) THEN
    IF (LSLAG .AND. LTWOTL) THEN
      CALL CPMVVPS ( LVERCOR, NPROMA, NPROMVC, IST, IEND, NFLEVG, ZDT,&
       &ZVCASRS0F, ZVCASRS0H, ZFP , ZRDELP0, ZALPH0, ZLNPR0,&
       &ZPRE0(1,NFLEVG), ZFEVL, ZFEVN,&
       &ZEVEL0, ZSDVBC0, ZSDFI0, ZVVEL0, PB1(1,MSLB1SP9,IB1),&
       &'CPMVVPS')
    ELSEIF (LSLAG .AND. (.NOT.LTWOTL)) THEN
      CALL CPMVVPS ( LVERCOR, NPROMA, NPROMVC, IST, IEND, NFLEVG, ZDT,&
       &ZVCASRS0F, ZVCASRS0H, ZFP , ZRDELP0, ZALPH0, ZLNPR0,&
       &ZPRE9(1,NFLEVG), ZFEVL, ZFEVN,&
       &ZEVEL0, ZSDVBC0, ZSDFI0, ZVVEL0, PB1(1,MSLB1SP9,IB1),&
       &'CPMVVPS')
    ELSE
      CALL CPMVVPS ( LVERCOR, NPROMA, NPROMVC, IST, IEND, NFLEVG, ZDT,&
       &ZVCASRS0F, ZVCASRS0H, ZFP , ZRDELP0, ZALPH0, ZLNPR0,&
       &ZPRE9(1,NFLEVG), ZFEVL, ZFEVN,&
       &ZEVEL0, ZSDVBC0, ZSDFI0, ZVVEL0, PB2(1,MSLB2SP1,IB2),&
       &'CPMVVPS')
    ENDIF
!   * recompute "W" with the updated version of "omega/prehyd".
    IF (LVERCOR) THEN
      CALL GPVCW(NPROMVC,IST,IEND,NFLEVG,ZVCTS0F,ZVVEL0,ZVCW0F,'GPVCW')
    ENDIF
  ENDIF

!    Calcul de T , Q et du Vent a l'instant 1
  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      IF (LLADVL.AND.LLADVI) THEN
        CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,&
         &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
         &ZCP0, ZDELP0(1,1), PTT0, PUT0, PVT0,&
         &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
         &PB1(1,MSLB1I9+1,IB1),PB1(1,MSLB1L9+1,IB1),&
         &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
      ELSEIF ((.NOT.LLADVL).AND.LLADVI) THEN
        CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,&
         &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
         &ZCP0, ZDELP0(1,1), PTT0, PUT0, PVT0,&
         &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
         &PB1(1,MSLB1I9+1,IB1),PB2(1,MSLB2L1,IB2),&
         &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
      ELSEIF (LLADVL.AND.(.NOT.LLADVI)) THEN
        CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,&
         &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
         &ZCP0, ZDELP0(1,1), PTT0, PUT0, PVT0,&
         &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
         &PB2(1,MSLB2I1,IB2),PB1(1,MSLB1L9+1,IB1),&
         &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
      ELSE
        CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,&
         &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
         &ZCP0, ZDELP0(1,1), PTT0, PUT0, PVT0,&
         &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
         &PB2(1,MSLB2I1,IB2),PB2(1,MSLB2L1,IB2),&
         &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
      ENDIF
    ELSE
      IF (LLADVL.AND.LLADVI) THEN
        CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,&
         &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
         &ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,&
         &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
         &PB1(1,MSLB1I9+1,IB1),PB1(1,MSLB1L9+1,IB1),&
         &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
      ELSEIF ((.NOT.LLADVL).AND.LLADVI) THEN
        CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,&
         &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
         &ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,&
         &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
         &PB1(1,MSLB1I9+1,IB1),PB2(1,MSLB2L1,IB2),&
         &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
      ELSEIF (LLADVL.AND.(.NOT.LLADVI)) THEN
        CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,&
         &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
         &ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,&
         &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
         &PB2(1,MSLB2I1,IB2),PB1(1,MSLB1L9+1,IB1),&
         &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
      ELSE
        CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,&
         &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
         &ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,&
         &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
         &PB2(1,MSLB2I1,IB2),PB2(1,MSLB2L1,IB2),&
         &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
      ENDIF
    ENDIF
  ELSE
    CALL CPUTQY( NPROMA, IST,IEND, NFLEVG, ZDTPHY,&
     &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,&
     &ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,&
     &ZFDIS, PB2(1,MSLB2T1,IB2), PB2(1,MSLB2Q1,IB2),&
     &PB2(1,MSLB2I1,IB2), PB2(1,MSLB2L1,IB2),&
     &PB2(1,MSLB2U1,IB2), PB2(1,MSLB2V1,IB2) )
  ENDIF
ENDIF

!*    6.2   Surface variables

IF (LLDIAB.AND..NOT.LLADNMI) THEN
  IF (LMPHYS) THEN
    IF (L2PHYS) THEN
      CALL CPTENDS( NPROMA, IST, IEND, NFLEVG, NCSS, ZDTPHY,&
       &Z1FPLCL, Z1FPLSL, Z1FPLCN, Z1FPLSN,&
       &Z1FRSO, Z1FRTH,&
       &ZGP1(1,MFSNNU1+1),Z1CT, Z1C1, Z1C2,&
       &Z1FCHSP, Z1FCLL, Z1FCLN, Z1FCS,&
       &Z1FEVI ,Z1FEVL, Z1FEVN,&
       &Z1FEVV, Z1FGEL, Z1FGELS, Z1FLWSP, Z1FONTE, Z1FTR,&
       &ZGP(1,MVFITM), ZGP1(1,MFSNNU1+2),&
       &Z1RUISL, Z1RUISP, Z1RUISS, ZGP1(1,MFSNNU1), Z1VEG,&
       &ZTDTS, ZTDTP, ZTDWS, ZTDWSI, ZTDWP, ZTDWPI, ZTDWL,&
       &ZTDSNS, ZTDALBNS, ZTDRHONS)

      CALL CPWTS ( NPROMA, IST,IEND, NCSS, ZDTPHY,&
       &ZTDTS, ZTDTP, ZTDWS, ZTDWSI, ZTDWP, ZTDWPI, ZTDWL,&
       &ZTDSNS, ZTDALBNS, ZTDRHONS,&
       &ZGP(1,MVPTPC),ZGP(1,MVPWPC),ZGP(1,MVFITM),ZGP(1,MVVIVEG),&
       &ZGP1(1,MTRENU1),ZGP1(1,MTSLNU1),ZGP1(1,MWRENU1),&
       &ZGP1(1,MWRENU1+2),&
       &ZGP1(1,MQLINU1),ZGP1(1,MQLINU1+NCSS),ZGP1(1,MWRENU1+1),&
       &ZGP1(1,MFSNNU1),ZGP1(1,MFSNNU1+1),ZGP1(1,MFSNNU1+2))
    ELSE
      CALL CPTENDS( NPROMA, IST, IEND, NFLEVG, NCSS, ZDTPHY,&
       &ZFPLCL, ZFPLSL, ZFPLCN, ZFPLSN,&
       &ZFRSO, ZFRTH,&
       &ZGP1(1,MFSNNU1+1),ZCT, ZC1, ZC2,&
       &ZFCHSP, ZFCLL, ZFCLN, ZFCS,&
       &ZFEVI,ZFEVL, ZFEVN,&
       &ZFEVV, ZFGEL, ZFGELS, ZFLWSP, ZFONTE, ZFTR,&
       &ZGP(1,MVFITM), ZGP1(1,MFSNNU1+2),&
       &ZRUISL, ZRUISP, ZRUISS, ZGP1(1,MFSNNU1), ZVEG,&
       &ZTDTS, ZTDTP, ZTDWS, ZTDWSI, ZTDWP, ZTDWPI, ZTDWL,&
       &ZTDSNS, ZTDALBNS, ZTDRHONS)

      CALL CPWTS ( NPROMA, IST,IEND, NCSS, ZDTPHY,&
       &ZTDTS, ZTDTP, ZTDWS, ZTDWSI, ZTDWP, ZTDWPI, ZTDWL,&
       &ZTDSNS, ZTDALBNS, ZTDRHONS,&
       &ZGP(1,MVPTPC),ZGP(1,MVPWPC),ZGP(1,MVFITM),ZGP(1,MVVIVEG),&
       &ZGP1(1,MTRENU1),ZGP1(1,MTSLNU1),ZGP1(1,MWRENU1),&
       &ZGP1(1,MWRENU1+2),&
       &ZGP1(1,MQLINU1),ZGP1(1,MQLINU1+NCSS),ZGP1(1,MWRENU1+1),&
       &ZGP1(1,MFSNNU1),ZGP1(1,MFSNNU1+1),ZGP1(1,MFSNNU1+2))
    ENDIF
    IF(LNUDG)THEN
      CALL CPNUDG ( NPROMA, IST,IEND, NFNUDG,&
       &XPNUDG,&
       &ZGP(1,MVUST),ZGP(1,MVUSM),ZGP(1,MVURM),ZGP(1,MVUSD),&
       &ZGP1(1,MTRENU1),ZGP1(1,MWRENU1),&
       &ZGP1(1,MQLINU1),ZGP1(1,MFSNNU1))
    ENDIF
  ENDIF
ENDIF

!       6. 3  Call simplified physics parametrization
!             ---------------------------------------

IF (LSIMPH.AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN

  TSPHY = MAX(ZDTPHY,_ONE_)

  IF (LTWOTL) THEN
    CALL APLPASSH (IST,IEND,NPROMA,NFLEVG,&
     &ZPRE0,PQT0,&
     &ZGP1(1,MFSNNU1),ZGP1(1,MTRENU1),ZGP1(1,MWRENU1),&
     &ZGP(1,MVFITM),ZGP(1,MVFVEG),&
     &ZQS1)

    IF (.NOT.LLDIAB) THEN
      CALL APLPASSH (IST,IEND,NPROMA,NFLEVG,&
       &ZPRE0,PQT0,&
       &ZGP(1,MFSNNU0),ZGP(1,MTRENU0),ZGP(1,MWRENU0),&
       &ZGP(1,MVFITM),ZGP(1,MVFVEG),&
       &ZQS)
    ENDIF

    IF (LRAYSP.AND.LRCOEF.AND.(NSTEP > 1.OR.LTLADDIA)) THEN
      IFIELDSS=NG3SR*NFLEVG
      IFIELDST=NGMTR*(NFLEVG+1)
      CALL RDRADCOEF(IST,IEND,KSTGLO,IPCT,IFIELDSS,IFIELDST,&
       &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
       &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
       &PRAT4C,PRAT4N,PRAT5C,PRAT5N,PCOR,ZAC)
    ENDIF

    CALL APLPARS (IST,IEND,NPROMA,1,NFLEVG,NTSSG,NSTEP,&
     &ZPHI0,ZPRE0,ZPHIF0,ZPRE0F,ZDELP0(1,1),ZRDELP0,&
     &PUT0,PVT0,PTT0,PQT0,ZCVGQ,&
     &ZGP(1,MFSNNU0),ZGP(1,MTRENU0),ZQS,&
     &ZGP1(1,MTRENU1),ZQS1,&
     &ZGP(1,MVFGETRL),ZGP(1,MVFITM),ZGP(1,MVFVEG),&
     &ZGP(1,MVFZ0F),ZGP(1,MVFVRLAN),ZGP(1,MVFVRLDI),&
     &ZGP(1,MVFALBF),ZGP(1,MVFEMISF),ZMU0,PGM,&
     &ZAC,PCOR,&
     &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
     &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
     &PRAT4C,PRAT4N,PRAT5C,PRAT5N,&
     &ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,&
     &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
     &ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRSO,ZFRTH,&
     &ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV,'APLPARS')
  ELSE
    CALL APLPASSH (IST,IEND,NPROMA,NFLEVG,&
     &ZPRE0,PQT0,&
     &ZGP1(1,MFSNNU1),ZGP1(1,MTRENU1),ZGP1(1,MWRENU1),&
     &ZGP(1,MVFITM),ZGP(1,MVFVEG),&
     &ZQS1)

    IF (.NOT.LLDIAB) THEN
      CALL APLPASSH (IST,IEND,NPROMA,NFLEVG,&
       &ZPRE9,ZQT9,&
       &ZGP(1,MFSNNU9),ZGP(1,MTRENU9),ZGP(1,MWRENU9),&
       &ZGP(1,MVFITM),ZGP(1,MVFVEG),&
       &ZQS)
    ENDIF

    IF (LRAYSP.AND.LRCOEF.AND.(NSTEP > 1.OR.LTLADDIA)) THEN
      IFIELDSS=NG3SR*NFLEVG
      IFIELDST=NGMTR*(NFLEVG+1)
      CALL RDRADCOEF(IST,IEND,KSTGLO,IPCT,IFIELDSS,IFIELDST,&
       &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
       &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
       &PRAT4C,PRAT4N,PRAT5C,PRAT5N,PCOR,ZAC)
    ENDIF

    CALL APLPARS (IST,IEND,NPROMA,1,NFLEVG,NTSSG,NSTEP,&
     &ZPHI9,ZPRE9,ZPHIF9,ZPRE9F,ZDELP9(1,1),ZRDELP9,&
     &ZUT9,ZVT9,ZTT9,ZQT9,ZCVGQ,&
     &ZGP(1,MFSNNU9),ZGP(1,MTRENU9),ZQS,&
     &ZGP1(1,MTRENU1),ZQS1,&
     &ZGP(1,MVFGETRL),ZGP(1,MVFITM),ZGP(1,MVFVEG),&
     &ZGP(1,MVFZ0F),ZGP(1,MVFVRLAN),ZGP(1,MVFVRLDI),&
     &ZGP(1,MVFALBF),ZGP(1,MVFEMISF),ZMU0,PGM,&
     &ZAC,PCOR,&
     &PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,&
     &PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,&
     &PRAT4C,PRAT4N,PRAT5C,PRAT5N,&
     &ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,&
     &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
     &ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRSO,ZFRTH,&
     &ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV,'APLPARS')
  ENDIF
ENDIF

!     6. 4  Store the model trajectory at t-dt
!           ----------------------------------

IF (LTRAJPS .AND. .NOT. LLADNMI.AND..NOT.LLNHSITER) THEN
  IFIELDS=NG3D95*NFLEVG+NG2D95
  CALL WRPHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
   &ZUT9,ZVT9,ZTT9,ZQT9,ZSPT9)
  CALL WRPHTRSF(NSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,&
   &ZQS,ZGP(1,MTRENU9),ZGP(1,MFSNNU9))
ENDIF
IF (LNHDYN.AND.LTRAJNH.AND..NOT.LLNHSITER) THEN
  INHFIELDS=NG3NH95*NFLEVG+1
  CALL WRNHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,INHFIELDS,&
   &ZSPD9,ZSVD9,ZVORT9,ZDIVT9,ZUT9L,ZVT9L,&
   &ZUT9,ZVT9,ZTT9,ZSPT9)
ENDIF

!     ------------------------------------------------------------------


!*    6.5   Cumul des tendances physiques (NMI diabatique)
!*          (Accumulation of diabatic tendencies, for diab. NMI)

IF (LLDIAB.AND..NOT.LLADNMI) THEN
  IF(LACUMTND) THEN

    LLTEND=  .NOT.LEPHYS
    IF (LSLAG) THEN
!           Use PB2 etc as workspace:
      DO JLEV=1,NFLEVG
        ILU1 = MSLB1U9+JLEV
        ILV1 = MSLB1V9+JLEV
        ILT1 = MSLB1T9+JLEV
        ILQ1 = MSLB1Q9+JLEV
        ILL1 = MSLB1L9+JLEV
        ILI1 = MSLB1I9+JLEV
        ILU2 = MSLB2U1+JLEV-1
        ILV2 = MSLB2V1+JLEV-1
        ILT2 = MSLB2T1+JLEV-1
        ILQ2 = MSLB2Q1+JLEV-1
        ILL2 = MSLB2L1+JLEV-1
        ILI2 = MSLB2I1+JLEV-1
        DO JROF=IST,IEND
          IF (LTWOTL) THEN
            PB2(JROF,ILU2,IB2)=PUT0(JROF,JLEV)+PB1(JROF,ILU1,IB1)
            PB2(JROF,ILV2,IB2)=PVT0(JROF,JLEV)+PB1(JROF,ILV1,IB1)
            PB2(JROF,ILT2,IB2)=PTT0(JROF,JLEV)+PB1(JROF,ILT1,IB1)
            PB2(JROF,ILQ2,IB2)=PQT0(JROF,JLEV)+PB1(JROF,ILQ1,IB1)
            IF(LSPL.OR.LGPL) THEN
              PB2(JROF,ILL2,IB2)=PLT0(JROF,JLEV)+PB1(JROF,ILL1,IB1)
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              PB2(JROF,ILI2,IB2)=PIT0(JROF,JLEV)+PB1(JROF,ILI1,IB1)
            ENDIF
          ELSE
            PB2(JROF,ILU2,IB2)=ZUT9(JROF,JLEV)+PB1(JROF,ILU1,IB1)
            PB2(JROF,ILV2,IB2)=ZVT9(JROF,JLEV)+PB1(JROF,ILV1,IB1)
            PB2(JROF,ILT2,IB2)=ZTT9(JROF,JLEV)+PB1(JROF,ILT1,IB1)
            PB2(JROF,ILQ2,IB2)=ZQT9(JROF,JLEV)+PB1(JROF,ILQ1,IB1)
            IF(LSPL.OR.LGPL) THEN
              PB2(JROF,ILL2,IB2)=ZLT9(JROF,JLEV)+PB1(JROF,ILL1,IB1)
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              PB2(JROF,ILI2,IB2)=ZIT9(JROF,JLEV)+PB1(JROF,ILI1,IB1)
            ENDIF
          ENDIF
        ENDDO
      ENDDO
    ENDIF
    IF (LTWOTL) THEN
      CALL CPACTND0(IST,IEND,&
       &PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2T1,IB2),&
       &PB2(1,MSLB2Q1,IB2),PB2(1,MSLB2L1,IB2),PB2(1,MSLB2I1,IB2),&
       &PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,&
       &ZPRE0,ZSDFI0,ZSDIV0,ZTENDU,ZTENDV,ZTENDT,ZTNDPS,LLTEND)
    ELSE
      CALL CPACTND0(IST,IEND,&
       &PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2T1,IB2),&
       &PB2(1,MSLB2Q1,IB2),PB2(1,MSLB2L1,IB2),PB2(1,MSLB2I1,IB2),&
       &ZUT9,ZVT9,ZTT9,ZQT9,ZLT9,ZIT9,&
       &ZPRE0,ZSDFI0,ZSDIV0,ZTENDU,ZTENDV,ZTENDT,ZTNDPS,LLTEND)
    ENDIF
!         ------------------------------------------------
!         N.B. If the "spectral RT" option is switched on,
!         ZTENDT now contains the tendencies of (RT)/Rd
!         ------------------------------------------------
    IF (LSLAG) THEN
!           Reset PB2 etc :
      DO JLEV=1,NFLEVG
        ILU2 = MSLB2U1+JLEV-1
        ILV2 = MSLB2V1+JLEV-1
        ILT2 = MSLB2T1+JLEV-1
        ILQ2 = MSLB2Q1+JLEV-1
        ILL2 = MSLB2L1+JLEV-1
        ILI2 = MSLB2I1+JLEV-1
        DO JROF=IST,IEND
          IF (LTWOTL) THEN
            PB2(JROF,ILU2,IB2)=PUT0(JROF,JLEV)*ZTE*ZLS
            PB2(JROF,ILV2,IB2)=PVT0(JROF,JLEV)*ZTE*ZLS
            PB2(JROF,ILT2,IB2)=PTT0(JROF,JLEV)*ZTE*ZLS
            PB2(JROF,ILQ2,IB2)=PQT0(JROF,JLEV)*ZTE*ZLS
            IF(LSPL.OR.LGPL) THEN
              PB2(JROF,ILL2,IB2)=PLT0(JROF,JLEV)*ZTE*ZLSAMV
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              PB2(JROF,ILI2,IB2)=PIT0(JROF,JLEV)*ZTE*ZLSAMV
            ENDIF
          ELSE
            PB2(JROF,ILU2,IB2)=ZUT9(JROF,JLEV)*ZTE*ZLS
            PB2(JROF,ILV2,IB2)=ZVT9(JROF,JLEV)*ZTE*ZLS
            PB2(JROF,ILT2,IB2)=ZTT9(JROF,JLEV)*ZTE*ZLS
            PB2(JROF,ILQ2,IB2)=ZQT9(JROF,JLEV)*ZTE*ZLS
            IF(LSPL.OR.LGPL) THEN
              PB2(JROF,ILL2,IB2)=ZLT9(JROF,JLEV)*ZTE*ZLSAMV
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              PB2(JROF,ILI2,IB2)=ZIT9(JROF,JLEV)*ZTE*ZLSAMV
            ENDIF
          ENDIF
        ENDDO
      ENDDO
    ENDIF
    IF (.NOT.LMESSP) THEN
      CALL CPACTND1(KGL1,KGL2,IST,IEND,IPCT,KWORK,PWORK,&
       &ZTENDU,ZTENDV,ZTENDT,ZTNDPS)
    ENDIF

  ENDIF


!*    6.6   ozone variable

  IF (LOZONE) THEN
    IDEBOZ=(IOZONE-1)*NFLEVG
    IDEBOZ1=(IOZONE-1)*(NFLEVG+2)
    IF (LSLAG) THEN
      IF (LTWOTL) THEN
        CALL CPOZO (NPROMA,IST,IEND,NFLEVG,ZDTPHY,ZFCHOZ,&
         &PB1(1,MSLB1SV9+1+IDEBOZ1,IB1),ZRDELP0)
      ELSE
        CALL CPOZO (NPROMA,IST,IEND,NFLEVG,ZDTPHY,ZFCHOZ,&
         &PB1(1,MSLB1SV9+1+IDEBOZ1,IB1),ZRDELP9)
      ENDIF
    ELSE
      CALL CPOZO (NPROMA,IST,IEND,NFLEVG,ZDTPHY,ZFCHOZ,&
       &PB2(1,MSLB2SV1+IDEBOZ,IB2), ZRDELP9 )
    ENDIF
  ENDIF


!*    6.7   surface specific humidity necessary to compute the vertical
!           advection of q in the case "delta m=1" (t-dt physics only).
!           (This hasn't been fixed for LTWOTL yet)

  IF (NDPSFI == 1) THEN
    CALL CPQSOL(NPROMA,IST,IEND,ZPRE0,ZGP(1,MTRENU0),ZQS,ZQSATS,ZQSOL)
  ENDIF
ENDIF

!     6. 8 Comput.of right hand side of the equations for simpl.physics
!            ------------------------------------------------------------


IF (LSIMPH.AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN

  TSPHY = MAX(ZDTPHY,_ONE_)

!       6. 8. 1 Computation of tendencies T,u,v and Q
!               -------------------------------------

  IF (LTWOTL) THEN
    CALL CPTENDSM (NPROMA,IST,IEND,NFLEVG,&
     &ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,&
     &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
     &ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,&
     &ZFRSO,ZFRTH,&
     &ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,&
     &ZSTRTU,ZSTRTV,&
     &ZRDELP0,ZPHIF0,&
     &PUT0,PVT0,PTT0,PQT0,&
     &ZQS,ZGP(1,MTRENU0),POROG,&
     &ZTENDU,ZTENDV,ZTENDH,ZTENDQ,&
     &ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,&
     &ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN)
  ELSE
    CALL CPTENDSM (NPROMA,IST,IEND,NFLEVG,&
     &ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,&
     &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
     &ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,&
     &ZFRSO,ZFRTH,&
     &ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,&
     &ZSTRTU,ZSTRTV,&
     &ZRDELP9,ZPHIF9,&
     &ZUT9,ZVT9,ZTT9,ZQT9,&
     &ZQS,ZGP(1,MTRENU9),POROG,&
     &ZTENDU,ZTENDV,ZTENDH,ZTENDQ,&
     &ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,&
     &ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN)
  ENDIF

!       6. 6. 2 Computation of evolution of T, u, v and Q
!               -----------------------------------------

  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      CALL CPUTQYS (NPROMA,IST,IEND,NFLEVG,ZDTPHY,&
       &ZTENDH,ZTENDQ,ZTENDU,ZTENDV,&
       &ZCP0,ZDELP0(1,1),PTT0,PUT0,PVT0,&
       &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
       &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
    ELSE
      CALL CPUTQYS (NPROMA,IST,IEND,NFLEVG,ZDTPHY,&
       &ZTENDH,ZTENDQ,ZTENDU,ZTENDV,&
       &ZCP9,ZDELP9(1,1),ZTT9,ZUT9,ZVT9,&
       &ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),&
       &PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
    ENDIF
  ELSE

    CALL CPUTQYS (NPROMA,IST,IEND,NFLEVG,ZDTPHY,&
     &ZTENDH,ZTENDQ,ZTENDU,ZTENDV,&
     &ZCP9,ZDELP9(1,1),ZTT9,ZUT9,ZVT9,&
     &ZFDIS,PB2(1,MSLB2T1,IB2),PB2(1,MSLB2Q1,IB2),&
     &PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2))
  ENDIF

ENDIF


ENDIF

!     ------------------------------------------------------------------

!*       7.    Dynamics.
!              ---------

IF(LLNHSITER) THEN
!     ------------------------------------------------------------------
!*       7.0   NHS iteration: corrective step
!
  CALL GNHSIM(IST,IEND,&
   &POROGL,POROGM,&
   &PUT0,PVT0,PTT0,PSVD0,ZLHU0,ZLHV0,ZLNPR0,&
   &ZGPNH(1,IGPN3Y),ZGPNH(1,IGPNRR),ZGPNH(1,IGPNGL),ZGPNH(1,IGPNGM),&
   &PB2(1,MSLB2PD1,IB2))

ELSEIF(LSLAG) THEN

!*    7.1   Semi-lagrangian scheme

  IF ((NCONF == 131.OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601)&
           &.AND.NTRSLTYPE == 1) THEN
    IFIELDS=7*NFLEVG
    CALL WRSLTRAJ(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
     &ZUT9,ZVT9,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,&
     &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
     &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM) 
  ENDIF

  IF ( LLSLPHY ) THEN
    CALL GPGETTEND(LLFSTEP,IST,IEND,ZGP(1,MVTEND),NFLEVG,NVTEND &
     &,ZPBUP9,ZPBVP9,ZPBTP9,ZPBQP9,ZPBLP9,ZPBIP9,ZPBAP9,ZPBO3P9)

    IF(ZDTPHY /= TDT) THEN
      TSPHY = MAX(ZDTPHY,_ONE_)
    ENDIF

    CALL GPADDSLPHY(IST,IEND,TSPHY &
     &,ZPBUP9,ZPBVP9,ZPBTP9,ZPBQP9,ZPBLP9,ZPBIP9,ZPBAP9,ZPBO3P9 &
     &,PB1(1,MSLB1UP9+1,IB1),PB1(1,MSLB1VP9+1,IB1)&
     &,PB1(1,MSLB1TP9+1,IB1),PB1(1,MSLB1QP9+1,IB1)&
     &,PB1(1,MSLB1LP9+1,IB1),PB1(1,MSLB1IP9+1,IB1)&
     &,PB1(1,MSLB1AP9+1,IB1),PB1(1,MSLB1O3P9+1,IB1))
  ENDIF

  CALL LACDYN (CDCONF, LDFULLIMP &
   &,NPROMA, NPROMNH, IST, IEND, NFPASS, ZDT &
   &,ZUT9   ,ZVT9   ,ZTT9   ,ZQT9   ,ZO3T9  ,ZLT9 &
   &,ZIT9   ,ZAT9   ,ZSVT9  ,ZSVD9  ,ZSPD9 &
   &,ZDIVT9 ,ZZSPT9 ,ZTT9L  ,ZTT9M  ,ZSPD9L ,ZSPD9M &
   &,ZSPT9L ,ZSPT9M &
   &,ZLHU9  ,ZLHV9 &
   &,PUT0   ,PVT0   ,PTT0   ,PQT0   ,PO3T0  ,PLT0 ,PIT0 ,PAT0 &
   &,PSVT0  ,PSVD0  ,PSPD0  ,PSPT0 &
   &,PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L &
   &,PLT0L,PIT0L,PSVT0L,PSPD0L,PSVD0L,ZSPT0L &
   &,PDIVT0,PVORT0,PTT0M,PQT0M,PO3T0M &
   &,PLT0M,PIT0M,PSVT0M,PSPD0M,PSVD0M,ZSPT0M &
   &,ZPRE0  ,ZPRE0F ,ZLHU0  ,ZLHV0 &
   &,ZKAP0  ,ZDELP9 &
   &,ZLNPR0 ,ZLNPR9 ,ZALPH0 ,ZRRED0 ,ZRTR0 &
   &,ZDELP0 ,ZRDELP0,ZEVEL0 ,ZVVEL0 ,ZSDVBC0 ,ZSGRTL,ZSGRTM &
   &,ZGPHL  ,ZGPHM  ,ZGRAWL ,ZGRAWM &
   &,PGM    ,PRCORI ,PGOMVRL,PGOMVRM &
   &,PRATATX,PRATATH,POROG  ,POROGL ,POROGM &
   &,POROGLL,POROGMM,POROGLM &
   &,ZGP(1,MTRENU0) ,ZQSOL &
   &,ZEDOTT9,ZUNLT9 ,ZVNLT9 ,ZTNLT9 ,ZSPNLT9 &
   &,ZSVDNLT9,ZSPDNLT9,ZYNLT9 &
   &,ZDATT99,ZDACT99 &
   &,PB1(1,MSLB1U9,IB1) ,PB1(1,MSLB1V9,IB1) ,PB1(1,MSLB1T9,IB1)&
   &,PB1(1,MSLB1DAT9,IB1),PB1(1,MSLB1Q9,IB1) ,PB1(1,MSLB1O39,IB1)&
   &,PB1(1,MSLB1L9,IB1) ,PB1(1,MSLB1I9,IB1) ,PB1(1,MSLB1A9,IB1)&
   &,PB1(1,MSLB1SV9,IB1),PB1(1,MSLB1C9,IB1) ,PB1(1,MSLB1DAC9,IB1)&
   &,PB1(1,MSLB1VD9,IB1),PB1(1,MSLB1PD9,IB1)&
   &,PB1(1,MSLB1U0,IB1) ,PB1(1,MSLB1V0,IB1) ,PB1(1,MSLB1T0,IB1)&
   &,PB1(1,MSLB1Q0,IB1) ,PB1(1,MSLB1C0,IB1) ,PB1(1,MSLB1SP9,IB1)&
   &,PB1(1,MSLB1VD0,IB1),PB1(1,MSLB1PD0,IB1),PB1(1,MSLB1Y9,IB1)&
   &,PB1(1,MSLB1SP0,IB1)&
   &,PB1(1,MSLB1UZ9,IB1),PB1(1,MSLB1VZ9,IB1)&
   &,PB1(1,MSLB1TZ9,IB1),PB1(1,MSLB1QZ9,IB1),PB1(1,MSLB1O3Z9,IB1)&
   &,PB1(1,MSLB1LZ9,IB1),PB1(1,MSLB1IZ9,IB1),PB1(1,MSLB1AZ9,IB1)&
   &,PB1(1,MSLB1SVZ9,IB1)&
   &,PB1(1,MSLB1UP9,IB1),PB1(1,MSLB1VP9,IB1) ,PB1(1,MSLB1TP9,IB1)&
   &,PB1(1,MSLB1QP9,IB1),PB1(1,MSLB1O3P9,IB1),PB1(1,MSLB1LP9,IB1)&
   &,PB1(1,MSLB1IP9,IB1),PB1(1,MSLB1AP9,IB1)&
   &,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)&
   &,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2)&
   &,PB2(1,MSLB2I1,IB2) ,PB2(1,MSLB2A1,IB2)&
   &,PB2(1,MSLB2SV1,IB2),PB2(1,MSLB2SP1,IB2)&
   &,PB2(1,MSLB2VD1,IB2),PB2(1,MSLB2PD1,IB2),PB2(1,MSLB2Y1,IB2)&
   &,PB2(1,MSLB2XU0L,IB2),PB2(1,MSLB2XV0L,IB2)&
   &,PB2(1,MSLB2XT0L,IB2),PB2(1,MSLB2XQ0L,IB2)&
   &,PB2(1,MSLB2XO30L,IB2)&
   &,PB2(1,MSLB2XL0L,IB2),PB2(1,MSLB2XI0L,IB2)&
   &,PB2(1,MSLB2XSV0L,IB2)&
   &,PB2(1,MSLB2XSPD0L,IB2),PB2(1,MSLB2XSVD0L,IB2)&
   &,PB2(1,MSLB2XSP0L,IB2)&
   &,PB2(1,MSLB2XU0M,IB2),PB2(1,MSLB2XV0M,IB2)&
   &,PB2(1,MSLB2XT0M,IB2),PB2(1,MSLB2XQ0M,IB2)&
   &,PB2(1,MSLB2XO30M,IB2)&
   &,PB2(1,MSLB2XL0M,IB2),PB2(1,MSLB2XI0M,IB2)&
   &,PB2(1,MSLB2XSV0M,IB2)&
   &,PB2(1,MSLB2XSPD0M,IB2),PB2(1,MSLB2XSVD0M,IB2)&
   &,PB2(1,MSLB2XSP0M,IB2)&
   &,PB1(1,MSLB1UR0,IB1),PB1(1,MSLB1VR0,IB1),PB1(1,MSLB1WR0,IB1)&
   &,PB1(1,MSLB1UR9,IB1),PB1(1,MSLB1VR9,IB1)&
   &,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2),PB2(1,MSLB2TSI,IB2)&
   &,PB2(1,MSLB2VDSI,IB2),PB2(1,MSLB2PDSI,IB2)&
   &,PB2(1,MSLB2SPSI,IB2)&
   &,PB2(1,MSLB2URL,IB2) ,PB2(1,MSLB2VRL,IB2) ,PB2(1,MSLB2WRL,IB2)&
   &)

!     7.15 SIMPLE PHYSICS.
!     -------------------

  IF (.NOT.LLADNMI.AND..NOT.(LMPHYS.OR.LEPHYS).AND.LSPHLC) THEN
    IF (LTWOTL) THEN
      CALL VDIFLCZ (IST,IEND,NPROMA,NFLEVG &
       &,ZDT &
       &,ZGP(1,MVFITM)&
       &,ZPHI0 &
       &,ZPHIF0,ZCP0,ZR0,ZRDELP0 &
       &,PUT0,PVT0,PTT0,ZPRE0 &
       &,PUT0,PVT0,PTT0 &
       &,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2)&
       &,PB2(1,MSLB2T1,IB2))
    ELSE
      CALL VDIFLCZ (IST,IEND,NPROMA,NFLEVG &
       &,ZDT &
       &,ZGP(1,MVFITM)&
       &,ZPHI0 &
       &,ZPHIF0,ZCP0,ZR0,ZRDELP0 &
       &,PUT0,PVT0,PTT0,ZPRE0 &
       &,ZUT9,ZVT9,ZTT9 &
       &,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2)&
       &,PB2(1,MSLB2T1,IB2))
    ENDIF
  ENDIF

  IF ((NCONF == 131.OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601)&
           &.AND.NTRSLTYPE == 2) THEN
    IFIELDS=14*NFLEVG+1
    IF (LADVF.AND.L2TLFF) IFIELDS=IFIELDS+2*NFLEVG
    IF (NVLAG == 1) IFIELDS=IFIELDS+NFLEVG+1
    IF (LGPO3.OR.LSPO3) IFIELDS=IFIELDS+NFLEVG
    CALL WRSLTRAJ(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
     &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
     &PB1(1,MSLB1U9+1,IB1) ,PB1(1,MSLB1V9+1,IB1) ,&
     &PB1(1,MSLB1T9+1,IB1) ,PB1(1,MSLB1Q9+1,IB1) ,&
     &PB1(1,MSLB1O39+1,IB1) ,PB1(1,MSLB1C9+1,IB1) ,&
     &PB1(1,MSLB1U0+1,IB1) ,PB1(1,MSLB1V0+1,IB1) ,&
     &PB1(1,MSLB1T0+1,IB1) ,PB1(1,MSLB1C0+1,IB1) ,&
     &PB1(1,MSLB1SP9,IB1) ,PB1(1,MSLB1SP0,IB1) ,&
     &PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,&
     &PB1(1,MSLB1UR0+1,IB1),PB1(1,MSLB1VR0+1,IB1) ,&
     &PB1(1,MSLB1WR0+1,IB1) ,&
     &PB2(1,MSLB2URL,IB2) ,PB2(1,MSLB2VRL,IB2) ,&
     &PB2(1,MSLB2WRL,IB2) )
  ENDIF

ELSE

!*    7.2   Eulerian.

  IF(LNHDYN) THEN
    CALL GNHDYN(CDCONF &
     &,NPROMA,IST,IEND,NFPASS,ZDT &
     &,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PVORT0,PDIVT0,PSVT0 &
     &,ZGP(1,MTRENU0)&
     &,ZQSOL,PUT0L,PVT0L,PTT0L,PQT0L,ZSPT0L,PSVT0L,POROGL,POROGM &
     &,PTT0M,PQT0M,ZSPT0M,PSVT0M,POROGLL,POROGMM,POROGLM &
     &,PSPD0,PSVD0,ZRRED0,ZLHU0,ZLHV0 &
     &,PSPD0L,PSPD0M,PSVD0L,PSVD0M,PLT0L,PLT0M,PIT0L,PIT0M &
     &,ZUT9,ZVT9,ZDIVT9,ZTT9,ZSPD9,ZSVD9,ZLHU9,ZLHV9 &
     &,ZTT9L,ZSPT9L,ZSPD9L,ZSVD9L,ZTT9M,ZSPT9M,ZSPD9M,ZSVD9M &
     &,PRCORI,PGM,PRATATH,PRATATX,ZSDVBC0,ZKENE0,ZEVEL0,ZVVEL0 &
     &,ZSGRTL,ZSGRTM,ZGPHL,ZGPHM,ZGRAWL,ZGRAWM &
     &,ZPRE0,ZPRE0F,ZRDELP0,ZLNPR0,ZLNPR9,ZALPH0 &
     &,ZRTR0,ZKAP0 &
     &,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)&
     &,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2L1,IB2) ,PB2(1,MSLB2I1,IB2)&
     &,PB2(1,MSLB2PD1,IB2),PB2(1,MSLB2VD1,IB2),PB2(1,MSLB2SP1,IB2)&
     &,PB2(1,MSLB2SV1,IB2)&
     &,ZD3Y &
     &,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2),PB2(1,MSLB2TSI,IB2)&
     &,PB2(1,MSLB2SPSI,IB2),PB2(1,MSLB2PDSI,IB2)&
     &,PB2(1,MSLB2VDSI,IB2))
  ELSE
    CALL CPDYN(CDCONF &
     &,LVERCOR &
     &,NPROMA,NPROMVC,IST,IEND,NFPASS,ZDT &
     &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PVORT0,PDIVT0,PSVT0 &
     &,ZGP(1,MTRENU0),ZQSOL &
     &,PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M &
     &,PLT0L,PLT0M,PIT0L,PIT0M,ZSPT0L,ZSPT0M,PSVT0L,PSVT0M &
     &,ZUT9,ZVT9 &
     &,ZDIVT9,ZTT9L,ZTT9M,ZSPT9L,ZSPT9M &
     &,PGNORDL,PGNORDM &
     &,PRCORI,PRCORIC,PGM,PRATATH,PRATATX &
     &,ZSDVBC0,ZKENE0,ZEVEL0,ZVVEL0,ZSGRTL,ZSGRTM &
     &,ZVCASRS0F,ZVCASRS0H,ZVCW0F &
     &,ZPRE0,ZRDELP0,ZKAP0 &
     &,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)&
     &,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2)&
     &,PB2(1,MSLB2I1,IB2) ,PB2(1,MSLB2SP1,IB2),PB2(1,MSLB2SV1,IB2)&
     &,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2),PB2(1,MSLB2TSI,IB2)&
     &,PB2(1,MSLB2SPSI,IB2)&
     &,'CPDYN')
  ENDIF

!     7.3 SIMPLE PHYSICS.
!     -------------------
!        (Not yet fixed up for LTWOTL=.TRUE.)

  IF (.NOT.LLADNMI.AND..NOT.(LMPHYS.OR.LEPHYS).AND.LSPHLC) THEN
    CALL VDIFLCZ (IST,IEND,NPROMA,NFLEVG &
     &,ZDT &
     &,ZGP(1,MVFITM)&
     &,ZPHI0 &
     &,ZPHIF0,ZCP0,ZR0,ZRDELP0 &
     &,PUT0,PVT0,PTT0,ZPRE0 &
     &,ZUT9,ZVT9,ZTT9 &
     &,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2)&
     &,PB2(1,MSLB2T1,IB2))
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       8.    DIAGNOSTICS:
!              ------------

!        8.0: ZONAL DIAGNOSTICS.


! NO ZONAL DIAGNOSTICS IF NNMI ITERATION OR NHS ITERATION.

IF(.NOT.LDFULLIMP .OR. CDCONF == 'T')THEN

  IF (.NOT.LLNHSITER.AND..NOT.LLADNMI .AND. CDCONF /= 'M' .AND. CDCONF /= 'X'&
      &.AND. .NOT.LMESSP) THEN
    IF (LZDIDY.AND.MOD(NSTEP,NFRZDY) == 0) THEN
      CALL ZODIDY(NPROMA,IST,IEND,NFLEVG,KGL1,KGL2,NSTABUF(KGL1)&
       &,PGM,ZEVEL0,ZVVEL0,ZPRE0F,ZKENE0 &
       &,PDIVT0,ZRDELP0)
    ENDIF
  
    IF (LZDIFI.AND.MOD(NSTEP,NFRZFI) == 0.AND.LLDIAB) THEN
      CALL ZODIFI(NPROMA,IST,IEND,NFLEVG,NFPASS,KGL1,KGL2 &
       &,NSTABUF(KGL1),PGM &
       &,PVORT0,PDIVT0,PUT0,PVT0,PTT0,PQT0,PSVT0 &
       &,ZDELP0,ZCP0,POROG,ZPRE0(1,NFLEVG)&
       &,ZNEB,ZQICE,ZQLI,ZRH)
    ENDIF
  
    IF (LZDIGI.AND.MOD(NSTEP,NFRZGI) == 0) THEN
      IF (LVOR) THEN
        CALL GPPVO(LVERCOR,NPROMA,NPROMVC,IST,IEND,NFLEVG,&
         &ZPRE0F,ZRDELP0,ZKAP0,PRCORI,PRCORIC,&
         &ZVCRSSA0F,ZVCASRS0F,&
         &PVORT0,PUT0,PVT0,PTT0,PTT0M,PTT0L,&
         &ZPRE0(1,NFLEVG),ZPRE0M,ZPRE0L,ZPVO0,ZTETA0,&
         &'GPPVO')
      ELSE
        CALL GPTET(NPROMA,IST,IEND,NFLEVG,ZPRE0F,PTT0,ZKAP0,ZTETA0)
      ENDIF
      CALL ZODIGI(NPROMA,IST,IEND,NFLEVG,KGL1,KGL2,NSTABUF(KGL1)&
       &,ZDELP0(1,1),PGM,PGEMU,PGECLO,PGESLO &
       &,ZPHIF0,ZKENE0,ZR0 &
       &,PTT0,ZTETA0,ZCP0,PUT0,PVT0,ZPVO0)
    ENDIF
  
    IF (LZDIFF.AND.LLDIAB) THEN
      CALL ZODIFF(NPROMA,IST,IEND,NFLEVG,KGL1,KGL2,NSTABUF(KGL1),PGM &
       &,ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS &
       &,ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN &
       &,ZFHP,ZFDIS &
       &,ZFRSO ,ZFRTH ,ZSTRCU,ZSTRCV &
       &,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV &
       &,ZFCQNG,ZSTRMU,ZSTRMV,ZFRMH ,ZFCHOZ)
    ENDIF
  
  ENDIF
  
  !        8.1: DIAGNOSTICS BY HORIZONTAL AREAS DDH.
  
  
  IF (NSTEP >= 0.AND.LSDDH.AND..NOT.LINITER.AND.CDCONF /= 'X'&
   &.AND..NOT.LLNHSITER) THEN
    IF(LAGPHY.OR..NOT.LLDIAB) THEN
      LLPHY=.FALSE.
      CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,_ONE_,_ZERO_,&
               &PQT0,PTT0,ZPRE0F,ZQSAT,ZRH)
  
      DO JROF=IST,IEND
        ZDUM1(JROF)=_ZERO_
      ENDDO
  
      IF(LGPA) THEN
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            ZNEB(JROF,JLEV)=PAT0(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF
  
  !           COMP. OF DYNAMICAL VARIABLES AND FLUX/TENDENCIES
  
      CALL CPDYDDH (NPROMA,NPROMVC,IST,IEND,NFLEVG,NFPASS,&
       &IVDHGO,IVDHJ,&
       &LVERCOR,&
       &ZVCRSSA0F,ZVCRSSA0FL,ZVCRSSA0FM,ZVCRSSA0H,ZVCASRS0F,ZVCASRS0H,&
       &ZVCW0F,ZVCMUS0F,&
       &PGEMU, PGSQM2, PGELAM,&
       &PGNORDL,PGNORDM,PRCORI,PRCORIC,&
       &PRATATH,PRATATX,&
       &ZDELP0(1,1),ZRDELP0,ZR0,ZRTGR0,ZSGRTL,ZSGRTM,&
       &ZCP0,ZPHI0,ZPHIF0,ZPHI0FL,ZPHI0FM,ZVVEL0,ZSDIV0,&
       &PDIVT0, ZDIVP0, PUT0, PVT0, PTT0, PQT0, ZKENE0,&
       &PVORT0, PUT0L, PVT0L,&
       &PTT0L, PTT0M, PQT0L, PQT0M,&
       &ZRT0L, ZRT0M, POROGL, POROGM, ZLNPR0,&
       &ZPRE0L, ZPRE0M, ZPRE0F, ZPRE0,&
       &ZEVEL0, PB2(1,MSLB2VVEL,IB2),&
       &ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,&
       &ZDUM1, ZDUM1, ZRH, ZNEB,&
       &ZQLI,ZQICE,PLT0L,PLT0M,PIT0L,PIT0M,PSVT0,&
       &ZUZGEO, ZVMGEO, ZDHCV, ZENTRA, ZENTRV,&
       &'CPDYDDH')
    ELSE
      IF(.NOT.(LMPHYS.OR.LEPHYS)) THEN
        LLPHY=.FALSE.
        CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,&
         &_ONE_,_ZERO_,PQT0,PTT0,ZPRE0F,ZQSAT,ZRH)
      ELSE
        LLPHY=.TRUE.
      ENDIF
      CALL CPDYDDH (NPROMA,NPROMVC,IST,IEND,NFLEVG,NFPASS,&
       &IVDHGO,IVDHJ,&
       &LVERCOR,&
       &ZVCRSSA0F,ZVCRSSA0FL,ZVCRSSA0FM,ZVCRSSA0H,ZVCASRS0F,ZVCASRS0H,&
       &ZVCW0F,ZVCMUS0F,&
       &PGEMU, PGSQM2, PGELAM,&
       &PGNORDL,PGNORDM,PRCORI,PRCORIC,&
       &PRATATH,PRATATX,&
       &ZDELP0(1,1),ZRDELP0,ZR0,ZRTGR0,ZSGRTL,ZSGRTM,&
       &ZCP0,ZPHI0,ZPHIF0,ZPHI0FL,ZPHI0FM,ZVVEL0,ZSDIV0,&
       &PDIVT0, ZDIVP0, PUT0, PVT0, PTT0, PQT0, ZKENE0,&
       &PVORT0, PUT0L, PVT0L,&
       &PTT0L, PTT0M, PQT0L, PQT0M,&
       &ZRT0L, ZRT0M, POROGL, POROGM, ZLNPR0,&
       &ZPRE0L, ZPRE0M, ZPRE0F, ZPRE0,&
       &ZEVEL0, PB2(1,MSLB2VVEL,IB2),&
       &ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,&
       &ZQS, ZGP(1,MTRENU0), ZRH, ZNEB,&
       &ZQLI,ZQICE,PLT0L,PLT0M,PIT0L,PIT0M,PSVT0,&
       &ZUZGEO, ZVMGEO, ZDHCV, ZENTRA, ZENTRV,&
       &'CPDYDDH')
  
  !           COMP. OF PHYS. FIELDS AND SURFACE FLUXES
  
      IF(LMPHYS.OR.LEPHYS)&
       &CALL CPPHDDH (NPROMA,NPROMVC,IST,IEND,NFLEVG,IVDHGO,IVDHJ,.TRUE.,&
       &LVERCOR,ZVCRSSA0H,&
       &PGNORDL, PGNORDM, ZUZGEO, ZVMGEO,&
       &PGEMU, PGSQM2, PGELAM,&
       &ZGP(1,MFSNNU0),ZGP(1,MTSLNU0),ZGP(1,MTRENU0),&
       &ZGP(1,MQLINU0),ZGP(1,MWRENU0),PTT0,ZGP(1,MVFITM),&
       &ZDIFCQ, ZDIFCS, ZDIFTQ, ZDIFTS, ZFCQNG,&
       &ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN, ZFRSO, ZFRTH,&
       &ZFHPCL, ZFHPCN, ZFHPSL, ZFHPSN,&
       &ZSTRCU, ZSTRCV, ZSTRDU, ZSTRDV, ZSTRTU, ZSTRTV,&
       &ZCT,&
       &ZFCHSP, ZFCLL, ZFCLN, ZFCS, ZFEVL, ZFEVN, ZFLWSP,&
       &ZFONTE, ZRUISP, ZRUISS,&
       &ZENTRA, ZENTRV,&
       &ZDIFTQL,ZDIFTQI,ZDIFCQL,ZDIFCQI,ZFCQLNG,ZFCQING,&
       &ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN,&
       &ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,&
       &ZDHCV,ZDHCS,&
       &'CPPHDDH')
    ENDIF
  
  !        STORE/ACCUM. IN HORIZONTAL MEAN ARRAYS
  
    IF (LHDREP) THEN
      IPROC=KPROC-NDGSA+1
    ELSE
      IPROC=IGPTSK
    ENDIF
    LLDYN=.TRUE.
    CALL CPCUDDH (NPROMA,IST,IEND,IPROC,IDDHI,ZDHSF,ZDHCV,ZDHCS,LLDYN,LLPHY)
  
  ENDIF

ENDIF

IF(LDFULLIMP.AND.CDCONF == 'T')THEN

! Save 9 buffers containing t

  CALL GPINISLB9(IST,IEND,LLADNMI,LLNHSITER &
   &,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9 ,ZAT9 &
   &,ZSPT9 &
   &,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9 ,ZAT9 &
   &,ZSPT9 &
   &,PB2(1,MSLB2U9,IB2) ,PB2(1,MSLB2V9,IB2) ,PB2(1,MSLB2T9,IB2)&
   &,PB2(1,MSLB2Q9,IB2) ,PB2(1,MSLB2O39,IB2),PB2(1,MSLB2L9,IB2)&
   &,PB2(1,MSLB2I9,IB2) ,PB2(1,MSLB2A9,IB2) ,PB2(1,MSLB2SP9,IB2)&
   &)

ELSE

! Save 0 buffers containing t

  CALL GPINISLB9(IST,IEND,LLADNMI,LLNHSITER &
   &,PUT0   ,PVT0    ,PTT0   ,PQT0  ,PO3T0 ,PLT0  ,PIT0 ,PAT0 &
   &,ZSPT0 &
   &,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9 ,ZAT9 &
   &,ZSPT9 &
   &,PB2(1,MSLB2U9,IB2) ,PB2(1,MSLB2V9,IB2) ,PB2(1,MSLB2T9,IB2)&
   &,PB2(1,MSLB2Q9,IB2) ,PB2(1,MSLB2O39,IB2),PB2(1,MSLB2L9,IB2)&
   &,PB2(1,MSLB2I9,IB2) ,PB2(1,MSLB2A9,IB2) ,PB2(1,MSLB2SP9,IB2)&
   &)

ENDIF

!     ------------------------------------------------------------------

!*       9.    Interface to global arrays.
!              ---------------------------


!*    9.1   Extension over the poles

IF(LSLAG.AND..NOT.LMESSP) THEN

  IF (LCUD) THEN
    IBFLB = NFLDSLB1 - NBFLDA
  ELSE
    IBFLB = NFLDSLB1
  ENDIF
  IF (NCONF == 131.OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601) THEN
!         * The following is for the case in which the nonlinear model
!           is being run inside a test of the adjoint or tangent-linear
!           code (or in the "inner loop" trajectory in 4D-Var):
    IBFLB = IBFLB/2      
  ENDIF
  IFLDSLB1=IBFLB

  CALL EXTMERB(KGL1,KGL2,NPROMA,IBFLB,NDGSA,NDGEN,NSTABUF,&
   &NLOEN,PB1(1,MSLBUF1,IB1))

  IF (LCUD) THEN
    CALL LACUDL(NPROMA,KGL1,KGL2,NBFLDA,NSTABUF(KGL1)&
     &,NLOEN(KGL1),NDLSUR,RCUDWL &
     &,PB1(1,MSLBUF1,IB1),PB1(1,MSLB1DER,IB1))
    CALL EXTMERB(KGL1,KGL2,NPROMA,NBFLDA &
     &,NDGSA,NDGEN,NSTABUF, NLOEN &
     &,PB1(1,MSLB1DER,IB1))
  ENDIF

  IF(NDGSUR > 0) THEN

    DO JGL=KGL1,KGL2

      CALL INIPEX(JGL,NDGL,NDGSUR,IX,IY)

      IF(IX /= -999)THEN
        IPCTY=NLATPBF(IY)
        IUSEY=NSLBCT(5,IPCTY)
        IB1Y=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,&
         &NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
        CALL EXTPOLB(IX,IY,NPROMA,NFLDSLB1,NSTABUF,NLOEN(IX),&
         &PB1(1,MSLBUF1,IB1),PB1(1,MSLBUF1,IB1Y),RPARSL1)

        CALL EXTMERB(IY,IY,NPROMA,NFLDSLB1,NDGSA,NDGEN,&
         &NSTABUF,NLOEN,PB1(1,MSLBUF1,IB1Y))
      ENDIF

    ENDDO

  ENDIF

ENDIF

!*    9.2   SURFACE FIELDS TIMESTEPPING

! NO TIME-STEPPING FOR SURFACE FIELDS IF ADIABATIC CALL OR NNMI ITERATION OR
! NHS ITERATION.

IF (.NOT.LLADNMI .AND. .NOT.LLNHSITER &
 &.AND. CDCONF /= 'M' .AND. CDCONF /= 'X'.AND. LLDIAB) THEN
  CALL GPTFP(IST,IEND,ZGP(1,MGP9),ZGP(1,MGP0),ZGP1)
ENDIF

IF ((LTRAJPS).AND.(NSTEP == (NSTOP-1))&
 &.AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN
  ISTEP=NSTEP+1
  CALL WRPHTRSF(ISTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,&
   &ZQS,ZGP(1,MTRENU9),ZGP(1,MFSNNU9))
ENDIF


!*       9.3   MAP FACTOR

IF (.NOT.LAGPHY .AND. .NOT.LLADNMI) THEN
  IFLAG=1
  CALL GPMPFC(LLNHSITER,IST,IEND,IFLAG,PGM,&
   &PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPD0L,PSPD0M,PSVD0L,PSVD0M,&
   &ZUT9,ZVT9,ZDIVT9,ZTT9L,ZTT9M,ZSPD9L,ZSPD9M,ZSVD9L,ZSVD9M,&
   &PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M,&
   &PIT0L,PIT0M,PSVT0L,PSVT0M,&
   &ZVORT9,ZUT9L,ZVT9L)
ENDIF

IF (.NOT.LLADNMI.AND..NOT.LLNHSITER.AND.(LLDIAB.OR.&
     &(LSIMPH.AND. .NOT.LTRAJPS))) THEN
  DO JLEV=0,NFLEVG
    DO JROF=IST,IEND
      ZSTRCU (JROF,JLEV)=ZSTRCU (JROF,JLEV)/PGM(JROF)
      ZSTRCV (JROF,JLEV)=ZSTRCV (JROF,JLEV)/PGM(JROF)
      ZSTRDU (JROF,JLEV)=ZSTRDU (JROF,JLEV)/PGM(JROF)
      ZSTRDV (JROF,JLEV)=ZSTRDV (JROF,JLEV)/PGM(JROF)
      ZSTRTU (JROF,JLEV)=ZSTRTU (JROF,JLEV)/PGM(JROF)
      ZSTRTV (JROF,JLEV)=ZSTRTV (JROF,JLEV)/PGM(JROF)
      ZSTRMU (JROF,JLEV)=ZSTRMU (JROF,JLEV)/PGM(JROF)
      ZSTRMV (JROF,JLEV)=ZSTRMV (JROF,JLEV)/PGM(JROF)
    ENDDO
  ENDDO
  DO JROF=IST,IEND
    ZUCLS (JROF)=ZUCLS (JROF)/PGM(JROF)
    ZVCLS (JROF)=ZVCLS (JROF)/PGM(JROF)
    ZUGST (JROF)=ZUGST (JROF)/PGM(JROF)
    ZVGST (JROF)=ZVGST (JROF)/PGM(JROF)
  ENDDO
ENDIF


IF(.NOT.LDFULLIMP .OR. CDCONF .NE. 'T')THEN
!*    9.5   CUMUL OF FLUX DIAGNOSTICS

IF(LCUMFU.AND..NOT.LLNHSITER.AND..NOT.LINITER.AND.CDCONF /= 'X'.AND.&
 &.NOT.LAGPHY)THEN
  CALL CPCFU(IST,IEND,ISTC,IENDC,IPCT,KSTGLO,LLFSTEP,&
   &ZDIFCQ, ZDIFCS, ZDIFTQ, ZDIFTS,&
   &ZFCCQL, ZFCCQN, ZFCSQL, ZFCSQN,&
   &ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,&
   &ZFRMH,ZFRSO, ZFRSOC, ZFRTH, ZFRTHC,ZFDIS(1,NFLEVG),&
   &ZSTRCU, ZSTRCV, ZSTRDU, ZSTRDV, ZSTRTU, ZSTRTV,&
   &ZDELP0(1,1),ZNEB,ZQICE,ZQLI,ZPRE0(1,NFLEVG),ZGP(1,MFSNNU0),&
   &PSVT0,PQT0,ZGP(1,MWRENU0),ZFEVL,ZFEVN,&
   &ZCLCT,ZCLCH,ZCLCM,ZCLCL,ZCLCC,&
   &ZFCLL,ZFCLN,ZFCS,ZFONTE,ZFCHSP,ZFLWSP,ZRUISS,&
   &ZRUISP,ZFEVV,ZFTR,ZRUISL,ZFGEL,ZFGELS,&
   &ZCAPE,ZMOCON,&
   &ZFRSODS,ZFRSOPS,ZFRSOPT,ZFRSOLU,ZFRTHDS)
ENDIF

!*    9.5.1 CUMUL OF COUPLED FIELDS

IF (LMOVPH.AND.CDCONF /= 'X'.AND..NOT.LLNHSITER) THEN
  CALL WMCUM(NPROMA,KGL1,KGL2,IST,IEND,NSTABUF(KGL1),ZFRTH(1,1,1),KSTGLO)
ENDIF

IF(NFRCO /= 0.AND.CDCONF /= 'X'.AND..NOT.LAGPHY.AND..NOT.LLNHSITER) THEN
  IF (L2PHYS)THEN
    IF(NPROMB /= NPROMA)THEN
      WRITE(NULOUT,'('' ERROR : NPROMB /= NPROMA '')')
      CALL ABOR1('CPG: ABOR1 CALLED')
    ENDIF

! THE FLUXES CALCULATED OVER EXTENDED OCEAN ARE CUMULATED FOR THE COUPLER

    ILEVCO=0
    IF(.NOT.LMESSP) THEN
      CALL CUMCOSM (ILEVCO,NPROMA,KGL1,KGL2,NTSSG,&
       &Z2STRDU,Z2STRTU,&
       &Z2STRDV,Z2STRTV,&
       &Z2FRTH,Z2FRSO,&
       &Z2FCLL,Z2FCLN,Z2FCS,&
       &Z2FEVL,Z2FEVN,&
       &Z2FPLCL,Z2FPLCN,&
       &Z2FPLSL,Z2FPLSN,&
       &Z2RUISS,Z2RUISP,Z2FRTHDS,&
       &ZGP(1,MQLINU0),Z2TCLS,ZGP(1,MFSNNU0),ZGP(1,MTRENU0))
    ELSE
      CALL CUMCODM (ILEVCO,IST,IEND,KSTGLO,NTSSG,&
       &Z2STRDU,Z2STRTU,&
       &Z2STRDV,Z2STRTV,&
       &Z2FRTH,Z2FRSO,&
       &Z2FCLL,Z2FCLN,Z2FCS,&
       &Z2FEVL,Z2FEVN,&
       &Z2FPLCL,Z2FPLCN,&
       &Z2FPLSL,Z2FPLSN,&
       &Z2RUISS,Z2RUISP,Z2FRTHDS,&
       &ZGP(1,MQLINU0),Z2TCLS,ZGP(1,MFSNNU0),ZGP(1,MTRENU0))
    ENDIF
  ELSE
    ILEVCO=NFLEVG
    IF(.NOT.LMESSP) THEN
      CALL CUMCOSM (ILEVCO,NPROMA,KGL1,KGL2,NTSSG,&
       &ZSTRDU(1,NFLEVG),ZSTRTU(1,NFLEVG),&
       &ZSTRDV(1,NFLEVG),ZSTRTV(1,NFLEVG),&
       &ZFRTH,ZFRSO,&
       &ZFCLL,ZFCLN,ZFCS,&
       &ZFEVL,ZFEVN,&
       &ZFPLCL(1,NFLEVG),ZFPLCN(1,NFLEVG),&
       &ZFPLSL(1,NFLEVG),ZFPLSN(1,NFLEVG),&
       &ZRUISS,ZRUISP,ZFRTHDS,&
       &ZGP(1,MQLINU0),ZTCLS,ZGP(1,MFSNNU0),ZGP(1,MTRENU0))
    ELSE
      CALL CUMCODM (ILEVCO,IST,IEND,KSTGLO,NTSSG,&
       &ZSTRDU(1,NFLEVG),ZSTRTU(1,NFLEVG),&
       &ZSTRDV(1,NFLEVG),ZSTRTV(1,NFLEVG),&
       &ZFRTH,ZFRSO,&
       &ZFCLL,ZFCLN,ZFCS,&
       &ZFEVL,ZFEVN,&
       &ZFPLCL(1,NFLEVG),ZFPLCN(1,NFLEVG),&
       &ZFPLSL(1,NFLEVG),ZFPLSN(1,NFLEVG),&
       &ZRUISS,ZRUISP,ZFRTHDS,&
       &ZGP(1,MQLINU0),ZTCLS,ZGP(1,MFSNNU0),ZGP(1,MTRENU0))
    ENDIF
  ENDIF
ENDIF

!*    9.5.2 INTERFACE FOR INSTANTANEOUS FLUXES

IF (LXFU.AND.LLDIAB .AND. .NOT.LINITER.AND..NOT.LLNHSITER) THEN
  CALL CPXFU(IST,IEND,ISTC,IENDC,IPCT,KSTGLO,LLRESET,&
   &ZDIFCQ, ZDIFCS, ZDIFTQ, ZDIFTS,&
   &ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,&
   &ZFRSO , ZFRTH , ZCLCT,&
   &ZSTRCU, ZSTRCV, ZSTRDU, ZSTRDV, ZSTRTU, ZSTRTV,&
   &ZNEB  , ZGP(1,MTRENU0), ZGP(1,MTSLNU0),ZGP(1,MWRENU0),&
   &ZGP(1,MQLINU0), ZGP(1,MFSNNU0),&
   &ZUCLS , ZVCLS , ZTCLS , ZQCLS , ZRHCLS,&
   &ZCLCH,  ZCLCM,  ZCLCL,  ZCLCC,&
   &ZPHIF0(1,NFLEVG), PUT0(1,NFLEVG), PVT0(1,NFLEVG),&
   &PTT0(1,NFLEVG), PQT0(1,NFLEVG),&
   &ZFONTE,ZFCHSP,ZFLWSP,ZFEVL,ZRUISP,ZRUISS,&
   &ZCAPE,  ZMOCON, ZCLPH,  ZUGST,  ZVGST,& 
   &ZFEVV,ZFTR,ZRUISL,&
   &PGM)
ENDIF

!*       9.7   TIME FILTER (PART 1)

! switch off time filter at T if NHS iteration is on

IF (.NOT.LLNHSITER) THEN

  CALL GPTF1(LDFULLIMP,IST,IEND,LLLSTEP,&
   &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,&
   &PSPT0M,PLT0,PIT0,PAT0,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,&
   &ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,&
   &ZZSPT9L,&
   &ZZSPT9M,ZLT9,ZIT9,ZAT9,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M,&
   &PVORT0,PUT0L,PVT0L,ZVORT9,ZUT9L,ZVT9L)
! end not llnhsiter
ENDIF

ENDIF

!*       9.8   WRITE TO WORK FILES

IF(.NOT.LLLSTEP.AND..NOT.LLNHSITER.OR.(LDFULLIMP.AND.CDCONF.NE.'T')) THEN
  CALL SC2WRT9(LDFULLIMP,ISTC,IENDC,KSTGLO,IPCT&
   &,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZZSPT9 &
   &,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M &
   &,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M &
   &,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZSVDNLT9,ZSPDNLT9,ZYNLT9 &
   &,ZVORT9,ZUT9L,ZVT9L,ZDATT99,ZDACT99)
ENDIF


IF(.NOT.LDFULLIMP.OR.CDCONF.NE.'T')THEN
IF ((LLDIAB.OR.LSPHLC.OR.LSIMPH).AND..NOT.LLADNMI.AND..NOT.LLNHSITER) THEN
  IF (CDCONF /= 'M'.AND.CDCONF /= 'X') THEN
    CALL SC2WRG(GPPBUF,IPCT,KSTGLO,ISTC,IENDC,ZGP)
  ENDIF
ENDIF
ELSE
IF (LLDIAB.OR.LSPHLC.OR.LSIMPH.AND..NOT.LLNHSITER) THEN
  CALL SC2WRG(GPPBUF,IPCT,KSTGLO,ISTC,IENDC,ZGP)
ENDIF
ENDIF

IF (ALLOCATED(ZGP)) THEN
  DEALLOCATE(ZGP)
  IF (LALLOPR) WRITE(NULOUT,9991) 'ZGP      '
ENDIF

IF (LLSLPHY) THEN
  IF ( ALLOCATED(ZPBUP9) ) DEALLOCATE(ZPBUP9)
  IF ( ALLOCATED(ZPBVP9) ) DEALLOCATE(ZPBVP9)
  IF ( ALLOCATED(ZPBTP9) ) DEALLOCATE(ZPBTP9)
  IF ( ALLOCATED(ZPBQP9) ) DEALLOCATE(ZPBQP9)
  IF ( ALLOCATED(ZPBLP9) ) DEALLOCATE(ZPBLP9)
  IF ( ALLOCATED(ZPBIP9) ) DEALLOCATE(ZPBIP9)
  IF ( ALLOCATED(ZPBAP9) ) DEALLOCATE(ZPBAP9)
  IF ( ALLOCATED(ZPBO3P9) ) DEALLOCATE(ZPBO3P9)
ENDIF

!*  Save the intermediate "strangers" for the corrective NHS
!   iteration, if needed (arrays will be read in section 3.1)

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

! * transforms grid-point into Fourier transmission coefficients
!   for simplified physics.

IF (LDWRTCFOU0.AND..NOT.LLNHSITER) THEN
  CALL CPPFTTCDIR(KGL3,KGL4,KOFF &
   &,PBASCOTC,PBASSITC &
   &,PRAB3C,PRAB4C,PRAB6C,PRAB3N,PRAB4N,PRAB6N &
   &,PRAT1C,PRAT2C,PRAT3C,PRAT4C,PRAT5C &
   &,PRAT1N,PRAT2N,PRAT3N,PRAT4N,PRAT5N &
   &,PCOR,PAC &
   &,PFORAB3C,PFORAB4C,PFORAB6C,PFORAB3N,PFORAB4N,PFORAB6N &
   &,PFORAT1C,PFORAT2C,PFORAT3C,PFORAT4C,PFORAT5C &
   &,PFORAT1N,PFORAT2N,PFORAT3N,PFORAT4N,PFORAT5N &
   &,PFOCOR,PFOAC)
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

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG
