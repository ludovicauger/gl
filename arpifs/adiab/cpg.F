      SUBROUTINE CPG(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KNUMBE,KWORK,PWORK,
     & KPROC,
     & PB1,PB2,PRCORI,PGEMU,PGSQM2,PGELAM,PGESLO,PGECLO,PGM,PRATATH,
     & PRATATX,PGOMVRL,PGOMVRM,PGNORDL,PGNORDM,POROG,POROGL,
     & POROGM,POROGLL,POROGMM,POROGLM,
     & PVORT0,PDIVT0,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PSPD0,PSVD0,
     & PSVT0,PSPT0,
     & PUT0L,PVT0L,PTT0L,PQT0L,PO3T0L,PLT0L,PIT0L,PSPD0L,PSVD0L,PSVT0L,
     & PSPT0L,
     & PTT0M,PQT0M,PO3T0M,PLT0M,PIT0M,PSPD0M,PSVD0M,PSVT0M,PSPT0M,PAT0,
     & PEVT0,
     & PRAB3C,PRAB4C,PRAB6C,PRAB3N,PRAB4N,PRAB6N,
     & PRAT1C,PRAT2C,PRAT3C,PRAT4C,PRAT5C,
     & PRAT1N,PRAT2N,PRAT3N,PRAT4N,PRAT5N,
     & PCOR,PAC )


      USE YOMDIM   , ONLY : NDGL     ,NDGSUR   ,NDGSA    ,NDGEN    ,
     &            NDLSUR   ,NFLEVG   ,NFPASS   ,NPROMA   ,NG2D9    ,
     &            NG3D9    ,NPROMB   ,NPROMM   ,NPROMNH  ,LVOR     ,
     &            LGPL     ,LGPI     ,LGPA     ,LSPL     ,LSPI     ,LSPA
      USE YOMCT0   , ONLY : NSTART   ,NSTOP    ,NFRCO    ,LMLTSK   ,
     &            LIOGPP   ,LSLAG    ,LTWOTL   ,LSPRT    ,
     &            LNHDYN   ,LCUD     ,LMESSP   ,LALLOPR  ,LRUBC
      USE YOMCT2   , ONLY : NSTOP2
      USE YOMCT3   , ONLY : NSTEP
      USE YOMCST   , ONLY : RG       ,RD       ,RV
      USE YOMDYN   , ONLY : SITLAH   ,SITLAF   ,SIDPHI   ,RCUDWL   ,
     &            NLOSP    ,TSTEP    ,TDT      ,LFREIN   ,LADVAMV
      USE YOMVX    , ONLY : VMAX     ,VMOXM
      USE YOMGEM   , ONLY : NLOEN    ,VBH      ,VAH      ,VC       ,
     &            VDELB    ,NSTTYP   ,RSTRET
      USE YOMZDI   , ONLY : NFRZFI   ,NFRZDY   ,NFRZGI   ,LZDIFI   ,
     &            LZDIDY   ,LZDIGI   ,LZDIFF
      USE YOMNMIA  , ONLY : RTACUMT  ,LINITER  ,LACUMTND
      USE YOMLUN   , ONLY : NULOUT
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NDIST    ,NDIEND   ,
     &            NCIST    ,NCIEND   ,NBFPSL1  ,NBFPSL2  ,NLATPBF  ,
     &            NLOCKSL1 ,NLOCKSL2 ,NSLB1    ,NSLB2    ,NFLDSLB1 ,
     &            NFLDSLB2 ,NSLB1EV  ,NSLB2EV  ,NBFLDA
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMPPC   , ONLY : LMOVPH
      USE YOMRIP   , ONLY : RIP0
      USE YOERIP   , ONLY : RIP0M
      USE YOMRIP15 , ONLY : RIP0M15
      USE YOMNUD   , ONLY : NFNUDG   ,LNUDG
      USE YOMSNU   , ONLY : XPNUDG
      USE YOMIOP   , ONLY : NG3D95   ,NG2D95   ,NG2DS5
      USE YOMIOPNH , ONLY : NG3NH95
      USE YOMMASS  , ONLY : XMSPT0   ,LMASCOR
      USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS   ,L2PHYS   ,LOZONE   ,
     &            LRAYFM   ,LRAYFM15 ,LSOLV
      USE YOMPHY2  , ONLY : TSPHY
      USE YOMPHY3  , ONLY : RII0
      USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LIOTRPS  ,LRAYSP
      USE YOEPHY   , ONLY : LEPHYS   ,LEZERO   ,LAGPHY   ,LEO3CH
      USE YOPHLC   , ONLY : NVDFLC   ,LSPHLC
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NCSS     ,NVCLIV   ,
     &            NVCLIN   ,NVCLIA   ,NVCLIG   ,NVCLIS   ,NTOZ1D   ,
     &            NTOZ2D   ,NTOZ3D   ,NTSSG
      USE YOMLDDH  , ONLY : LSDDH    ,LHDREP
      USE YOMMDDH  , ONLY : NDHCSSU  ,NDHCVSUN
      USE YOMCFU   , ONLY : LCUMFU
      USE YOMXFU   , ONLY : LXFU     ,LRESET
      USE PTRGP0   , ONLY : MGP0     ,MTSLNU0  ,MQLINU0  ,MFSNNU0  ,
     &            MTRENU0  ,MWRENU0
      USE PTRGP9   , ONLY : MGP9     ,MTSLNU9  ,MQLINU9  ,MFSNNU9  ,
     &            MTRENU9  ,MWRENU9
      USE PTRGP1   , ONLY : MTSLNU1  ,MQLINU1  ,MFSNNU1  ,MTRENU1  ,
     &            MWRENU1
      USE PTRGPD   , ONLY : MVFZ0F   ,MVFZ0RLF ,MVFALBF  ,MVFALBSF ,
     &            MVFCONT  ,MVFEMISF ,MVFGETRL ,MVFITM   ,MVFSST   ,
     &            MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVVIVEG  ,MVVRSMIN ,
     &            MVVARG   ,MVVSAB   ,MVVD2    ,MVVLAI   ,MVVHV    ,
     &            MVVZ0H   ,MVPTPC   ,MVPWPC   ,MVNNEBH  ,MVAESEA  ,
     &            MVAELAN  ,MVAEURB  ,MVAEDES  ,MVGICFR  ,MVGSOUP  ,
     &            MVGIRUP  ,MVGCHSS  ,MVGEVAP  ,MVGTAUX  ,MVGTAUY  ,
     &            MVUST    ,MVUSM    ,MVURM    ,MVUSD    ,MVREMTD  ,
     &            MVREMTU  ,MVRTRSW
      USE PTRSLB1  , ONLY : RPARSL1  ,MSLBUF1  ,MSLB1U9  ,MSLB1V9  ,
     &            MSLB1T9  ,MSLB1Q9  ,MSLB1O39 ,MSLB1L9  ,MSLB1I9  ,
     &            MSLB1A9  ,MSLB1SV9 ,MSLB1PD9 ,MSLB1VD9 ,MSLB1Y9  ,
     &            MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1UR9 ,MSLB1VR9 ,
     &            MSLB1U0  ,MSLB1V0  ,
     &            MSLB1T0  ,MSLB1Q0  ,MSLB1PD0 ,MSLB1VD0 ,MSLB1C9  ,
     &            MSLB1SP9 ,MSLB1SP0 ,MSLB1C0  ,MSLB1UZ9 ,MSLB1VZ9 ,
     &            MSLB1TZ9 ,MSLB1QZ9 ,MSLB1O3Z9,MSLB1LZ9 ,MSLB1IZ9 ,
     &            MSLB1AZ9 ,MSLB1SVZ9,MSLB1DER
      USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,
     &            MSLB2O31 ,MSLB2L1  ,MSLB2I1  ,MSLB2A1  ,MSLB2PD1 ,
     &            MSLB2VD1 ,MSLB2Y1  ,MSLB2SV1 ,MSLB2SP1 ,MSLB2U0  ,
     &            MSLB2V0  ,MSLB2T0  ,MSLB2SP0 ,MSLB2U9  ,MSLB2V9  ,
     &            MSLB2T9  ,MSLB2Q9  ,MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,
     &            MSLB2A9  ,MSLB2SP9 ,MSLB2USI ,MSLB2VSI ,MSLB2TSI ,
     &            MSLB2PDSI,MSLB2VDSI,MSLB2SPSI,MSLB2VVEL,MSLB2URL ,
     &            MSLB2VRL ,MSLB2WRL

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
!        KGL1,KGL2 : first and last latitude of computations
!        KNUMB     : number of elements of arrays for which computations
!                    are performed (used in message passing version)
!        KSTGLO    : global offset (used in message passing version)
!        KPROC     : packet number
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
!      Modified 97-02    by J.M. Piriou: soil inertia to diagnostics.
!      Modified 96-06-01 by Th. Lagarde : double physics for land/sea (update)
!      Modified 96-07-03 by M. Deque :  nudging for surface variables
!      Modified 97-03-10 by JPh. Piedelievre : call to CPCFU 
!      Modified 97-05-10 by M. Deque : frozen FMR            
!      Modified 96-11    by M. Janiskova: transmission coef. for simpl.
!                                         radiation scheme
!      Modified 97-07-11 by P. Le Moigne :
!        - Dimensioning of OROGLL, OROGLM and OROGMM to NPROMNH
!      Modified 97-08    by J.M. Piriou: APLPAR's arguments lock.
!      Modified 98-01-05 by E. Holm: Ozone in Eulerian model (for assimilation)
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
!      Modified 98-09-01 by P. Le Moigne : LAM case, land sea mask value
!                           in the extension zone (op only).
!      Modified 98-10-21 by Z. Bencetic Klaic: control on NTOZ1D
!      Modified 99-01-04 by P. Le Moigne : LAM case, land sea mask value
!                           in the extension zone (op only).
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     Control of parameterisations Meteo-France
!     ------------------------------------------
!     ECMWF physics switches
!     ----------------------
!     Surface fields and geographical constants
!     Diagnostics DDH
!     ---------------
!     ACCUMULATED AND INSTANTANEOUS FLUX
!     ----------------------------------

      REAL PWORK(KWORK)
      REAL PB1  (NPROMA,NFLDSLB1,NSLB1)
      REAL PB2  (NPROMA,NFLDSLB2,NSLB2)
      REAL PRCORI (NPROMA )
      REAL PGEMU  (NPROMA )
      REAL PGSQM2 (NPROMA )
      REAL PGELAM (NPROMA )
      REAL PGESLO (NPROMA )
      REAL PGECLO (NPROMA )
      REAL PGM    (NPROMA )
      REAL PRATATH(NPROMA )
      REAL PRATATX(NPROMA)
      REAL PGOMVRL(NPROMA )
      REAL PGOMVRM(NPROMA )
      REAL PGNORDL(NPROMA )
      REAL PGNORDM(NPROMA )
      REAL POROG  (NPROMA )
      REAL POROGL (NPROMA )
      REAL POROGM (NPROMA )
      REAL POROGLL(NPROMNH )
      REAL POROGMM(NPROMNH )
      REAL POROGLM(NPROMNH )
      REAL PVORT0(NPROMA,NFLEVG)
      REAL PDIVT0(NPROMA,NFLEVG)
      REAL PUT0  (NPROMA,NFLEVG)
      REAL PVT0  (NPROMA,NFLEVG)
      REAL PTT0  (NPROMA,NFLEVG)
      REAL PQT0  (NPROMA,NFLEVG)
      REAL PO3T0 (NPROMA,NFLEVG)
      REAL PLT0  (NPROMA,NFLEVG)
      REAL PIT0  (NPROMA,NFLEVG)
      REAL PSPD0 (NPROMA,NFLEVG)
      REAL PSVD0 (NPROMA,NFLEVG)
      REAL PSVT0 (NPROMA,NFLEVG,NFPASS)
      REAL PSPT0 (NPROMA)
      REAL PUT0L (NPROMA,NFLEVG)
      REAL PVT0L (NPROMA,NFLEVG)
      REAL PTT0L (NPROMA,NFLEVG)
      REAL PQT0L (NPROMA,NFLEVG)
      REAL PO3T0L(NPROMA,NFLEVG)
      REAL PLT0L (NPROMA,NFLEVG)
      REAL PIT0L (NPROMA,NFLEVG)
      REAL PSPD0L(NPROMA,NFLEVG)
      REAL PSVD0L(NPROMA,NFLEVG)
      REAL PSVT0L(NPROMA,NFLEVG,NFPASS)
      REAL PSPT0L(NPROMA)
      REAL PTT0M (NPROMA,NFLEVG)
      REAL PQT0M (NPROMA,NFLEVG)
      REAL PO3T0M(NPROMA,NFLEVG)
      REAL PLT0M (NPROMA,NFLEVG)
      REAL PIT0M (NPROMA,NFLEVG)
      REAL PSPD0M(NPROMA,NFLEVG)
      REAL PSVD0M(NPROMA,NFLEVG)
      REAL PSVT0M(NPROMA,NFLEVG,NFPASS)
      REAL PSPT0M(NPROMA)
      REAL PAT0  (NPROMA,NFLEVG)
      REAL PEVT0(NPROMA)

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

!     Pointer blocks.
!     ---------------


!     Local arrays.
!     -------------

!     time 0.

      REAL ZRT0  (NPROMA,NFLEVG)
      REAL ZRT0L (NPROMA,NFLEVG),ZRT0M (NPROMA,NFLEVG)

      REAL ZSPT0 (NPROMA),ZSPT0L(NPROMA),ZSPT0M(NPROMA)
      REAL ZSPT9 (NPROMA),ZSPT9L(NPROMA),ZSPT9M(NPROMA)

!     tendencies

      REAL ZTENDH (NPROMM,NFLEVG), ZTENDQ(NPROMM,NFLEVG)
      REAL ZTENDU (NPROMM,NFLEVG), ZTENDV(NPROMM,NFLEVG)
      REAL ZTENDQI(NPROMM,NFLEVG), ZTENDQL(NPROMM,NFLEVG)

      REAL ZTENDT (NPROMM,NFLEVG), ZTNDPS(NPROMM)
      REAL ZTDTS (NPROMM),ZTDTP (NPROMM,NCSS),ZTDWS (NPROMM)
      REAL ZTDWP (NPROMM),ZTDWL (NPROMM),ZTDSNS(NPROMM)
      REAL ZTDWPI(NPROMM)
      REAL ZTDALBNS(NPROMA), ZTDRHONS(NPROMA)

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
      REAL ZZSPT9   (NPROMA)
      REAL ZTT9L   (NPROMA,NFLEVG)
      REAL ZTT9M   (NPROMA,NFLEVG)
      REAL ZZSPT9L  (NPROMA)
      REAL ZZSPT9M  (NPROMA)
      REAL ZSPD9   (NPROMNH,NFLEVG)
      REAL ZSVD9   (NPROMNH,NFLEVG)
      REAL ZSPD9L  (NPROMNH,NFLEVG)
      REAL ZSVD9L  (NPROMNH,NFLEVG)
      REAL ZSPD9M  (NPROMNH,NFLEVG)
      REAL ZSVD9M  (NPROMNH,NFLEVG)
      REAL ZEDOTT9 (NPROMA,NFLEVG)
      REAL ZUNLT9  (NPROMA,NFLEVG)
      REAL ZVNLT9  (NPROMA,NFLEVG)
      REAL ZTNLT9  (NPROMA,NFLEVG)
      REAL ZSPNLT9 (NPROMA,NFLEVG)
      REAL ZSVDNLT9(NPROMNH,NFLEVG)
      REAL ZSPDNLT9(NPROMNH,NFLEVG)
      REAL ZYNLT9  (NPROMNH,NFLEVG)
      REAL ZVORT9(NPROMA,NFLEVG)
      REAL ZUT9L(NPROMA,NFLEVG)
      REAL ZVT9L(NPROMA,NFLEVG)

!     === COMPUTED BY GPPRE ===
! ZPRE0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE0F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

      REAL ZPRE0(NPROMA,0:NFLEVG),ZPRE0F(NPROMA,NFLEVG)

! ZPRE9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL PRESSURE
! ZPRE9F : (NPROMA,  NFLEVG)     ; FULL LEVEL PRESSURE

      REAL ZPRE9(NPROMA,0:NFLEVG),ZPRE9F(NPROMA,NFLEVG)

!     ==== COMPUTED BY GPXYB ===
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

      REAL ZD3Y  (NPROMNH,  NFLEVG) ,ZWW0  (NPROMNH,  NFLEVG)
      REAL ZRRED0(NPROMNH,  NFLEVG) ,ZRTR0 (NPROMNH,  NFLEVG)
      REAL ZRRED9(NPROMNH,  NFLEVG)
      REAL ZGPHL (NPROMNH,0:NFLEVG) ,ZGPHM (NPROMNH,0:NFLEVG)
      REAL ZGRAWL(NPROMNH,0:NFLEVG) ,ZGRAWM(NPROMNH,0:NFLEVG)
      REAL ZLHU0 (NPROMNH,0:NFLEVG) ,ZLHV0 (NPROMNH,0:NFLEVG)
      REAL ZLHU9 (NPROMNH,0:NFLEVG) ,ZLHV9 (NPROMNH,0:NFLEVG)

!     ==== COMPUTED BY GPRCP2 ===
! ZR0    : (NPROMA,NFLEVG)       ; R
! ZCP0   : (NPROMA,NFLEVG)       ; CP
! ZKAP0  : (NPROMA,NFLEVG)       ; R/CP

      REAL ZR0(NPROMA,NFLEVG),ZCP0(NPROMA,NFLEVG),ZKAP0(NPROMA,NFLEVG)

! ZR9    : (NPROMA,NFLEVG)       ; R
! ZCP9   : (NPROMA,NFLEVG)       ; CP
! ZKAP9  : (NPROMA,NFLEVG)       ; R/CP

      REAL ZR9(NPROMM,NFLEVG),ZCP9(NPROMM,NFLEVG),ZKAP9(NPROMM,NFLEVG)

!     ==== COMPUTED BY GPGEO ===
! ZPHI0  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF0 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

!     ==== COMPUTED BY GPGRP ===

! ZSGRTL  :  (NPROMA,  NFLEVG  ) ; terme de force de pression
! ZSGRTM  :  (NPROMA,  NFLEVG  )

      REAL ZSGRTL(NPROMA,  NFLEVG  ), ZSGRTM(NPROMA,  NFLEVG)

      REAL ZPHI0(NPROMA,0:NFLEVG),ZPHIF0(NPROMA,NFLEVG)

! ZPHI9  : (NPROMA,0:NFLEVG)     ; HALF LEVEL GEOPOTENTIAL
! ZPHIF9 : (NPROMA,  NFLEVG)     ; FULL LEVEL GEOPOTENTIAL

      REAL ZPHI9(NPROMM,0:NFLEVG),ZPHIF9(NPROMM,NFLEVG)

!     ==== COMPUTED BY GPCTY ===
! ZEVEL0 : (NPROMA,0:NFLEVG)     ; ETADOT DP/DETA
! ZVVEL0 : (NPROMA,  NFLEVG)     ; (W/P) VERT. VEL. DIVIDED BY PRESSURE
! ZSDIV0 : (NPROMA,0:NFLEVG)     ; SUM OF DIVERGENCE
! ZSDFI0 : (NPROMA,0:NFLEVG)     : INTEGRALE DIVERGENCE AVEC EFFET DES PLUIES
! ZDIVP0 : (NPROMA,  NFLEVG)     : DIVERGENCE.(V X DELTA P)

      REAL ZEVEL0(NPROMA,0:NFLEVG)
      REAL ZSDIV0(NPROMA,0:NFLEVG)
      REAL ZVVEL0(NPROMA,  NFLEVG)
      REAL ZSDFI0(NPROMA,0:NFLEVG)
      REAL ZDIVP0(NPROMA,  NFLEVG)

!     ==== COMPUTED IN GPPVO ===
! ZTETA0 : (NPROMA,NFLEVG)       ; POTENTIAL TEMPERATURE
! ZPVO0  : (NPROMA,NFLEVG)       ; POTENTIAL VORTICITY

      REAL ZPVO0(NPROMA,NFLEVG), ZTETA0(NPROMA,NFLEVG)

!     ==== COMPUTED BY CPG   ===
! ZMU0   : (NPROMA)         ; SOLAR ANGLE
! ZMU0M  : (NPROMA)         ; SOLAR ANGLE (mean between radiation steps)
! ZMMU0  : (NPROMA)         ; MEAN SOLAR ANGLE (for given day for simpl.
!                             radiation scheme) 
! ZCVGQ : (NPROMA,NFLEVG)      ; CONVERGENCE of humidity
! ZKENE0 : (NPROMA,NFLEVG)      ; Kinetic energy by unit of mass time 0
! ZPRE0L  : (NPROMA)            ; E-O derivative of Ps ,time 0
! ZPRE0M  : (NPROMA)            ; N-S derivative of Ps ,time 0
! ZPRE9L  : (NPROMA)            ; E-O derivative of Ps ,time9
! ZPRE9M  : (NPROMA)            ; N-S derivative of Ps ,time 0

      REAL ZMU0(NPROMA),ZCVGQ(NPROMM,NFLEVG)
      REAL ZMU0M(NPROMA)
      REAL ZKENE0(NPROMA,NFLEVG)
      REAL ZPRE0L(NPROMA),ZPRE0M(NPROMA)
      REAL ZPRE9L(NPROMA),ZPRE9M(NPROMA)
      REAL ZMMU0(NPROMA)


!     TABLEAUX LOCAUX POUR LES PARAMETRISATIONS PHYSIQUES
!     LOCAL ARRAYS FOR PHYSICAL PARAMETERISATIONS
!     ------------------------------------------------------------------
!     ** POUR L IDENTIFICATION DES TABLEAUX, VOIR LES COMMENTAIRES
!     DES ROUTINES LES UTILISANT, EN PARTICULIER APLPAR **
!     ** FOR ARRAYS IDENTIFICATIONS SEE COMMENTS IN ROUTINES
!     USING THEM SPECIALLY IN APLPAR **

!     --- CHAMPS DE CONSTANTES EN ALTITUDE ---
!     --- UPPER AIR CONSTANTS FIELDS ---
      REAL ZKOZO(NPROMA,NFLEVG*NVCLIS+1)
!     --- CHAMPS DE CONSTANTES EN SUFACE ---
!     --- SURFACE CONSTANT FIELDS ---
      REAL ZTSSG(NPROMA,NTSSG)

!     --- FLUXES FROM PARAMETERISATIONS ---
      REAL ZDIFCQ(NPROMM,0:NFLEVG), ZDIFCS(NPROMM,0:NFLEVG)
      REAL ZDIFCQI(NPROMM,0:NFLEVG), ZDIFCQL(NPROMM,0:NFLEVG)
      REAL ZDIFTQ(NPROMM,0:NFLEVG), ZDIFTS(NPROMM,0:NFLEVG)
      REAL ZDIFTQI(NPROMM,0:NFLEVG), ZDIFTQL(NPROMM,0:NFLEVG)
      REAL ZFCCQN(NPROMM,0:NFLEVG), ZFCCQL(NPROMM,0:NFLEVG)
      REAL ZFCSQN(NPROMM,0:NFLEVG), ZFCSQL(NPROMM,0:NFLEVG)
      REAL ZFCQLNG(NPROMM,0:NFLEVG),ZFCQING(NPROMM,0:NFLEVG)
      REAL ZFCQNG(NPROMM,0:NFLEVG), ZFPLCL(NPROMM,0:NFLEVG)
      REAL ZFPLCN(NPROMM,0:NFLEVG), ZFPLSL(NPROMM,0:NFLEVG)
      REAL ZFPLSN(NPROMM,0:NFLEVG), ZFRSO (NPROMM,0:NFLEVG,NTSSG+1)
      REAL ZFRTH (NPROMM,0:NFLEVG,NTSSG+1), ZSTRCU(NPROMM,0:NFLEVG)
      REAL ZSTRCV(NPROMM,0:NFLEVG), ZSTRDU(NPROMM,0:NFLEVG)
      REAL ZSTRDV(NPROMM,0:NFLEVG), ZSTRTU(NPROMM,0:NFLEVG)
      REAL ZSTRTV(NPROMM,0:NFLEVG)
      REAL ZSTRMU(NPROMM,0:NFLEVG)
      REAL ZSTRMV(NPROMM,0:NFLEVG)
      REAL ZFRMH (NPROMM,0:NFLEVG)
      REAL ZFCHOZ(NPROMM,0:NFLEVG)

!     --- FLUXES FROM PARAMETERISATIONS AND TENDENCIES COMP.
      REAL ZFP(NPROMM,0:NFLEVG),ZFEPFP(NPROMM,0:NFLEVG)
      REAL ZFDIS (NPROMM,0:NFLEVG), ZFHP(NPROMM,0:NFLEVG)
      REAL ZFHPSL(NPROMM,0:NFLEVG), ZFHPSN(NPROMM,0:NFLEVG)
      REAL ZFHPCL(NPROMM,0:NFLEVG), ZFHPCN(NPROMM,0:NFLEVG)
      REAL ZFHSCL(NPROMM,0:NFLEVG), ZFHSCN(NPROMM,0:NFLEVG)
      REAL ZFHSSL(NPROMM,0:NFLEVG), ZFHSSN(NPROMM,0:NFLEVG)

!     --- MISCELLANEOUS PARAMETERISATIONS, 2D ARRAYS ---
      REAL ZLSCPE (NPROMM,NFLEVG), ZLH    (NPROMM,NFLEVG)
      REAL ZNEB   (NPROMA,NFLEVG), ZQLI   (NPROMA,NFLEVG)
      REAL ZQICE  (NPROMA,NFLEVG), ZRH    (NPROMA,NFLEVG)
      REAL ZQSAT  (NPROMA,NFLEVG), ZQW    (NPROMM,NFLEVG)
      REAL ZTW    (NPROMM,NFLEVG)
      REAL ZFRSOC(NPROMM,0:1),ZFRTHC(NPROMM,0:1)

!     --- 1D DIAGNOSTIC FIELDS, SURFACE FLUXES
      REAL ZALB  (NPROMM), ZCD   (NPROMM), ZCDN  (NPROMM)
      REAL ZCH   (NPROMM), ZEMIS (NPROMM)
      REAL ZFCHSP(NPROMM,NCSS), ZFCLL (NPROMM,NTSSG+1)
      REAL ZFCLN (NPROMM,NTSSG+1), ZFCS  (NPROMM,NTSSG+1)
      REAL ZFEVL (NPROMM,NTSSG+1), ZFEVN (NPROMM,NTSSG+1)
      REAL ZFEVV (NPROMM), ZFLWSP(NPROMM), ZFTR  (NPROMM)
      REAL ZFRSODS(NPROMM),ZFRSOPS(NPROMM), ZFRTHDS(NPROMM)
      REAL ZFONTE(NPROMM), ZGZ0  (NPROMM) , ZFGEL(NPROMM)
      REAL ZNEIJ(NPROMM),  ZVEG(NPROMM)
      REAL ZQSATS(NPROMA), ZRUISL(NPROMM), ZRUISP(NPROMM)
      REAL ZRUISS(NPROMM), ZQS   (NPROMA), ZQS1  (NPROMM)   

!     --- 1D DIAGNOSTIC FIELDS, TOP FLUXES
      REAL ZFRSOPT(NPROMM)

!     --- DIAGNOSTIC FIELDS STATE OF SURFACE BOUNDARY LAYER ---
      REAL ZQCLS (NPROMM), ZTCLS (NPROMM)
      REAL ZUCLS (NPROMM), ZVCLS (NPROMM)
      REAL ZRHCLS(NPROMM)

!     --- DIAGNOSTIC FIELDS CLOUDINESS (Total, High, Medium, Low, Conv.)
      REAL ZCLCT (NPROMA), ZCLCH (NPROMM), ZCLCM (NPROMM)
      REAL ZCLCL (NPROMM), ZCLCC (NPROMM)

!     --- DIAGNOSTIC FIELDS STATE OF SURFACE AIR ---
      REAL ZC1 (NPROMM),ZC2 (NPROMM),ZCT(NPROMM)
      REAL ZCPS(NPROMM),ZLHS(NPROMM),ZRS(NPROMM)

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

      INTEGER IDDHI(NPROMA)
      REAL ZDHSF(NPROMA)
      REAL ZDHCV(NPROMA,0:NFLEVG,NDHCVSUN)
      REAL ZDHCS(NPROMM,NDHCSSU)
      REAL ZUZGEO(NPROMA,NFLEVG), ZVMGEO(NPROMA,NFLEVG)
      REAL ZENTRA(NPROMA,NFLEVG), ZENTRV(NPROMA,NFLEVG)

!      Surface variables necessary to compute vertical advections
!      in the case "delta m=1".
      REAL ZQSOL(NPROMA)
      REAL ZDUM1(NPROMA)

!       P2PHYS OUTPUT FOR SURFACE VARIABLES

      REAL Z1FPLCL(NPROMB,0:NFLEVG),Z1FPLCN(NPROMB,0:NFLEVG)
      REAL Z1FPLSL(NPROMB,0:NFLEVG),Z1FPLSN(NPROMB,0:NFLEVG)
      REAL Z1FRSO(NPROMB,0:NFLEVG,NTSSG+1)
      REAL Z1FRTH(NPROMB,0:NFLEVG,NTSSG+1)
      REAL Z1C1(NPROMB),Z1C2(NPROMB)
      REAL Z1CT(NPROMB),Z1FCHSP(NPROMB,NCSS)
      REAL Z1FCLL(NPROMB,NTSSG+1),Z1FCLN(NPROMB,NTSSG+1) 
      REAL Z1FCS(NPROMB,NTSSG+1),Z1FEVL(NPROMB,NTSSG+1)
      REAL Z1FEVN(NPROMB,NTSSG+1),Z1FEVV(NPROMB)
      REAL Z1FTR(NPROMB),Z1FLWSP(NPROMB)
      REAL Z1FONTE(NPROMB),Z1VEG(NPROMB),Z1FGEL(NPROMB)
      REAL Z1RUISL(NPROMB),Z1RUISP(NPROMB),Z1RUISS(NPROMB)

!       APLPAR OUTPUT FOR OCEAN (PRELIMINARY CALL)

      REAL Z2FCLL(NPROMB,NTSSG+1),Z2FCLN(NPROMB,NTSSG+1)
      REAL Z2FCS(NPROMB,NTSSG+1)
      REAL Z2FEVL(NPROMB,NTSSG+1),Z2FEVN(NPROMB,NTSSG+1)
      REAL Z2FPLCL(NPROMB),Z2FPLCN(NPROMB)
      REAL Z2FPLSL(NPROMB),Z2FPLSN(NPROMB)
      REAL Z2FRSO(NPROMB,NTSSG+1)
      REAL Z2FRTH(NPROMB,NTSSG+1),Z2FRTHDS(NPROMB)
      REAL Z2RUISP(NPROMB),Z2RUISS(NPROMB)
      REAL Z2STRDU(NPROMB),Z2STRDV(NPROMB)
      REAL Z2STRTU(NPROMB),Z2STRTV(NPROMB)
      REAL Z2TCLS(NPROMB)

      REAL,ALLOCATABLE :: ZGP (:,:)
      REAL ZGP1(NPROMM,NGPP)

!     For converting Ln(Ps) to Ps
      REAL ZPSTMP(NPROMA)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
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
! Physics is called in CPG
      LLDIAB= (LMPHYS.OR.LEPHYS) .AND. .NOT.LAGPHY
! Adiabatic NNMI iteration
      LLADNMI= CDCONF.EQ.'E' .OR. CDCONF.EQ.'F'
! NNMI iteration or initial fluxes
      IF (LLADNMI .OR. CDCONF.EQ.'M' .OR. CDCONF.EQ.'X') THEN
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

!*       1.1   T-DT INCLUDING PART 2 OF TIME FILTER

      LLREAD=.NOT.LLFSTEP
      IFLDT9=NG3D9*NFLEVG+NG2D9
      IF(LLREAD) THEN
        CALL SC2RDT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9
     &   ,ZSVT9,ZZSPT9
     &   ,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M
     &   ,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M
     &   ,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZSVDNLT9,ZSPDNLT9,ZYNLT9
     &   ,ZVORT9,ZUT9L,ZVT9L)
      ENDIF

      CALL GPTF2(IST,IEND,LLFSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,
     & PSPT0M,PLT0,PIT0,PAT0,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,
     & ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,
     & ZZSPT9L,
     & ZZSPT9M,ZLT9,ZIT9,ZAT9,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M,
     & PVORT0,PUT0L,PVT0L,ZVORT9,ZUT9L,ZVT9L)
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

      CALL GPSPV(IST,IEND,PGM
     &          ,PSPT0 ,PSPT0L,PSPT0M ,ZZSPT9 ,ZZSPT9L,ZZSPT9M 
     &          ,ZSPT0 ,ZPRE0 ,ZSPT0L ,ZPRE0L ,ZSPT0M ,ZPRE0M
     &          ,ZSPT9 ,ZPRE9 ,ZSPT9L ,ZPRE9L ,ZSPT9M ,ZPRE9M)

!    SURFACE VARIABLES
      IF ((LLDIAB.OR.LSPHLC.OR.LSIMPH).AND. .NOT.LLADNMI) THEN
        ALLOCATE(ZGP(NPROMA,NGP))
        IF (LALLOPR) WRITE(NULOUT,9990) 'ZGP      ',SIZE(ZGP),
     &    SHAPE(ZGP)
        CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &   GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &   ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)
        DO JROF=IST,IEND
          ZQS(JROF)=0.
          ZQSATS(JROF)=0.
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
!
!     Semi-Lagrangian mass fix
      IF (LMASCOR.AND.NLOSP.EQ.0) THEN
        DO JROF=IST,IEND
          ZPSTMP(JROF)=EXP(PSPT0(JROF))
        ENDDO
        IF(LMESSP) THEN
          ITYPE=1
        ELSE
          ITYPE=2
        ENDIF
        CALL GAVGE(ZMASS,ZPSTMP,NPROMA,KSTGLO,ITYPE,KGL1,KGL2)
        XMSPT0=ZMASS
      ENDIF

!*       1.4   OZONE PHYSICO-CHEMICAL PROPERTIES
!               AND SUBGRID SURFACE TEMPERATURE

      IF(NTOZ3D.GT.0.OR.NTOZ2D.GT.0.OR.NTOZ1D.GT.0
     &   .AND..NOT.LEO3CH) THEN
        IF (LMESSP) THEN
          CALL GPINOZSTDM(IST,IEND,KSTGLO,ZKOZO)
        ELSE
          CALL GPINOZSTSM(IST,IEND,KSTGLO,KGL1,KGL2,ZKOZO,ZTSSG)
        ENDIF
      ENDIF   

!*       1.5  INFORMATION ON INTERNAL AREAS - DIAGNOSTICS DDH

      IF ( LSDDH ) THEN
        CALL GPINIDDH(KGL1,KGL2,IST,IEND
     &   ,IDDHI,ZDHSF,ZDHCV,ZNEB,ZCLCT
     &   ,IVDHGO,IVDHJ,KSTGLO)
      ENDIF

!*       1.6   MAP FACTOR

      IF(.NOT.(ABS(RSTRET-1.).LT.1.E-14.AND.NSTTYP.EQ.1)) THEN
        IFLAG=0
        CALL GPMPFC(IST,IEND,IFLAG,PGM,
     &   PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPD0L,PSPD0M,PSVD0L,PSVD0M,
     &   ZUT9,ZVT9,ZDIVT9,ZTT9L,ZTT9M,ZSPD9L,ZSPD9M,ZSVD9L,ZSVD9M,
     &   PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M,
     &   PIT0L,PIT0M,PSVT0L,PSVT0M,
     &   ZVORT9,ZUT9L,ZVT9L)      
      ENDIF

!*       1.7 NUDGING 
      IF(LNUDG)THEN
        CALL UPDSST ( NPROMA, IST,IEND, NFNUDG, NCSS,
     &        XPNUDG,
     &        ZGP(1,MVUST),
     &        ZGP(1,MTRENU0),ZGP(1,MTSLNU0),ZGP(1,MWRENU0),
     &        ZGP(1,MQLINU0),ZGP(1,MFSNNU0),
     &        ZGP(1,MVFITM) ,ZGP(1,MVFALBF),ZGP(1,MVFEMISF),
     &        ZGP(1,MVFZ0F) ,ZGP(1,MVVZ0H) ,ZGP(1,MVVD2),
     &        ZGP(1,MVVIVEG))
      ENDIF                     

!     ------------------------------------------------------------------

!*       2.    Initialize auxiliary variables
!              ------------------------------


!*    2.1   Compute pressure

      CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE0)
      IF (.NOT.LTWOTL) THEN
        CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE9)
      ENDIF

!*    2.2   Compute auxiliary arrays related to the vertical

      CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &          ,ZPRE0,ZDELP0(1,1),ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0
     &          ,ZRPRE0,ZRPP0
     &          )
      CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH0,ZPRE0,ZPRE0F)
      IF (.NOT.LTWOTL) THEN
        CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC
     &   ,ZPRE9,ZDELP9(1,1),ZRDELP9,ZLNPR9,ZALPH9,ZRTGR9
     &   ,ZRPRE9,ZRPP9
     &   )
        CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH9,ZPRE9,ZPRE9F)
      ENDIF

!*    2.3   Compute R, Cp and Kappa

      CALL GPRCP(NPROMA,IST,IEND,NFLEVG,PQT0,PIT0,PLT0,ZCP0,ZR0,ZKAP0)
      IF((LLDIAB.AND..NOT.LTWOTL).OR.LSIMPH) THEN
        CALL GPRCP(NPROMA,IST,IEND,NFLEVG,ZQT9,ZIT9,ZLT9,ZCP9,ZR9,ZKAP9)
      ENDIF

      IF(LNHDYN) THEN
        DO JLEV = 1, NFLEVG
          DO JROF = IST,IEND
            ZRRED0(JROF,JLEV) = ZR0(JROF,JLEV)/(1.+PSPD0(JROF,JLEV)*
     &       SITLAF(JLEV)/ZPRE0F(JROF,JLEV))
            IF((LLDIAB.AND..NOT.LTWOTL).OR.LSIMPH) THEN
              ZRRED9(JROF,JLEV) = ZR9(JROF,JLEV)/(1.+ZSPD9(JROF,JLEV)*
     &         SITLAF(JLEV)/ZPRE9F(JROF,JLEV))
            ENDIF
            ZRTR0(JROF,JLEV)  = ZRRED0(JROF,JLEV)*PTT0(JROF,JLEV)
          ENDDO
        ENDDO  
      ENDIF

!*    2.4   Solve continuity equation

      CALL GPCTY(NPROMA,IST,IEND ,NFLEVG,VDELB,VBH
     &          ,PUT0  ,PVT0  ,PDIVT0 ,PEVT0 ,LRUBC
     &          ,ZDELP0(1,1)  ,ZRDELP0,ZLNPR0,ZALPH0,ZRTGR0
     &          ,ZPRE0L,ZPRE0M ,ZEVEL0,ZVVEL0,ZSDIV0
     &          ,ZDIVP0)


!*    2.5   Integrate Hydrostatics

      DO JROF=IST,IEND
        ZPHI0(JROF,NFLEVG)=POROG(JROF)
        IF((LLDIAB.AND..NOT.LTWOTL).OR.LSIMPH) THEN
          ZPHI9(JROF,NFLEVG)=POROG(JROF)
        ENDIF
      ENDDO

      IF(LNHDYN) THEN
        CALL GPGEO(NPROMA,IST,IEND,NFLEVG
     &   ,ZPHI0,ZPHIF0,PTT0,ZRRED0,ZLNPR0,ZALPH0)
        IF((LLDIAB.AND..NOT.LTWOTL).OR.LSIMPH) THEN
          CALL GPGEO(NPROMA,IST,IEND,NFLEVG
     &     ,ZPHI9,ZPHIF9,ZTT9,ZRRED9,ZLNPR9,ZALPH9)
        ENDIF
      ELSE
        CALL GPGEO(NPROMA,IST,IEND,NFLEVG
     &   ,ZPHI0,ZPHIF0,PTT0,ZR0,ZLNPR0,ZALPH0)
        IF((LLDIAB.AND..NOT.LTWOTL).OR.LSIMPH) THEN
          CALL GPGEO(NPROMA,IST,IEND,NFLEVG
     &     ,ZPHI9,ZPHIF9,ZTT9,ZR9,ZLNPR9,ZALPH9)
        ENDIF
      ENDIF

!*    2.6   Computes kinetic energy (and maximum wind)0

      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          ZVSQR=PUT0(JROF,JLEV)**2+PVT0(JROF,JLEV)**2
          ZKENE0(JROF,JLEV)=0.5*ZVSQR
        ENDDO
      ENDDO

!*    2.6.1 Transfer of sum of divergence for modification by physics

      DO JLEV = 0, NFLEVG
        DO JROF = IST,IEND
          ZSDFI0(JROF,JLEV) = ZSDIV0(JROF,JLEV)
        ENDDO
      ENDDO

!*    2.6.2 Compute half-level winds for non-hydrostatic                 

      IF(LNHDYN) THEN
        CALL GPHLWI(NPROMA,IST,IEND,ZLNPR0,ZALPH0,ZWW0)

        CALL GPHLUV(NPROMA,IST,IEND,PUT0,PVT0,ZLHU0,ZLHV0,ZWW0
     &              ,POROGL,POROGM,POROGLL,POROGMM,POROGLM
     &              ,PVORT0,PDIVT0,PUT0L,PVT0L
     &              ,ZALPH0,PTT0,ZRRED0)
        IF (.NOT.LTWOTL) THEN
          CALL GPHLUV(NPROMA,IST,IEND,ZUT9,ZVT9,ZLHU9,ZLHV9,ZWW0
     &                ,POROGL,POROGM,POROGLL,POROGMM,POROGLM
     &                ,ZVORT9,ZDIVT9,ZUT9L,ZVT9L
     &                ,ZALPH9,ZTT9,ZRRED9)
        ENDIF

      ENDIF

!*    2.6.6 Compute max (real wind*map factor)

      IF(.NOT.LSLAG) THEN
        IF(LMESSP) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              VMAX(JLEV)=MAX(VMAX(JLEV)
     &         ,ZKENE0(JROF,JLEV)*PGM(JROF)*PGM(JROF))
            ENDDO
          ENDDO
        ELSE
          IPROC=KPROC+(1-NDGSA)
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              VMOXM(JLEV,IPROC)=MAX(VMOXM(JLEV,IPROC)
     &         ,ZKENE0(JROF,JLEV)*PGM(JROF)*PGM(JROF))
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*    2.7   Computation of the pressure force

!*    2.7.1 Computations of RT and its derivatives

        CALL GPRT (LSPRT,NPROMA,IST,IEND,NFLEVG,RD,RV,
     &   ZR0,PTT0,PTT0L,PTT0M,PQT0L,PQT0M,ZRT0,ZRT0L,ZRT0M)

      IF(LNHDYN) THEN

        CALL GNHGRP(NPROMA ,IST    ,IEND   ,NFLEVG  ,VC
     &   ,ZRTR0  ,ZRT0L  ,ZRT0M  ,ZPRE0L ,ZPRE0M
     &   ,ZRPP0  ,ZLNPR0 ,ZALPH0 ,POROGL ,POROGM
     &   ,ZPRE0F ,POROGLL,POROGMM,POROGLM
     &   ,PSPD0L ,PSPD0M
     &   ,PVORT0 ,PDIVT0 ,PSVD0L ,PSVD0M
     &   ,PUT0   ,PUT0L  ,PVT0   ,PVT0L  ,PSPD0
     &   ,ZRDELP0,ZRTGR0 ,SITLAF ,SIDPHI ,SITLAH
     &   ,ZSGRTL ,ZSGRTM ,ZGPHL  ,ZGPHM  ,ZGRAWL ,ZGRAWM)

      ELSE

        CALL GPGRP(NPROMA,IST   ,IEND  ,NFLEVG ,VC    ,VBH
     &   ,ZRT0  ,ZRT0L ,ZRT0M ,ZPRE0L,ZPRE0M
     &   ,ZRPRE0,ZRPP0 ,ZLNPR0,ZALPH0,POROGL,POROGM
     &   ,ZSGRTL,ZSGRTM)
      ENDIF

!*       2.8   SEMI-LAGRANGIAN BUFFERS

      IF (LMESSP) THEN
        IB2= 1
      ELSE
        IUSE = NSLBCT(6,IPCT)
        IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,
     &   LMLTSK,LLNEWB)
      ENDIF

      IF(LSLAG) THEN
        IF (LMESSP) THEN
          IB1 = 1
        ELSE
          IUSE = NSLBCT(5,IPCT)
          IB1  = MGETBUF(IPCT,IUSE,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,
     &     LMLTSK,LLNEWB)
        ENDIF
      ELSE
        IB1=1
      ENDIF

!     ------------------------------------------------------------------

!*       3.    Time dimension.
!              --------------


      IF(LSLAG) THEN
        ZLS=0.
        IF(LADVAMV) THEN
          ZLSAMV=0.0
        ELSE
          ZLSAMV=1.0
        ENDIF
      ELSE
        ZLS=1.
        ZLSAMV=1.0
      ENDIF
      IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'X') THEN
! usual time-step
        ZDT=TDT
        ZDTPHY=TDT
        ZTE=1.
      ELSEIF (LLADNMI) THEN
! dynamical tendencies (adiabatic NNMI iteration : CDCONF='E' or 'F')
        IF (LSLAG) THEN
          ZDT=RTACUMT
        ELSE
          ZDT=TSTEP
        ENDIF
        ZDTPHY=0.
        IF (LSPRT) THEN
          ZTE=1.
        ELSE
          ZTE=0.
        ENDIF
      ELSEIF (CDCONF.EQ.'M') THEN
! total tendencies (last iteration of diabatic NNMI with EMERAUDE scheme)
        ZDT=RTACUMT
        ZDTPHY=RTACUMT
        IF (LSPRT) THEN
          ZTE=1.
        ELSE
          ZTE=0.
        ENDIF
      ELSE
        ZTE=0
        WRITE(NULOUT,*)'*********ERROR ON CDCONF'
        CALL ABOR1('CPG: ABOR1 CALLED')
      ENDIF

      CALL GPINISLB(CDCONF,IST,IEND,LLADNMI,ZLS,ZLSAMV,ZTE
     & ,PUT0   ,PVT0    ,PTT0   ,PQT0  ,PO3T0 ,PLT0  ,PIT0  ,PAT0
     & ,PSPD0  ,PSVD0   ,PSVT0  ,ZSPT0
     & ,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9  ,ZAT9
     & ,ZSPD9  ,ZSVD9   ,ZSVT9  ,ZSPT9
     & ,ZRT0   ,ZVVEL0  ,ZPRE0F
     & ,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)
     & ,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2) 
     & ,PB2(1,MSLB2I1,IB2), PB2(1,MSLB2A1,IB2) 
     & ,PB2(1,MSLB2PD1,IB2),PB2(1,MSLB2VD1,IB2),PB2(1,MSLB2SV1,IB2)
     & ,PB2(1,MSLB2SP1,IB2)
     & ,PB2(1,MSLB2U0,IB2) ,PB2(1,MSLB2V0,IB2) ,PB2(1,MSLB2T0,IB2)
     & ,PB2(1,MSLB2SP0,IB2)
     & ,PB1(1,MSLBUF1,IB1) ,PB2(1,MSLB2VVEL,IB2),ZQICE  ,ZQLI)

      IF ((LLDIAB.OR.LSIMPH).AND..NOT.LLADNMI) THEN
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

!*    3.2   Initialization of indices for the scalar variables
!           which pass through physics

      IOZONE=0
      IF (LOZONE) THEN
!         IOZONE : Ozone number
        IOZONE=1
        IF (IOZONE.GT.NFPASS) THEN
          WRITE(NULOUT,*)'*********ERROR ON OZONE INDEX'
          CALL ABOR1('CPG: ABOR1 CALLED')
        ENDIF
      ENDIF
!     ------------------------------------------------------------------

!*       4.    Compute input to physics.
!              -------------------------

      IF (LRAYSP .AND.(NSTEP.EQ.0).AND..NOT.LLADNMI) THEN
        CALL CPPSOLAN(IST,IEND,PGEMU,PGELAM,ZMMU0)
      ENDIF

      IF ((LLDIAB.OR.LSIMPH) .AND. .NOT.LLADNMI) THEN

        CALL CPPHINP(IST,IEND
     &   ,PGEMU,PGELAM
     &   ,PUT0,PVT0,PQT0,PQT0L,PQT0M,ZRDELP0,ZEVEL0
     &   ,ZMU0,ZMU0M,ZCVGQ)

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

        TSPHY = MAX(ZDTPHY,1.)

!     SOLAR FLUX AT THE TOP (/YOMPHY3/)
!      introduce season correction
        RII0 = RIP0
        IF(LRAYFM) RII0 = RIP0M
        IF(LRAYFM15) RII0 = RIP0M15

!     (N.B. Sections 5 and 6 have not yet been fixed up for
!                                      LTWOTL=.TRUE. and NDPSFI=1)

!     CALL PARAMETERISATIONS

        DO J=IST,IEND
           ZGP(J,MVFITM)=REAL(NINT(ZGP(J,MVFITM)))
        ENDDO

        IF (LTWOTL) THEN

          CALL APLPAR ( IST    , IEND   , NPROMA ,
     &     1      , NFLEVG  , KGL1   , KGL2   , NFPASS , NVCLIA ,
     &     NVCLIG , NVCLIS , NVCLIV , IOZONE , NVCLIN , NSTART , 
     &  NSTEP  ,
     &     NTSSG  , NCSS   , KWORK  ,
     &     ZPHI0  , ZPRE0  , ZPHIF0 , ZPRE0F , ZALPH0 , ZGP(1,
     &  MVVARG)   ,
     &     ZGP(1,MVVD2)    ,
     &     ZDELP0(1,1),ZGP(1,MVVIVEG),ZGP(1,MVVLAI)   , ZLNPR0 , 
     &  ZRDELP0,
     &     ZGP(1,MVVRSMIN) , ZGP(1,MVVSAB  ) ,
     &     ZGP(1,MVVZ0H  ) , ZGP(1,MVAESEA ) , ZGP(1,MVAELAN ) ,
     &     ZGP(1,MVAEURB ) , ZGP(1,MVAEDES ) , PRCORI          ,
     &     ZGP(1,MVGCHSS ) , ZGP(1,MVGEVAP ) , ZGP(1,MVGICFR ) ,
     &     ZGP(1,MVGIRUP ) , ZGP(1,MVGSOUP ) , ZGP(1,MVGTAUX ) ,
     &     ZGP(1,MVGTAUY ) , 
     &     PUT0   , PVT0   , PTT0   , PQT0   , PIT0   , PLT0   , 
     &  PSVT0  ,
     &     ZCP0   , ZCVGQ  , ZR0    , ZKOZO  , ZTSSG  ,
     &     ZGP(1,MVNNEBH ) , ZGP(1,MFSNNU0 ) ,
     &     ZGP(1,MFSNNU0+1), ZGP(1,MFSNNU0+2),
     &     ZGP(1,MTSLNU0 ) , ZGP(1,MTRENU0 ) , ZGP(1,MWRENU0+1) ,
     &     ZGP(1,MQLINU0 ) , ZGP(1,MQLINU0+NCSS), ZGP(1,MWRENU0 )  ,
     &     ZGP(1,MVVHV)    , ZGP(1,MVPTPC),
     &     ZGP(1,MVPWPC  ) , PB2(1,MSLB2VVEL,IB2),
     &     ZGP(1,MVREMTD ) , ZGP(1,MVREMTU ) , ZGP(1,MVRTRSW ) ,
     &     PGECLO , PGESLO ,
     &     ZGP(1,MVFALBF ) , ZGP(1,MVFALBSF) , ZGP(1,MVFEMISF) , 
     &     ZGP(1,MVFGETRL) , ZGP(1,MVFITM  ) , ZGP(1,MVFVEG  ) , 
     &     ZGP(1,MVFZ0F  ) , ZGP(1,MVFZ0RLF ),
     &     ZGP(1,MVFVRLAN) , ZGP(1,MVFVRLDI) ,
     &     ZMU0   , ZMU0M  , PGEMU  , PWORK  , PGM    ,
     &     PAC    , PCOR   , ZMMU0  ,
     &     PRAB3C , PRAB3N , PRAB4C , PRAB4N , PRAB6C , PRAB6N ,
     &     PRAT1C , PRAT1N , PRAT2C , PRAT2N , PRAT3C , PRAT3N ,
     &     PRAT4C , PRAT4N , PRAT5C , PRAT5N,           
     &     ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS , ZDIFTQ , ZDIFTQI, 
     &  ZDIFTQL,
     &     ZDIFTS , ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN , ZFCQNG , 
     &  ZFCQING,
     &     ZFCQLNG, ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN , ZFRSO  , 
     &  ZFRSOC ,
     &     ZFRTH  , ZFRTHC , ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV , 
     &  ZSTRTU ,
     &     ZSTRTV , ZSTRMU , ZSTRMV , ZFRMH  , ZFCHOZ , ZCPS   , 
     &  ZLHS   ,
     &     ZRS    , ZLH    , ZLSCPE , ZNEB   , ZQICE  , ZQLI   , 
     &  ZQSAT  ,
     &     ZQW    , ZRH    , ZTW    , ZALB   , ZCD    , ZCDN   , 
     &  ZCH    ,
     &     ZC1    , ZC2    , ZCT    , ZEMIS  , ZFCHSP , ZFCLL  , 
     &  ZFCLN  ,
     &     ZFCS   , ZFEVL  , ZFEVN  , ZFEVV  , ZFTR   , ZFLWSP , 
     &  ZFONTE , ZFGEL ,
     &     ZFRSODS, ZFRSOPS, ZFRSOPT, ZFRTHDS, ZGZ0   , ZNEIJ  , 
     &  ZVEG   ,
     &     ZQS    ,
     &     ZQSATS , ZRUISL , ZRUISP , ZRUISS , ZUCLS  , ZVCLS  , 
     &  ZTCLS  ,
     &     ZQCLS  , ZRHCLS , ZCLCT  , ZCLCH  , ZCLCM  , ZCLCL  , 
     &  ZCLCC  ,
     &     'APLPAR ' )

        ELSE

          IF (L2PHYS)THEN

!              CALL TO PHYSICS TWICE FOR MIXED LAND/SEA POINTS

            CALL APL2PHY(IST   , IEND   , NPROMA ,
     &       1      , NFLEVG  , KPROC  , KGL1   , KGL2   , NFPASS , 
     &  NVCLIA ,
     &       NVCLIG , NVCLIS  , NVCLIV , IOZONE , NVCLIN , NSTART , 
     &  NSTEP  ,
     &       NTSSG  , NCSS    , KWORK  ,
!---------------------------------------------------------------------
     &       ZGP(1,MVFCONT)  , ZGP(1,MVFSST)   , 
!---------------------------------------------------------------------
     &       ZPHI9  , ZPRE9  , ZPHIF9 , ZPRE9F , ZALPH9 , ZGP(1,
     &  MVVARG)   ,
     &       ZGP(1,MVVD2)    ,
     &       ZDELP9(1,1),ZGP(1,MVVIVEG),ZGP(1,MVVLAI)   , ZLNPR9 , 
     &  ZRDELP9,
     &       ZGP(1,MVVRSMIN) , ZGP(1,MVVSAB  ) ,
     &       ZGP(1,MVVZ0H )  , ZGP(1,MVAESEA ) , ZGP(1,MVAELAN ) ,
     &       ZGP(1,MVAEURB ) , ZGP(1,MVAEDES ) , PRCORI          ,
     &       ZGP(1,MVGCHSS ) , ZGP(1,MVGEVAP ) , ZGP(1,MVGICFR ) ,
     &       ZGP(1,MVGIRUP ) , ZGP(1,MVGSOUP ) , ZGP(1,MVGTAUX ) ,
     &       ZGP(1,MVGTAUY ) ,
     &       ZUT9   , ZVT9   , ZTT9   , ZQT9   , ZIT9   , ZLT9   , 
     &  ZSVT9  ,
     &       ZCP9   , ZCVGQ  , ZR9    , ZKOZO  , ZTSSG  ,
     &       ZGP(1,MVNNEBH)  , ZGP(1,MFSNNU9)  ,
     &       ZGP(1,MFSNNU9+1), ZGP(1,MFSNNU9+2),
     &       ZGP(1,MTSLNU9)  , ZGP(1,MTRENU9)  ,ZGP(1,MWRENU9+1),
     &       ZGP(1,MQLINU9)  , ZGP(1,MQLINU9+NCSS), ZGP(1,MWRENU9)  ,
     &       ZGP(1,MVVHV),ZGP(1,MVPTPC) ,
     &       ZGP(1,MVPWPC)   , PB2(1,MSLB2VVEL,IB2),
     &       ZGP(1,MVREMTD)  , ZGP(1,MVREMTU)  , ZGP(1,MVRTRSW)  ,
     &       PGECLO , PGESLO ,
     &       ZGP(1,MVFALBF)  , ZGP(1,MVFALBSF) , ZGP(1,MVFEMISF) , 
     &       ZGP(1,MVFGETRL) , ZGP(1,MVFITM )  , ZGP(1,MVFVEG )  , 
     &       ZGP(1,MVFZ0F)   , ZGP(1,MVFZ0RLF ),
     &       ZGP(1,MVFVRLAN) , ZGP(1,MVFVRLDI) ,
     &       ZMU0   , ZMU0M  , PGEMU  , PWORK  , PGM    ,
     &       PAC    , PCOR   , ZMMU0  ,
     &       PRAB3C , PRAB3N , PRAB4C , PRAB4N , PRAB6C , PRAB6N ,
     &       PRAT1C , PRAT1N , PRAT2C , PRAT2N , PRAT3C , PRAT3N ,
     &       PRAT4C , PRAT4N , PRAT5C , PRAT5N,           
!---------------------------------------------------------------------
     &       ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS , ZDIFTQ , ZDIFTQI, 
     &  ZDIFTQL,
     &       ZDIFTS , ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN , ZFCQNG , 
     &  ZFCQING,
     &       ZFCQLNG, ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN , ZFRSO  , 
     &  ZFRSOC ,
     &       ZFRTH  , ZFRTHC , ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV , 
     &  ZSTRTU ,
     &       ZSTRTV , ZSTRMU , ZSTRMV , ZFRMH  , ZFCHOZ , ZCPS   , 
     &  ZLHS   ,
     &       ZRS    , ZLH    , ZLSCPE , ZNEB   , ZQICE  , ZQLI   , 
     &  ZQSAT  ,
     &       ZQW    , ZRH    , ZTW    , ZALB   , ZCD    , ZCDN   , 
     &  ZCH    ,
     &       ZC1    , ZC2    , ZCT    , ZEMIS  , ZFCHSP , ZFCLL  , 
     &  ZFCLN  ,
     &       ZFCS   , ZFEVL  , ZFEVN  , ZFEVV  , ZFTR   , ZFLWSP , 
     &  ZFONTE , ZFGEL ,
     &       ZFRSODS, ZFRSOPS, ZFRSOPT, ZFRTHDS, ZGZ0   , ZNEIJ  , 
     &  ZVEG   ,
     &       ZQS    ,
     &       ZQSATS , ZRUISL , ZRUISP , ZRUISS , ZUCLS  , ZVCLS  , 
     &  ZTCLS  ,
     &       ZQCLS  , ZRHCLS , ZCLCT  , ZCLCH  , ZCLCM  , ZCLCL  , 
     &  ZCLCC  ,
!---------------------------------------------------------------------
!   OCEAN COUPLING     
     &       Z2FPLCL ,Z2FPLCN ,Z2FPLSL ,Z2FPLSN ,
     &       Z2FRSO  ,Z2FRTH  ,
     &       Z2STRDU ,Z2STRDV ,Z2STRTU ,Z2STRTV ,
     &       Z2FCLL  ,Z2FCLN  ,Z2FCS   ,Z2FEVL  ,Z2FEVN  ,
     &       Z2FRTHDS,
     &       Z2RUISP ,Z2RUISS ,
     &       Z2TCLS  ,
!---------------------------------------------------------------------
!   LAND SURFACE
     &       Z1FPLCL ,Z1FPLCN ,Z1FPLSL ,Z1FPLSN ,Z1FRSO  ,Z1FRTH  ,
     &       Z1C1    ,Z1C2    ,Z1CT    ,Z1FCHSP ,Z1FCLL  ,Z1FCLN  ,
     &  Z1FCS   ,
     &       Z1FEVL  ,Z1FEVN  ,Z1FEVV  ,Z1FTR   ,Z1FLWSP ,Z1FONTE ,
     &  Z1FGEL  ,Z1VEG   ,
     &       Z1RUISL ,Z1RUISP ,Z1RUISS ,'APL2PHY')  

          ELSE

!              STANDARD CALL

            CALL APLPAR ( IST    , IEND   , NPROMA ,
     &  1      , NFLEVG  , KGL1   , KGL2   , NFPASS , NVCLIA ,
     &  NVCLIG , NVCLIS , NVCLIV , IOZONE , NVCLIN , NSTART , NSTEP  ,
     &  NTSSG  , NCSS   , KWORK  ,
     &  ZPHI9  , ZPRE9  , ZPHIF9 , ZPRE9F , ZALPH9 , ZGP(1,MVVARG)   ,
     &  ZGP(1,MVVD2)    ,
     &  ZDELP9(1,1),ZGP(1,MVVIVEG),ZGP(1,MVVLAI)   , ZLNPR9 , ZRDELP9,
     &  ZGP(1,MVVRSMIN) , ZGP(1,MVVSAB  ) ,
     &  ZGP(1,MVVZ0H )  , ZGP(1,MVAESEA ) , ZGP(1,MVAELAN ) ,
     &  ZGP(1,MVAEURB ) , ZGP(1,MVAEDES ) , PRCORI          ,
     &  ZGP(1,MVGCHSS ) , ZGP(1,MVGEVAP ) , ZGP(1,MVGICFR ) ,
     &  ZGP(1,MVGIRUP ) , ZGP(1,MVGSOUP ) , ZGP(1,MVGTAUX ) ,
     &  ZGP(1,MVGTAUY ) , 
     &  ZUT9   , ZVT9   , ZTT9   , ZQT9   , ZIT9   , ZLT9   , ZSVT9  ,
     &  ZCP9   , ZCVGQ  , ZR9    , ZKOZO  , ZTSSG  ,
     &  ZGP(1,MVNNEBH)  , ZGP(1,MFSNNU9)  ,
     &  ZGP(1,MFSNNU9+1), ZGP(1,MFSNNU9+2),
     &  ZGP(1,MTSLNU9)  , ZGP(1,MTRENU9)  , ZGP(1,MWRENU9+1),
     &  ZGP(1,MQLINU9)  , ZGP(1,MQLINU9+NCSS), ZGP(1,MWRENU9)  ,
     &  ZGP(1,MVVHV),ZGP(1,MVPTPC) ,
     &  ZGP(1,MVPWPC)   , PB2(1,MSLB2VVEL,IB2),
     &  ZGP(1,MVREMTD)  , ZGP(1,MVREMTU)  , ZGP(1,MVRTRSW)  ,
     &  PGECLO , PGESLO ,
     &  ZGP(1,MVFALBF)  , ZGP(1,MVFALBSF) , ZGP(1,MVFEMISF) , 
     &  ZGP(1,MVFGETRL) , ZGP(1,MVFITM )  , ZGP(1,MVFVEG )  , 
     &  ZGP(1,MVFZ0F)   , ZGP(1,MVFZ0RLF ),
     &  ZGP(1,MVFVRLAN) , ZGP(1,MVFVRLDI) ,
     &  ZMU0   , ZMU0M  , PGEMU  , PWORK  , PGM    ,
     &  PAC    , PCOR   , ZMMU0  ,
     &  PRAB3C , PRAB3N , PRAB4C , PRAB4N , PRAB6C , PRAB6N ,
     &  PRAT1C , PRAT1N , PRAT2C , PRAT2N , PRAT3C , PRAT3N ,
     &  PRAT4C , PRAT4N , PRAT5C , PRAT5N,           
     &  ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS , ZDIFTQ , ZDIFTQI, ZDIFTQL,
     &  ZDIFTS , ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN , ZFCQNG , ZFCQING,
     &  ZFCQLNG, ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN , ZFRSO  , ZFRSOC ,
     &  ZFRTH  , ZFRTHC , ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV , ZSTRTU ,
     &  ZSTRTV , ZSTRMU , ZSTRMV , ZFRMH  , ZFCHOZ , ZCPS   , ZLHS   ,
     &  ZRS    , ZLH    , ZLSCPE , ZNEB   , ZQICE  , ZQLI   , ZQSAT  ,
     &  ZQW    , ZRH    , ZTW    , ZALB   , ZCD    , ZCDN   , ZCH    ,
     &  ZC1    , ZC2    , ZCT    , ZEMIS  , ZFCHSP , ZFCLL  , ZFCLN  ,
     &  ZFCS   , ZFEVL  , ZFEVN  , ZFEVV  , ZFTR   , ZFLWSP , ZFONTE ,
     &  ZFGEL  , ZFRSODS, ZFRSOPS, ZFRSOPT, ZFRTHDS, ZGZ0   , ZNEIJ  , 
     &  ZVEG   , ZQS    ,
     &  ZQSATS , ZRUISL , ZRUISP , ZRUISS , ZUCLS  , ZVCLS  , ZTCLS  ,
     &  ZQCLS  , ZRHCLS , ZCLCT  , ZCLCH  , ZCLCM  , ZCLCL  , ZCLCC  ,
     &  'APLPAR ' )

          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       6.    Computes right hand side of the equations.
!              ------------------------------------------

      IF (LLDIAB.AND. .NOT.LLADNMI.AND. .NOT.LSIMPH) THEN

        TSPHY = MAX(ZDTPHY,1.)

!*    6.1   CPTEND+CPUTQY = Old( CPATY + CPDUP + CPDTHP )
!           Calcul des tendances de T , U et de Q et modifications
!        eventuelles de W et de OMEGA/P

        IF (LTWOTL) THEN

          CALL CPFHPFS( NPROMA, IST, IEND, NFLEVG,
     &     ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN ,
     &     ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN ,
     &     ZCP0   , PTT0   ,
     &     ZCPS   , ZGP(1,MTRENU0)  ,
     &     ZFHSCL , ZFHSCN , ZFHSSL , ZFHSSN ,
     &     ZFHPCL , ZFHPCN , ZFHPSL , ZFHPSN ,
     &     ZFHP   , ZFP    , ZFEPFP )

          CALL CPTEND( NPROMA, IST, IEND, NFLEVG,
     &     ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS ,
     &     ZDIFTQ , ZDIFTQI, ZDIFTQL, ZDIFTS ,
     &     ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN ,
     &     ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN ,
     &     ZFRMH  , ZFRSO  , ZFRTH  ,
     &     ZFHP   , ZFP    ,
     &     ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV ,
     &     ZSTRTU , ZSTRTV , ZSTRMU , ZSTRMV ,
     &     ZRDELP0, ZPHIF0 , ZCP0   ,
     &     PUT0   , PVT0   , PTT0   ,
     &     PQT0   , PIT0   , PLT0   ,
     &     ZGP(1,MTRENU0 ) , ZQS    , POROG  ,
     &     ZTENDU , ZTENDV , ZTENDH ,
     &     ZTENDQ , ZTENDQI, ZTENDQL )

        ELSE

          CALL CPFHPFS( NPROMA, IST, IEND, NFLEVG,
     &     ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN ,
     &     ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN ,
     &     ZCP9   , ZTT9   ,
     &     ZCPS   , ZGP(1,MTRENU9 ) ,
     &     ZFHSCL , ZFHSCN , ZFHSSL , ZFHSSN ,
     &     ZFHPCL , ZFHPCN , ZFHPSL , ZFHPSN ,
     &     ZFHP   , ZFP    , ZFEPFP )

          CALL CPTEND( NPROMA, IST, IEND, NFLEVG,
     &     ZDIFCQ , ZDIFCQI, ZDIFCQL, ZDIFCS ,
     &     ZDIFTQ , ZDIFTQI, ZDIFTQL, ZDIFTS ,
     &     ZFCCQL , ZFCCQN , ZFCSQL , ZFCSQN ,
     &     ZFPLCL , ZFPLCN , ZFPLSL , ZFPLSN ,
     &     ZFRMH  , ZFRSO  , ZFRTH  ,
     &     ZFHP   , ZFP    ,
     &     ZSTRCU , ZSTRCV , ZSTRDU , ZSTRDV ,
     &     ZSTRTU , ZSTRTV , ZSTRMU , ZSTRMV ,
     &     ZRDELP9, ZPHIF9 , ZCP9   ,
     &     ZUT9   , ZVT9   , ZTT9   ,
     &     ZQT9   , ZIT9   , ZLT9   ,
     &     ZGP(1,MTRENU9)  , ZQS    , POROG  ,
     &     ZTENDU , ZTENDV , ZTENDH ,
     &     ZTENDQ , ZTENDQI, ZTENDQL )

        ENDIF

!         MODIFICATION DE LA VITESSE VERTICALE ET DE LA TENDANCE DE
!         PRESSION DE SURFACE SI NDPSFI=1 ( MASSE VARIABLE ).
!         (This hasn't been fixed for LTWOTL yet)

        IF (NDPSFI.EQ.1) THEN
          CALL CPMVVPS ( NPROMA, IST, IEND, NFLEVG,
     &     ZFP , ZRDELP0, ZALPH0, ZLNPR0,
     &     ZFEVL, ZFEVN,
     &     ZEVEL0, ZSDFI0, ZVVEL0 )
        ENDIF

!    Calcul de T , Q et du Vent a l'instant 1
        IF (LSLAG) THEN
          IF (LTWOTL) THEN
            IF (LLADVL.AND.LLADVI) THEN
              CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,
     &         ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &         ZCP0, ZDELP0(1,1), PTT0, PUT0, PVT0,
     &         ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &         PB1(1,MSLB1I9+1,IB1),PB1(1,MSLB1L9+1,IB1),
     &         PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
            ELSEIF ((.NOT.LLADVL).AND.LLADVI) THEN
              CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,
     &         ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &         ZCP0, ZDELP0(1,1), PTT0, PUT0, PVT0,
     &         ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &         PB1(1,MSLB1I9+1,IB1),PB2(1,MSLB2L1+1,IB2),
     &         PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
            ELSEIF (LLADVL.AND.(.NOT.LLADVI)) THEN
              CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,
     &         ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &         ZCP0, ZDELP0(1,1), PTT0, PUT0, PVT0,
     &         ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &         PB2(1,MSLB2I1+1,IB2),PB1(1,MSLB1L9+1,IB1),
     &         PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
            ELSE
              CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,
     &         ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &         ZCP0, ZDELP0(1,1), PTT0, PUT0, PVT0,
     &         ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &         PB2(1,MSLB2I1+1,IB2),PB2(1,MSLB2L1+1,IB2),
     &         PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
            ENDIF
          ELSE
            IF (LLADVL.AND.LLADVI) THEN
              CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,
     &         ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &         ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,
     &         ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &         PB1(1,MSLB1I9+1,IB1),PB1(1,MSLB1L9+1,IB1),
     &         PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
            ELSEIF ((.NOT.LLADVL).AND.LLADVI) THEN
              CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,
     &         ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &         ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,
     &         ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &         PB1(1,MSLB1I9+1,IB1),PB2(1,MSLB2L1+1,IB2),
     &         PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
            ELSEIF (LLADVL.AND.(.NOT.LLADVI)) THEN
              CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,
     &         ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &         ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,
     &         ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &         PB2(1,MSLB2I1+1,IB2),PB1(1,MSLB1L9+1,IB1),
     &         PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
            ELSE
              CALL CPUTQY( NPROMA, IST,IEND,NFLEVG, ZDTPHY,
     &         ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &         ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,
     &         ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &         PB2(1,MSLB2I1+1,IB2),PB2(1,MSLB2L1+1,IB2),
     &         PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
            ENDIF
          ENDIF
          IF (NDPSFI.EQ.1) THEN
            DO JROF=IST,IEND
              PB1(JROF,MSLB1SP9,IB1)=-ZDT*RG*ZFP(JROF,NFLEVG)
            ENDDO
          ENDIF
        ELSE
          CALL CPUTQY( NPROMA, IST,IEND, NFLEVG, ZDTPHY,
     &     ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, ZTENDU, ZTENDV,
     &     ZCP9, ZDELP9(1,1), ZTT9, ZUT9, ZVT9,
     &     ZFDIS, PB2(1,MSLB2T1,IB2), PB2(1,MSLB2Q1,IB2),
     &     PB2(1,MSLB2I1,IB2), PB2(1,MSLB2L1,IB2),
     &     PB2(1,MSLB2U1,IB2), PB2(1,MSLB2V1,IB2) )
        ENDIF
      ENDIF

!*    6.2   Surface variables

      IF (LLDIAB.AND..NOT.LLADNMI) THEN
        IF (LMPHYS) THEN
          IF (L2PHYS) THEN
            CALL CPTENDS( NPROMA, IST, IEND, NFLEVG, NCSS, ZDTPHY,
     &        Z1FPLCL, Z1FPLSL, Z1FPLCN, Z1FPLSN,
     &        Z1FRSO, Z1FRTH,
     &        ZGP1(1,MFSNNU1+1),Z1CT, Z1C1, Z1C2,
     &        Z1FCHSP, Z1FCLL, Z1FCLN, Z1FCS, Z1FEVL, Z1FEVN, 
     &        Z1FEVV, Z1FGEL, Z1FLWSP, Z1FONTE, Z1FTR,
     &        ZGP(1,MVFITM), ZGP1(1,MFSNNU1+2), 
     &        Z1RUISL, Z1RUISP, Z1RUISS, ZGP1(1,MFSNNU1), Z1VEG,
     &        ZTDTS, ZTDTP, ZTDWS, ZTDWP, ZTDWPI, ZTDWL,
     &        ZTDSNS, ZTDALBNS, ZTDRHONS)

            CALL CPWTS ( NPROMA, IST,IEND, NCSS, ZDTPHY,
     &        ZTDTS, ZTDTP, ZTDWS, ZTDWP, ZTDWPI, ZTDWL,
     &        ZTDSNS, ZTDALBNS, ZTDRHONS,
     &        ZGP(1,MVPTPC),ZGP(1,MVPWPC),ZGP(1,MVFITM),ZGP(1,MVVIVEG),
     &        ZGP1(1,MTRENU1),ZGP1(1,MTSLNU1),ZGP1(1,MWRENU1),
     &        ZGP1(1,MQLINU1),ZGP1(1,MQLINU1+NCSS),ZGP1(1,MWRENU1+1),
     &        ZGP1(1,MFSNNU1),ZGP1(1,MFSNNU1+1),ZGP1(1,MFSNNU1+2))
          ELSE
            CALL CPTENDS( NPROMA, IST, IEND, NFLEVG, NCSS, ZDTPHY,
     &        ZFPLCL, ZFPLSL, ZFPLCN, ZFPLSN,
     &        ZFRSO, ZFRTH,
     &        ZGP1(1,MFSNNU1+1),ZCT, ZC1, ZC2,
     &        ZFCHSP, ZFCLL, ZFCLN, ZFCS, ZFEVL, ZFEVN, 
     &        ZFEVV, ZFGEL, ZFLWSP, ZFONTE, ZFTR,
     &        ZGP(1,MVFITM), ZGP1(1,MFSNNU1+2), 
     &        ZRUISL, ZRUISP, ZRUISS, ZGP1(1,MFSNNU1), ZVEG,
     &        ZTDTS, ZTDTP, ZTDWS, ZTDWP, ZTDWPI, ZTDWL,
     &        ZTDSNS, ZTDALBNS, ZTDRHONS)

            CALL CPWTS ( NPROMA, IST,IEND, NCSS, ZDTPHY,
     &        ZTDTS, ZTDTP, ZTDWS, ZTDWP, ZTDWPI, ZTDWL,
     &        ZTDSNS, ZTDALBNS, ZTDRHONS,
     &        ZGP(1,MVPTPC),ZGP(1,MVPWPC),ZGP(1,MVFITM),ZGP(1,MVVIVEG),
     &        ZGP1(1,MTRENU1),ZGP1(1,MTSLNU1),ZGP1(1,MWRENU1),
     &        ZGP1(1,MQLINU1),ZGP1(1,MQLINU1+NCSS),ZGP1(1,MWRENU1+1),
     &        ZGP1(1,MFSNNU1),ZGP1(1,MFSNNU1+1),ZGP1(1,MFSNNU1+2))
          ENDIF
          IF(LNUDG)THEN
            CALL CPNUDG ( NPROMA, IST,IEND, NFNUDG,
     &        XPNUDG,
     &        ZGP(1,MVUST),ZGP(1,MVUSM),ZGP(1,MVURM),ZGP(1,MVUSD),
     &        ZGP1(1,MTRENU1),ZGP1(1,MWRENU1),
     &        ZGP1(1,MQLINU1),ZGP1(1,MFSNNU1))
          ENDIF
        ENDIF
      ENDIF

!       6. 3  Call simplified physics parametrization
!             ---------------------------------------

      IF (LSIMPH.AND..NOT.LLADNMI) THEN

!     SOLAR FLUX AT THE TOP (/YOMPHY3/)
!      introduce season correction
        RII0 = RIP0

        TSPHY = MAX(ZDTPHY,1.)

        IF (LTWOTL) THEN
          CALL APLPASSH (IST,IEND,NPROMA,NFLEVG,
     &     ZPRE0,PQT0,
     &     ZGP1(1,MFSNNU1),ZGP1(1,MTRENU1),ZGP1(1,MWRENU1),
     &     ZGP(1,MVFITM),ZGP(1,MVFVEG),
     &     ZQS1)

          IF (.NOT.LLDIAB) THEN
            CALL APLPASSH (IST,IEND,NPROMA,NFLEVG,
     &       ZPRE0,PQT0,
     &       ZGP(1,MFSNNU0),ZGP(1,MTRENU0),ZGP(1,MWRENU0),
     &       ZGP(1,MVFITM),ZGP(1,MVFVEG),
     &       ZQS)
          ENDIF

          CALL APLPARS (IST,IEND,NPROMA,1,NFLEVG,NTSSG,
     &     ZPHI0,ZPRE0,ZPHIF0,ZPRE0F,ZDELP0(1,1),ZRDELP0,
     &     PUT0,PVT0,PTT0,PQT0,ZCVGQ,
     &     ZGP(1,MFSNNU0),ZGP(1,MTRENU0),ZQS,
     &     ZGP1(1,MTRENU1),ZQS1,
     &     ZGP(1,MVFGETRL),ZGP(1,MVFITM),ZGP(1,MVFVEG),
     &     ZGP(1,MVFZ0F),ZGP(1,MVFVRLAN),ZGP(1,MVFVRLDI),
     &     ZGP(1,MVFALBF),ZGP(1,MVFEMISF),ZMU0,PGM,
     &     PAC,PCOR,
     &     PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,
     &     PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,
     &     PRAT4C,PRAT4N,PRAT5C,PRAT5N,           
     &     ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,
     &     ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,
     &     ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRSO,ZFRTH,
     &     ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV,'APLPARS')
        ELSE
          CALL APLPASSH (IST,IEND,NPROMA,NFLEVG,
     &     ZPRE0,PQT0,
     &     ZGP1(1,MFSNNU1),ZGP1(1,MTRENU1),ZGP1(1,MWRENU1),
     &     ZGP(1,MVFITM),ZGP(1,MVFVEG),
     &     ZQS1)

          IF (.NOT.LLDIAB) THEN
            CALL APLPASSH (IST,IEND,NPROMA,NFLEVG,
     &       ZPRE9,ZQT9,
     &       ZGP(1,MFSNNU9),ZGP(1,MTRENU9),ZGP(1,MWRENU9),
     &       ZGP(1,MVFITM),ZGP(1,MVFVEG),
     &       ZQS)
          ENDIF

          CALL APLPARS (IST,IEND,NPROMA,1,NFLEVG,NTSSG,
     &     ZPHI9,ZPRE9,ZPHIF9,ZPRE9F,ZDELP9(1,1),ZRDELP9,
     &     ZUT9,ZVT9,ZTT9,ZQT9,ZCVGQ,
     &     ZGP(1,MFSNNU9),ZGP(1,MTRENU9),ZQS,
     &     ZGP1(1,MTRENU1),ZQS1,
     &     ZGP(1,MVFGETRL),ZGP(1,MVFITM),ZGP(1,MVFVEG),
     &     ZGP(1,MVFZ0F),ZGP(1,MVFVRLAN),ZGP(1,MVFVRLDI),
     &     ZGP(1,MVFALBF),ZGP(1,MVFEMISF),ZMU0,PGM,
     &     PAC,PCOR,
     &     PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,
     &     PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,
     &     PRAT4C,PRAT4N,PRAT5C,PRAT5N,           
     &     ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,
     &     ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,
     &     ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,ZFRSO,ZFRTH,
     &     ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV,'APLPARS')
        ENDIF
      ENDIF

!     6. 4  Store the model trajectory at t-dt
!           ----------------------------------

      IF ((LTRAJPS.OR.LIOTRPS).AND..NOT.LLADNMI) THEN
        IFIELDS=NG3D95*NFLEVG+NG2D95
        CALL WRPHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,
     &   ZUT9,ZVT9,ZTT9,ZQT9,ZSPT9)
        IF (LNHDYN) THEN
          INHFIELDS=NG3NH95*NFLEVG
          CALL WRNHTRAJM(NSTEP,IST,IEND,KSTGLO,IPCT,INHFIELDS,
     &                   ZSPD9,ZSVD9,ZVORT9,ZDIVT9,ZUT9L,ZVT9L)
        ENDIF
        CALL WRPHTRSF(NSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,
     &   ZQS,ZGP(1,MTRENU9),ZGP(1,MFSNNU9))
      ENDIF

!     ------------------------------------------------------------------


!*    6.5   Cumul des tendances physiques (NMI diabatique)
!*          (Accumulation of diabatic tendencies, for diab. NMI)

      IF (LLDIAB.AND..NOT.LLADNMI) THEN
        IF(LACUMTND) THEN

          LLTEND= LEZERO .OR. .NOT.LEPHYS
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
                    PB2(JROF,ILL2,IB2)=PLT0(JROF,JLEV)+PB1(JROF,ILL1,
     &               IB1)
                  ENDIF
                  IF(LSPI.OR.LGPI) THEN
                    PB2(JROF,ILI2,IB2)=PIT0(JROF,JLEV)+PB1(JROF,ILI1,
     &               IB1)
                  ENDIF
                ELSE
                  PB2(JROF,ILU2,IB2)=ZUT9(JROF,JLEV)+PB1(JROF,ILU1,IB1)
                  PB2(JROF,ILV2,IB2)=ZVT9(JROF,JLEV)+PB1(JROF,ILV1,IB1)
                  PB2(JROF,ILT2,IB2)=ZTT9(JROF,JLEV)+PB1(JROF,ILT1,IB1)
                  PB2(JROF,ILQ2,IB2)=ZQT9(JROF,JLEV)+PB1(JROF,ILQ1,IB1)
                  IF(LSPL.OR.LGPL) THEN
                    PB2(JROF,ILL2,IB2)=ZLT9(JROF,JLEV)+PB1(JROF,ILL1,
     &               IB1)
                  ENDIF
                  IF(LSPI.OR.LGPI) THEN
                    PB2(JROF,ILI2,IB2)=ZIT9(JROF,JLEV)+PB1(JROF,ILI1,
     &               IB1)
                  ENDIF
                ENDIF
              ENDDO
            ENDDO
          ENDIF
          IF (LTWOTL) THEN
!         This has also not been fixed for NDPSFI=1
!              (ZPRE2,ZSDFI2,ZSDIV2 don't exist as arrays !) 
            CALL CPACTND0(IST,IEND,
     &        PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2T1,IB2),
     &        PB2(1,MSLB2Q1,IB2),PB2(1,MSLB2L1,IB2),PB2(1,MSLB2I1,IB2),
     &        PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,
     &        ZPRE2,ZSDFI2,ZSDIV2,ZTENDU,ZTENDV,ZTENDT,ZTNDPS,LLTEND)
          ELSE
            CALL CPACTND0(IST,IEND,
     &        PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2),PB2(1,MSLB2T1,IB2),
     &        PB2(1,MSLB2Q1,IB2),PB2(1,MSLB2L1,IB2),PB2(1,MSLB2I1,IB2),
     &        ZUT9,ZVT9,ZTT9,ZQT9,ZLT9,ZIT9,
     &        ZPRE0,ZSDFI0,ZSDIV0,ZTENDU,ZTENDV,ZTENDT,ZTNDPS,LLTEND)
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
            CALL CPACTND1(KGL1,KGL2,IST,IEND,IPCT,KWORK,PWORK,
     &                    ZTENDU,ZTENDV,ZTENDT,ZTNDPS)
          ENDIF

        ENDIF


!*    6.6   ozone variable

        IF (LOZONE) THEN
          IDEBOZ=(IOZONE-1)*NFLEVG
          IDEBOZ1=(IOZONE-1)*(NFLEVG+2)
          IF (LSLAG) THEN
            IF (LTWOTL) THEN
              CALL CPOZO (NPROMA,IST,IEND,NFLEVG,ZDTPHY,ZFCHOZ,
     &         PB1(1,MSLB1SV9+1+IDEBOZ1,IB1),ZRDELP0)
            ELSE
              CALL CPOZO (NPROMA,IST,IEND,NFLEVG,ZDTPHY,ZFCHOZ,
     &         PB1(1,MSLB1SV9+1+IDEBOZ1,IB1),ZRDELP9)
            ENDIF
          ELSE
            CALL CPOZO (NPROMA,IST,IEND,NFLEVG,ZDTPHY,ZFCHOZ,
     &       PB2(1,MSLB2SV1+IDEBOZ,IB2), ZRDELP9 )
          ENDIF
        ENDIF


!*    6.7   surface specific humidity necessary to compute the vertical
!           advection of q in the case "delta m=1" (t-dt physics only).
!           (This hasn't been fixed for LTWOTL yet)

        IF (NDPSFI.EQ.1) THEN
          CALL CPQSOL(NPROMA,IST,IEND,ZPRE0,ZGP(1,MTRENU0),
     &     ZQS,ZQSATS,ZQSOL)
        ENDIF
      ENDIF

!     6. 8 Comput.of right hand side of the equations for simpl.physics
!            ------------------------------------------------------------


      IF (LSIMPH.AND..NOT.LLADNMI) THEN

        TSPHY = MAX(ZDTPHY,1.)

!       6. 8. 1 Computation of tendencies T,u,v and Q
!               -------------------------------------

        IF (LTWOTL) THEN
          CALL CPTENDSM (NPROMA,IST,IEND,NFLEVG,
     &     ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,
     &     ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,
     &     ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,
     &     ZFRSO,ZFRTH,
     &     ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,
     &     ZSTRTU,ZSTRTV,
     &     ZRDELP0,ZPHIF0,
     &     PUT0,PVT0,PTT0,PQT0,
     &     ZQS,ZGP(1,MTRENU0),POROG,
     &     ZTENDU,ZTENDV,ZTENDH,ZTENDQ,
     &     ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,
     &     ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN)
        ELSE
          CALL CPTENDSM (NPROMA,IST,IEND,NFLEVG,
     &     ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS,
     &     ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,
     &     ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN,
     &     ZFRSO,ZFRTH,
     &     ZSTRCU,ZSTRCV,ZSTRDU,ZSTRDV,
     &     ZSTRTU,ZSTRTV,
     &     ZRDELP9,ZPHIF9,
     &     ZUT9,ZVT9,ZTT9,ZQT9,
     &     ZQS,ZGP(1,MTRENU9),POROG,
     &     ZTENDU,ZTENDV,ZTENDH,ZTENDQ,
     &     ZFHPCL,ZFHPCN,ZFHPSL,ZFHPSN,
     &     ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN)
        ENDIF

!       6. 6. 2 Computation of evolution of T, u, v and Q
!               -----------------------------------------

        IF (LSLAG) THEN
          IF (LTWOTL) THEN
            CALL CPUTQYS (NPROMA,IST,IEND,NFLEVG,ZDTPHY,
     &       ZTENDH,ZTENDQ,ZTENDU,ZTENDV,
     &       ZCP0,ZDELP0(1,1),PTT0,PUT0,PVT0,
     &       ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &       PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
          ELSE
            CALL CPUTQYS (NPROMA,IST,IEND,NFLEVG,ZDTPHY,
     &       ZTENDH,ZTENDQ,ZTENDU,ZTENDV,
     &       ZCP9,ZDELP9(1,1),ZTT9,ZUT9,ZVT9,
     &       ZFDIS,PB1(1,MSLB1T9+1,IB1),PB1(1,MSLB1Q9+1,IB1),
     &       PB1(1,MSLB1U9+1,IB1),PB1(1,MSLB1V9+1,IB1))
          ENDIF
        ELSE

          CALL CPUTQYS (NPROMA,IST,IEND,NFLEVG,ZDTPHY,
     &     ZTENDH,ZTENDQ,ZTENDU,ZTENDV,
     &     ZCP9,ZDELP9(1,1),ZTT9,ZUT9,ZVT9,
     &     ZFDIS,PB2(1,MSLB2T1,IB2),PB2(1,MSLB2Q1,IB2),
     &     PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2))
        ENDIF

      ENDIF


!     ------------------------------------------------------------------

!*       7.    Dynamics.
!              ---------


      IF(LSLAG) THEN

!*    7.1   Semi-lagrangian scheme

        CALL LACDYN (CDCONF, NPROMA, NPROMNH, IST, IEND, NFPASS, ZDT
     &   ,ZUT9   ,ZVT9   ,ZTT9   ,ZQT9   ,ZO3T9  ,ZLT9
     &   ,ZIT9   ,ZAT9   ,ZSVT9  ,ZSVD9  ,ZSPD9
     &   ,ZDIVT9 ,ZZSPT9 ,ZTT9L  ,ZTT9M  ,ZSPD9L ,ZSPD9M
     &   ,ZSPT9L ,ZSPT9M ,ZPRE9
     &   ,ZLHU9  ,ZLHV9
     &   ,PUT0   ,PVT0   ,PTT0   ,PQT0   ,PO3T0  ,PLT0 ,PIT0 ,PAT0
     &   ,PSVT0  ,PSVD0  ,PSPD0  ,PDIVT0 ,PSPT0
     &   ,PTT0L  ,PTT0M  ,PSPD0L ,PSPD0M ,ZSPT0L ,ZSPT0M 
     &   ,ZPRE0  ,ZPRE0F ,ZLHU0  ,ZLHV0
     &   ,PVORT0 ,PUT0L  ,PVT0L
     &   ,ZKAP0  ,ZDELP9
     &   ,ZLNPR0 ,ZLNPR9 ,ZALPH0 ,ZRRED0 ,ZRTR0
     &   ,ZDELP0 ,ZRDELP0,ZEVEL0 ,ZVVEL0 ,ZSGRTL,ZSGRTM
     &   ,ZGPHL  ,ZGPHM  ,ZGRAWL ,ZGRAWM
     &   ,PGM    ,PRCORI ,PGOMVRL,PGOMVRM
     &   ,PRATATX,PRATATH,POROG  ,POROGL ,POROGM
     &   ,POROGLL,POROGMM,POROGLM
     &   ,ZGP(1,MTRENU0) ,ZQSOL
     &   ,ZEDOTT9,ZUNLT9 ,ZVNLT9 ,ZTNLT9 ,ZSPNLT9
     &   ,ZSVDNLT9,ZSPDNLT9,ZYNLT9
     &   ,PB1(1,MSLB1U9,IB1) ,PB1(1,MSLB1V9,IB1) ,PB1(1,MSLB1T9,IB1)
     &   ,PB1(1,MSLB1Q9,IB1) ,PB1(1,MSLB1O39,IB1),PB1(1,MSLB1L9,IB1)
     &   ,PB1(1,MSLB1I9,IB1) ,PB1(1,MSLB1A9,IB1)
     &   ,PB1(1,MSLB1SV9,IB1),PB1(1,MSLB1C9,IB1)
     &   ,PB1(1,MSLB1VD9,IB1),PB1(1,MSLB1PD9,IB1)
     &   ,PB1(1,MSLB1U0,IB1) ,PB1(1,MSLB1V0,IB1) ,PB1(1,MSLB1T0,IB1)
     &   ,PB1(1,MSLB1Q0,IB1) ,PB1(1,MSLB1C0,IB1) ,PB1(1,MSLB1SP9,IB1)
     &   ,PB1(1,MSLB1VD0,IB1),PB1(1,MSLB1PD0,IB1),PB1(1,MSLB1Y9,IB1)
     &   ,PB1(1,MSLB1SP0,IB1)
     &   ,PB1(1,MSLB1UZ9,IB1),PB1(1,MSLB1VZ9,IB1)
     &   ,PB1(1,MSLB1TZ9,IB1),PB1(1,MSLB1QZ9,IB1),PB1(1,MSLB1O3Z9,IB1)
     &   ,PB1(1,MSLB1LZ9,IB1),PB1(1,MSLB1IZ9,IB1),PB1(1,MSLB1AZ9,IB1)
     &   ,PB1(1,MSLB1SVZ9,IB1)
     &   ,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)
     &   ,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2L1,IB2) ,PB2(1,MSLB2I1,IB2)
     &   ,PB2(1,MSLB2A1,IB2) ,PB2(1,MSLB2O31,IB2)
     &   ,PB2(1,MSLB2SV1,IB2),PB2(1,MSLB2SP1,IB2)
     &   ,PB2(1,MSLB2VD1,IB2),PB2(1,MSLB2PD1,IB2),PB2(1,MSLB2Y1,IB2)
     &   ,PB1(1,MSLB1UR0,IB1),PB1(1,MSLB1VR0,IB1),PB1(1,MSLB1WR0,IB1)
     &   ,PB1(1,MSLB1UR9,IB1),PB1(1,MSLB1VR9,IB1)
     &   ,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2),PB2(1,MSLB2TSI,IB2)
     &   ,PB2(1,MSLB2VDSI,IB2),PB2(1,MSLB2PDSI,IB2)
     &   ,PB2(1,MSLB2SPSI,IB2)
     &   ,PB2(1,MSLB2URL,IB2) ,PB2(1,MSLB2VRL,IB2) ,PB2(1,MSLB2WRL,IB2)
     &   )

      ELSE

!*    7.2   Eulerian.

        IF(LNHDYN) THEN
          CALL GNHDYN(CDCONF
     &     ,NPROMA,IST,IEND,NFPASS,ZDT
     &     ,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)
     &     ,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2L1,IB2) ,PB2(1,MSLB2I1,IB2)
     &     ,PB2(1,MSLB2PD1,IB2),PB2(1,MSLB2VD1,IB2),PB2(1,MSLB2SP1,IB2)
     &     ,PB2(1,MSLB2SV1,IB2)
     &     ,PUT0,PVT0,PTT0,PQT0,PLT0,PIT0,PVORT0,PDIVT0,PSVT0
     &     ,ZGP(1,MTRENU0)
     &     ,ZQSOL,PUT0L,PVT0L,PTT0L,PQT0L,ZSPT0L,PSVT0L,POROGL,POROGM
     &     ,PTT0M,PQT0M,ZSPT0M,PSVT0M,POROGLL,POROGMM,POROGLM
     &     ,PSPD0,PSVD0,ZD3Y,ZRRED0,ZLHU0,ZLHV0
     &     ,PSPD0L,PSPD0M,PSVD0L,PSVD0M,PLT0L,PLT0M,PIT0L,PIT0M
     &     ,ZUT9,ZVT9,ZDIVT9,ZTT9,ZSPD9,ZSVD9,ZLHU9,ZLHV9
     &     ,ZTT9L,ZSPT9L,ZSPD9L,ZSVD9L,ZTT9M,ZSPT9M,ZSPD9M,ZSVD9M
     &     ,PRCORI,PGM,PRATATH,PRATATX,ZSDFI0,ZKENE0,ZEVEL0,ZVVEL0
     &     ,ZSGRTL,ZSGRTM,ZGPHL,ZGPHM,ZGRAWL,ZGRAWM
     &     ,ZPRE0,ZPRE0F,ZRDELP0,ZLNPR0,ZLNPR9,ZALPH0
     &     ,ZRTR0,ZKAP0
     &     ,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2),PB2(1,MSLB2TSI,IB2)
     &     ,PB2(1,MSLB2SPSI,IB2),PB2(1,MSLB2PDSI,IB2)
     &     ,PB2(1,MSLB2VDSI,IB2))

        ELSE
          CALL CPDYN(CDCONF
     &     ,NPROMA,IST,IEND,ZDT
     &     ,PB2(1,MSLB2U1,IB2) ,PB2(1,MSLB2V1,IB2) ,PB2(1,MSLB2T1,IB2)
     &     ,PB2(1,MSLB2Q1,IB2) ,PB2(1,MSLB2O31,IB2),PB2(1,MSLB2L1,IB2) 
     &     ,PB2(1,MSLB2I1,IB2) ,PB2(1,MSLB2SP1,IB2),PB2(1,MSLB2PD1,IB2)
     &     ,PB2(1,MSLB2VD1,IB2)
     &     ,ZSDFI0,ZPRE0,ZEVEL0,PGM
     &     ,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PSPD0,PSVD0
     &     ,ZRDELP0,ZKAP0,PRATATH,PRATATX,ZKENE0,ZSPT0L,ZSPT0M
     &     ,ZVVEL0,ZSGRTL,ZSGRTM,PEVT0
     &     ,PVORT0,PRCORI
     &     ,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M
     &     ,PIT0L,PIT0M,PSPD0L,PSVD0L,PSPD0M,PSVD0M
     &     ,ZDIVT9,PDIVT0,PUT0L,PVT0L
     &     ,ZSPT9L,ZSPT9M,ZTT9L,ZTT9M
     &     ,NFPASS,PB2(1,MSLB2SV1,IB2),PSVT0,PSVT0L,PSVT0M
     &     ,ZGP(1,MTRENU0),ZQSOL
     &     ,PB2(1,MSLB2USI,IB2),PB2(1,MSLB2VSI,IB2),PB2(1,MSLB2TSI,IB2)
     &     ,PB2(1,MSLB2SPSI,IB2),PB2(1,MSLB2PDSI,IB2)
     &     ,PB2(1,MSLB2VDSI,IB2))
        ENDIF

!     7.3 SIMPLE PHYSICS.
!     -------------------
!        (Not yet fixed up for LTWOTL=.TRUE.)

        IF (.NOT.LLADNMI.AND..NOT.(LMPHYS.OR.LEPHYS).AND.LSPHLC) THEN
          IF(NVDFLC.EQ.1) THEN
            CALL VDIFLCZ (IST,IEND,NPROMA,NFLEVG
     &       ,ZDT
     &       ,ZGP(1,MVFITM)
     &       ,ZPHI0
     &       ,ZPHIF0,ZCP0,ZR0,ZRDELP0
     &       ,PUT0,PVT0,PTT0,ZPRE0
     &       ,ZUT9,ZVT9,ZTT9
     &       ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2)
     &       ,PB2(1,MSLB2T1,IB2))
          ELSEIF (NVDFLC.EQ.2) THEN
            CALL VDIFLCZ1 (IST,IEND,NPROMA,NFLEVG
     &       ,ZDT
     &       ,ZGP(1,MVFITM)
     &       ,ZPHI0
     &       ,ZPHIF0,ZCP0,ZR0,ZRDELP0
     &       ,PUT0,PVT0,PTT0,ZPRE0
     &       ,PB2(1,MSLB2U1,IB2),PB2(1,MSLB2V1,IB2)
     &       ,PB2(1,MSLB2T1,IB2))
          ENDIF
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       8.    DIAGNOSTICS:
!              ------------

!        8.0: ZONAL DIAGNOSTICS.


! NO ZONAL DIAGNOSTICS IF NNMI ITERATION.

      IF (.NOT.LLADNMI .AND. CDCONF.NE.'M' .AND. CDCONF.NE.'X'
     &    .AND. .NOT.LMESSP) THEN
        IF (LZDIDY.AND.MOD(NSTEP,NFRZDY).EQ.0) THEN
          CALL ZODIDY(NPROMA,IST,IEND,NFLEVG,KGL1,KGL2,NSTABUF(KGL1)
     &              ,PGM,ZEVEL0,ZVVEL0,ZPRE0F,ZKENE0
     &              ,PDIVT0,ZRDELP0)
        ENDIF

        IF (LZDIFI.AND.MOD(NSTEP,NFRZFI).EQ.0.AND.LLDIAB) THEN
          CALL ZODIFI(NPROMA,IST,IEND,NFLEVG,NFPASS,KGL1,KGL2
     &              ,NSTABUF(KGL1),PGM
     &               ,PVORT0,PDIVT0,PUT0,PVT0,PTT0,PQT0,PSVT0
     &               ,ZDELP0,ZCP0,POROG,ZPRE0(1,NFLEVG)
     &               ,ZNEB,ZQICE,ZQLI,ZRH)
        ENDIF

        IF (LZDIGI.AND.MOD(NSTEP,NFRZGI).EQ.0) THEN
          IF (LVOR) THEN
            CALL GPPVO(NPROMA,IST,IEND,NFLEVG,ZPRE0F,ZRDELP0,
     &                 ZKAP0,PRCORI,PVORT0,
     &                 PUT0,PVT0,PTT0,
     &                 PTT0M,PTT0L,
     &                 ZPRE0(1,NFLEVG),ZPRE0M,ZPRE0L,ZPVO0,ZTETA0)
          ELSE
            CALL GPTET(NPROMA,IST,IEND,NFLEVG,ZPRE0F,PTT0,ZKAP0,ZTETA0)
          ENDIF
          CALL ZODIGI(NPROMA,IST,IEND,NFLEVG,KGL1,KGL2,NSTABUF(KGL1)
     &              ,ZDELP0(1,1),PGM,PGEMU,PGECLO,PGESLO
     &               ,ZPHIF0,ZKENE0,ZR0
     &               ,PTT0,ZTETA0,ZCP0,PUT0,PVT0,ZPVO0)
        ENDIF

        IF (LZDIFF.AND.LLDIAB) THEN
          CALL ZODIFF(NPROMA,IST,IEND,NFLEVG,KGL1,KGL2,NSTABUF(KGL1),PGM
     &     ,ZDIFCQ,ZDIFCS,ZDIFTQ,ZDIFTS
     &     ,ZFPLCL,ZFPLCN,ZFPLSL,ZFPLSN
     &     ,ZFHP,ZFDIS
     &     ,ZFRSO ,ZFRTH ,ZSTRCU,ZSTRCV
     &     ,ZSTRDU,ZSTRDV,ZSTRTU,ZSTRTV
     &     ,ZFCQNG,ZSTRMU,ZSTRMV,ZFRMH ,ZFCHOZ)
        ENDIF

      ENDIF

!        8.1: DIAGNOSTICS BY HORIZONTAL AREAS DDH.


      IF (NSTEP.GE.0.AND.LSDDH.AND..NOT.LINITER.AND.CDCONF.NE.'X') THEN
        IF(LAGPHY.OR..NOT.LLDIAB) THEN
          LLPHY=.FALSE.
          CALL GPRH(NPROMA,IST,IEND,NFLEVG,
     &     1.0,0.0,PQT0,PTT0,ZPRE0F,ZQSAT,ZRH)

          DO JROF=IST,IEND
            ZDUM1(JROF)=0.0
          ENDDO

          IF(LGPA) THEN
            DO JLEV=1,NFLEVG
              DO JROF=IST,IEND
                ZNEB(JROF,JLEV)=PAT0(JROF,JLEV)
              ENDDO
            ENDDO
          ENDIF

!           COMP. OF DYNAMICAL VARIABLES AND FLUX/TENDENCIES

          CALL CPDYDDH (NPROMA,IST,IEND,NFLEVG,NFPASS,
     &     IVDHGO,IVDHJ,
     &     PGEMU, PGSQM2, PGELAM,
     &     PGNORDL,PGNORDM,PRCORI,
     &     PRATATH,PRATATX,
     &     ZDELP0(1,1),ZR0,ZRTGR0,ZSGRTL,ZSGRTM,
     &     ZCP0,ZPHI0,ZPHIF0,ZVVEL0,ZSDIV0,
     &     PDIVT0, ZDIVP0, PUT0, PVT0, PTT0, PQT0, ZKENE0,
     &     PVORT0, PUT0L, PVT0L,
     &     PTT0L, PTT0M, PQT0L, PQT0M,
     &     ZRT0L, ZRT0M, POROGL, POROGM, ZLNPR0,
     &     ZPRE0L, ZPRE0M, ZPRE0F, ZPRE0,
     &     ZEVEL0, PB2(1,MSLB2VVEL,IB2),
     &     ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,
     &     ZDUM1, ZDUM1, ZDUM1, ZRH, ZNEB,
     &     ZQLI,ZQICE,PLT0L,PLT0M,PIT0L,PIT0M,PSVT0,
     &     ZUZGEO, ZVMGEO, ZDHCV, ZENTRA, ZENTRV)
        ELSE
          IF(.NOT.(LMPHYS.OR.LEPHYS)) THEN
            LLPHY=.FALSE.
            CALL GPRH(NPROMA,IST,IEND,NFLEVG,
     &       1.0,0.0,PQT0,PTT0,ZPRE0F,ZQSAT,ZRH)
          ELSE
            LLPHY=.TRUE.
          ENDIF
          CALL CPDYDDH (NPROMA,IST,IEND,NFLEVG,NFPASS,
     &     IVDHGO,IVDHJ,
     &     PGEMU, PGSQM2, PGELAM,
     &     PGNORDL,PGNORDM,PRCORI,
     &     PRATATH,PRATATX,
     &     ZDELP0(1,1),ZR0,ZRTGR0,ZSGRTL,ZSGRTM,
     &     ZCP0,ZPHI0,ZPHIF0,ZVVEL0,ZSDIV0,
     &     PDIVT0, ZDIVP0, PUT0, PVT0, PTT0, PQT0, ZKENE0,
     &     PVORT0, PUT0L, PVT0L,
     &     PTT0L, PTT0M, PQT0L, PQT0M,
     &     ZRT0L, ZRT0M, POROGL, POROGM, ZLNPR0,
     &     ZPRE0L, ZPRE0M, ZPRE0F, ZPRE0,
     &     ZEVEL0, PB2(1,MSLB2VVEL,IB2),
     &     ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,
     &     ZDIFTQ(1,NFLEVG), ZQS, ZGP(1,MTRENU0), ZRH, ZNEB,
     &     ZQLI,ZQICE,PLT0L,PLT0M,PIT0L,PIT0M,PSVT0,
     &     ZUZGEO, ZVMGEO, ZDHCV, ZENTRA, ZENTRV)

!           COMP. OF PHYS. FIELDS AND SURFACE FLUXES

          IF(LMPHYS.OR.LEPHYS)
     &     CALL CPPHDDH (NPROMA,IST,IEND,NFLEVG,.TRUE.,
     &     PGNORDL, PGNORDM, ZUZGEO, ZVMGEO,
     &     PGEMU, PGSQM2, PGELAM,
     &     ZPHI9, ZPHIF9, ZPRE9F, ZALPH9,
     &     ZDELP9(1,1), ZLNPR9, ZRDELP9,
     &     ZTT9, ZQT9, ZCP9, ZCVGQ, ZR9,
     &     ZGP(1,MFSNNU0),ZGP(1,MTSLNU0),ZGP(1,MTRENU0),
     &     ZGP(1,MQLINU0), ZGP(1,MWRENU0),
     &     PTT0,
     &     ZGP(1,MVFALBF), ZGP(1,MVFEMISF), ZGP(1,MVFGETRL),
     &     ZGP(1,MVFITM),ZGP(1,MVFVEG),ZGP(1,MVFZ0F),
     &     ZDIFCQ, ZDIFCS, ZDIFTQ, ZDIFTS, ZFCQNG,
     &     ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN, ZFRSO, ZFRTH,
     &     ZFHPCL, ZFHPCN, ZFHPSL, ZFHPSN,
     &     ZSTRCU, ZSTRCV, ZSTRDU, ZSTRDV, ZSTRTU, ZSTRTV,
     &     ZLH, ZLSCPE, ZNEB, ZQLI, ZQSAT, ZQW, ZTW,
     &     ZALB, ZCD, ZCDN, ZCH, ZEMIS, ZCT,
     &     ZFCHSP, ZFCLL, ZFCLN, ZFCS, ZFEVL, ZFEVN, ZFLWSP,
     &     ZFONTE, ZGZ0, ZNEIJ, ZQS, ZQSATS, ZRUISP, ZRUISS,
     &     ZUCLS, ZVCLS, ZTCLS, ZQCLS,
     &     ZENTRA, ZENTRV,
     &     ZDIFTQL,ZDIFTQI,ZDIFCQL,ZDIFCQI,ZFCQLNG,ZFCQING,
     &     ZFHSCL,ZFHSCN,ZFHSSL,ZFHSSN,
     &     ZFCCQL,ZFCCQN,ZFCSQL,ZFCSQN,
     &     ZDHCV,ZDHCS,IVDHGO,IVDHJ)
        ENDIF

!        STORE/ACCUM. IN HORIZONTAL MEAN ARRAYS

        IF (LHDREP) THEN
          IPROC=KPROC-NDGSA+1
        ELSE
          IPROC=IGPTSK
        ENDIF
        LLDYN=.TRUE.
        CALL CPCUDDH (NPROMA,IST,IEND,IPROC,IDDHI,ZDHSF,
     &   ZDHCV,ZDHCS,LLDYN,LLPHY)

      ENDIF

      CALL GPINISLB9(IST,IEND,LLADNMI
     & ,PUT0   ,PVT0    ,PTT0   ,PQT0  ,PO3T0 ,PLT0  ,PIT0 ,PAT0 
     & ,ZSPT0
     & ,ZUT9   ,ZVT9    ,ZTT9   ,ZQT9  ,ZO3T9 ,ZLT9  ,ZIT9 ,ZAT9 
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

        IF (LCUD) THEN
          IBFLB = NFLDSLB1 - NBFLDA
        ELSE
          IBFLB = NFLDSLB1
        ENDIF

        CALL EXTMERB(KGL1,KGL2,NPROMA,IBFLB,NDGSA,NDGEN,NSTABUF,
     &   NLOEN,PB1(1,MSLBUF1,IB1))

        IF (LCUD) THEN
          CALL LACUDL(NPROMA,KGL1,KGL2,NBFLDA,NSTABUF(KGL1)
     &     ,NLOEN(KGL1),NDLSUR,RCUDWL
     &     ,PB1(1,MSLBUF1,IB1),PB1(1,MSLB1DER,IB1))
          CALL EXTMERB(KGL1,KGL2,NPROMA,NBFLDA
     &     ,NDGSA,NDGEN,NSTABUF, NLOEN
     &     ,PB1(1,MSLB1DER,IB1))
        ENDIF

        IF(NDGSUR.GT.0) THEN

          DO JGL=KGL1,KGL2

            CALL INIPEX(JGL,NDGL,NDGSUR,IX,IY)

            IF(IX.NE.-999)THEN
              IPCTY=NLATPBF(IY)
              IUSEY=NSLBCT(5,IPCTY)
              IB1Y=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,
     &         NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
              CALL EXTPOLB(IX,IY,NPROMA,NFLDSLB1,NSTABUF,NLOEN(IX),
     &         PB1(1,MSLBUF1,IB1),PB1(1,MSLBUF1,IB1Y),RPARSL1)

              CALL EXTMERB(IY,IY,NPROMA,NFLDSLB1,NDGSA,NDGEN,
     &         NSTABUF,NLOEN,PB1(1,MSLBUF1,IB1Y))
            ENDIF

          ENDDO

        ENDIF

      ENDIF

!*    9.2   SURFACE FIELDS TIMESTEPPING

! NO TIME-STEPPING FOR SURFACE FIELDS IF ADIABATIC CALL OR NNMI ITERATION.

      IF (.NOT.LLADNMI .AND. CDCONF.NE.'M' .AND. CDCONF.NE.'X'
     &                                              .AND. LLDIAB) THEN
        CALL GPTFP(IST,IEND,ZGP(1,MGP9),ZGP(1,MGP0),ZGP1)
      ENDIF

      IF ((LTRAJPS.OR.LIOTRPS).AND.(NSTEP.EQ.(NSTOP-1))
     &   .AND..NOT.LLADNMI) THEN
        KSTEP=NSTEP+1
        CALL WRPHTRSF(KSTEP,IST,IEND,KSTGLO,IPCT,NG2DS5,
     &   ZQS,ZGP(1,MTRENU9),ZGP(1,MFSNNU9))
      ENDIF


!*       9.3   MAP FACTOR

      IF (.NOT.LAGPHY .AND. .NOT.LLADNMI) THEN
        IFLAG=1
        CALL GPMPFC(IST,IEND,IFLAG,PGM,
     &   PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPD0L,PSPD0M,PSVD0L,PSVD0M,
     &   ZUT9,ZVT9,ZDIVT9,ZTT9L,ZTT9M,ZSPD9L,ZSPD9M,ZSVD9L,ZSVD9M,
     &   PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M,
     &   PIT0L,PIT0M,PSVT0L,PSVT0M,
     &   ZVORT9,ZUT9L,ZVT9L)      
      ENDIF

      IF (.NOT.LLADNMI.AND.(LLDIAB.OR.LSIMPH)) THEN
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
        ENDDO
      ENDIF


!*    9.5   CUMUL OF FLUX DIAGNOSTICS

      IF(LCUMFU.AND..NOT.LINITER.AND.CDCONF.NE.'X'.AND..NOT.LAGPHY)
     &THEN
        CALL CPCFU(IST,IEND,ISTC,IENDC,IPCT,KSTGLO,LLFSTEP,
     &  ZDIFCQ, ZDIFCS, ZDIFTQ, ZDIFTS,
     &  ZFCCQL, ZFCCQN, ZFCSQL, ZFCSQN,
     &  ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,
     &  ZFRMH,ZFRSO, ZFRSOC, ZFRTH, ZFRTHC,ZFDIS(1,NFLEVG),
     &  ZSTRCU, ZSTRCV, ZSTRDU, ZSTRDV, ZSTRTU, ZSTRTV,
     &  ZDELP0(1,1),ZNEB,ZQICE,ZQLI,ZPRE0(1,NFLEVG),ZGP(1,MFSNNU0),
     &  PSVT0,PQT0,ZGP(1,MWRENU0),ZFEVL,ZFEVN,
     &  ZCLCT,ZCLCH,ZCLCM,ZCLCL,ZCLCC,
     &  ZFCLL,ZFCLN,ZFCS,ZFONTE,ZFCHSP,ZFLWSP,ZRUISS,
     &  ZRUISP,ZFEVV,ZFTR,ZRUISL,
     &  ZFRSODS,ZFRSOPS,ZFRSOPT,ZFRTHDS)
      ENDIF

!*    9.5.1 CUMUL OF COUPLED FIELDS

      IF (LMOVPH.AND.CDCONF.NE.'X') THEN
        CALL WMCUM(NPROMA,KGL1,KGL2,IST,IEND,NSTABUF(KGL1),
     &             ZFRTH(1,1,1),KSTGLO)
      ENDIF

      IF(NFRCO.NE.0.AND.CDCONF.NE.'X'.AND..NOT.LAGPHY) THEN
        IF (L2PHYS)THEN
          IF(NPROMB.NE.NPROMA)THEN
            WRITE(NULOUT,'('' ERROR : NPROMB.NE.NPROMA '')')
            CALL ABOR1('CPG: ABOR1 CALLED')
          ENDIF

! THE FLUXES CALCULATED OVER EXTENDED OCEAN ARE CUMULATED FOR THE COUPLER

          ILEVCO=0
          IF(.NOT.LMESSP) THEN
            CALL CUMCOSM (ILEVCO,NPROMA,KGL1,KGL2,NTSSG,
     &       Z2STRDU,Z2STRTU,
     &       Z2STRDV,Z2STRTV,
     &       Z2FRTH,Z2FRSO,
     &       Z2FCLL,Z2FCLN,Z2FCS,
     &       Z2FEVL,Z2FEVN,
     &       Z2FPLCL,Z2FPLCN,
     &       Z2FPLSL,Z2FPLSN,
     &       Z2RUISS,Z2RUISP,Z2FRTHDS,
     &       ZGP(1,MQLINU0),Z2TCLS,ZGP(1,MFSNNU0),ZGP(1,MTRENU0))
          ELSE
            CALL CUMCODM (ILEVCO,IST,IEND,KSTGLO,NTSSG,
     &       Z2STRDU,Z2STRTU,
     &       Z2STRDV,Z2STRTV,
     &       Z2FRTH,Z2FRSO,
     &       Z2FCLL,Z2FCLN,Z2FCS,
     &       Z2FEVL,Z2FEVN,
     &       Z2FPLCL,Z2FPLCN,
     &       Z2FPLSL,Z2FPLSN,
     &       Z2RUISS,Z2RUISP,Z2FRTHDS,
     &       ZGP(1,MQLINU0),Z2TCLS,ZGP(1,MFSNNU0),ZGP(1,MTRENU0))
          ENDIF
        ELSE
          ILEVCO=NFLEVG
          IF(.NOT.LMESSP) THEN
            CALL CUMCOSM (ILEVCO,NPROMA,KGL1,KGL2,NTSSG,
     &       ZSTRDU(1,NFLEVG),ZSTRTU(1,NFLEVG),
     &       ZSTRDV(1,NFLEVG),ZSTRTV(1,NFLEVG),
     &       ZFRTH,ZFRSO,
     &       ZFCLL,ZFCLN,ZFCS,
     &       ZFEVL,ZFEVN,
     &       ZFPLCL(1,NFLEVG),ZFPLCN(1,NFLEVG),
     &       ZFPLSL(1,NFLEVG),ZFPLSN(1,NFLEVG),
     &       ZRUISS,ZRUISP,ZFRTHDS,
     &       ZGP(1,MQLINU0),ZTCLS,ZGP(1,MFSNNU0),ZGP(1,MTRENU0))
          ELSE
            CALL CUMCODM (ILEVCO,IST,IEND,KSTGLO,NTSSG,
     &       ZSTRDU(1,NFLEVG),ZSTRTU(1,NFLEVG),
     &       ZSTRDV(1,NFLEVG),ZSTRTV(1,NFLEVG),
     &       ZFRTH,ZFRSO,
     &       ZFCLL,ZFCLN,ZFCS,
     &       ZFEVL,ZFEVN,
     &       ZFPLCL(1,NFLEVG),ZFPLCN(1,NFLEVG),
     &       ZFPLSL(1,NFLEVG),ZFPLSN(1,NFLEVG),
     &       ZRUISS,ZRUISP,ZFRTHDS,
     &       ZGP(1,MQLINU0),ZTCLS,ZGP(1,MFSNNU0),ZGP(1,MTRENU0))
          ENDIF
        ENDIF
      ENDIF

!*    9.5.2 INTERFACE FOR INSTANTANEOUS FLUXES

      IF (LXFU.AND.LLDIAB .AND. .NOT.LINITER) THEN
        CALL CPXFU(IST,IEND,ISTC,IENDC,IPCT,KSTGLO,LLRESET,
     &   ZDIFCQ, ZDIFCS, ZDIFTQ, ZDIFTS,
     &   ZFPLCL, ZFPLCN, ZFPLSL, ZFPLSN,
     &   ZFRSO , ZFRTH , ZCLCT,
     &   ZSTRCU, ZSTRCV, ZSTRDU, ZSTRDV, ZSTRTU, ZSTRTV,
     &   ZNEB  , ZGP(1,MTRENU0), ZGP(1,MTSLNU0),ZGP(1,MWRENU0),
     &   ZGP(1,MQLINU0), ZGP(1,MFSNNU0),
     &   ZUCLS , ZVCLS , ZTCLS , ZQCLS , ZRHCLS,
     &   ZCLCH,  ZCLCM,  ZCLCL,  ZCLCC,
     &   ZPHIF0(1,NFLEVG), PUT0(1,NFLEVG), PVT0(1,NFLEVG),
     &   PTT0(1,NFLEVG), PQT0(1,NFLEVG),
     &   ZFONTE,ZFCHSP,ZFLWSP,ZFEVL,ZRUISP,ZRUISS,ZFEVV,ZFTR,ZRUISL)
      ENDIF

!*       9.7   TIME FILTER (PART 1)

      CALL GPTF1(IST,IEND,LLLSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,
     & PSPT0M,PLT0,PIT0,PAT0,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,
     & ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZDIVT9,ZTT9L,ZTT9M,ZSVT9,ZZSPT9,
     & ZZSPT9L,
     & ZZSPT9M,ZLT9,ZIT9,ZAT9,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M,
     & PVORT0,PUT0L,PVT0L,ZVORT9,ZUT9L,ZVT9L)

!*       9.8   WRITE TO WORK FILES

      LLWRITE=.NOT.LLLSTEP
      IF(LLWRITE) THEN
        CALL SC2WRT9(ISTC,IENDC,KSTGLO,IPCT,IFLDT9
     &   ,ZDIVT9,ZUT9,ZVT9,ZTT9,ZQT9,ZO3T9,ZLT9,ZIT9,ZAT9,ZSVT9,ZZSPT9
     &   ,ZTT9L,ZTT9M,ZZSPT9L,ZZSPT9M
     &   ,ZSPD9,ZSVD9,ZSPD9L,ZSVD9L,ZSPD9M,ZSVD9M
     &   ,ZEDOTT9,ZUNLT9,ZVNLT9,ZTNLT9,ZSPNLT9,ZSVDNLT9,ZSPDNLT9,ZYNLT9
     &   ,ZVORT9,ZUT9L,ZVT9L)
      ENDIF

      IF ((LLDIAB.OR.LSPHLC.OR.LSIMPH).AND. .NOT.LLADNMI) THEN
        IF (CDCONF.NE.'M'.AND.CDCONF.NE.'X') THEN
          CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &     GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &     ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)
        ENDIF
        IF (ALLOCATED(ZGP)) THEN
          DEALLOCATE(ZGP)
          IF (LALLOPR) WRITE(NULOUT,9991) 'ZGP      '
        ENDIF 

      ENDIF

      IF(LNHDYN) THEN
        DO JLEV=1, NFLEVG
          DO JROF=IST,IEND
            PSPD0 (JROF,JLEV) = ZD3Y  (JROF,JLEV  )
            PSVD0 (JROF,JLEV) = ZRRED0(JROF,JLEV  )
            PSPD0L(JROF,JLEV) = ZGPHL (JROF,JLEV-1)
            PSPD0M(JROF,JLEV) = ZGPHM (JROF,JLEV-1)
            PSVD0L(JROF,JLEV) = ZWW0  (JROF,JLEV  )
          ENDDO
        ENDDO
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
