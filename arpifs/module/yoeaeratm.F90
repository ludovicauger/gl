MODULE YOEAERATM

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    ** *YOEAERATM* - CONTROL PARAMETERS FOR AEROSOLS IN THE ATMOSPHERE
!     ------------------------------------------------------------------

TYPE :: TEAERATM
INTEGER(KIND=JPIM) :: NAERCONF
INTEGER(KIND=JPIM) :: NINIDAY   
INTEGER(KIND=JPIM) :: NXT3DAER
INTEGER(KIND=JPIM) :: NDD1, NSS1
INTEGER(KIND=JPIM) :: NBCOPTP, NDDOPTP, NOMOPTP, NSSOPTP, NSUOPTP
INTEGER(KIND=JPIM) :: NVISWL
INTEGER(KIND=JPIM) :: NDRYDEP
INTEGER(KIND=JPIM) :: NWHTDDEP, NTDDEP, NINDDDEP(18)
INTEGER(KIND=JPIM) :: NWHTSCAV, NTSCAV, NINDSCAV(18)
INTEGER(KIND=JPIM) :: NWHTSEDM, NTSEDM, NINDSEDM(18)
INTEGER(KIND=JPIM) :: NWHTWDEP, NTWDEP, NINDWDEP(18)

REAL(KIND=JPRB) :: RGRATE
REAL(KIND=JPRB) :: RMASSE(18)

REAL(KIND=JPRB) :: REPSCAER

LOGICAL :: LAERCLIMG, LAERCLIMZ, LAERCLIST, LAERDRYDP, LAERHYGRO, LAERLISI 
LOGICAL :: LAERNGAT , LAERSCAV , LAERSEDIM, LAERSURF , LAERELVS , LAER6SDIA
LOGICAL :: LAERGTOP , LAERRAD  , LAERCCN  , LAEROPT(9),LAERINIT , LAERVOL
LOGICAL :: LAERCSTR , LAERDIAG1, LAERDIAG2, LAERRRTM , LAERUVP
LOGICAL :: LAEREXTR , LAERGBUD , LAERPRNT
LOGICAL :: LAERSCAV_CHEM 
LOGICAL :: LAERSOA_CHEM 
LOGICAL :: LSEASALT_RH80

! Pre-computed conversion factors according to LSEASALT_RH80.
! Computed in SU_AERW after reading namelist and calling SU_AERP
! to initialise growth tables.
REAL(KIND=JPRB) :: RSS_DRY_DIAFAC, RSS_DRY_DENSFAC, RSS_DRY_MASSFAC
REAL(KIND=JPRB) :: RSS_RH80_DIAFAC, RSS_RH80_DENSFAC, RSS_RH80_MASSFAC

LOGICAL :: LAERNITRATE
!----------------------------------------------------------------------------
CONTAINS
  PROCEDURE, PASS :: PRINT => PRINT_CONFIGURATION 
END TYPE TEAERATM
!============================================================================

TYPE(TEAERATM), POINTER :: YREAERATM => NULL()

!     ------------------------------------------------------------------
! NDD1       : location of first bin for desert dust
! NSS1       : location of first bin for sea-salt
! NBCOPTP    : index for choosing the black carbon LW and SW optic.prop. (1: Boucher, 2: Bond, Bergstrom, 3: Stier et al.)
! NDDOPTP    : index for choosing the dust LW and SW optic.prop. (1: Dubovik(SW)+Fouquart(LW), 2: Fouquart, 3: Woodward)
! NOMOPTP    : index for choosing the organic carbon optic.prop.
! NSSOPTP    : index for choosing the sea salt optic.prop.
! NSUOPTP    : index for choosing the sulphate optic.prop.
! NVISWL     : index of wavelength for visibility computations
! RMFMIN     : minimum mass flux for convective aerosol transport
! RGRATE     : transformation rate from hygrophopic to hygrophilic for BC and OM aerosols
! RMASSE     : Molar mass: N.B.: either g/mol or Avogadro number

! REPSCAER   : security on aerosol concentration: always >= 1.E-18

! LAERCLIMG  : .T. to start prognostic aerosols with geographical monthly 
!                  mean climatology
! LAERCLIMZ  : .T. to start prognostic aerosols with zonal annual mean 
!                  climatology
! LAERCLIST  : .T. to start prognostic aerosols with geographical monthly 
!                  mean climatology for background stratospheric only
! LAERDRYDP  : .T. dry deposition is active
! LAERHYDRO  : .T. hygroscopic effects on BC and OM aerosols
! LAERNGAT   : .T. prevents negative aerosol concentrations
! LAERSCAV   : .T. in-cloud and below cloud scavenging is active
! LAERSEDIM  : .T. sedimentation is active
! LAERSURF   : .T. if surface emissions
! LAERELVS   : .T. if "elevated" source
! LAER6SDIA  : .T. if radiance diagnostics with 6S
! LAERGTOP   : .T. if gas-to-particle conversion for SO2/SO4
! LAERRAD    : .T. if there is any prognostic aerosols used for RT
! LAEROPT(.) : .T. if a given aerosol type is radiatively interactive
! LAERCCN    : .T. if prognostic aerosols are used to define the Re of liq.wat.clds
! LAERUVP    : .T. if prognostic aerosols are used in UV-processor
! LAERCSTR   : .T. if climatological stratospheric aerosols are used in radiation 
!                  schemes with the prognostic tropospheric aerosols.
! LAERRRTM   : .T. if RRTM schemes get the information from the prognostic aerosols
! LAERINIT   : .T. if analysed prognostic aerosols are ONLY used as "climatological" aerosols
! LAERVOL    : .T. if volcanic aerosol is considered
! NDRYDEP    : dry deposition 1: a la GEMS; 2: "exp" (a la D_GRG_4.6)
! NWHTDDEP   : =0 only SS+DU;  =1 SS+DU+VOL;  =2 SS+DU+OM+BC+SU+VOL
! NTDDEP     : total number of aerosol species to be in- and below-cloud scavenged
! NINDDDEP   : actual set of aerosol indices to be dry deposited
! NWHTSEDM   : =0 only SS+DU;  =1 SS+DU+VOL;  =2 SS+DU+OM+BC+SU+VOL
! NTSEDM     : total number of aerosol species to be in- and below-cloud scavenged
! NINDSEDM   : actual set of aerosol indices to be sedimented
! NWHTWDEP   : =0 only SS+DU;  =1 SS+DU+VOL;  =2 SS+DU+OM+BC+SU+VOL
! NTWDEP     : total number of aerosol species to be in- and below-cloud scavenged
! NINDWDEP   : actual set of aerosol indices to be scavenged
! NWHTSCAV   : =0 only SS+DU;  =1 SS+DU+VOL;  =2 SS+DU+OM+BC+SU+VOL
! NTSCAV     : total number of aerosol species to be in- and below-cloud scavenged
! NINDSCAV   : actual set of aerosol indices to be scavenged
! LAERSCAV_CHEM: use wet deposition from chemistry aerscavc
! LAERSOA_CHEM: use SOA sources scaled from CO fluxes in aer_src.F90.
! LSEASALT_RH80: transport sea salt at fixed 80% RH (as done historically) rather than dry (as all other aerosols)
!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE PRINT_CONFIGURATION(SELF, KDEPTH, KOUTNO)
IMPLICIT NONE
CLASS(TEAERATM), INTENT(IN) :: SELF
INTEGER        , INTENT(IN) :: KDEPTH
INTEGER        , INTENT(IN) :: KOUTNO

INTEGER :: IDEPTHLOC

IDEPTHLOC = KDEPTH+2

WRITE(KOUTNO,*) REPEAT(' ',KDEPTH   ) // 'model%yrml_phy_rad%yreaeratm : '
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NAERCONF = ', SELF%NAERCONF
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NINIDAY = ', SELF%NINIDAY
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NXT3DAER = ', SELF%NXT3DAER
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDD1 = ', SELF%NDD1
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NSS1 = ', SELF%NSS1
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NBCOPTP = ', SELF%NBCOPTP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDDOPTP = ', SELF%NDDOPTP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NOMOPTP = ', SELF%NOMOPTP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NSSOPTP = ', SELF%NSSOPTP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NSUOPTP = ', SELF%NSUOPTP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NVISWL = ', SELF%NVISWL
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NDRYDEP = ', SELF%NDRYDEP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NWHTDDEP = ', SELF%NWHTDDEP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NTDDEP = ', SELF%NTDDEP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NINDDDEP SUM = ', SUM(SELF%NINDDDEP)
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NWHTSCAV = ', SELF%NWHTSCAV
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NTSCAV = ', SELF%NTSCAV
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NINDSCAV SUM = ', SUM(SELF%NINDSCAV)
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NWHTSEDM = ', SELF%NWHTSEDM
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NTSEDM = ', SELF%NTSEDM
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NINDSEDM SUM = ', SUM(SELF%NINDSEDM)
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NWHTWDEP = ', SELF%NWHTWDEP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NTWDEP = ', SELF%NTWDEP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'NINDWDEP SUM = ', SUM(SELF%NINDWDEP)
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'RGRATE = ', SELF%RGRATE
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'RMASSE SUM = ', SUM(SELF%RMASSE)
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'REPSCAER = ', SELF%REPSCAER
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERCLIMG = ', SELF%LAERCLIMG
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERCLIMZ = ', SELF%LAERCLIMZ
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERCLIST = ', SELF%LAERCLIST
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERDRYDP = ', SELF%LAERDRYDP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERHYGRO = ', SELF%LAERHYGRO
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERLISI = ', SELF%LAERLISI
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERNGAT = ', SELF%LAERNGAT
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERSCAV = ', SELF%LAERSCAV
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERSEDIM = ', SELF%LAERSEDIM
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERSURF = ', SELF%LAERSURF
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERELVS = ', SELF%LAERELVS
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAER6SDIA = ', SELF%LAER6SDIA
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERGTOP = ', SELF%LAERGTOP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERRAD = ', SELF%LAERRAD
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERCCN = ', SELF%LAERCCN
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAEROPT values ', SELF%LAEROPT
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERINIT = ', SELF%LAERINIT
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERVOL = ', SELF%LAERVOL
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERCSTR = ', SELF%LAERCSTR
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERDIAG1 = ', SELF%LAERDIAG1
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERDIAG2 = ', SELF%LAERDIAG2
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERRRTM = ', SELF%LAERRRTM
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERUVP = ', SELF%LAERUVP
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAEREXTR = ', SELF%LAEREXTR
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERGBUD = ', SELF%LAERGBUD
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERPRNT = ', SELF%LAERPRNT
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERSCAV_CHEM = ', SELF%LAERSCAV_CHEM
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERSOA_CHEM = ', SELF%LAERSOA_CHEM
WRITE(KOUTNO,*) REPEAT(' ',IDEPTHLOC) // 'LAERNITRATE = ', SELF%LAERNITRATE

END SUBROUTINE PRINT_CONFIGURATION

END MODULE YOEAERATM

