MODULE BATOR_MODULE

!**************************************************************************************************
! Source Filename  | bator_module.F90 
! Author           | D. Puech (CNRM/GMAP/AAD)
! Creation Date    | 01/2000
!--------------------------------------------------------------------------------------------------
! Description : Declaration des variables
!
!==================================================================================================
! History :
!          10/04/2007 Trojakova A. : adding of NLON_GRIB,NLAT_GRIB
!          07/07/2009 Guillaume F. : adding SSMIS_Select type
!          18/12/2009 Payan C.     : adding NScaWSolMax_DcdAscat
!          24/03/2010 Trojakova A. : adding nsatidata
!          06/05/2010 Desportes C. Payan C. : aeolus types
!          18/06/2010 F. Guillaume : call to ABOR1() instead using STOP in all Bator
!          08/07/2010 F. Guillaume : add tconfig type and INbTypeObs to read param.cfg
!          18/11/2010 Guillaume F. : adding iprod_sec in TAB_LN type
!          07/07/2011 Guillaume F. : adding TS_Gpssol and INbAllowedGpssol
!          28/11/2011 F. Guillaume : adding llignore_tpd, ll_applyqc1, ll_applyqc2, ll_applyqc3
!                                    and NbMaxLevel (used to decode gpsro data)
!          08/02/2012 Guillaume F. : adding TS_ATMS declaration
!          22/02/2012 Guillaume F. : adding NbTempMaxLevels, TempSondOrTraj
!          07/03/2012 Payan C.     : ECTERO 2nd dimension increased for SCATT data, base 38_main
!          26/06/2012 Guillaume F. : adding TS_SEVIRI declaration
!          02/10/2012 Guidard V.   : adding TS_CRIS declaration
!          20/09/2012 Berre L. Desroziers G. : adding LPERTOBS, NMEMBER
!          04/09/2013 Meunier LF.  : add threshold for satellite altitude SATMINALTI
!          03/04/2014 Guillaume F. : adding PaobProdList & PaobDomain declaration
!          16/10/2014 Moll P.      : adding NFREQVERT_TPHR
!          18/12/2014 Guillaume F. : adding ifmt_mes in TAB_LN type
!          15/01/2015 Guillaume F. : adding NbMinLevelHr
!          31/03/2015 F. Guillaume : adding ElimTemp0 and ElimPilot0
!          08/04/2015 F.Guillaume  : adding LPacome and Origine
!          29/04/2015 LF. Meunier  : adding FORCE_MTD_POOL_BALANCE and PACKETSIZE_POOL_BALANCE
!          10/08/2015 LF. Meunier  : adding MANDATORY_AVG in TS structures
!          17/08/2015 F. Guillaume : addind NFTS_SEVIRI, NF_SATOBSEL, INbTypeNetcdf (format netcdf)
!          26/07/2017 F. Guillaume : adding Template in ref_ficobs & increase dimension of tref_* 
!          28/07/2017 F. Guillaume : changing INbTypeObs in INbtypeBufr
!          20/12/2017 V. Pourret   : adding aeolus tables
!          15/02/2018 F. Guillaume : add TS_MWRI
<<<<<<< HEAD
!**************************************************************************************************

USE PARKIND1, ONLY : JPIM, JPRB, JPIB, JPRD
=======
!          26/09/2018 F. Duruisseau : Add BAYRAD namelist in SATOBSSEL
!          05/07/2019 M. Martet    : add variables for odim-hdf5 radar data
!**************************************************************************************************

USE PARKIND1, ONLY : JPIM, JPRD, JPIB
>>>>>>> mf-CY46T1_bf.02
USE PARDIMO,  ONLY : JPNOTP
USE YOMLUN,   ONLY : NULOUT, NULNAM
USE NETCDF
USE BATOR_DATETIME_MOD, ONLY : TDate

IMPLICIT NONE

#include "abor1.intfb.h"

! definitions liste noire locale
TYPE TAB_LN
  INTEGER(KIND=JPIM)            :: iaction
  INTEGER(KIND=JPIM)            :: iotp
  INTEGER(KIND=JPIM)            :: icodmes
  INTEGER(KIND=JPIM)            :: iprod
  INTEGER(KIND=JPIM)            :: iprod_sec
  INTEGER(KIND=JPIM)            :: ivarno
  INTEGER(KIND=JPIM)            :: ifmt_mes
  CHARACTER(LEN=8)              :: cident
  CHARACTER(LEN=4)              :: code
  REAL(KIND=jprd),DIMENSION(20) :: vref
END TYPE TAB_LN

! definition reference radar
TYPE REF_RADAR
  INTEGER(KIND=JPIM)            :: ident
  CHARACTER(LEN=8)              :: type
  REAL(KIND=JPRD)               :: lat
  REAL(KIND=JPRD)               :: lon
  REAL(KIND=JPRD)               :: stalt
  REAL(KIND=JPRD)               :: antenht
  REAL(KIND=JPRD)               :: beamwidth
  REAL(KIND=JPRD)               :: frequency
END TYPE REF_RADAR

! definition type de fichier
TYPE REF_FICOBS
  INTEGER(KIND=JPIM)            :: nbobs
  INTEGER(KIND=JPIM)            :: ilwag
  INTEGER(KIND=JPIM)            :: ilsup
  INTEGER(KIND=JPIB)            :: nbwag
  CHARACTER(LEN=8)              :: nomfic
  CHARACTER(LEN=8)              :: format
  CHARACTER(LEN=16)             :: type
  INTEGER(KIND=jpim)            :: Template = 0
  INTEGER(KIND=JPIM)            :: coobs  ! uniquement dans le programme - pas dans refdata
  INTEGER(KIND=JPIM)            :: nbsubset
  LOGICAL                       :: valide = .FALSE.   ! pour fichier hdf5 & netcdf
END TYPE REF_FICOBS

INTEGER(KIND=JPIM),PARAMETER    :: JPNVAS  =    9   ! atmosphere standard
INTEGER(KIND=JPIM),PARAMETER    :: JPNVS   =   19   ! mod stat
INTEGER(KIND=JPIM),PARAMETER    :: JPEOTO  =    6   ! mod stat
INTEGER(KIND=JPIM),PARAMETER    :: JPMXVNM =  220
INTEGER(KIND=JPIM),PARAMETER    :: JPNBWM  = 1162   ! nb max de wagons par obs 
INTEGER(KIND=JPIM),PARAMETER    :: JPNBSUP =   12   ! nb max de donnees sup (3 blocs 200)
INTEGER(KIND=JPIM)              :: JPXRADS          ! nb max radar - saisies

! unites logiques
INTEGER(KIND=JPIM)              :: NULOBI, NULOBO, NULFLN, BATOUT, BATNAM

! valeurs manquantes
INTEGER(KIND=JPIM),PARAMETER    :: NABSI = -2147483647
INTEGER(KIND=JPIM),PARAMETER    :: NABSO =  2147483647
<<<<<<< HEAD
REAL(KIND=JPRD),PARAMETER       :: RABSI =  1.7000E+38_JPRD
REAL(KIND=JPRD),PARAMETER       :: RABSO = -2147483647_JPRD
=======
REAL(KIND=jprd),PARAMETER       :: RABSI =  1.7000E+38_jprd
REAL(KIND=jprd),PARAMETER       :: RABSO = -2147483647_jprd
>>>>>>> mf-CY46T1_bf.02


! namelist
LOGICAL                         :: LLPRINT
<<<<<<< HEAD
INTEGER(KIND=JPIM)              :: NFREQ_SEV
INTEGER(KIND=JPIM)              :: NLON_GRIB,NLAT_GRIB
=======
>>>>>>> mf-CY46T1_bf.02

! zsampl_radar : First arbitrary sampling of radar data (in m)
REAL(KIND=JPRD)    :: zsampl_radar

! satellite number for SEVIRI reading
INTEGER(KIND=jpim) :: nsatidata

! scatterometer data
INTEGER(KIND=JPIM) :: NScaWSolMax_DcdAscat
LOGICAL,DIMENSION(JPEOTO) :: LSCAT_REORDER ,LSCAT_UVBYCELL 
! UVBYCELL ECTERR arrays declaration (last R for ratio)
<<<<<<< HEAD
REAL(KIND=JPRB),DIMENSION( 1:42,124:125) :: ECTERR_ASCAT25_UVBYCELL
REAL(KIND=JPRB),DIMENSION( 1:36,124:125) :: ECTERR_OSCAT50_UVBYCELL
REAL(KIND=JPRB),DIMENSION( 1:38,124:125) :: ECTERR_HSCAT50_UVBYCELL
REAL(KIND=JPRB),DIMENSION( 1:21,124:125) :: ECTERR_RSCAT50_UVBYCELL
REAL(KIND=JPRB),DIMENSION( 1:38,124:125) :: ECTERR_SSCAT50_UVBYCELL
REAL(KIND=JPRB),PARAMETER :: PPSCAT_ECTERO_PRECIS=100._JPRB
=======
REAL(KIND=JPRD),DIMENSION( 1:42,124:125) :: ECTERR_ASCAT25_UVBYCELL
REAL(KIND=JPRD),DIMENSION( 1:36,124:125) :: ECTERR_OSCAT50_UVBYCELL
REAL(KIND=JPRD),DIMENSION( 1:38,124:125) :: ECTERR_HSCAT50_UVBYCELL
REAL(KIND=JPRD),DIMENSION( 1:21,124:125) :: ECTERR_RSCAT50_UVBYCELL
REAL(KIND=JPRD),DIMENSION( 1:38,124:125) :: ECTERR_SSCAT50_UVBYCELL
REAL(KIND=JPRD),PARAMETER :: PPSCAT_ECTERO_PRECIS=100._JPRD
>>>>>>> mf-CY46T1_bf.02

! for gps data
LOGICAL            :: LVARBC_APD

! for gpsro data
LOGICAL            :: llignore_tpd, ll_applyqc1, ll_applyqc2, ll_applyqc3
INTEGER(KIND=jpim) :: NbGpsroMaxLevels

! for tempomm data
INTEGER(KIND=jpim) :: NbTempMaxLevels, NbMinLevelHr, NFREQVERT_TPHR
LOGICAL            :: TempSondOrTraj, TempSondSplit, ElimTemp0, ElimPilot0

! for solomm data
LOGICAL                          :: LPacome
INTEGER(KIND=jpim),DIMENSION(20) :: Origine

! passif/actif
INTEGER(KIND=JPIM),DIMENSION(JPMXVNM) :: IPACTIF, IPPASSIF

! constantes - yomnumnc
REAL(KIND=JPRD)                 :: RADIANS

! constante type yomcst interne
REAL(KIND=JPRD)                 :: RCOEF

! tableaux et constantes atmosphere standard
REAL(KIND=JPRD),DIMENSION(JPNVAS) :: RATMSZ, RATMST, RATMSP, RDTDZ

! niveaux pressions paob
REAL(KIND=JPRD),DIMENSION(3)    :: PRPAOB

! altitude minimale pour un satellite
REAL(KIND=JPRD)                 :: SATMINALTI 

! indices tableaux pointeurs fichier oulan
INTEGER(KIND=JPIM) :: NCILET, NCILBO, NCIRLN, NCIOTP, NCIOCH, NCILAT, NCILON, NCIDAT
INTEGER(KIND=JPIM) :: NCIETM, NCISID, NCIALT, NCINLV, NCIRFL, NCISTD, NCIVNM, NCIPPP
INTEGER(KIND=JPIM) :: NCIPRL, NCIVAR, NCIFLG, NCITLA, NCITLO, NCIZON

! modele statistique
REAL(KIND=JPRD),DIMENSION(JPNVS,6)                     :: REF_STAT    
REAL(KIND=JPRD),DIMENSION(JPNOTP,JPEOTO,JPMXVNM,JPNVS) :: ECTERO 

! modification sigmao par un facteur uniforme
REAL(KIND=JPRD) :: SIGMAO_COEF(JPNOTP)

! perturbation optionnelle des observations
LOGICAL            :: LPERTOBS
INTEGER(KIND=JPIM) :: NMEMBER

! tableaux de donnees
INTEGER(KIND=JPIM) :: NDATE, NRESO
LOGICAL            :: lexsup
REAL(KIND=JPRD),DIMENSION(:,:),ALLOCATABLE :: ZENT, ZENTSUP, ZWAGON  ! donnes entrees
CHARACTER(LEN=8),DIMENSION(:),ALLOCATABLE  :: CLSID ! indicatif des obs
REAL(KIND=JPRD),DIMENSION(:,:),ALLOCATABLE :: ZDATALOC, ZDATAWAG  ! tableaux de sauvegardes

! pointeurs, compteurs de donnees
INTEGER(KIND=JPIM) :: INBOBS, INBWAG, INBSLOT, INBPOOL, NUMPOOL
INTEGER(KIND=JPIB) :: INBWTOT  ! nb par proc   INBWAG par proc et par pool
INTEGER(KIND=JPIM) :: IDATDEB, IDATFIN
INTEGER(KIND=JPIM),DIMENSION(JPNOTP)          :: INBOTP        ! nb d'obs par type d'obs
INTEGER(KIND=JPIM),DIMENSION(:),ALLOCATABLE   :: ITNBOPO

! listes noires - lamflag
INTEGER(KIND=JPIM),DIMENSION(JPNOTP) :: NBLNDIAP
INTEGER(KIND=JPIM),DIMENSION(3)      :: NBLNLOC
INTEGER(KIND=JPIM)                   :: NBLOCMAX
TYPE(TAB_LN),DIMENSION(5000)         :: LN_DIAP
TYPE(TAB_LN),DIMENSION(1000)         :: LN_LOC
LOGICAL                              :: LELIM, LAMFLAG

! decodage 
TYPE(REF_RADAR),DIMENSION(200)    :: TREF_RADAR
TYPE(REF_FICOBS),DIMENSION(200)   :: TREF_FICOBS
INTEGER(KIND=JPIM),DIMENSION(40) :: ITNBSAUT  ! num sensor

! pour lecture du param.cfg
TYPE bufrfileconfig
  CHARACTER(LEN=16)                          :: ssensor
  LOGICAL                                    :: LPrint = .TRUE.
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: ictrlcodage => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: icheck => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: ioffset => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: iindice => NULL()
END TYPE bufrfileconfig
TYPE(bufrfileconfig),DIMENSION(:),ALLOCATABLE :: tconfig

INTEGER(KIND=jpim)                            :: INbTypeBufr, INbTypeHdf5,INbTypeNetcdf
  
! pour lecture de la white list gpssol
TYPE TimeSlot
  INTEGER(KIND=jpim)                       :: delta_time = 99999
  INTEGER(KIND=jpim)                       :: IndexKobs  = -9
  INTEGER(KIND=jpim)                       :: IndexKw    = -9
  INTEGER(KIND=jpim)                       :: NbSlotObs  = 0
  REAL(KIND=JPRD)                          :: SumValues  = 0._JPRD
END TYPE TimeSlot
TYPE GpssolType
  CHARACTER(LEN=8)                         :: statid
  REAL(KIND=JPRD)                          :: lat
  REAL(KIND=JPRD)                          :: lon
  REAL(KIND=JPRD)                          :: alt
  REAL(KIND=JPRD)                          :: dt
  REAL(KIND=JPRD)                          :: bias
  REAL(KIND=JPRD)                          :: future_use
  REAL(KIND=JPRD)                          :: obserr
END TYPE GpssolType
TYPE T_gpssol
  TYPE(GpssolType)                         :: WhiteList
  TYPE (TimeSlot),DIMENSION(:), POINTER    :: SlotList => NULL()
END TYPE T_gpssol
TYPE(T_Gpssol), DIMENSION(:),POINTER       :: TS_Gpssol
INTEGER(KIND=jpim)                         :: INbAllowedGpssol = 0
<<<<<<< HEAD
CHARACTER(LEN=3)                           :: SynopPsMethod    ! method to read SYNOP pressure
=======
>>>>>>> mf-CY46T1_bf.02
CHARACTER(LEN=4)                           :: GpssolMethod     ! méthode de sélection des Gpssol

! definitions des parametres pour la selection des observations BUFR
INTEGER(KIND=JPIM),PARAMETER :: NMxFov  =  1000  ! nombre maximum de Fov / scanline
INTEGER(KIND=JPIM),PARAMETER :: NMxChan = 10000  ! nombre maximum de canaux
INTEGER(KIND=JPIM),PARAMETER :: NMxSat  =  1024  ! nombre maximum de satellites (limite OMM)
INTEGER(KIND=JPIM),PARAMETER :: NMxPro  =   256  ! nombre maximum de producteurs
INTEGER(KIND=JPIM),PARAMETER :: NMxCan  =    16  ! nombre maximum de canaux (geowind)
INTEGER(KIND=JPIM),PARAMETER :: NMxSur  =    10  ! nombre maximum de type de surface

! equilibrage des pools
INTEGER(KIND=JPIM) :: FORCE_MTD_POOL_BALANCE    ! Imposer la methode de repartition de
INTEGER(KIND=JPIM) :: PACKETSIZE_POOL_BALANCE   ! Taille des packets pour la répartition

!declaration des variables & structures pour les fichiers du type NETCDF ------------------------------------
integer(kind=jpim)                                     :: MinSeviriSatid = 0
integer(kind=jpim)                                     :: MaxSeviriSatid = 0
integer(kind=jpim),parameter                           :: NbMaxSevChan   = 11

TYPE NetcdfFileConfig
  character(len=16)                                    :: ssensor        =  ''
  integer(kind=jpim)                                   :: NbChannels     =  0
  character(len=nf90_max_name),dimension(:),pointer    :: Dimension      => NULL()
  character(len=nf90_max_name),dimension(:),pointer    :: GenAttrib      => NULL()
  character(len=nf90_max_name),dimension(:),pointer    :: Variable       => NULL()
END TYPE NetcdfFileConfig
TYPE(NetcdfFileConfig),dimension(:),allocatable        :: NetConfig

TYPE NSevSel
  integer(kind=jpim)                                   :: Saut           =  1
  integer(kind=JPIM)                                   :: NbChannels     =  0
  integer(kind=jpim),dimension(NbMaxSevChan)           :: Channels       = -9
  integer(kind=jpim)                                   :: NbSupp         =  0
<<<<<<< HEAD
=======
  integer(kind=jpim)                                   :: Sensor         = -9
>>>>>>> mf-CY46T1_bf.02
  character(len=nf90_max_name),dimension(NbMaxSevChan) :: NamChannels    = ''
  character(len=nf90_max_name)                         :: NcmlName       = ''
  character(len=nf90_max_name)                         :: NwcSafName     = ''
  character(len=nf90_max_name)                         :: NamLat         = ''
  character(len=nf90_max_name)                         :: NamLon         = ''
  character(len=nf90_max_name)                         :: NamTime        = ''
  character(len=nf90_max_name)                         :: NamSatAzimuth  = ''
  character(len=nf90_max_name)                         :: NamSatZenith   = ''
<<<<<<< HEAD
=======
  character(len=nf90_max_name)                         :: NamSolAzimuth  = ''
  character(len=nf90_max_name)                         :: NamSolZenith   = ''
>>>>>>> mf-CY46T1_bf.02
  character(len=nf90_max_name)                         :: NamCT          = ''
  character(len=nf90_max_name)                         :: NamCTQ         = ''
  character(len=nf90_max_name)                         :: NamCTP         = ''
  character(len=nf90_max_name)                         :: NamCTPQ        = ''
  LOGICAL                                              :: LPrint         = .TRUE.
END TYPE NSevSel
TYPE(NSevSel),dimension(:),allocatable                 :: NSeviri

! declaration des variables & structures pour les fichiers du type HDF5 -------------------------------------
integer(kind=jpim)                                     :: MinMtvzaSatid      =   0
integer(kind=jpim)                                     :: MaxMtvzaSatid      =   0
integer(kind=jpim),parameter                           :: NbMaxMtvzaChan     =  29
integer(kind=jpim),parameter                           :: LabelLength        = 256

TYPE Hdf5Group
  character(len=LabelLength)                           :: Label              = ''
  integer(kind=jpim)                                   :: Num                = 0
END TYPE Hdf5Group

TYPE Hdf5Dataset
  character(len=LabelLength)                           :: Label              =  ''
  integer(kind=jpim)                                   :: Num                =  0
END TYPE Hdf5Dataset

TYPE Hdf5Attribute
  character(len=LabelLength)                           :: Label              =  ''
END TYPE Hdf5Attribute

TYPE Hdf5FileConfig
  character(len=16)                                    :: ssensor            =  ''
  TYPE(Hdf5Attribute),dimension(:),pointer             :: GenAttrib          => NULL()
  TYPE(Hdf5Group),dimension(:),pointer                 :: Group              => NULL()
  TYPE(Hdf5Dataset),dimension(:),pointer               :: Dataset            => NULL()
END TYPE Hdf5FileConfig
TYPE(Hdf5FileConfig),dimension(:),allocatable          :: hdfconfig

TYPE HMtvzaSel
  character(len=LabelLength)                           :: DatasetNameRoot    = '?'
  character(len=LabelLength),dimension(NbMaxMtvzaChan) :: NamChannels        = '?'
  character(len=LabelLength)                           :: Julien             = '?'
  character(len=LabelLength)                           :: Time               = '?'
  character(len=LabelLength)                           :: Lat                = '?'
  character(len=LabelLength)                           :: Lon                = '?'
  character(len=LabelLength)                           :: Surf               = '?'
  character(len=LabelLength)                           :: SunAzimuth         = '?'
  character(len=LabelLength)                           :: SunZenith          = '?'
  character(len=LabelLength)                           :: TbMinAttrib        = '?'
  character(len=LabelLength)                           :: TbMaxAttrib        = '?'
  integer(kind=jpim)                                   :: Sensor             = -9
  integer(kind=jpim)                                   :: NbWagon            =  0
  integer(kind=jpim)                                   :: NbSupp             =  0
  integer(kind=jpim)                                   :: NbChannels         =  0
  integer(kind=jpim),dimension(NbMaxMtvzaChan)         :: Channels           = -9
  logical                                              :: LPrint             = .TRUE.
END TYPE HMtvzaSel
TYPE(HMtvzaSel),dimension(:),allocatable               :: HMtvza

TYPE HRadarSel
<<<<<<< HEAD
  real(kind=jprb)                                      :: Resolution         =  rabsi
=======
  real(kind=jprd)                                      :: Resolution         =  rabsi
  real(kind=jprd)                                      :: DOWThreshold       =  rabsi
  real(kind=jprd)                                      :: NIlimit            =  rabsi
>>>>>>> mf-CY46T1_bf.02
  integer(kind=jpim)                                   :: Sample             =  1000
  character(len=LabelLength)                           :: ChoosenTask        = '?'
  character(len=LabelLength)                           :: GrpElevName        = '?'
  character(len=LabelLength)                           :: GrpWhereName       = '?'
  character(len=LabelLength)                           :: GrpWhatName        = '?'
  character(len=LabelLength)                           :: GrpHowName         = '?'
  character(len=LabelLength)                           :: GrpParamName       = '?'
  character(len=LabelLength)                           :: GrpFlagName        = '?'
  integer(kind=jpim)                                   :: NbWagon            =  0
  integer(kind=jpim)                                   :: NbSupp             =  0
  character(len=5), dimension(200)                     :: NodeNames          = '?'
  character(len=LabelLength)                           :: ConventionName     = '?'
  character(len=LabelLength), dimension(10)            :: AllowedConventions = '?'
  character(len=LabelLength)                           :: ElevName           = '?'
  character(len=LabelLength)                           :: NRaysName          = '?'
  character(len=LabelLength)                           :: NbinsName          = '?'
  character(len=LabelLength)                           :: RStartName         = '?'
  character(len=LabelLength)                           :: RScaleName         = '?'
  character(len=LabelLength)                           :: ObjectName         = '?'
  character(len=LabelLength)                           :: SourceName         = '?'
  character(len=LabelLength)                           :: DateName           = '?'
  character(len=LabelLength)                           :: TimeName           = '?'
  character(len=LabelLength)                           :: StartDateName      = '?'
  character(len=LabelLength)                           :: StartTimeName      = '?'
  character(len=LabelLength)                           :: QuantityName       = '?'
  character(len=LabelLength)                           :: GainName           = '?'
  character(len=LabelLength)                           :: OffsetName         = '?'
  character(len=LabelLength)                           :: NoDataName         = '?'
  character(len=LabelLength)                           :: NoDetectName       = '?'
  character(len=LabelLength)                           :: SiteHeightName     = '?'
  character(len=LabelLength)                           :: SiteLatName        = '?'
  character(len=LabelLength)                           :: SiteLonName        = '?'
  character(len=LabelLength)                           :: TaskName           = '?'
  character(len=LabelLength)                           :: BeamWidthName      = '?'
<<<<<<< HEAD
=======
  character(len=LabelLength)                           :: MinDetectName      = '?'
  character(len=LabelLength)                           :: NyquistVelName     = '?'
>>>>>>> mf-CY46T1_bf.02
  logical                                              :: LPrint             = .TRUE.
END TYPE HRadarSel
TYPE(HRadarSel)                                        :: HOdim

! declaration des structures de base pour la selection des observations BUFR
TYPE SATOBSSEL
  INTEGER(KIND=JPIM)                      :: SclStart          ! Scl de depart
  INTEGER(KIND=JPIM)                      :: SclJump           ! saut en Scl
  INTEGER(KIND=JPIM),DIMENSION(1:NMxFov)  :: TabFov            ! tableau des Fov
  INTEGER(KIND=JPIM),DIMENSION(1:NMxFov)  :: TabFovInterlace   ! tableau des Fov entrelaces
  LOGICAL                                 :: FovInterlace      ! active/desactive l'entrelacement
  INTEGER(KIND=JPIM)                      :: NbChannels        ! nombre de canaux dans le fichier
  INTEGER(KIND=JPIM),DIMENSION(1:NMxChan) :: ChannelsList      ! liste des canaux a recuperer
  LOGICAL                                 :: LPrint            ! impression de la structure
  LOGICAL                                 :: BAYRAD=.FALSE.    ! create extended base (with T and Q)
  INTEGER(KIND=JPIM),DIMENSION(90)        :: VARNOLIST=-1      ! list of varno to consider (2 for T, 29 for RH, 7 for Q)
  REAL(KIND=JPRD),DIMENSION(90)           :: BAYRADPRES=-1.0   ! pressure levels (pseudo obs.)
  LOGICAL                                 :: BAYRADEXP=.FALSE. ! create experimental extended base
  INTEGER(KIND=JPIM)                      :: NLEVEXP=90        ! number of levels used in exp data
END TYPE SATOBSSEL

TYPE SATOBSSID
  INTEGER(KIND=JPIM)                      :: ModSid            ! Sid de substitution dans ODB
  LOGICAL                                 :: LPrint            ! impression de la substitution
END TYPE SATOBSSID

TYPE SATOBSSENS
  INTEGER(KIND=JPIM)                      :: ModSensor         ! Sensor de substitution dans ODB
  LOGICAL                                 :: LPrint            ! impression de la substitution
END TYPE SATOBSSENS

TYPE SATOBSSURF
  LOGICAL,DIMENSION(0:NMxsur-1)           :: SurfList          ! liste des types de surface a prendre
  LOGICAL                                 :: LPrint            ! impression de la liste
END TYPE SATOBSSURF

! lcanal(:,n) : 1=IR, 2=VIS, 3=cloudy WV, 4=combined channels, 5=clear sky WV, 6=ozone, 7=cloudy or clear sky WV
TYPE SATOBSWIND
  CHARACTER(LEN=10)                       :: CSeries          ! satellite series
  INTEGER(KIND=JPIM),DIMENSION(0:NMxPro-1,0:NMxPro-1)  :: DataStream  ! dim1/dim2 : subcentre/centre; =O/>0 : global/other
  LOGICAL,DIMENSION(0:NMxCan-1)           :: LCanal            ! liste des canaux a retenir
  INTEGER(KIND=JPIM),DIMENSION(0:NMxCan-1):: ICepCanal         ! canal de substitution CEP
  INTEGER(KIND=JPIM),DIMENSION(0:NMxPro-1):: QiTemplate        ! QI harmonisation by originating centre
  LOGICAL                                 :: LPrint
END TYPE SATOBSWIND
! NReadMode_SatobFreq initialization in /1,2,other/=/wo namelist,with namelist,call abor1/
INTEGER(KIND=jpim)    :: NReadMode_SatobFreq
  
! declaration des structures de selection pour chaque type d'observations BUFR
TYPE S_SSMI
  TYPE(SATOBSSEL)                         :: t_select
  TYPE(SATOBSSID)                         :: t_satsid
  TYPE(SATOBSSURF)                        :: t_surf
END TYPE S_SSMI

TYPE S_SSMIS
  TYPE(SATOBSSEL)                         :: t_select
  TYPE(SATOBSSID)                         :: t_satsid
END TYPE S_SSMIS

TYPE S_IASI
  TYPE(SATOBSSEL)                         :: t_select
END TYPE S_IASI

TYPE S_CRIS
  TYPE(SATOBSSEL)                         :: t_select
END TYPE S_CRIS

TYPE S_HIRS
  TYPE(SATOBSSEL)                         :: t_select
END TYPE S_HIRS

TYPE S_AMSUA
  TYPE(SATOBSSEL)                         :: t_select
  TYPE(SATOBSSID)                         :: t_satsid
END TYPE S_AMSUA

TYPE S_AMSUB
  TYPE(SATOBSSEL)                         :: t_select
  TYPE(SATOBSSENS)                        :: t_satsens
END TYPE S_AMSUB

TYPE S_AIRS
  TYPE(SATOBSSEL)                         :: t_select
END TYPE S_AIRS

TYPE S_GEOWIND
  TYPE(SATOBSWIND)                        :: t_select
END TYPE S_GEOWIND

TYPE S_SEVIRI
  TYPE(SATOBSSEL)                         :: t_select
  TYPE(SATOBSSENS)                        :: t_satsens
END TYPE S_SEVIRI

TYPE S_GMI
  TYPE(SATOBSSEL)                         :: t_select
  TYPE(SATOBSSENS)                        :: t_satsens
END TYPE S_GMI

TYPE(S_CRIS),DIMENSION(-1:NMxSat)        :: TS_CRIS
TYPE(S_SSMIS),DIMENSION(-1:NMxSat)       :: TS_SSMIS
TYPE(S_SSMI),DIMENSION(-1:NMxSat)        :: TS_SSMI
TYPE(S_IASI),DIMENSION(-1:NMxSat)        :: TS_IASI
TYPE(S_HIRS),DIMENSION(-1:NMxSat)        :: TS_HIRS
TYPE(S_AMSUA),DIMENSION(-1:NMxSat)       :: TS_AMSUA
TYPE(S_AMSUB),DIMENSION(-1:NMxSat),target:: TS_MWRI
TYPE(S_AMSUB),DIMENSION(-1:NMxSat),target:: TS_AMSUB
TYPE(S_AMSUB),DIMENSION(-1:NMxSat)       :: TS_ATMS
TYPE(S_AIRS),DIMENSION(-1:NMxSat)        :: TS_AIRS
TYPE(S_GEOWIND),DIMENSION(-1:NMxSat)     :: TS_GEOWIND
TYPE(S_SEVIRI),DIMENSION(-1:NMxSat)      :: TS_SEVIRI
TYPE(S_GMI),DIMENSION(-1:NMxSat)         :: TS_GMI

LOGICAL :: LATMS_MANDATORY_AVG
LOGICAL :: LSSMIS_MANDATORY_AVG
LOGICAL :: LAMSUB_MANDATORY_AVG
LOGICAL :: LSAPHIR_MANDATORY_AVG

! aeolus declarations V. Pourret 12/2017
<<<<<<< HEAD
REAL(KIND=JPRB),allocatable :: aeolus_hdr(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_auxmet(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_body(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_errstat(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_sat(:,:)
=======
REAL(KIND=JPRD),allocatable :: aeolus_hdr(:,:)
REAL(KIND=JPRD),allocatable :: aeolus_auxmet(:,:)
REAL(KIND=JPRD),allocatable :: aeolus_body(:,:)
REAL(KIND=JPRD),allocatable :: aeolus_errstat(:,:)
REAL(KIND=JPRD),allocatable :: aeolus_sat(:,:)
>>>>>>> mf-CY46T1_bf.02


! aeolus declarations
INTEGER(KIND=JPIM),PARAMETER :: naeolus_channel  =  2
INTEGER(KIND=JPIM),PARAMETER :: naeolus_profile  = 24
INTEGER(KIND=JPIM),PARAMETER :: naeolus_class_2b =  5
INTEGER(KIND=JPIM),PARAMETER :: naeolus_hdrperbrc =  naeolus_channel * ( naeolus_class_2b + 1 ) * naeolus_profile
INTEGER(KIND=JPIM),PARAMETER :: NSPECTROMETER_20061125 =  20
INTEGER(KIND=JPIM),PARAMETER :: naeolus_spectrometer =  NSPECTROMETER_20061125
INTEGER(KIND=JPIM),PARAMETER :: naeolus_tripod_corr  =  16
INTEGER(KIND=JPIM),PARAMETER :: naeolus_frequency_step =  60 ! Not a constant; can be changed via ODB_getval()
INTEGER(KIND=JPIM),PARAMETER :: naeolus_variable = 1

<<<<<<< HEAD

REAL(KIND=JPRB),allocatable :: aeolus_hdr_cal(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_1b(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_2b(:,:)
=======
REAL(KIND=JPRD),allocatable :: aeolus_hdr_cal(:,:)
REAL(KIND=JPRD),allocatable :: aeolus_1b(:,:)
REAL(KIND=JPRD),allocatable :: aeolus_2b(:,:)
>>>>>>> mf-CY46T1_bf.02

! types spécifiques aeolus
type aeolus_hdr_t
INTEGER(KIND=JPIM) :: l_hdrflag
INTEGER(KIND=JPIM) :: l_aeolus_1b
INTEGER(KIND=JPIM) :: l_aeolus_auxmet
INTEGER(KIND=JPIM) :: l_aeolus_2b
INTEGER(KIND=JPIM) :: l_aeolus_hdr_cal
INTEGER(KIND=JPIM) :: l_productname_1
INTEGER(KIND=JPIM) :: l_geoid_seprtn
INTEGER(KIND=JPIM) :: l_mie_gwdhls
INTEGER(KIND=JPIM) :: l_mie_gwdhlswt
INTEGER(KIND=JPIM) :: l_ray_gwdhls
INTEGER(KIND=JPIM) :: l_ray_gwdhlswt
INTEGER(KIND=JPIM) :: l_laser_wavlen
INTEGER(KIND=JPIM) :: l_mie_error_quantifier_1
INTEGER(KIND=JPIM) :: l_ray_error_quantifier_1
INTEGER(KIND=JPIM) :: l_tripod_correction_1
INTEGER(KIND=JPIM) :: l_mie_calib_valid
INTEGER(KIND=JPIM) :: l_mie_meas_mean_sensitivity
INTEGER(KIND=JPIM) :: l_mie_meas_zero_frequency
INTEGER(KIND=JPIM) :: l_mie_meas_response_err_stdev
INTEGER(KIND=JPIM) :: l_mie_ref_pulse_mean_sensitiv
INTEGER(KIND=JPIM) :: l_ray_calib_valid
INTEGER(KIND=JPIM) :: l_ray_meas_mean_sensitivity
INTEGER(KIND=JPIM) :: l_ray_meas_zero_frequency
INTEGER(KIND=JPIM) :: l_ray_meas_response_err_stdev
INTEGER(KIND=JPIM) :: l_ray_ref_pulse_mean_sensitiv
INTEGER(KIND=JPIM) :: l_dem_int_lat
INTEGER(KIND=JPIM) :: l_dem_int_lon
INTEGER(KIND=JPIM) :: l_dem_int_alt
end type aeolus_hdr_t

type aeolus_hdr_cal_t
INTEGER(KIND=JPIM) :: l_calib_stepno
INTEGER(KIND=JPIM) :: l_mie_frequency_offset
INTEGER(KIND=JPIM) :: l_mie_meas_response
INTEGER(KIND=JPIM) :: l_mie_meas_response_err
INTEGER(KIND=JPIM) :: l_mie_ref_pulse_response
INTEGER(KIND=JPIM) :: l_mie_ref_pulse_response_err
INTEGER(KIND=JPIM) :: l_ray_frequency_offset
INTEGER(KIND=JPIM) :: l_ray_meas_response
INTEGER(KIND=JPIM) :: l_ray_meas_response_err
INTEGER(KIND=JPIM) :: l_ray_ref_pulse_response
INTEGER(KIND=JPIM) :: l_ray_ref_pulse_response_err
end type aeolus_hdr_cal_t

type aeolus_1b_t
INTEGER(KIND=JPIM) :: m_azimuth
INTEGER(KIND=JPIM) :: m_channel
INTEGER(KIND=JPIM) :: m_aeolus_bin1b
INTEGER(KIND=JPIM) :: m_aeolus_meas
INTEGER(KIND=JPIM) :: m_lat
INTEGER(KIND=JPIM) :: m_lon
INTEGER(KIND=JPIM) :: m_altitude
INTEGER(KIND=JPIM) :: m_aocs_los_velocity
INTEGER(KIND=JPIM) :: m_scattering_ratio
INTEGER(KIND=JPIM) :: m_mie_ref_pulse_1
INTEGER(KIND=JPIM) :: m_ray_a_ref_pulse
INTEGER(KIND=JPIM) :: m_ray_b_ref_pulse
INTEGER(KIND=JPIM) :: m_mie_meas_data_1
INTEGER(KIND=JPIM) :: m_mie_useful_signal
INTEGER(KIND=JPIM) :: m_ray_a_useful_signal
INTEGER(KIND=JPIM) :: m_ray_b_useful_signal
end type aeolus_1b_t

type aeolus_auxmet_t
INTEGER(KIND=JPIM) :: m_lat
INTEGER(KIND=JPIM) :: m_lon
INTEGER(KIND=JPIM) :: m_lev
INTEGER(KIND=JPIM) :: m_ptop
INTEGER(KIND=JPIM) :: m_pnom
INTEGER(KIND=JPIM) :: m_ztop
INTEGER(KIND=JPIM) :: m_znom
INTEGER(KIND=JPIM) :: m_u
INTEGER(KIND=JPIM) :: m_v
INTEGER(KIND=JPIM) :: m_t
INTEGER(KIND=JPIM) :: m_rh
INTEGER(KIND=JPIM) :: m_q
INTEGER(KIND=JPIM) :: m_cc
INTEGER(KIND=JPIM) :: m_clwc
INTEGER(KIND=JPIM) :: m_ciwc
INTEGER(KIND=JPIM) :: m_error_t
INTEGER(KIND=JPIM) :: m_error_rh
INTEGER(KIND=JPIM) :: m_error_p
end type aeolus_auxmet_t

type aeolus_2b_t
INTEGER(KIND=JPIM) :: m_azimuth
INTEGER(KIND=JPIM) :: m_channel
INTEGER(KIND=JPIM) :: m_bin2b
INTEGER(KIND=JPIM) :: m_hlos_method
INTEGER(KIND=JPIM) :: m_cog_lat
INTEGER(KIND=JPIM) :: m_cog_lon
INTEGER(KIND=JPIM) :: m_cog_zbase
INTEGER(KIND=JPIM) :: m_cog_ztop
INTEGER(KIND=JPIM) :: m_hlos
INTEGER(KIND=JPIM) :: m_hlos_err
end type aeolus_2b_t

type (aeolus_hdr_t)     :: idx_aeolus_hdr
type (aeolus_hdr_cal_t) :: idx_aeolus_hdr_cal
type (aeolus_1b_t)      :: idx_aeolus_1b
type (aeolus_2b_t)      :: idx_aeolus_2b
type (aeolus_auxmet_t)  :: idx_aeolus_auxmet

END MODULE BATOR_MODULE
