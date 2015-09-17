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
!**************************************************************************************************

USE PARKIND1, ONLY : JPIM, JPRB, JPIB
USE PARDIMO,  ONLY : JPNOTP
USE YOMLUN,   ONLY : NULOUT, NULNAM
USE NETCDF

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
  REAL(KIND=JPRB),DIMENSION(20) :: vref
END TYPE TAB_LN

! definition reference radar
TYPE REF_RADAR
  INTEGER(KIND=JPIM)            :: ident
  CHARACTER(LEN=8)              :: type
  REAL(KIND=JPRB)               :: lat
  REAL(KIND=JPRB)               :: lon
  REAL(KIND=JPRB)               :: stalt
  REAL(KIND=JPRB)               :: antenht
  REAL(KIND=JPRB)               :: beamwidth
  REAL(KIND=JPRB)               :: frequency
END TYPE REF_RADAR

! definition type de fichier
TYPE REF_FICOBS
  INTEGER(KIND=JPIM)            :: nbobs
  INTEGER(KIND=JPIM)            :: ilwag
  INTEGER(KIND=JPIM)            :: ilsup
  INTEGER(KIND=JPIM)            :: date
  INTEGER(KIND=JPIM)            :: heure
  INTEGER(KIND=JPIB)            :: nbwag
  CHARACTER(LEN=8)              :: nomfic
  CHARACTER(LEN=8)              :: format
  CHARACTER(LEN=16)             :: type
  INTEGER(KIND=JPIM)            :: coobs  ! uniquement dans le programme - pas dans refdata
  INTEGER(KIND=JPIM)            :: nbsubset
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
INTEGER(KIND=JPIM)              :: NABSI, NABSO
REAL(KIND=JPRB)                 :: RABSI, RABSO


! namelist
LOGICAL                                              :: LLPRINT
INTEGER(KIND=JPIM)                                   :: NFREQ_SEV, NFREQVERT_TPHR, NBSAUT
INTEGER(KIND=JPIM)                                   :: NLON_GRIB,NLAT_GRIB, NbMinLevelHr

! zsampl_radar : First arbitrary sampling of radar data (in m)
REAL(KIND=JPRB)    :: zsampl_radar

! satellite number for SEVIRI reading
INTEGER(KIND=jpim) :: nsatidata

! scatterometer data
INTEGER(KIND=JPIM) :: NScaWSolMax_DcdAscat
LOGICAL,DIMENSION(JPEOTO) :: LSCAT_REORDER ,LSCAT_UVBYCELL 
! UVBYCELL ECTERR arrays declaration (last R for ratio)
REAL(KIND=JPRB),DIMENSION( 1:42,124:125) :: ECTERR_ASCAT25_UVBYCELL
REAL(KIND=JPRB),DIMENSION( 1:36,124:125) :: ECTERR_OSCAT50_UVBYCELL
REAL(KIND=JPRB),DIMENSION( 1:38,124:125) :: ECTERR_HSCAT50_UVBYCELL
REAL(KIND=JPRB),DIMENSION( 1:21,124:125) :: ECTERR_RSCAT50_UVBYCELL
REAL(KIND=JPRB),PARAMETER :: PPSCAT_ECTERO_PRECIS=100._JPRB

! for gps data
LOGICAL            :: LVARBC_APD

! for gpsro data
LOGICAL            :: llignore_tpd, ll_applyqc1, ll_applyqc2, ll_applyqc3
INTEGER(KIND=jpim) :: NbMaxLevels

! for tempomm data
INTEGER(KIND=jpim) :: NbTempMaxLevels, NbMinLevelHr, NFREQVERT_TPHR
LOGICAL            :: TempSondOrTraj, TempSondSplit, ElimTemp0, ElimPilot0

! for solomm data
LOGICAL                          :: LPacome
INTEGER(KIND=jpim),DIMENSION(20) :: Origine

! passif/actif
INTEGER(KIND=JPIM),DIMENSION(JPMXVNM) :: IPACTIF, IPPASSIF

! constantes - yomnumnc
REAL(KIND=JPRB)                 :: RADIANS

! constante type yomcst interne
REAL(KIND=JPRB)                 :: RCOEF

! tableaux et constantes atmosphere standard
REAL(KIND=JPRB),DIMENSION(JPNVAS) :: RATMSZ, RATMST, RATMSP, RDTDZ

! niveaux pressions paob
REAL(KIND=JPRB),DIMENSION(3)    :: PRPAOB

! altitude minimale pour un satellite
REAL(KIND=JPRB)                 :: SATMINALTI 

! indices tableaux pointeurs fichier oulan
INTEGER(KIND=JPIM) :: NCILET, NCILBO, NCIRLN, NCIOTP, NCIOCH, NCILAT, NCILON, NCIDAT
INTEGER(KIND=JPIM) :: NCIETM, NCISID, NCIALT, NCINLV, NCIRFL, NCISTD, NCIVNM, NCIPPP
INTEGER(KIND=JPIM) :: NCIPRL, NCIVAR, NCIFLG, NCITLA, NCITLO, NCIZON

! modele statistique
REAL(KIND=JPRB),DIMENSION(JPNVS,6)                     :: REF_STAT    
REAL(KIND=JPRB),DIMENSION(JPNOTP,JPEOTO,JPMXVNM,JPNVS) :: ECTERO 

! modification sigmao par un facteur uniforme
REAL(KIND=JPRB) :: SIGMAO_COEF(JPNOTP)

! perturbation optionnelle des observations
LOGICAL            :: LPERTOBS
INTEGER(KIND=JPIM) :: NMEMBER

! tableaux de donnees
INTEGER(KIND=JPIM) :: NDATE, NRESO
LOGICAL            :: lexsup
REAL(KIND=JPRB),DIMENSION(:,:),ALLOCATABLE :: ZENT, ZENTSUP, ZWAGON  ! donnes entrees
CHARACTER(LEN=8),DIMENSION(:),ALLOCATABLE  :: CLSID ! indicatif des obs
REAL(KIND=JPRB),DIMENSION(:,:),ALLOCATABLE :: ZDATALOC, ZDATAWAG  ! tableaux de sauvegardes

! pointeurs, compteurs de donnees
INTEGER(KIND=JPIM) :: INBOBS, INBWAG, INBSLOT, INBPOOL, NUMPOOL
INTEGER(KIND=JPIB) :: INBWTOT  ! nb par proc   INBWAG par proc et par pool
INTEGER(KIND=JPIM) :: IDATDEB, IDATFIN
INTEGER(KIND=JPIM),DIMENSION(JPNOTP)          :: INBOTP        ! nb d'obs par type d'obs
INTEGER(KIND=JPIM),DIMENSION(:),ALLOCATABLE   :: ITNBOPO
INTEGER(KIND=JPIM),DIMENSION(:,:),ALLOCATABLE :: CenterSlots  ! 
INTEGER(KIND=JPIM),DIMENSION(:,:),ALLOCATABLE :: IT_DATE_SLOT 

! listes noires - lamflag
INTEGER(KIND=JPIM),DIMENSION(JPNOTP) :: NBLNDIAP
INTEGER(KIND=JPIM),DIMENSION(3)      :: NBLNLOC
INTEGER(KIND=JPIM)                   :: NBLOCMAX
TYPE(TAB_LN),DIMENSION(5000)         :: LN_DIAP
TYPE(TAB_LN),DIMENSION(1000)         :: LN_LOC
LOGICAL                              :: LELIM, LAMFLAG

! decodage 
TYPE(REF_RADAR),DIMENSION(30)    :: TREF_RADAR
TYPE(REF_FICOBS),DIMENSION(30)   :: TREF_FICOBS
INTEGER(KIND=JPIM),DIMENSION(40) :: ITNBSAUT  ! num sensor

! pour lecture du param.cfg
TYPE bufrfileconfig
  CHARACTER(LEN=16)                          :: ssensor
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: ictrlcodage => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: icheck => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: ioffset => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: iindice => NULL()
END TYPE bufrfileconfig
TYPE(bufrfileconfig),DIMENSION(:),ALLOCATABLE :: tconfig

TYPE netcdffileconfig
  CHARACTER(LEN=16)                                 :: ssensor
  INTEGER(KIND=jpim)                                :: NbChannels
  CHARACTER(LEN=nf90_max_name),DIMENSION(:),POINTER :: dim_name => NULL()
  CHARACTER(LEN=nf90_max_name),DIMENSION(:),POINTER :: gatt_name => NULL()
  CHARACTER(LEN=nf90_max_name),DIMENSION(:),POINTER :: var_name => NULL()
END TYPE netcdffileconfig
TYPE(netcdffileconfig),DIMENSION(:),ALLOCATABLE     :: netconfig

INTEGER(KIND=jpim)                            :: INbTypeObs, INbTypeNetcdf
  
! pour lecture de la white list gpssol
TYPE TimeSlot
  INTEGER(KIND=jpim)                       :: delta_time = 99999
  INTEGER(KIND=jpim)                       :: IndexKobs  = -9
  INTEGER(KIND=jpim)                       :: IndexKw    = -9
  INTEGER(KIND=jpim)                       :: NbSlotObs  = 0
  REAL(KIND=jprb)                          :: SumValues  = 0._jprb
END TYPE TimeSlot
TYPE GpssolType
  CHARACTER(LEN=8)                         :: statid
  REAL(KIND=jprb)                          :: lat
  REAL(KIND=jprb)                          :: lon
  REAL(KIND=jprb)                          :: alt
  REAL(KIND=jprb)                          :: dt
  REAL(KIND=jprb)                          :: bias
  REAL(KIND=jprb)                          :: future_use
  REAL(KIND=jprb)                          :: obserr
END TYPE GpssolType
TYPE T_gpssol
  TYPE(GpssolType)                         :: WhiteList
  TYPE (TimeSlot),DIMENSION(:), POINTER    :: SlotList => NULL()
END TYPE T_gpssol
TYPE(T_Gpssol), DIMENSION(:),POINTER       :: TS_Gpssol
INTEGER(KIND=jpim)                         :: INbAllowedGpssol ! nombre de GPSSOL autorisés dans list.gpssol
CHARACTER(LEN=4)                           :: GpssolMethod     ! méthode de sélection des Gpssol

! parametres pour paobvent
INTEGER(KIND=jpim), DIMENSION(10)          :: PaobProdList ! liste des producteurs acceptes
REAL(KIND=jprb),DIMENSION(5)               :: PaobDomain   ! (lat_min,lat_max,lon_min,lon_max,limit)
INTEGER(KIND=jpim),DIMENSION(4)            :: PaobLevel    ! liste des niveaux
INTEGER(KIND=jpim),DIMENSION(2,3)          :: Paobdist     ! distances au centre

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

!declaration des structures de base pour la selection des observations NETCDF
TYPE NF_SATOBSSEL
  INTEGER(KIND=jpim)                      :: saut
  INTEGER(KIND=JPIM)                      :: NbChannels        ! nombre de canaux dans le fichier
  INTEGER(KIND=jpim),DIMENSION(NMxChan)   :: channels
  LOGICAL                                 :: LPrint            ! impression de la structure
END TYPE NF_SATOBSSEL
TYPE(NF_SATOBSSEL),DIMENSION(-1:NMxSat)           :: NFTS_SEVIRI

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
TYPE(S_AMSUB),DIMENSION(-1:NMxSat)       :: TS_AMSUB
TYPE(S_AMSUB),DIMENSION(-1:NMxSat)       :: TS_ATMS
TYPE(S_AIRS),DIMENSION(-1:NMxSat)        :: TS_AIRS
TYPE(S_GEOWIND),DIMENSION(-1:NMxSat)     :: TS_GEOWIND
TYPE(S_SEVIRI),DIMENSION(-1:NMxSat)      :: TS_SEVIRI
TYPE(S_GMI),DIMENSION(-1:NMxSat)         :: TS_GMI

LOGICAL :: LATMS_MANDATORY_AVG
LOGICAL :: LSSMIS_MANDATORY_AVG
LOGICAL :: LAMSUB_MANDATORY_AVG
LOGICAL :: LSAPHIR_MANDATORY_AVG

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

REAL(KIND=JPRB),allocatable :: aeolus_hdr(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_hdr_cal(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_1b(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_auxmet(:,:)
REAL(KIND=JPRB),allocatable :: aeolus_2b(:,:)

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