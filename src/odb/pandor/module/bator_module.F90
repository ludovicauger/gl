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
!**************************************************************************************************

USE PARKIND1, ONLY : JPIM, JPRB, JPIB
USE PARDIMO,  ONLY : JPNOTP
USE YOMLUN,   ONLY : NULOUT, NULNAM

IMPLICIT NONE

! definitions liste noire locale
TYPE TAB_LN
  INTEGER(KIND=JPIM)            :: iaction
  INTEGER(KIND=JPIM)            :: iotp
  INTEGER(KIND=JPIM)            :: icodmes
  INTEGER(KIND=JPIM)            :: iprod
  INTEGER(KIND=JPIM)            :: ivarno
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
INTEGER(KIND=JPIM),PARAMETER    :: JPEOTO  =    5   ! mod stat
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
INTEGER(KIND=JPIM)                                   :: NFREQ_SEV, NBSAUT
INTEGER(KIND=JPIM)                                   :: NLON_GRIB,NLAT_GRIB

! to chose between MF Harmonie BUFR/settings
LOGICAL                                              :: LMFBUFR

! satellite number for SEVIRI reading
INTEGER(KIND=jpim) :: nsatidata

INTEGER(KIND=jpim) :: NScaWSolMax_DcdAscat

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

! indices tableaux pointeurs fichier oulan
INTEGER(KIND=JPIM) :: NCILET, NCILBO, NCIRLN, NCIOTP, NCIOCH, NCILAT, NCILON, NCIDAT
INTEGER(KIND=JPIM) :: NCIETM, NCISID, NCIALT, NCINLV, NCIRFL, NCISTD, NCIVNM, NCIPPP
INTEGER(KIND=JPIM) :: NCIPRL, NCIVAR, NCIFLG, NCITLA, NCITLO, NCIZON

! modele statistique
REAL(KIND=JPRB),DIMENSION(JPNVS,6)                     :: REF_STAT    
REAL(KIND=JPRB),DIMENSION(JPNOTP,JPEOTO,JPMXVNM,JPNVS) :: ECTERO 

! modification sigmao par un facteur uniforme
REAL(KIND=JPRB) :: SIGMAO_COEF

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
TYPE bufrfileconfig
  INTEGER(KIND=jpim),DIMENSION(:,:), POINTER :: ictrlcodage => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: icheck => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: ioffset => NULL()
  INTEGER(KIND=jpim),DIMENSION(:),   POINTER :: iindice => NULL()
END TYPE bufrfileconfig


! definitions des parametres pour la selection des observations BUFR
INTEGER(KIND=JPIM),PARAMETER :: NMxFov  =  1000  ! nombre maximum de Fov / scanline
INTEGER(KIND=JPIM),PARAMETER :: NMxChan = 10000  ! nombre maximum de canaux
INTEGER(KIND=JPIM),PARAMETER :: NMxSat  =  1024  ! nombre maximum de satellites (limite OMM)
INTEGER(KIND=JPIM),PARAMETER :: NMxPro  =   256  ! nombre maximum de producteurs
INTEGER(KIND=JPIM),PARAMETER :: NMxCan  =    16  ! nombre maximum de canaux (geowind)
INTEGER(KIND=JPIM),PARAMETER :: NMxSur  =    10  ! nombre maximum de type de surface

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


TYPE(S_SSMIS),DIMENSION(-1:NMxSat)       :: TS_SSMIS
TYPE(S_SSMI),DIMENSION(-1:NMxSat)        :: TS_SSMI
TYPE(S_IASI),DIMENSION(-1:NMxSat)        :: TS_IASI
TYPE(S_HIRS),DIMENSION(-1:NMxSat)        :: TS_HIRS
TYPE(S_AMSUA),DIMENSION(-1:NMxSat)       :: TS_AMSUA
TYPE(S_AMSUB),DIMENSION(-1:NMxSat)       :: TS_AMSUB
TYPE(S_AIRS),DIMENSION(-1:NMxSat)        :: TS_AIRS
TYPE(S_GEOWIND),DIMENSION(-1:NMxSat)     :: TS_GEOWIND

END MODULE BATOR_MODULE
