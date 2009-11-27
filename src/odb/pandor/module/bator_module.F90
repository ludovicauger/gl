MODULE BATOR_MODULE

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!-------------------------------------------------------------
!  Modifications
!  10/04/2007 : Trojakova A. : adding of NLON_GRIB,NLAT_GRIB
!-------------------------------------------------------------

USE PARKIND1 ,ONLY : JPIM     ,JPRB   , JPIB
USE PARDIMO  ,ONLY : JPNOTP
USE YOMLUN , ONLY   : NULOUT   ,NULNAM

implicit none

! definitions liste noire locale
TYPE TAB_LN
INTEGER(KIND=JPIM) :: iaction,iotp,icodmes,iprod,ivarno
character :: cident*8, code*4
REAL(KIND=JPRB) :: vref(20)
END TYPE TAB_LN

! definition reference radar
TYPE REF_RADAR
INTEGER(KIND=JPIM) :: ident
character :: type*8
REAL(KIND=JPRB) :: lat, lon, stalt, antenht, beamwidth, frequency
END TYPE REF_RADAR

! definition type de fichier
TYPE REF_FICOBS
INTEGER(KIND=JPIM) :: nbobs, ilwag, ilsup, date, heure
INTEGER(KIND=JPIB) :: nbwag
character :: nomfic*8, format*8, type*16
INTEGER(KIND=JPIM) :: coobs  ! uniquement dans le programme - pas dans refdata
INTEGER(KIND=JPIM) :: nbsubset
END TYPE REF_FICOBS

INTEGER(KIND=JPIM), PARAMETER :: JPNVAS = 9  ! atmosphere standard
INTEGER(KIND=JPIM), PARAMETER :: JPNVS=19, JPEOTO=5 ! mod stat
INTEGER(KIND=JPIM), PARAMETER :: JPMXVNM=220
INTEGER(KIND=JPIM), PARAMETER :: JPNBWM = 1162! nb max de wagons par obs 
INTEGER(KIND=JPIM), PARAMETER :: JPNBSUP = 12 ! nb max de donnees sup (3 blocs 200)
INTEGER(KIND=JPIM) :: JPXRADS   ! nb max radar - saisies

! unites logiques
INTEGER(KIND=JPIM) :: NULOBI,NULOBO,NULFLN,BATOUT,BATNAM

! valeurs manquantes
INTEGER(KIND=JPIM) :: NABSI, NABSO
REAL(KIND=JPRB) :: RABSI, RABSO


! namelist
logical :: LLPRINT
logical :: LSEVIRIBIN
! Use of IASI in full spectra
logical :: LIASILOC
! Since in HARMONIE pre-processing chaine choice of observations
! is done before oulan and bator, at this level there is no need 
! any more of bufr coding ckeck. The following parameter was 
! created to distingush between MF bufrs and "HARMONIE" bufrs.
logical :: LMFBUFR 

INTEGER(KIND=JPIM) :: NFREQ_SEV, NBSAUT
INTEGER(KIND=JPIM) :: NLON_GRIB,NLAT_GRIB
INTEGER(KIND=JPIM) :: AQUA_FOV_SAUT, AQUA_SCL_SAUT, AQUA_FOV_BEGI
INTEGER(KIND=JPIM) :: AQUA_SCL_BEGI, AQUA_FOV_END, AQUA_SCL_END
INTEGER(KIND=JPIM) :: AIRS_FOV_SAUT, AIRS_SCL_SAUT, AIRS_FOV_BEGI
INTEGER(KIND=JPIM) :: AIRS_SCL_BEGI, AIRS_FOV_END, AIRS_SCL_END
INTEGER(KIND=JPIM) :: AMSUA_FOV_SAUT, AMSUA_SCL_SAUT, AMSUA_FOV_BEGI
INTEGER(KIND=JPIM) :: AMSUA_SCL_BEGI, AMSUA_FOV_END, AMSUA_SCL_END
INTEGER(KIND=JPIM) :: AMSUB_FOV_SAUT, AMSUB_SCL_SAUT, AMSUB_FOV_BEGI
INTEGER(KIND=JPIM) :: AMSUB_SCL_BEGI, AMSUB_FOV_END, AMSUB_SCL_END
INTEGER(KIND=JPIM) :: HIRS_FOV_SAUT, HIRS_SCL_SAUT, HIRS_FOV_BEGI
INTEGER(KIND=JPIM) :: HIRS_SCL_BEGI, HIRS_FOV_END, HIRS_SCL_END
INTEGER(KIND=JPIM) :: SSMI_FOV_SAUT, SSMI_SCL_SAUT, SSMI_FOV_BEGI
INTEGER(KIND=JPIM) :: SSMI_SCL_BEGI, SSMI_FOV_END, SSMI_SCL_END

LOGICAL            :: LAMVMAP_SATBYCH(1:999,1:7)

! passif/actif
INTEGER(KIND=JPIM) :: IPACTIF(JPMXVNM), IPPASSIF(JPMXVNM)

! constantes - yomnumnc
REAL(KIND=JPRB) :: RADIANS

! constante type yomcst interne
REAL(KIND=JPRB) :: RCOEF

! tableaux et constantes atmosphere standard
REAL(KIND=JPRB) :: RATMSZ(JPNVAS),RATMST(JPNVAS),RATMSP(JPNVAS),RDTDZ(JPNVAS)

! niveaux pressions paob
REAL(KIND=JPRB) :: PRPAOB(3)

! indices tableaux pointeurs fichier oulan
INTEGER(KIND=JPIM) :: NCILET,NCILBO,NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT
INTEGER(KIND=JPIM) :: NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,NCIVNM,NCIPPP
INTEGER(KIND=JPIM) :: NCIPRL,NCIVAR,NCIFLG,NCITLA,NCITLO,NCIZON

! modele statistique
REAL(KIND=JPRB) :: REF_STAT(JPNVS,6)    
REAL(KIND=JPRB) :: ECTERO(JPNOTP,JPEOTO,JPMXVNM,JPNVS) 

! tableaux de donnees
INTEGER(KIND=JPIM) :: NDATE,NRESO
REAL(KIND=JPRB), allocatable :: ZENT(:,:), ZENTSUP(:,:), ZWAGON(:,:) ! donnees entrees 
LOGICAL :: lexsup
character(8), allocatable :: CLSID(:) ! indicatif des obs
REAL(KIND=JPRB)      , dimension(:,:) ,  allocatable ::  ZDATALOC  ! tableaux de sauvegardes
REAL(KIND=JPRB)      , dimension(:,:) ,  allocatable ::  ZDATAWAG

! pointeurs, compteurs de donnees
INTEGER(KIND=JPIM) :: INBOBS, INBWAG, INBSLOT, INBPOOL, NUMPOOL
INTEGER(KIND=JPIB) :: INBWTOT  ! nb par proc   INBWAG par proc et par pool
INTEGER(KIND=JPIM), allocatable :: ITNBOPO(:)
INTEGER(KIND=JPIM), allocatable :: IT_DATE_SLOT(:,:) 
INTEGER(KIND=JPIM) :: IDATDEB, IDATFIN
INTEGER(KIND=JPIM) :: INBOTP(JPNOTP)        ! nb d'obs par type d'obs

! listes noires - lamflag
INTEGER(KIND=JPIM) :: NBLNDIAP(JPNOTP), NBLNLOC(3), NBLOCMAX
TYPE(TAB_LN) :: LN_DIAP(5000), LN_LOC(1000)
LOGICAL :: LELIM, LAMFLAG

! decodage 
TYPE(REF_RADAR) :: TREF_RADAR(30)
TYPE(REF_FICOBS) :: TREF_FICOBS(30)
INTEGER(KIND=JPIM) :: ITNBSAUT(40)  ! num sensor

END MODULE BATOR_MODULE
