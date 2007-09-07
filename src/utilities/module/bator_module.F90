MODULE BATOR_MODULE

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!-------------------------------------------------------------
!  Modifications

!-------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARDIMO, ONLY : JPNOTP

implicit none

! definitions liste noire locale
TYPE TAB_LN
INTEGER(KIND=JPIM) :: iaction,iotp,icodmes,iprod,ivarno
character :: cident*8, code*4
REAL(KIND=JPRB) :: vref(20)
END TYPE TAB_LN
INTEGER(KIND=JPIM), PARAMETER :: NBLLOC=100  ! nb ligne listeloc 

! definition reference radar
TYPE REF_RADAR
INTEGER(KIND=JPIM) :: ident
character :: type*8
REAL(KIND=JPRB) :: lat, lon, stalt, antenht, beamwidth, frequency
END TYPE REF_RADAR

! definition type de fichier
TYPE REF_FICOBS
INTEGER(KIND=JPIM) :: nbobs, nbwag, ilwag, ilsup, date, heure
character :: nomfic*8, format*8, type*16
INTEGER(KIND=JPIM) :: coobs  ! uniquement dans le programme - pas dans refdata
END TYPE REF_FICOBS

INTEGER(KIND=JPIM), PARAMETER :: JPNVAS = 9  ! atmosphere standard
INTEGER(KIND=JPIM), PARAMETER :: JPNVS=19, JPEOTO=5 ! mod stat
INTEGER(KIND=JPIM), PARAMETER :: JPMXVNM = 220 , JPMXOTP = 15
INTEGER(KIND=JPIM), PARAMETER :: JPNBWM = 1162! nb max de wagons par obs 
INTEGER(KIND=JPIM), PARAMETER :: JPNBSUP = 12 ! nb max de donnees sup (3 blocs 200)
INTEGER(KIND=JPIM) :: JPXRADS   ! nb max radar - saisies

! unites logiques
INTEGER(KIND=JPIM) :: NULOUT,NULOBI,NULOBO,NULFLN,NULNAM

! valeurs manquantes
INTEGER(KIND=JPIM) :: NABSI, NABSO
REAL(KIND=JPRB) :: RABSI, RABSO

! namelist
logical :: LLPRINT
INTEGER(KIND=JPIM) :: NFREQ_SEV, NBSAUT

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
INTEGER(KIND=JPIM) :: INBOBS, INBSLOT, INBPOOL, INBWAG
INTEGER(KIND=JPIM), allocatable :: ITNBOPO(:)
INTEGER(KIND=JPIM), allocatable :: IT_DATE_SLOT(:,:) 
INTEGER(KIND=JPIM) :: IDATDEB, IDATFIN
INTEGER(KIND=JPIM) :: INBOTP(JPNOTP)        ! nb d'obs par type d'obs

! listes noires - lamflag
INTEGER(KIND=JPIM) :: INBLNDIAP(JPNOTP), INBLNLOC
TYPE(TAB_LN) :: LN_DIAP(5000), LN_LOC(100)
LOGICAL :: LELIM, LAMFLAG

! decodage 
TYPE(REF_RADAR) :: TREF_RADAR(10)
TYPE(REF_FICOBS) :: TREF_FICOBS(10)
INTEGER(KIND=JPIM) :: ITNBSAUT(40)  ! num sensor

END MODULE BATOR_MODULE
