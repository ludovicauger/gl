MODULE BATODB_MODULE

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    01/2000
!-------------------------------------------------------------
!  Modifications
!
!-------------------------------------------------------------

#include "tsmbkind.h"
USE PARDIMO, ONLY : JPNOTP

implicit none

! definitions liste noire locale
   TYPE TAB_LN
     INTEGER_M :: iaction,iotp,icodmes,ivarno
     character :: cident*8, code*4
     REAL_B :: vref(20)
   END TYPE TAB_LN

   INTEGER_M, PARAMETER :: JPNVAS = 9  ! atmosphere standard
   INTEGER_M, PARAMETER :: JPNVS=19, JPEOTO=5, JPEOPO=5 ! mod stat
   INTEGER_M, PARAMETER :: JPMXVNM = 200 

! unites logiques
   INTEGER_M :: NULOUT,NULOBI,NULOBO,NULFLN,NULNAM,NULCOB,NULCOBA

! valeurs manquantes
   INTEGER_M :: NABSI, NABSO
   REAL_B :: RABSI, RABSO

! namelist
   logical :: LLPRINT

! passif/actif
   INTEGER_M :: IPACTIF(JPMXVNM), IPPASSIF(JPMXVNM)

! constantes - yomnumnc
   REAL_B :: RADIANS

! constante type yomcst interne
   REAL_B :: RCOEF

! tableaux et constantes atmosphere standard
   REAL_B :: RATMSZ(JPNVAS),RATMST(JPNVAS),RATMSP(JPNVAS),RDTDZ(JPNVAS)

! niveaux pressions satem 7 couches
   REAL_B :: PRSATEM7(8)

! indices tableaux pointeurs fichier oulan
   INTEGER_M :: NCILET,NCILBO,NCIRLN,NCIOTP,NCIOCH,NCILAT,NCILON,NCIDAT
   INTEGER_M :: NCIETM,NCISID,NCIALT,NCINLV,NCIRFL,NCISTD,NCIVNM,NCIPPP
   INTEGER_M :: NCIPRL,NCIVAR,NCIFLG

! modele statistique
   REAL_B :: REF_STAT(JPNVS,6)      ! module arpege qaref
   REAL_B :: ECTERO(JPNOTP,JPEOTO,JPEOPO,JPNVS)  ! module arpege qaeteo
   REAL_B :: ETEOST(JPNVS*(JPNVS-1)/2),ETEOHU(3) !   "

! tableaux de donnees
   INTEGER_M :: NDATE,NRESO
   INTEGER_M, allocatable :: IOBIN(:)    ! donnees entrees integer
   REAL_B, allocatable :: ZOBIN(:)      ! donnees entrees real
   character(8), allocatable :: CLSID(:) ! indicatif des obs
   REAL_B      , dimension(:,:) ,  allocatable ::  ZDATALOC  ! tableaux de sauvegardes
   REAL_B      , dimension(:,:) ,  allocatable ::  ZDATAWAG

! pointeurs, compteurs de donnees
   INTEGER_M :: INBOBS, INBSLOT
   INTEGER_M :: INBOTP(JPNOTP)        ! nb d'obs par type d'obs
   INTEGER_M, allocatable :: IADRO(:), ISORT(:) ! adresse des obs - ordonnees

! listes noires
   INTEGER_M :: INBLNDIAP(JPNOTP), INBLNLOC
   TYPE(TAB_LN) :: LN_DIAP(5000), LN_LOC(100)

END MODULE BATODB_MODULE
