SUBROUTINE CANAMI
!****------------------------------------------------------------------------
!****  DK CANAMI : choix des predictands et des predicteurs
!****------------------------------------------------------------------------
!**   ROUTINES APPELANTES: - CANARI -  APPEL: CALL CANAMI
!**   ENTREES:
!**            - EXPLICITE - NAMELIST NAMPRE
!**            - IMPLICITE - COMMONS  QAPAVU YOMVNMB QACTEX YOMPHY QAPADO
!**   SORTIES: - QAPREX -
!**                        NPREK  : CODE VARIABLES PREDICTEURS par "checking"
!**                        NBPREK : NOMBRE DE PREDICTEURS par "checking"
!**                        NPREA  : CODE VARIABLES PREDICTEURS par analyse
!**                        NBPREA : NOMBRE DE PREDICTEURS par analyse
!**   COMMONS:
!**            - QAPADO - VALEURS DONNEES MANQUANTES.
!**            - QAPAVU - DIMENSIONS ET INDICES RELATIFS A *QAVARA*.
!**            - QAPREX - PREDICTEURS RETENUS
!**            - PARDIMO - dimension pour *YOMNUMBR*
!**            - YOMVNMB - liste des codes de predicteurs.
!**            - QACTEX - cles de controle de l'analyse
!**            - YOMPHY - cles de controle de la physique
!**   NAMELIST:
!**            - NAMPRE liste des predicteurs demandes pour les controles
!**                     et les differentes analyses
!**   EXTERNES:
!**            - ABORT  - ROUTINE SYSTEME D'ARRET D'EXECUTION.
!**            - CAVEGI - INITIALISATION DE QACVEG/NACVEG (ISBA)
!**   METHODE:
!**            - definition des predicteurs possibles
!**            - lecture de *NAMPRE* definissant les predicteurs souhaites
!**            - definition par *CAPREDI* des predicteurs utilisables.

! MODIFICATIONS:
!****------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : NMDI
USE YOMLUN   , ONLY : NULNAM
USE QAPAVU   , ONLY : JPPXZ    ,JPPXT    ,JPPXDZ   ,&
 & JPPXHU  ,JPPXST   ,JPPXSN   ,JPPXT2   ,JPPXH2   ,&
 & JPPXU1  ,JPPXQ    ,JPPXU    ,JPPXV    ,JPPXV1   
USE QAPREX   , ONLY : JPNPRE   ,JPCHEK   ,JPANAL   ,NJPP     ,&
 & NPREK   ,NBPREK   ,NPREA    ,NBPREA   ,NKZV     ,&
 & NKTT    ,NKHU     ,NKDZ     ,NKST     ,NKSN     ,&
 & NAPS    ,NATT     ,NAUV     ,NAHU     ,NAT2     ,&
 & NAH2    ,NAV1     ,NASN     ,NAST     ,NKQQ     ,&
 & NAQQ    ,NKT2     ,NKH2     ,NKV1    
USE VARNO_MODULE, ONLY : VARNO, NVNUMAX
USE QAVARA  , ONLY : NVXINV, NCLPAR

IMPLICIT NONE

!     IPRPx : CODE PREDICTEURS POSSIBLES.
!     IPRSx : CODE PREDICTEURS SOUHAITES PUIS SELECTIONNES.

INTEGER(KIND=JPIM) :: IPRPK(JPNPRE,JPCHEK), INBK(JPCHEK)
INTEGER(KIND=JPIM) :: IPRPA(JPNPRE,JPANAL), INBA(JPANAL)

INTEGER(KIND=JPIM) :: JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "capredi.intfb.h"
#include "posnam.intfb.h"

#include "nampre.nam.h"

!**--------------------------------------------------------------------------
!**       1. DEFINITION DES PREDICTANDS ET DES PREDICTEURS ENVISAGEABLES.
!**          -----------------------------------------------------------
!**

IF (LHOOK) CALL DR_HOOK('CANAMI',0,ZHOOK_HANDLE)
INBK = 0
INBA = 0

NKZV = 1
NKTT = 2
NKHU = 3
NKDZ = 4
NKST = 5
NKSN = 6
NKQQ = 7
NKT2 = 8
NKH2 = 9
NKV1 = 10

NAPS = 1
NATT = 2
NAUV = 3
NAHU = 4
NAT2 = 5
NAH2 = 6
NAV1 = 7
NASN = 8
NAST = 9
NAQQ =10

IPRPK(1,NKZV) = VARNO%U !u
IPRPK(2,NKZV) = VARNO%V !v
IPRPK(3,NKZV) = VARNO%Z !phi
IPRPK(4,NKZV) = VARNO%U10M !u10
IPRPK(5,NKZV) = VARNO%V10M !v10
INBK(NKZV) = 5

IPRPK(1,NKTT) = VARNO%T !T
IPRPK(2,NKTT) = VARNO%T2M !T2
INBK(NKTT) = 2

IPRPK(1,NKHU) = VARNO%RH !Hu
IPRPK(2,NKHU) = VARNO%PWC !PWC
IPRPK(3,NKHU) = VARNO%RH2M !Hu2
INBK(NKHU) = 3

IPRPK(1,NKDZ) = VARNO%Z !phi
IPRPK(2,NKDZ) = VARNO%DZ !E
IPRPK(3,NKDZ) = VARNO%T !T
INBK(NKDZ) = 3

IPRPK(1,NKST) = VARNO%TS !SST
INBK(NKST) = 1

!IPRPK(1,NKSN) = VARNO%SDEPTH !snow depth
!IPRPK(2,NKSN) = VARNO%RR !RRliqu
!IPRPK(3,NKSN) = VARNO%SFALL !RRsnow
!INBK(NKSN) = 3
!temporary solution
IPRPK(1,NKSN) = VARNO%SFALL  !quantity of snow
INBK(NKSN) = 1

IPRPK(1,NKQQ) = VARNO%Q !QQ
INBK(NKQQ) = 1
 
IPRPK(1,NKT2) = VARNO%T2M !T2
INBK(NKT2) = 1

IPRPK(1,NKH2) = VARNO%RH2M !Hu2
INBK(NKH2) = 1

IPRPK(1,NKV1) = VARNO%U10M !u10
IPRPK(2,NKV1) = VARNO%V10M !v10
INBK(NKV1) = 2

IPRPA(1,NAPS) = VARNO%U !u
IPRPA(2,NAPS) = VARNO%V !v
IPRPA(3,NAPS) = VARNO%Z !phi
IPRPA(4,NAPS) = VARNO%DZ !E
IPRPA(5,NAPS) = VARNO%T !T
IPRPA(6,NAPS) = VARNO%U10M !u10
IPRPA(7,NAPS) = VARNO%V10M !v10
INBA(NAPS) = 7

IPRPA(1,NATT) = VARNO%U !u
IPRPA(2,NATT) = VARNO%V !v
IPRPA(3,NATT) = VARNO%Z !phi
IPRPA(4,NATT) = VARNO%DZ !E
IPRPA(5,NATT) = VARNO%T !T
IPRPA(6,NATT) = VARNO%T2M !T2
IPRPA(7,NATT) = VARNO%U10M !u10
IPRPA(8,NATT) = VARNO%V10M !v10
INBA(NATT) = 8

INBA(NAUV) = 0

IPRPA(1,NAHU) = VARNO%RH !Hu
IPRPA(2,NAHU) = VARNO%PWC !PWC
IPRPA(3,NAHU) = VARNO%RH2M !Hu2
INBA(NAHU) = 3

IPRPA(1,NAT2) = VARNO%T2M !T2
INBA(NAT2) = 1

IPRPA(1,NAH2) = VARNO%RH2M !Hu2
INBA(NAH2) = 1

IPRPA(1,NAV1) = VARNO%U10M !u10
IPRPA(2,NAV1) = VARNO%V10M !v10
INBA(NAV1) = 2

!IPRPA(1,NASN) = VARNO%SDEPTH !snow depth
!IPRPA(2,NASN) = VARNO%RR !RRliqu
!IPRPA(3,NASN) = VARNO%SFALL !RRsnow
!INBA(NASN) = 3
!temporary solution
IPRPA(1,NASN) = VARNO%SFALL !quantity of snow
INBA(NASN) = 1

IPRPA(1,NAST) = VARNO%TS !SST
INBA(NAST) = 1

IPRPA(1,NAQQ) = VARNO%Q
INBA(NAQQ) = 1

!**--------------------------------------------------------------------------
!**       2. SELECTION DES PREDICTEURS.
!**          -------------------------
!**

DO JJ = 1 , JPCHEK
  IF (INBK(JJ)  >  JPNPRE) CALL ABOR1('CANAMI inconsistant')
ENDDO

IPRSK = NMDI

DO JJ = 1 , JPANAL
  IF (INBA(JJ)  >  JPNPRE) CALL ABOR1('CANAMI inconsistant')
ENDDO

IPRSA = NMDI

CALL POSNAM(NULNAM,'NAMPRE')
READ (NULNAM,NAMPRE) 

! cf qapavu    
NJPP(NKZV) = JPPXZ  ! 1
NJPP(NKTT) = JPPXT  ! 2
NJPP(NKHU) = JPPXHU ! 6
NJPP(NKDZ) = JPPXDZ ! 5 
NJPP(NKST) = JPPXST ! 7
NJPP(NKSN) = JPPXSN ! 8
NJPP(NKQQ) = JPPXQ  ! 9 
NJPP(NKT2) = JPPXT2 ! 10
NJPP(NKH2) = JPPXH2 ! 11
NJPP(NKV1) = JPPXU1 ! 12

NVXINV(:)  = 0
NVXINV( VARNO%U ) = JPPXU ! 3
NVXINV( VARNO%V ) = JPPXV ! 4
NVXINV( VARNO%Z ) = JPPXZ
NVXINV( VARNO%DZ ) = JPPXDZ
NVXINV( VARNO%RH ) = JPPXHU
NVXINV( VARNO%PWC ) = 0     ! there is no statistical model for PWC in CANARI
NVXINV( VARNO%RH2M ) = JPPXH2
NVXINV( VARNO%T ) = JPPXT
NVXINV( VARNO%T2M ) = JPPXT2
NVXINV( VARNO%TS ) = JPPXST
NVXINV( VARNO%SDEPTH ) = JPPXSN
NVXINV( VARNO%RR ) = JPPXSN
NVXINV( VARNO%SFALL ) = JPPXSN
NVXINV( VARNO%U10M ) = JPPXU1
NVXINV( VARNO%V10M ) = JPPXV1 ! 13
NVXINV( VARNO%Q ) = JPPXQ

NCLPAR(:)  = 0
NCLPAR( VARNO%U ) = NKZV      ! 1
NCLPAR( VARNO%V ) = NKZV      
NCLPAR( VARNO%Z ) = NKZV      
NCLPAR( VARNO%DZ ) = NKDZ     ! 4
NCLPAR( VARNO%RH ) = NKHU     ! 3
NCLPAR( VARNO%RH2M ) = NKH2   ! 9
NCLPAR( VARNO%T ) = NKTT      ! 2
NCLPAR( VARNO%T2M ) = NKT2    ! 8
NCLPAR( VARNO%TS ) = NKST     ! 5
NCLPAR( VARNO%SDEPTH ) = NKSN ! 6
NCLPAR( VARNO%RR ) = NKSN     ! 6
NCLPAR( VARNO%SFALL ) = NKSN  ! 6
NCLPAR( VARNO%U10M ) = NKV1   ! 10
NCLPAR( VARNO%V10M ) = NKV1   
NCLPAR( VARNO%Q ) = NKQQ      ! 7

DO JJ = 1 , JPCHEK
  CALL CAPREDI(IPRSK(1,JJ), IPRPK(1,JJ), INBK(JJ),NBPREK(JJ), NPREK(1,JJ))
ENDDO

DO JJ = 1 , JPANAL
  CALL CAPREDI(IPRSA(1,JJ), IPRPA(1,JJ), INBA(JJ),NBPREA(JJ), NPREA(1,JJ))
ENDDO

IF (LHOOK) CALL DR_HOOK('CANAMI',1,ZHOOK_HANDLE)

END SUBROUTINE CANAMI
