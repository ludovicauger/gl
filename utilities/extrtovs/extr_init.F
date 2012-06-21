!#####################################################################
!
!  Objet : Initialisations
!
!  Modules :
!     EXTR_INIT_0  : initialisations common et NAMELIST  12/97
!     EXTR_INIT_1  : initialisations liees au cmafoc     02/99
!     EXTR_INIT_2  : initialisation des tableaux         12/97
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!====================================================================
!  21/05/1999 : V03 : NBRESM=80 ajout data tant que pas atteint
!                     modifiable en namelist
!                     remplace IOPER
!  25/05/1999 : V03 : passage a 43 niveaux
!                     supression NBNIHU
!                     modif initialisation niveaux de pression
!  29/09/1999 : V04 : elim NBCANO - init liste canaux
!  03/04/2001 : Add NOAA16 (satid 207) - E. Gerard
!
!#####################################################################

      SUBROUTINE EXTR_INIT_0

!=====================================================================
!  Objet : initialisations generales
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE YOMEXTR
      USE EXTR_MODULE
#include "param.h"
#include "yomoba.h"
#include "yomcmddr.h"

!  - 1 -  initialisation common CONST

      NULNAM0 = 5
      NULTOVS = 10
      NULARCH = 12
      PI = 3.141592654

!  - 2 -  Initialisation de la namelist NAARG 
!      contient tous les satellites utilisables

      NBRESM = 80
      NBSAT = 3
      NTSAT(1:3)=(/ 205,206,207 /)

!  - 3 -  initialisation common REFDATA

      NBPRED = JP_NBPRED
! format archivage 
      NTNBCANO(205)=20      ! NOAA14 hirs-msu-ssu
      NTNUMCANO(205,1:NTNBCANO(205))=
     &   (/ (I,I=1,8) , (I+1,I=9,14) , (I+7,I=15,20) /)
      NTNBCANO(206)=25      ! NOAA15 hirs-amsua
      NTNUMCANO(206,1:NTNBCANO(206))=
     &   (/ (I,I=1,8) , (I+1,I=9,14) , (I+17,I=15,25) /)
      NTNBCANO(207)=25      ! NOAA16 hirs-amsua
      NTNUMCANO(207,1:NTNBCANO(207))=
     &   (/ (I,I=1,8) , (I+1,I=9,14) , (I+17,I=15,25) /)

!  - 4 -  Initialisation niveaux pression

      NBNIMOD=43
      NBVALMOD=7

!  - 5 -  Fin du sous-programme

      RETURN

      END SUBROUTINE EXTR_INIT_0

!#####################################################################

      SUBROUTINE EXTR_INIT_1

!=====================================================================
!  Objet : initialisations liees aux infos cmafoc
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE YOMEXTR
#include "param.h"
#include "yomoba.h"
#include "yomcmddr.h"

!  - 1 -  initialisation common REFSAT

      NBSATCMA=6
      NTINDSAT(1,1)=NCD2SAI1
      NTINDSAT(2,1)=NCD2SAI2
      NTINDSAT(3,1)=NCD2SAI3
      NTINDSAT(4,1)=NCD2SAI4
      NTINDSAT(5,1)=NCD2SAI5
      NTINDSAT(6,1)=NCD2SAI6
      NTINDSAT(1,2)=NCD2SAT1
      NTINDSAT(2,2)=NCD2SAT2
      NTINDSAT(3,2)=NCD2SAT3
      NTINDSAT(4,2)=NCD2SAT4
      NTINDSAT(5,2)=NCD2SAT5
      NTINDSAT(6,2)=NCD2SAT6

!  - 2 -  initialisation common LOCDATA

      NBMOBS=0
      NBMOCMA=0
      DO JS=1,NBSATCMA
        DO JSA=1,NBSAT
          IF(MOBDD2(NTINDSAT(JS,1),1) == NTSAT(JSA)) 
     &           NBMOCMA=INT(MAX(NBMOCMA,MOBDD2(NTINDSAT(JS,2),1)))
        END DO
      END DO

      RETURN

      END SUBROUTINE EXTR_INIT_1

!#####################################################################

      SUBROUTINE EXTR_INIT_2(PTOVS_NEW,PTB_NEW)

!=====================================================================
!  Objet : initialisation des tableaux
!
!====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE EXTR_MODULE
      USE YOMEXTR
#include "yomcsts.h"

      TYPE(DATA_TOVS), INTENT (OUT) :: PTOVS_NEW(NBMOCMA)
      REAL PTB_NEW(NBMOCMA,2,NBCANO)

!  - 1 -  Initialisation des tableaux

      PTOVS_NEW(:)%NDATE=NMDI 
      PTOVS_NEW(:)%NHEUR=NMDI 
      PTOVS_NEW(:)%NCIEL=NMDI 
      PTOVS_NEW(:)%NPOS=NMDI 
      PTOVS_NEW(:)%NSCAN=NMDI 
      PTOVS_NEW(:)%VLAT=RMDI 
      PTOVS_NEW(:)%VLON=RMDI 
      PTOVS_NEW(:)%VOZO=RMDI 
      DO JPRED=1,NBPRED
        PTOVS_NEW(:)%PREDE(JPRED)=RMDI
      ENDDO

      PTB_NEW(:,:,:)=RMDI

!  - 2 -  Fin

      RETURN

      END SUBROUTINE EXTR_INIT_2

