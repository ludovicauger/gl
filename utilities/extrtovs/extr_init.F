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
      NBSAT = 1
!      NTSAT(1:2)=(/ 203,205 /)
      NTSAT(1)=205

!  - 3 -  initialisation common REFDATA

      NBCANO = JP_NBCANO
      NBPRED = JP_NBPRED

!  - 4 -  Initialisation niveaux pression

      NBNIMOD=43
      QTPNIV(:) = (/ 0.10,    0.29,    0.69,   1.42,    2.61,
     *               4.41,    6.95,   10.37,  14.81,   20.40,
     *              27.26,   35.51,   45.29,  56.73,   69.97,
     *              85.18,  102.05,  122.04, 143.84,  167.95, 
     *             194.36,  222.94,  253.71, 286.60,  321.50,
     *             358.28,  396.81,  436.95, 478.54,  521.46,  
     *             565.54,  610.60,  656.43, 702.73,  749.12,
     *             795.09,  839.95,  882.80, 922.46,  957.44,
     *             985.88, 1005.43, 1013.25 /)
      QTDLOGP(1:NBNIMOD-1) = 
     &   ALOG(QTPNIV(2:NBNIMOD)) - ALOG(QTPNIV(1:NBNIMOD-1))
      QTDP(1:NBNIMOD-1) = QTPNIV(2:NBNIMOD) - QTPNIV(1:NBNIMOD-1)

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

      SUBROUTINE EXTR_INIT_2(PTOVS_NEW)

!=====================================================================
!  Objet : initialisation des tableaux
!
!====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE EXTR_MODULE
      USE YOMEXTR
!include "yomextr.h"
#include "yomcsts.h"

      TYPE(DATA_TOVS), INTENT (OUT) :: PTOVS_NEW(NBMOCMA)

!  - 1 -  Initialisation des tableaux

      PTOVS_NEW(:)%NDATE=NMDI 
      PTOVS_NEW(:)%NHEUR=NMDI 
      PTOVS_NEW(:)%NCIEL=NMDI 
      PTOVS_NEW(:)%NPOS=NMDI 
      PTOVS_NEW(:)%NSCAN=NMDI 
      PTOVS_NEW(:)%VLAT=RMDI 
      PTOVS_NEW(:)%VLON=RMDI 
      PTOVS_NEW(:)%VOZO=RMDI 
      DO JTB=1,2
        DO JCANO=1,NBCANO
          PTOVS_NEW(:)%VTB(JTB,JCANO)=RMDI
        END DO
      END DO
      DO JPRED=1,NBPRED
        PTOVS_NEW(:)%PREDE(JPRED)=RMDI
      ENDDO

!  - 2 -  Fin

      RETURN

      END SUBROUTINE EXTR_INIT_2

