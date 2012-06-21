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

      IOPER=1
      NBSAT = 2
      NTSAT(1:2)=(/ 203,205 /)

!  - 3 -  initialisation common REFDATA

      NBCANO = JP_NBCANO
      NBPRED = JP_NBPRED
      NBRESM = 150

!  - 4 -  Initialisation niveaux pression

      NBNIMOD=40
      NBNIHU=15
      QTPNIV(:) = (/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0,
     &   10.0,15.0,20.0,25.0,30.0,50.0,60.0,70.0,85.0,100.0,
     &   115.0,135.0,150.0,200.0,250.0,300.0,350.0,400.0,
     &   430.0,475.0,500.0,570.0,620.0,670.0,700.0,780.0,
     &   850.0,920.0,950.0,1000.0/)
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

