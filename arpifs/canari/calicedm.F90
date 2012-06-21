SUBROUTINE CALICEDM
!****--------------------------------------------------------------------------
!****   CALICEDM : CALCUL DES ECART-TYPES D'ERREUR D'ANALYSE ET ALIMENTATION
!****   --------   DU FICHIER POUR L'ASSIMILATION DES STATISTIQUES.
!****
!****    Auteurs :      P. MOLL et F. TAILLEFER    16/11/92
!****--------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSEFRE   ,NSPEC2   ,NSPEC2G
USE YOMCT0   , ONLY : LELAM    ,NPRTRW
USE YOMGEM   , ONLY : NGPTOT
USE YOMLUN   , ONLY : NULOUT   ,NULASS
USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,NBSETLEV
USE YOMOP    , ONLY : NASPIO
USE YOMMPG   , ONLY : NPOSSP
USE QACTEX   , ONLY : LAEUVT   
USE QASSET   , ONLY : ESIG
USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

#ifdef DOC
!* BUT : CALCUL DES ECART-TYPES D'ERREUR D'ANALYSE POUR PHI ET HU (SI ELLES
!* ---   ONT ETE ANALYSEES BIEN SUR !!!) SUR LES NFLEVG NIVEAUX DU MODELE.
!*       OUVERTURE ET ALIMENTATION DU FICHIER STATISTIQUE PAR CES DEUX CHAMPS
!*       (POUR INTEGRATION DANS LE CALCUL DES ECART-TYPES D'ERREUR DE
!*       PREVISION DANS LA FUTURE ANALYSE QUI UTILISERA UN GUESS FABRIQUE A
!*       PARTIR DE L'ANALYSE ACTUELLE).

!* ROUTINE APPELANTE :    *CANARI*
!* -----------------

!* SOUS-PROGRAMME APPELE :  REESPE - EREESPE
!* ---------------------

!* ARGUMENT D'ENTREE :
!* -----------------
!*    Explicite : aucun
!*    Implicite : YOMDIM YOMCT0 YOMGEM YOMLAP YOMLUN
!*                QASSET QACTEX  QAGPSF

!* ARGUMENT DE SORTIE :
!* ------------------
!*    Explicite : aucun
!*    Implicite : aucun

!* MODIFICATIONS :
!* -------------
!*     95-10-12 F. TAILLEFER : le fichier des statistiques assimilees est
!*                             desormais en coordonnees spectrales (et non plus
!*                             en points de grille).
!*     95-12-25 Y. Bouteloup : Recuperation d'ecarts types utiles en previsibilite
!*     97-12-15 D. Giard     : call to EREESPE
!*     98-02-13 R. El Khatib : DIWRSPE -> DIWRSPE+SPREORD
!*     01-03-20 S. Ivatek-Sahdan : call DIWRSPE -> call DIWRSPE0
!*     01-08-07 R. El Khatib : Pruning options
!****--------------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER (LEN = 8) ::  CLTYP(2*NFLEVG)
INTEGER(KIND=JPIM) :: ILEV(2*NFLEVG)
REAL(KIND=JPRB) :: ZCH1(NGPTOT,NFLEVG), ZCH2(NGPTOT,NFLEVG), ZECH(NSPEC2)
REAL(KIND=JPRB) :: ZICH1(NFLSUR,NSPEC2), ZICH2(NFLSUR,NSPEC2)
REAL(KIND=JPRB) :: ZSPECG(NSPEC2G,2*NFLEVG), ZDATA(NSEFRE)

INTEGER(KIND=JPIM) :: IND, INUML, IOPROC, IREP, JFLD, JLEV, JN, JPG, JSP, I_KBSOUT, IBSETV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "diwrspe0.intfb.h"
#include "ereespe.intfb.h"
#include "reespe.intfb.h"
#include "spreord.intfb.h"
#include "suarpio.intfb.h"

!**----------------------------------------------------------------------------
!**   1.    Calcul de sigma PHI.
!**         -------------------

IF (LHOOK) CALL DR_HOOK('CALICEDM',0,ZHOOK_HANDLE)
IF ( .NOT. LAEUVT ) THEN
  RSGPHI(:,:)=ESIG(1:NFLEVG,:)
ENDIF

!**----------------------------------------------------------------------------
!**   2.    Calcul de sigma Humidite.
!**         ------------------------

!     IF ( .NOT. LAEHUM ) THEN
RSGHUM(:,:)=ESIG(NFLEVG+1:2*NFLEVG,:)
!     ENDIF

!**----------------------------------------------------------------------------
!**   3.    Ecriture des champs d'ecart-types.
!**         ---------------------------------

!*    3.1.  Passage des champs d'ecart-type dans l'espace spectral

DO JN = 1 , NFLEVG
  DO JPG = 1 , NGPTOT
    ZCH1(JPG,JN)=RSGPHI(JN,JPG)
    ZCH2(JPG,JN)=RSGHUM(JN,JPG)
  ENDDO
ENDDO

IF ( .NOT. LELAM ) THEN
  CALL REESPE(NFLSUR,NFLEVG,ZICH1,ZCH1)
  CALL REESPE(NFLSUR,NFLEVG,ZICH2,ZCH2)
ELSE
  CALL EREESPE(NFLSUR,NFLEVG,ZICH1,ZCH1)
  CALL EREESPE(NFLSUR,NFLEVG,ZICH2,ZCH2)
ENDIF

!*    3.2.  Envoi des champs aux processeurs concernes

CALL SUARPIO(2)
INUML=0
DO JLEV = 1 , NFLEVG
  INUML=INUML+1
  CLTYP(INUML)='ETAPHI'
  ILEV(INUML)=JLEV
  ZECH(:)=ZICH1(JLEV,:)
  IF (NASPIO(1,INUML) /= MYPROC) THEN
    IOPROC=NASPIO(1,INUML)
    CALL DIWRSPE0(IOPROC,NBSETLEV(JLEV),1,0,NSPEC2,1,NPOSSP,NPRTRW,ZECH)
  ELSE
    IND=1
    DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
      ZSPECG(JSP,INUML)=ZECH(IND)
      IND=IND+1
    ENDDO
  ENDIF
  INUML=INUML+1
  ZECH(:)=ZICH2(JLEV,:)
  CLTYP(INUML)='ETAHU'
  ILEV(INUML)=JLEV
  IF (NASPIO(1,INUML) /= MYPROC) THEN
    IOPROC=NASPIO(1,INUML)
    CALL DIWRSPE0(IOPROC,NBSETLEV(JLEV),1,0,NSPEC2,1,NPOSSP,NPRTRW,ZECH)
  ELSE
    IND=1
    DO JSP = NPOSSP(MYSETA) , NPOSSP(MYSETA+1)-1
      ZSPECG(JSP,INUML)=ZECH(IND)
      IND=IND+1
    ENDDO
  ENDIF
ENDDO

I_KBSOUT=INUML

!*    3.3.  Alimentation fichier apres reception des champs

WRITE(NULOUT,'(/,'' --> alimentation par ecart-types''&
 & ,'' d erreur d analyse'')')  

DO JFLD = 1 , I_KBSOUT
  IF (NASPIO(1,JFLD) == MYPROC) THEN
    IOPROC=NASPIO(1,JFLD)
    IBSETV=NBSETLEV(ILEV(JFLD))
    CALL DIWRSPE0(IOPROC,IBSETV,1,1,NSPEC2G,1,NPOSSP,NPRTRW,ZSPECG(1,JFLD))
    CALL SPREORD(1,ZDATA,ZSPECG(1,JFLD),.FALSE.)
    CALL FAIENC(IREP,NULASS,'S',ILEV(JFLD),CLTYP(JFLD),ZDATA,.TRUE.)
  ENDIF
ENDDO

!**----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CALICEDM',1,ZHOOK_HANDLE)
END SUBROUTINE CALICEDM
