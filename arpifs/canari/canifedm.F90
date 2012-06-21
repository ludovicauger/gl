SUBROUTINE CANIFEDM
!****-----------------------------------------------------------------------
!****   CANIFEDM : SAUVEGARDE SUR FICHIER DES ECART-TYPES D'ERREUR DU GUESS.
!****   --------
!****     Auteur :      F. TAILLEFER  14/01/93
!****-----------------------------------------------------------------------
!**    Modifications :
!**    -------------
!**         F. TAILLEFER : le fichier des statistiques assimilees est
!**            12/10/95    desormais en coordonnees spectrales (et non plus
!**                        en points de grille).
!**         D. Giard     : 97-12-15  call to EREESPE
!**         JF. Estrade  : 97-11     CANIFE --> CANIFESM et CANIFEDM
!**         F. Taillefer : 98-02     debugging pour le MP
!**         R. El Khatib : 98-02-13  DIWRSPE -> DIWRSPE+SPREORD
!**     S. Ivatek-Sahdan : 01-03-20  call DIWRSPE -> call DIWRSPE0
!****-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR   ,NSPEC2   ,NSPEC2G  ,NSEFRE
USE YOMCT0   , ONLY : LELAM    ,NPRTRW
USE YOMGEM   , ONLY : NGPTOT
USE YOMLUN   , ONLY : NULOUT   ,NULASS
USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,NBSETLEV
USE YOMOP    , ONLY : NASPIO
USE YOMMPG   , ONLY : NPOSSP
USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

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

!**-------------------------------------------------------------------------
!**   1.    Remplissage du fichier par les champs d'ecart-types.
!**         ---------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CANIFEDM',0,ZHOOK_HANDLE)
WRITE(NULOUT,'(/,'' REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
WRITE(NULOUT,'('' --> alimentation par ecart-types'',&
 & '' d erreur du guess'')')  

!*    1.1.  Passage des champs d'ecart-type dans l'espace spectral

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

!*    1.2.  Envoi des champs aux processeurs concernes

CALL SUARPIO(2)
INUML=0
DO JLEV = 1 , NFLEVG
  INUML=INUML+1
  CLTYP(INUML)='ETPPHI'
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
  CLTYP(INUML)='ETPHU'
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

!*    1.3.  Alimentation fichier apres reception des champs

DO JFLD = 1 , I_KBSOUT
  IF (NASPIO(1,JFLD) == MYPROC) THEN
    IOPROC=NASPIO(1,JFLD)
    IBSETV=NBSETLEV(ILEV(JFLD))
    CALL DIWRSPE0(IOPROC,IBSETV,1,1,NSPEC2G,1,NPOSSP,NPRTRW,ZSPECG(1,JFLD))
    CALL SPREORD(1,ZDATA,ZSPECG(1,JFLD),.FALSE.)
    CALL FAIENC(IREP,NULASS,'S',ILEV(JFLD),CLTYP(JFLD),ZDATA,.TRUE.)
  ENDIF
ENDDO

!**-------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANIFEDM',1,ZHOOK_HANDLE)
END SUBROUTINE CANIFEDM
