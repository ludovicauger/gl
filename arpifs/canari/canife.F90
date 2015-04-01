SUBROUTINE CANIFE
!****-----------------------------------------------------------------------
!****   CANIFE : SAUVEGARDE SUR FICHIER DES ECART-TYPES D'ERREUR DU GUESS.
!****   --------
!****     Auteur :      F. TAILLEFER  14/01/93
!****-----------------------------------------------------------------------

!**    Modifications :
!**    -------------
!       S. Ivatek-Sahdan : 01-03-20  call DIWRSPE -> call DIWRSPE0
!       F. Taillefer : 04-08-04  on repasse en fichier points de grille
!       R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!       P. Marguinaud: 18-Jun-2012 fix array bounds
!****-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGEM   , ONLY : YRGEM
USE YOMLUN   , ONLY : NULOUT, NULASS
USE YOMMP0   , ONLY : MYPROC
USE YOMOPH   , ONLY : YROPH
USE QAGPSF   , ONLY : RSGHUM, RSGPHI
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV

IMPLICIT NONE

CHARACTER (LEN = 8) :: CLTYP(2*YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: ILEV(2*YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZCH(YRGEM%NGPTOT,2*YRDIMV%NFLEVG),ZFIELD(YRGEM%NGPTOTG,2*YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: IND, IOPROC, IREP, JN, JPG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suarpio.intfb.h"

!**-------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

IF (LHOOK) CALL DR_HOOK('CANIFE',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, NGPTOTG=>YRGEM%NGPTOTG, &
 & NAGDIO=>YROPH%NAGDIO)

WRITE(NULOUT,'(/,'' REMPLISSAGE FICHIER STATISTIQUE ANALYSE'')')
WRITE(NULOUT,'('' --> alimentation par ecart-types'',&
 & '' d erreur du guess'')')  

DO JN = 1,NFLEVG
  DO JPG = 1,NGPTOT
    ZCH(JPG,JN)=RSGPHI(JN,JPG)
    ZCH(JPG,JN+NFLEVG)=RSGHUM(JN,JPG)
  ENDDO
  CLTYP(JN)='ETPPHI'
  CLTYP(JN+NFLEVG)='ETPHU'
  ILEV(JN)=JN
  ILEV(JN+NFLEVG)=JN
ENDDO

IND=2*NFLEVG

CALL SUARPIO(2)

!**-------------------------------------------------------------------------
!**   2.    Regroupement champs et ecriture dans le fichier.
!**         -----------------------------------------------

DO JN = 1,IND
  IF (NAGDIO(1,JN) /= MYPROC) THEN
    IOPROC=NAGDIO(1,JN)
    CALL DIWRGRID_SEND(IOPROC,1,ZCH(1,JN),JN)
  ENDIF
ENDDO

DO JN = 1,IND
  IF (NAGDIO(1,JN) == MYPROC) THEN
    IOPROC=NAGDIO(1,JN)
    CALL DIWRGRID_RECV(1,ZCH(:,JN),JN,ZFIELD(:,JN))
    CALL FAIENC(IREP,NULASS,'S',ILEV(JN),CLTYP(JN),ZFIELD(1,JN),.FALSE.)
  ENDIF
ENDDO

!**-------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CANIFE',1,ZHOOK_HANDLE)
END SUBROUTINE CANIFE
