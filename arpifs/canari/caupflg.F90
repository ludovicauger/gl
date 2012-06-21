SUBROUTINE CAUPFLG(KBUFR,KDIM,KTAG)

!-----------------------------------------------------------------------
!   CAUPFLG : Mise a jour du flag d'utilisation des observations dans 
!   -------   les differentes analyses en memoire distribuee
!
!    auteur : F. Taillefer  12/00
!-----------------------------------------------------------------------
!
!  ENTREES/SORTIES :
!  ------- -------
!    KBUFR : tableau des flags pour tous les parametres
!    KDIM  : dimension de KBUFR
!
!  ENTREES :
!  -------
!    KTAG  : etiquette d'envoi
!
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMMPI   , ONLY : MINTET
USE YOMCT0   , ONLY : NPROC
USE MPL_MODULE

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM,KTAG
INTEGER_M :: KBUFR(KDIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLG,IFLGF,ILREC,IRECVID,ITAG,ITAG1,IERR,JP,JO,JBIT

INTEGER_M :: IBUFGL(KDIM,NPROC),IBIT(NPROC)

#include "qabitu.h"

!-----------------------------------------------------------------------
!  - 1 -  Recuperation de tous les flags par le processeur 1
!         --------------------------------------------------

ITAG=MTAGGSUM+KTAG

IF (MYPROC == 1) THEN
  IBUFGL(:,1)=KBUFR(:)
  DO JP = 2 , NPROC
    CALL MPL_RECV(KBUFR,KSOURCE=NPRCIDS(JP),KTAG=ITAG1,KOUNT=ILREC, &
      & CDSTRING='CAUPFLG:')
    IF (ILREC /= KDIM) CALL ABOR1('CAUPFLG 1: MESSAGE LENGTH OF WRONG SIZE')
    IBUFGL(:,JP)=KBUFR(:)
  ENDDO
ELSE
  CALL MPL_SEND(IBUFGL,KDEST=NPRCIDS(1),KTAG=ITAG,CDSTRING='CAUPFLG:')
ENDIF

!-----------------------------------------------------------------------
!  - 2 -  Elaboration valeur finale du flag d'utilisation
!         -----------------------------------------------

! on ne s'interesse qu'aux bits 21 a 28 pour l'analyse

IF (MYPROC == 1) THEN
  DO JO = 1 , KDIM
    DO JBIT = 21 , 28
      IFLG=0
      DO JP = 1 , NPROC
        IBIT(JP)=KBITLU(IBUFGL(JO,JP),JBIT,1)
        IFLG=IFLG+IBIT(JP)
      ENDDO
      IFLGF=MIN(1,IFLG)
      IBUFGL(JO,1)=KBIT1OU0(IBUFGL(JO,1),IFLGF,JBIT)
    ENDDO
  ENDDO
ENDIF

!-----------------------------------------------------------------------
!  - 3 -  Envoi du flag a tous les processeurs
!         ------------------------------------

IF (MYPROC == 1) THEN
  KBUFR(:)=IBUFGL(:,1)
  DO JP = 2 , NPROC
    ITAG=MTAGGSUM+JP
    CALL MPL_SEND(KBUFR,KDEST=NPRCIDS(JP),KTAG=ITAG,CDSTRING='CAUPFLG:')
  ENDDO
ELSE
  ITAG=MTAGGSUM+MYPROC
  CALL MPL_RECV(IBUFGL(:,1),KSOURCE=NPRCIDS(1),KTAG=ITAG1,KOUNT=ILREC, &
      & CDSTRING='CAUPFLG:')
  IF (ILREC /= KDIM) CALL ABOR1('CAUPFLG 2: MESSAGE LENGTH OF WRONG SIZE')
  KBUFR(:)=IBUFGL(:,1)
ENDIF

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE CAUPFLG
