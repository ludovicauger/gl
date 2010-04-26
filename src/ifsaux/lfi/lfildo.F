      SUBROUTINE LFILDO ( KREP, KNUMER, KREC, KTAB, KNBLEC, KFACTM,
     S                    KRETIN )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
      USE SAMIO_MOD
#include "lficomt.h"
C****
C        Sous-programme charge des Lectures de DOnnees du logiciel LFI,
C     *SAUF* pour les articles d'index de type caractere.
C**
C     Arguments: KREP   (Sortie) ==> Code-reponse ( zero si OK; code-
C                                    reponse du "READ" FORTRAN sinon);
C                KNUMER (Entree) ==> NUMERo d'unite logique FORTRAN;
C                KREC   (Entree) ==> Numero d'enregistrement a lire;
C                KTAB   (Sortie) ==> Zone a lire, de Longueur
C                                    JPLARD*KFACTM *mots*;
C                KNBLEC (Entree  ==> Compteur de LECtures sur l'unite;
C                       +Sortie)
C                KFACTM (Entree) ==> FACteur Multiplicatif LFI de
C                                    l'unite logique;
C                KRETIN (Sortie) ==> Code-retour interne.
C
#include "lficom0.h"
C
      INTEGER KREP, KNUMER, KREC, KNBLEC, KFACTM, KRETIN
#ifndef f77
#include "precision.h"
C
      INTEGER (KIND=JPDBLE)  KTAB (JPLARD*KFACTM)
#else
      INTEGER KTAB (JPLARD*KFACTM)
#endif
      LOGICAL :: LLSAMIO
C
C        LECTURE .
C
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('LFILDO',0,ZHOOK_HANDLE)
      LLSAMIO = SAMIO_HAS_OPENED(KNUMER)
      IF (LLSAMIO) THEN
#ifdef USE_SAMIO
         CALL SAMIO_READ (UNIT=KNUMER,REC=KREC,ERR=901,IOSTAT=KREP, 
     &        ARRAY=KTAB)
         IF (KREP /= 0) GOTO 901
#endif
      ELSE
         READ (UNIT=KNUMER,REC=KREC,ERR=901,IOSTAT=KREP) KTAB
      ENDIF
C
      IF (LMISOP) THEN
        PRINT *,'+++++ LFILDO - READ / ',KNUMER,', REC = ',KREC,
     S          ' +++++'
      ENDIF
C
      KNBLEC=KNBLEC+1
      KRETIN=0
      GOTO 1001
C
  901 CONTINUE
      KRETIN=2
C
 1001 CONTINUE
C
      IF (LHOOK) CALL DR_HOOK('LFILDO',1,ZHOOK_HANDLE)
      RETURN
C
      IF (LHOOK) CALL DR_HOOK('LFILDO',1,ZHOOK_HANDLE)
      END
