      SUBROUTINE LFILCC ( KREP, KNUMER, KREC, CDTAB, KNBLEC, KFACTM,
     S                    KRETIN )
#include "lficomt.h"
C****
C        Sous-programme charge des Lectures de Chaines de Caracteres
C     du logiciel LFI (articles d'index "noms").
C**
C     Arguments: KREP   (Sortie) ==> Code-reponse ( zero si OK; code-
C                                    reponse du "READ" FORTRAN sinon);
C                KNUMER (Entree) ==> NUMERo d'unite logique FORTRAN;
C                KREC   (Entree) ==> Numero d'enregistrement a lire;
C                KTAB   (Sortie) ==> Zone a lire, de Longueur
C                                    JPLARD*KFACTM *mots*;
C                KNBLEC (Entree) ==> Compteur de LECtures sur l'unite;
C                       +Sortie)
C                KFACTM (Entree) ==> FACteur Multiplicatif LFI de
C                                    l'unite logique;
C                KRETIN (Sortie) ==> Code-retour interne.
C
#include "lficom0.h"
C
      INTEGER KREP, KNUMER, KREC, KNBLEC, KFACTM, KRETIN
C
      CHARACTER CDTAB (JPNXNA*KFACTM)*(JPNCPN)
C
C        LECTURE .
C
      READ (UNIT=KNUMER,REC=KREC,ERR=901,IOSTAT=KREP) CDTAB
C
      IF (LMISOP) THEN
        PRINT *,'+++++ LFILCC - READ / ',KNUMER,', REC = ',KREC,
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
      RETURN
C
      END
