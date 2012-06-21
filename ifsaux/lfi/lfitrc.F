      SUBROUTINE LFITRC ( KREP, KNUMER, KREC, CDTAB, LDSENS, KNBES,
     S                    KFACTM, * )
#include "lficomt.h"
C****
C        SOUS-PROGRAMME CHARGE DES ECRITURES/LECTURES FORTRAN DU
C     LOGICIEL LFI *POUR LES ARTICLES D'INDEX DE TYPE CARACTERE*.
C**
C     ARGUMENTS : KREP   ==> CODE-REPONSE ( ZERO SI OK; CODE REPONSE
C                                           SS-PROG. E/S FORTRAN SINON);
C                 KNUMER ==> NUMERO D'UNITE LOGIQUE FORTRAN CONCERNEE;
C                 KREC   ==> NUMERO D'ENREGISTREMENT A TRAITER;
C                 CDTAB  ==> TABleau a transferer, JPNXNA*KFACTM objets;
C                 LDSENS ==> SENS DE TRANSFERT; (VRAI SI LECTURE,
C                                                FAUX SI ECRITURE )
C                 KNBES  ==> COMPTEUR D'E/S FAITES SUR L'UNITE LOG;
C                 *      ==> ETIQUETTE DE RETOUR EN CAS D'ERREUR E/S.
C
#include "lficom0.h"
C
      CHARACTER CDTAB (JPNXNA*KFACTM)*16
C
      LOGICAL LDSENS
C
      IF (LDSENS) THEN
C
C        LECTURE .
C
        READ (UNIT=KNUMER,REC=KREC,ERR=901,IOSTAT=KREP) CDTAB
        IF (LMISOP)
     S PRINT *,'*/*/* LFITRC - READ / ',KNUMER,', REC = ',KREC,' */*/*'
C
      ELSE
C
C        ECRITURE .
C
        WRITE (UNIT=KNUMER,REC=KREC,ERR=901,IOSTAT=KREP) CDTAB
        IF (LMISOP)
     S PRINT *,'*/*/* LFITRC - WRITE / ',KNUMER,', REC = ',KREC,' */*/*'
C
      ENDIF
C
      KNBES=KNBES+1
      RETURN
C
  901 CONTINUE
C
      RETURN 1
C
      END
