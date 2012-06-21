      SUBROUTINE LFITRA ( KREP, KNUMER, KREC, KTAB, LDSENS, KNBES,
     S                    KFACTM, * )
#include "lficomt.h"
C****
C        SOUS-PROGRAMME CHARGE DES ECRITURES/LECTURES FORTRAN DU
C     LOGICIEL LFI, *SAUF* POUR LES ARTICLES D'INDEX DE TYPE CARACTERE.
C**
C     ARGUMENTS : KREP   ==> CODE-REPONSE ( ZERO SI OK; CODE REPONSE
C                                           SS-PROG. E/S FORTRAN SINON);
C                 KNUMER ==> NUMERO D'UNITE LOGIQUE FORTRAN CONCERNEE;
C                 KREC   ==> NUMERO D'ENREGISTREMENT A TRAITER;
C                 KTAB   ==> Zone a transferer, de Longueur
C                            JPLARD*KFACTM;
C                 LDSENS ==> SENS DE TRANSFERT; (VRAI SI LECTURE,
C                                                FAUX SI ECRITURE )
C                 KNBES  ==> Compteur d'Entrees/Sorties sur l'unite;
C                 KFACTM ==> FACteur Multiplicatif de l'unite logique;
C                 *      ==> ETIQUETTE DE RETOUR EN CAS D'ERREUR E/S.
C
#include "lficom0.h"
C
      INTEGER KREP, KNUMER, KREC, KNBES, KFACTM
#ifndef f77
#include "precision.h"
C
      INTEGER (KIND=JPDBLE)  KTAB (JPLARD*KFACTM)
#else
      INTEGER KTAB (JPLARD*KFACTM)
#endif
C
      LOGICAL LDSENS
C
      IF (LDSENS) THEN
C
C        LECTURE .
C
        READ (UNIT=KNUMER,REC=KREC,ERR=901,IOSTAT=KREP) KTAB
        IF (LMISOP)
     S PRINT *,'+++++ LFITRA - READ / ',KNUMER,', REC = ',KREC,' +++++'
C
      ELSE
C
C        ECRITURE .
C
        WRITE (UNIT=KNUMER,REC=KREC,ERR=901,IOSTAT=KREP) KTAB
        IF (LMISOP)
     S PRINT *,'+++++ LFITRA - WRITE / ',KNUMER,', REC = ',KREC,' +++++'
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
