      SUBROUTINE ECRBIN ( KREP, KUNITE, KTAB, KLONG, CDTYPE, KNBIMO,
     S                    LDBLOC )
C****
C     Sous-programme ECRBIN - ECRiture de donnees type chaine BINaire.
C
C     But: Ecrire sur une unite logique FORTRAN, dont le fichier
C          associe est destine a l'export sur un autre systeme
C          (ftp en type binaire ou equivalent)
C
C Methode:  
C          Le nombre de bits par caractere est suppose le meme sur le
C          systeme local et sur le systeme distant.
C
C          Pour de telles donnees, il ne doit pas y avoir la moindre
C          transformation des donnees. Par contre, on effectue un
C          bourrage pour se cadrer sur une frontiere de mot du
C          systeme distant.
C
C          Dans cette version, on considere que la representation des
C          caracteres -pris individuellement- est la meme sur les 2
C          systemes, qu'en outre il n'y a a pas de
C          changement de l'ordre  des caracteres au niveau des
C          Entrees/Sorties FORTRAN du systeme ecrivain, en vue de
C          l'export. Ou que ce changement n'est pas active.
C
C          On utilise donc le type caractere pour ecrire les donnees
C          dans le cas de bourrage en mode bloque, par ailleurs les
C          entrees/sorties non bloquees se font par caracteres,
C          ce qui suppose un nombre de bits a traiter multiple du
C          nombre de bits par caractere (commun aux 2 systemes).
C
C          Par souci de simplification, on suppose aussi que la
C          chaine binaire a traiter demarre sur une frontiere de mot.
C
C          On considere aussi que les aspects lies au blocage des
C          articles (ou a son absence) sont traites au niveau des
C          Entrees/Sorties FORTRAN dans tous les cas.
C
C Remarques:
C          Le sous-programme ne cherche en aucun cas a se saborder.
C          Tous les cas d'erreur detectes entrainent le retour, sans
C          action complementaire, avec un code-reponse approprie.
C
C          L'unite logique a traiter doit avoir ete ouverte au
C          prealable, de la maniere appropriee a LDBLOC.
C
C Arguments d'appel:
C
C     KREP   (Sortie) ==> Code-reponse du sous-programme (0 si OK,
C                         negatif pour une erreur syntaxique, positif
C                         pour une erreur WRITE);
C     KUNITE (Entree) ==> Unite logique sur laquelle ecrire;
C     KTAB   (Entree) ==> Tableau contenant les donnees a exporter,
C                         demarrant sur une frontiere de mot;
C     KLONG  (Entree) ==> Longueur du tableau KTAB a traiter (en bits);
C     CDTYPE (Entree) ==> Type (arithmetique et logique de rangement
C                         memoire) du systeme distant concerne;
C     KNBIMO (Entree) ==> Nombre de bits par mot du systeme distant;
C     LDBLOC (Entree) ==> Vrai si le fichier a un BLOCage.
C
C     KUNITE est un numero d'unite logique FORTRAN si LDBLOC est vrai,
C     un numero d'unite logique au sens de pbio (C) sinon.
C
C     Auteur: Jean Clochard, METEO FRANCE, SCEM/TTI/DAO, Juin 1996.
C
C     Modifications:
C
C     Janvier 1997, J. Clochard.
C
C     Dans le cas non bloque, utilisation d'interfaces permettant
C     de faire ce type d'entrees/sorties. Il s'agit d'un enrobage des
C     primitives C fopen, fwrite, fread, fclose, appelable depuis le
C     FORTRAN, que l'on trouve dans le logiciel "pbio" du CEPMMT.
C
      INTEGER JPNTYP, JPNBIT, JPLTYP, JPLMES, JPLFIX, JPLUME, JPLAUX
      INTEGER JPNBIM, JPNBIC, JPCAMO
C
      PARAMETER ( JPNTYP=2, JPLTYP=16, JPNBIT=2, JPLAUX=2 )
      PARAMETER ( JPLMES=79, JPLFIX=50, JPNBIC=8 )
      PARAMETER ( JPNBIM=64 )
      PARAMETER ( JPLUME=JPLMES-JPLFIX, JPCAMO=JPNBIM/JPNBIC )
C
#include "precision.h"
C
      INTEGER KREP, KUNITE, KLONG, KNBIMO
C
      INTEGER (KIND=JPDBLE)  KTAB (1+(KLONG-1)/KNBIMO), IAUXIL (JPLAUX)
C
      INTEGER INBIMO (JPNBIT), INDTYP, ILAUXI, J, INDBIT, IREPON
      INTEGER ISENS, ILONGM, ILONGD, ILONGC
      INTEGER IDECBI, IRESTE, ICARAC, INCAMO, IRESTD
C
      CHARACTER CDTYPE*(*), CLTYPE (0:JPNTYP)*(JPLTYP), CLMESS*(JPLMES)
      CHARACTER CLAUXI*(JPLUME)
C
      LOGICAL LLEXIS, LLOUVR, LDBLOC
C
      SAVE INBIMO, CLTYPE, IAUXIL
C
#ifdef ieee
      DATA CLTYPE / 'local', 'cray', 'ultrix' /
#else
      DATA CLTYPE / 'local', 'ieee', 'ultrix' /
#endif
C
      DATA INBIMO / 32, 64 /
C
      DATA IAUXIL / JPLAUX*0 /
C**
C     1.  -  CONTROLES ET INITIALISATIONS.
C-----------------------------------------------------------------------
C
      IF (MIN (KLONG,KNBIMO).LE.0) THEN
        CLAUXI='KLONG et/ou KNBIMO <= 0'
        KREP=-1
        GOTO 910
      ELSEIF (LDBLOC) THEN
C
        INQUIRE (UNIT=KUNITE,EXIST=LLEXIS,OPENED=LLOUVR)
C
        IF (.NOT.LLEXIS) THEN
          CLAUXI='Unite Log. FORTRAN invalide'
          KREP=-3
          GOTO 910
        ELSEIF (.NOT.LLOUVR) THEN
          CLAUXI='Unite Log.FORTRAN non ouverte'
          KREP=-4
          GOTO 910
        ENDIF
C
      ENDIF
C
      DO 101 J=0,JPNTYP
C
      IF (CDTYPE.EQ.CLTYPE(J)) THEN
        INDTYP=J
        GOTO 102
      ENDIF
C
  101 CONTINUE
C
      ILAUXI=MIN ( LEN (CDTYPE), LEN (CLTYPE(1)) )
      CLAUXI='Type<'//CDTYPE(:ILAUXI)//'>imprevu'
      KREP=-5
      GOTO 910
C
  102 CONTINUE
C
      DO 103 J=1,JPNBIT
C
      IF (KNBIMO.EQ.INBIMO(J)) THEN
        INDBIT=J
        GOTO 104
      ENDIF
C
  103 CONTINUE
C
      WRITE (UNIT=CLAUXI,FMT='(''Nb bits/mot'',I3,'' non prevu'')')
     S     KNBIMO
      KREP=-6
      GOTO 910
C
  104 CONTINUE
C
      INCAMO=KNBIMO/JPNBIC
C
      IF (MOD (KLONG,JPNBIC).NE.0) THEN
        WRITE (UNIT=CLAUXI,FMT='(''KLONG doit etre multiple de'',I2)')
     S            JPNBIC
        KREP=-7
        GOTO 910
      ENDIF
C
      ILONGM=KLONG/JPNBIM
      ILONGC=ILONGM*JPCAMO
      ISENS=-JPNBIC
      IDECBI=JPNBIM
C**
C     2.  -  CAS OU IL N'Y A RIEN DE SPECIFIQUE A FAIRE.
C-----------------------------------------------------------------------
C
      IF (LDBLOC.AND.
     S    MOD (KLONG,JPNBIM).EQ.0.AND.MOD (KLONG,KNBIMO).EQ.0) THEN
C*
C     2.1 -  ECRITURE FORTRAN DIRECTE DES DONNEES PASSEES EN ARGUMENT.
C-----------------------------------------------------------------------
C
        WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON) (KTAB(J),J=1,ILONGM)
C
      ELSEIF (.NOT.LDBLOC.AND.MOD (KLONG,KNBIMO).EQ.0) THEN
C*
C     2.1 -  ECRITURE C DIRECTE DES DONNEES PASSEES EN ARGUMENT.
C-----------------------------------------------------------------------
C      
        CALL PBWRITE (KUNITE,KTAB,ILONGC,IREPON)
C
        IF (IREPON.NE.ILONGC) THEN
          GOTO 908
        ENDIF
C
      ELSEIF (LDBLOC) THEN
C**
C     3.  -  TRAITEMENTS A EFFECTUER DANS LE CAS DE FICHIER BLOQUE.
C-----------------------------------------------------------------------
C*
C     3.1 -  RELIQUAT EVENTUEL (MOT INCOMPLET POUR LE SYSTEME ECRIVAIN).
C-----------------------------------------------------------------------
C
        IRESTE=(KLONG-ILONGM*JPNBIM)/JPNBIC
C
        DO 311 J=1,IRESTE
        ICARAC=IBITS (KTAB(ILONGM+1),IDECBI+J*ISENS,JPNBIC)
        CLAUXI(J:J)=CHAR (ICARAC)
  311   CONTINUE
C*
C     3.2 -  BOURRAGE EVENTUEL AVEC DES ZEROS BINAIRES POUR ALIGNEMENT
C            SUR UNE FRONTIERE DE MOT DU SYSTEME DISTANT.
C-----------------------------------------------------------------------
C
        ILONGD=1+(KLONG-1)/KNBIMO
        IRESTD=ILONGD*INCAMO-ILONGC
C
        DO 321 J=IRESTE+1,IRESTD
        CLAUXI(J:J)=CHAR (0)
  321   CONTINUE
C*
C     3.3 -  ECRITURE FORTRAN DES DONNEES, AVEC UN BOURRAGE.
C-----------------------------------------------------------------------
C
        WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON)
     S         (KTAB(J),J=1,ILONGM), CLAUXI(:IRESTD)
C
      ELSE
C**
C     4.  -  TRAITEMENTS A EFFECTUER DANS LE CAS DE FICHIER NON BLOQUE.
C-----------------------------------------------------------------------
C*
C     4.1 -  BOURRAGE AVEC DES ZEROS BINAIRES POUR ALIGNEMENT
C            SUR UNE FRONTIERE DE MOT DU SYSTEME DISTANT.
C-----------------------------------------------------------------------
C
        CALL PBWRITE (KUNITE,KTAB,ILONGC,IREPON)
C
        IF (IREPON.NE.ILONGC) THEN
          GOTO 908
        ENDIF
C
        ILONGD=1+(KLONG-1)/KNBIMO
        IRESTD=ILONGD*INCAMO-ILONGC
        CALL PBWRITE (KUNITE,IAUXIL,IRESTD,IREPON)
C
        IF (IREPON.NE.IRESTD) THEN
          GOTO 908
        ENDIF
C
      ENDIF
C
      KREP=0
      GOTO 1000
C**
C     9.  -  TRAITEMENT EN CAS D'ERREUR.
C-----------------------------------------------------------------------
C
  903 CONTINUE
      WRITE (UNIT=CLMESS,FMT='(''*** ECRBIN, Erreur WRITE'',I8,
     S       '' sur KUNITE='',I3,'', KLONG='',I8)') IREPON,KUNITE,KLONG
      KREP=ABS (IREPON)
      GOTO 990
C
  908 CONTINUE
      WRITE (UNIT=CLMESS,FMT='(''*** ECRBIN, Erreur PBWRITE'',I8,
     S       '' sur KUNITE='',I8,'', KLONG='',I8)') IREPON,KUNITE,KLONG
      GOTO 990
C
  910 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''*** ECRBIN,KREP/KUNITE/KLONG='',I2,
     S       ''/'',I8,''/'',I8,'','',A)') KREP,KUNITE,KLONG,CLAUXI
C
  990 CONTINUE
C
      WRITE (UNIT=*,FMT='(A)') CLMESS
C**
C     10. -  RETOUR DE SOUS-PROGRAMME.
C
 1000 CONTINUE
C
      RETURN
C
      END
