      SUBROUTINE ECREAL ( KREP, KUNITE, PTAB, KLONG, CDTYPE, KNBIMO,
     S                    LDBLOC )
C****
C     Sous-programme ECREAL - ECriture de donnees de type REAL.
C
C-----------------------------------------------------------------------
C                  ==========> Version CRAY <==========
C-----------------------------------------------------------------------
C
C     But: Ecrire sur une unite logique FORTRAN, dont le fichier
C          associe est destine a l'export sur un autre systeme
C          (ftp en type binaire ou equivalent)
C
C Methode:  
C          Le nombre de bits par caractere est suppose le meme sur le
C          systeme local et sur le systeme distant.
C
C          Dans cette version, on considere que le changement de
C          representation des valeurs est fait au niveau des
C          Entrees/Sorties FORTRAN pour les systemes (distants)
C          en 32 bits. Et que le traitement est neutre dans le
C          cas de caracteres.
C
C          On considere aussi que les aspects lies au blocage des
C          articles (ou a son absence) sont traites au niveau des
C          Entrees/Sorties FORTRAN dans tous les cas.
C
C          Cependant, si il y a un changement de representation a
C          faire explicitement, si le nombre de valeurs a ecrire depasse
C          JPLBUF et si le fichier est bloque (cf. LDBLOC), cela
C          debouchera sur une erreur, accompagnee d'un message.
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
C     KUNITE (Entree) ==> Unite logique FORTRAN sur laquelle ecrire;
C     PTAB   (Entree) ==> Tableau contenant les donnees a exporter;
C     KLONG  (Entree) ==> Longueur du tableau KTAB;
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
      INTEGER JPNTYP, JPNBIT, JPLBUF, JPLTYP, JPLMES, JPLFIX, JPLUME
      INTEGER JPNBIM, JPNBIC, JPCAMO
C
      PARAMETER ( JPNTYP=2, JPLTYP=16, JPNBIT=2, JPLBUF=10240 )
      PARAMETER ( JPLMES=79, JPLFIX=49, JPNBIC=8 )
C
      PARAMETER ( JPNBIM=64 )
C
      PARAMETER ( JPLUME=JPLMES-JPLFIX, JPCAMO=JPNBIM/JPNBIC )
C
      INTEGER KREP, KUNITE, KLONG, KNBIMO
C
#include "precision.h"
C
      INTEGER (KIND=JPDBLE)  ILBUFF (JPLBUF)
      INTEGER INBIMO (JPNBIT), INDTYP, ILAUXI, J, INDBIT, IREPON
      INTEGER INFOIS, JFOIS, IDECAL, INBVAL, IFACTE, ILGTRA
      INTEGER ITYPCV, IBITOF, INCAMO, ILONGC, IOCT1, IRESTD, IDECBI
      INTEGER CRAY2IEG, CRAY2IEU
C
      CHARACTER CDTYPE*(*), CLTYPE (0:JPNTYP)*(JPLTYP), CLMESS*(JPLMES)
      CHARACTER CLAUXI*(JPLUME), CLFOCV*8
C
      LOGICAL LLEXIS, LLOUVR, LDBLOC
C
      REAL PTAB (KLONG)
C
      SAVE INBIMO, CLTYPE
C
#ifdef ieee
      DATA CLTYPE / 'local', 'cray', 'ultrix' /
#else
      DATA CLTYPE / 'local', 'ieee', 'ultrix' /
#endif
C
      DATA INBIMO / 32, 64 /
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
      IFACTE=JPNBIM/KNBIMO
      ILGTRA=JPLBUF*IFACTE
C
      IF (LDBLOC.AND.KLONG.GT.ILGTRA.AND.CDTYPE.NE.'local') THEN
        WRITE (UNIT=CLAUXI,FMT='(''Fichier bloque/KLONG >'',I7)')
     S     JPLBUF
        KREP=-2
        GOTO 910
      ENDIF
C
      IF (INDTYP.EQ.0) THEN
C***
C     2.  -  CAS OU IL N'Y A RIEN DE SPECIFIQUE A FAIRE.
C-----------------------------------------------------------------------
C*
C     2.1 -  ECRITURE DIRECTE DES DONNEES PASSEES EN ARGUMENT.
C-----------------------------------------------------------------------
C
        IF (LDBLOC) THEN
          WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON) PTAB
        ELSE
          ILONGC=KLONG*JPCAMO
          CALL PBWRITE (KUNITE,PTAB,ILONGC,IREPON)
C
          IF (IREPON.NE.ILONGC) THEN
            GOTO 908
          ENDIF
C
        ENDIF
C
      ELSE
C**
C     3.  -  CAS D'ARITHMETIQUE IEEE (32 ou 64 bits, big/little-endian).
C-----------------------------------------------------------------------
C
        IF (KNBIMO.EQ.32) THEN
          ITYPCV=2
        ELSE
          ITYPCV=8
        ENDIF
C
        IBITOF=0
        INFOIS=1+(KLONG-1)/ILGTRA
        IDECAL=0
        IRESTD=MOD (KLONG,IFACTE)*INCAMO
C
C   Si la taille de la zone a traiter depasse la dimension traitable
C   via le tableau ILBUFF, on decoupe en paquets. Ce fractionnement
C   suppose que le fichier est non bloque (cas teste plus haut).
C
        DO 390 JFOIS=1,INFOIS
        INBVAL=MIN (KLONG-IDECAL,ILGTRA)
C*
C     3.1 -  CONVERSION PROPREMENT DITE.
C-----------------------------------------------------------------------
C
        IF (INDTYP.EQ.1) THEN
C
#ifdef ieee
C           par une bibliotheque du NCAR.
C
          CLFOCV='DPTOCF'
          CALL DPTOCF(PTAB(IDECAL+1:IDECAL+1+INBVAL),
     &                ILBUFF(1:INBVAL),INBVAL)
#else
C           par fonction CRAY.
C
          CLFOCV='CRAY2IEG'
          IREPON=CRAY2IEG (ITYPCV,INBVAL,ILBUFF,IBITOF,PTAB(IDECAL+1))
C
          IF (IREPON.NE.0) GOTO 907
#endif
C
        ELSE
C
#ifdef ieee
C           par une bibliotheque du NCAR.
C
          CALL ABOR2("not yet implemented")
#else
C           par fonction CRAY.
C
          CLFOCV='CRAY2IEU'
          IREPON=CRAY2IEU (ITYPCV,INBVAL,ILBUFF,IBITOF,PTAB(IDECAL+1))
C
          IF (IREPON.NE.0) GOTO 907
#endif
C
        ENDIF
C
C*
C     3.2 -  ECRITURE DU TABLEAU CONVERTI.
C-----------------------------------------------------------------------
C
        IF (.NOT.LDBLOC) THEN
          ILONGC=INBVAL*INCAMO
          CALL PBWRITE (KUNITE,ILBUFF,ILONGC,IREPON)
C
          IF (IREPON.NE.ILONGC) THEN
            GOTO 908
          ENDIF
C
        ELSEIF (JFOIS.NE.INFOIS.OR.IRESTD.EQ.0) THEN
          WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON)
     S                       (ILBUFF(J),J=1,INBVAL/IFACTE)
        ELSE
C
C     Cas ou il y a un mot incomplet pour le systeme ecrivain,
C     en mode bloque.
C
          IDECBI=KNBIMO
C
          DO 331 J=1,IRESTD
          IDECBI=IDECBI-JPNBIC
          IOCT1=IBITS (ILBUFF(INBVAL/IFACTE+1),IDECBI,JPNBIC)
          CLAUXI(J:J)=CHAR (IOCT1)
  331     CONTINUE
C          
          WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON)
     S                 (ILBUFF(J),J=1,INBVAL/IFACTE),CLAUXI(:IRESTD)
        ENDIF
C
        IDECAL=IDECAL+INBVAL
C
  390   CONTINUE         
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
C
      WRITE (UNIT=CLMESS,FMT='(''*** ECREAL, Erreur WRITE'',I8,
     S       '' sur KUNITE='',I3,'', KLONG='',I8)') IREPON,KUNITE,KLONG
      KREP=ABS (IREPON)
      GOTO 990
C
  907 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''*** ECREAL, Erreur '',A,I8,
     S       '' sur KUNITE='',I3,'', KLONG='',I8)')
     S            CLFOCV,IREPON,KUNITE,KLONG
      KREP=IREPON
      GOTO 990
C
  908 CONTINUE
      WRITE (UNIT=CLMESS,FMT='(''*** ECREAL, Erreur PBWRITE'',I8,
     S       '' sur KUNITE='',I8,'', KLONG='',I8)') IREPON,KUNITE,KLONG
      GOTO 990
C
  910 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''*** ECREAL,KREP/KUNITE/KLONG='',I2,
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
