      SUBROUTINE ECRINT ( KREP, KUNITE, KTAB, KLONG, CDTYPE, KNBIMO,
     S                    LDBLOC )
C****
C     Sous-programme ECRINT - ECRiture de donnees de type INTeger.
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
C          Dans cette version, on considere qu'il n'y a pas de
C          changement de  representation des valeurs au niveau des
C          Entrees/Sorties FORTRAN (variables caracteres comprises).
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
C     KTAB   (Entree) ==> Tableau contenant les donnees a exporter;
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
C     Mai 1998, J. Clochard.
C
C     Dans le cas non bloque, utilisation d'interfaces permettant
C     de faire ce type d'entrees/sorties. Il s'agit d'un enrobage des
C     primitives C fopen, fwrite, fread, fclose, appelable depuis le
C     FORTRAN, que l'on trouve dans le logiciel "pbio" du CEPMMT.
C
      INTEGER JPNTYP, JPNBIT, JPLBUF, JPLTYP, JPLMES, JPLFIX, JPLUME
      INTEGER JPNBIM, JPLBUB, JPLBUM, JPNBIC, JPLBUC, JPCAMO
      INTEGER JPSHI1, JPSHI2, JPSHI3, JPSHI4, JPSHI5, JPSHI6, JPSHI7
C
      PARAMETER ( JPNTYP=2, JPLTYP=16, JPNBIT=2, JPLBUF=10240 )
      PARAMETER ( JPLMES=79, JPLFIX=49, JPNBIC=8 )
C
      PARAMETER ( JPNBIM=64 )
      PARAMETER ( JPSHI1=JPNBIM-JPNBIC, JPSHI2=JPNBIM-2*JPNBIC )
      PARAMETER ( JPSHI3=JPNBIM-3*JPNBIC, JPSHI4=JPNBIM-4*JPNBIC )
      PARAMETER ( JPSHI5=3*JPNBIC, JPSHI6=2*JPNBIC, JPSHI7=JPNBIC )
C
      PARAMETER ( JPLUME=JPLMES-JPLFIX, JPCAMO=JPNBIM/JPNBIC )
      PARAMETER ( JPLBUB=JPLBUF*64 )
      PARAMETER ( JPLBUM=JPLBUB/JPNBIM, JPLBUC=JPLBUB/JPNBIC )
C
#include "precision.h"
C
      INTEGER KREP, KUNITE, KLONG, KNBIMO
C
      INTEGER (KIND=JPDBLE)  KTAB (KLONG), ILBUFF (JPLBUF)
      INTEGER (KIND=JPDBLE)  IOCT1, IOCT2, IOCT3, IOCT4
      INTEGER (KIND=JPDBLE)  IOCT5, IOCT6, IOCT7, IOCT8
C
      INTEGER INBIMO (JPNBIT), INDTYP, ILAUXI, J, INDBIT, IREPON
      INTEGER ISENS, INFOIS, JFOIS, IDECAL, INBVAL, IFACTE, ILGTRA
      INTEGER IDECBI, ITYPCV, IBITOF, ILONGC, INCAMO, IRESTD
      INTEGER CRAY2IEG, CRAY2IEU
C
      CHARACTER CDTYPE*(*), CLTYPE (0:JPNTYP)*(JPLTYP), CLMESS*(JPLMES)
      CHARACTER CLAUXI*(JPLUME), CLBUFF (JPLBUC)*(JPCAMO), CLFOCV*8
C
      LOGICAL LLEXIS, LLOUVR, LDBLOC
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
      IF (INDTYP.EQ.0.OR.
     S    (INDTYP.EQ.1.AND.KNBIMO.EQ.JPNBIM.AND..NOT.LDBLOC)) THEN
C**
C     2.  -  CAS OU IL N'Y A RIEN DE SPECIFIQUE A FAIRE.
C-----------------------------------------------------------------------
C*
C     2.1 -  ECRITURE DIRECTE DES DONNEES PASSEES EN ARGUMENT.
C-----------------------------------------------------------------------
C
        IF (LDBLOC) THEN
          WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON) KTAB
        ELSE
          ILONGC=KLONG*JPCAMO
          CALL PBWRITE (KUNITE,KTAB,ILONGC,IREPON)
C
          IF (IREPON.NE.ILONGC) THEN
            GOTO 908
          ENDIF
C
        ENDIF
C
      ELSEIF (KNBIMO.EQ.32) THEN
C**
C     3.  -  CAS ARITHMETIQUE IEEE 32 BITS.
C-----------------------------------------------------------------------
C
        ITYPCV=1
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
          CLFOCV='SPTOCI'
          CALL SPTOCI(KTAB(IDECAL+1:IDECAL+1+INBVAL),
     &                ILBUFF(1:INBVAL),INBVAL)
#else
C           par fonction CRAY.
C
          CLFOCV='CRAY2IEG'
          IREPON=CRAY2IEG (ITYPCV,INBVAL,ILBUFF,IBITOF,KTAB(IDECAL+1))
          IF (IREPON.NE.0) GOTO 907
C
#endif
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
          IREPON=CRAY2IEU (ITYPCV,INBVAL,ILBUFF,IBITOF,KTAB(IDECAL+1))
          IF (IREPON.NE.0) GOTO 907
C
#endif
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
     S                 (ILBUFF(J),J=1,INBVAL/IFACTE)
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
      ELSEIF (KNBIMO.EQ.JPNBIM.AND..NOT.LDBLOC) THEN
C**
C     5.  -  CAS ARITHMETIQUE IEEE 64 BITS COMPATIBLE, LES OCTETS ETANT
C            RANGES DANS L'ORDRE INVERSE, EN MODE NON BLOQUE.
C-----------------------------------------------------------------------
C
C   Si la taille de la zone a traiter depasse la dimension traitable
C   via le tableau CLBUFF, on decoupe en paquets.        
C
        INFOIS=1+(KLONG-1)/JPLBUF
        IDECAL=0
C
        DO 490 JFOIS=1,INFOIS
        INBVAL=MIN (KLONG-IDECAL,JPLBUF)
C
        DO 411 J=1,INBVAL
C*
C     4.1 -  TRAITEMENT DES DONNEES PAR OCTETS.
C-----------------------------------------------------------------------
C
C                    Decomposition en octets...
C
        IOCT1 = IBITS ( KTAB(IDECAL+J),      0, JPNBIC )
        IOCT2 = IBITS ( KTAB(IDECAL+J), JPSHI7, JPNBIC )
        IOCT3 = IBITS ( KTAB(IDECAL+J), JPSHI6, JPNBIC )
        IOCT4 = IBITS ( KTAB(IDECAL+J), JPSHI5, JPNBIC )
        IOCT5 = IBITS ( KTAB(IDECAL+J), JPSHI4, JPNBIC )
        IOCT6 = IBITS ( KTAB(IDECAL+J), JPSHI3, JPNBIC )
        IOCT7 = IBITS ( KTAB(IDECAL+J), JPSHI2, JPNBIC )
        IOCT8 = IBITS ( KTAB(IDECAL+J), JPSHI1, JPNBIC )
C
C                    ...recomposition des octets.
C
        ILBUFF(J) = IOR ( IOR ( IOR ( ISHFT ( IOCT1, JPSHI1 ) ,
     S                                ISHFT ( IOCT2, JPSHI2 ) ) ,
     S                          IOR ( ISHFT ( IOCT3, JPSHI3 ) ,
     S                                ISHFT ( IOCT4, JPSHI4 ) ) ) ,
     S                    IOR ( IOR ( ISHFT ( IOCT5, JPSHI5 ) ,
     S                                ISHFT ( IOCT6, JPSHI6 ) ) ,
     S                          IOR ( ISHFT ( IOCT7, JPSHI7 ) ,
     S                                        IOCT8           ) ) )
C
  411   CONTINUE
C*
C     4.2 -  ECRITURE DU TABLEAU REAGENCE.
C-----------------------------------------------------------------------
C
        ILONGC=INBVAL*JPCAMO
        CALL PBWRITE (KUNITE,ILBUFF,ILONGC,IREPON)
C
        IF (IREPON.NE.ILONGC) THEN
          GOTO 908
        ENDIF
C
        IDECAL=IDECAL+INBVAL
C
  490   CONTINUE
C
      ELSE
C**
C     5.  -  CAS ARITHMETIQUE IEEE 64 BITS COMPATIBLE, A L'ORDRE DES
C            OCTETS PRES, EN MODE BLOQUE.
C-----------------------------------------------------------------------
C
C On garde l'ordre des octets dans le cas directement compatible (ieee),
C on inverse les octets sinon (ultrix).
C
        IF (INDTYP.EQ.2) THEN
          ISENS=+JPNBIC
          IDECBI=-JPNBIC
        ELSE
          ISENS=-JPNBIC
          IDECBI=KNBIMO
        ENDIF
C
C   La taille de la zone a traiter ne depasse pas la dimension traitable
C   via le tableau CLBUFF (cas teste plus haut).
C
        DO 511 J=1,KLONG
C*
C     5.1 -  TRAITEMENT DES DONNEES PAR OCTETS.
C-----------------------------------------------------------------------
C
C                    Decomposition en octets...
C
        IOCT1 = IBITS ( KTAB(J), IDECBI+  ISENS, JPNBIC )
        IOCT2 = IBITS ( KTAB(J), IDECBI+2*ISENS, JPNBIC )
        IOCT3 = IBITS ( KTAB(J), IDECBI+3*ISENS, JPNBIC )
        IOCT4 = IBITS ( KTAB(J), IDECBI+4*ISENS, JPNBIC )
        IOCT5 = IBITS ( KTAB(J), IDECBI+5*ISENS, JPNBIC )
        IOCT6 = IBITS ( KTAB(J), IDECBI+6*ISENS, JPNBIC )
        IOCT7 = IBITS ( KTAB(J), IDECBI+7*ISENS, JPNBIC )
        IOCT8 = IBITS ( KTAB(J), IDECBI+8*ISENS, JPNBIC )
C
C                    ...recomposition des octets.
C
        CLBUFF(J)=CHAR (IOCT1)//CHAR (IOCT2)//CHAR (IOCT3)//CHAR (IOCT4)
     S          //CHAR (IOCT5)//CHAR (IOCT6)//CHAR (IOCT7)//CHAR (IOCT8)
C
  511   CONTINUE
C*
C     5.2 -  ECRITURE DU TABLEAU REAGENCE.
C-----------------------------------------------------------------------
C
        WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON) (CLBUFF(J),J=1,KLONG)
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
      WRITE (UNIT=CLMESS,FMT='(''*** ECRINT, Erreur WRITE'',I8,
     S       '' sur KUNITE='',I3,'', KLONG='',I8)') IREPON,KUNITE,KLONG
      KREP=ABS (IREPON)
      GOTO 990
C
  907 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''*** ECRINT, Erreur '',A,I8,
     S       '' sur KUNITE='',I3,'', KLONG='',I8)')
     S            CLFOCV,IREPON,KUNITE,KLONG
      KREP=IREPON
      GOTO 990
C
  908 CONTINUE
      WRITE (UNIT=CLMESS,FMT='(''*** ECRINT, Erreur PBWRITE'',I8,
     S       '' sur KUNITE='',I8,'', KLONG='',I8)') IREPON,KUNITE,KLONG
      GOTO 990
C
  910 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''*** ECRINT,KREP/KUNITE/KLONG='',I2,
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
