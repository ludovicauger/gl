      SUBROUTINE ECRCHA ( KREP, KUNITE, CDCHAR, KLONG, CDTYPE, KNBIMO,
     S                    LDBLOC )
C****
C     Sous-programme ECRCHA - ECRiture de donnees de type CHAracter.
C
C     But: Ecrire sur une unite logique FORTRAN, dont le fichier
C          associe est destine a l'export sur un autre systeme
C          (ftp en type binaire ou equivalent)
C
C Methode:  
C          Le nombre de bits par caractere est suppose le meme sur le
C          systeme local et sur le systeme distant.
C
C          Dans cette version, on considere qu'au niveau des
C          Entrees/Sorties FORTRAN , le traitement est neutre dans le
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
C     CDCHAR (Entree) ==> Chaine de caracteres a exporter;
C     KLONG  (Entree) ==> Longueur a traiter dans la chaine CDCHAR;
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
      INTEGER JPNBIM, JPLBUB, JPLBUM, JPNBIC, JPCBUF, JPCAMO
      INTEGER JPSHI1, JPSHI2, JPSHI3, JPSHI4, JPSHI5, JPSHI6, JPSHI7
C
      PARAMETER ( JPNTYP=2, JPLTYP=16, JPNBIT=2, JPLBUF=10240 )
      PARAMETER ( JPLMES=79, JPLFIX=50, JPNBIC=8, JPCBUF=8 )
C
      PARAMETER ( JPNBIM=64 )
      PARAMETER ( JPSHI1=JPNBIM-JPNBIC, JPSHI2=JPNBIM-2*JPNBIC )
      PARAMETER ( JPSHI3=JPNBIM-3*JPNBIC, JPSHI4=JPNBIM-4*JPNBIC )
      PARAMETER ( JPSHI5=3*JPNBIC, JPSHI6=2*JPNBIC, JPSHI7=JPNBIC )
C
      PARAMETER ( JPLUME=JPLMES-JPLFIX, JPCAMO=JPNBIM/JPNBIC )
      PARAMETER ( JPLBUB=JPNBIC*JPLBUF*JPCBUF )
      PARAMETER ( JPLBUM=JPLBUB/JPNBIM )
C
#include "precision.h"
C
      INTEGER KREP, KUNITE, KLONG, KNBIMO
      INTEGER INBIMO (JPNBIT), INDTYP, ILAUXI, J, INDBIT, IREPON
      INTEGER INFOIS, JFOIS, IDECAL, INBVAL, ILONGB, ILONGD, ILONGC
      INTEGER IDECH1, IDECH2, INCAMO, IAUXIL, IRESTE, IRESTD, IDECBI
C
      INTEGER (KIND=JPDBLE)  IOCT1, IOCT2, IOCT3, IOCT4
      INTEGER (KIND=JPDBLE)  IOCT5, IOCT6, IOCT7, IOCT8, IASOCT
      INTEGER (KIND=JPDBLE) ICBUFF (JPLBUB)
C
      CHARACTER CDTYPE*(*), CLTYPE (0:JPNTYP)*(JPLTYP), CLMESS*(JPLMES)
      CHARACTER CLAUXI*(JPLUME), CLBUFF (JPLBUF)*(JPCBUF), CDCHAR*(*)
      CHARACTER CLAUX2*(JPCBUF)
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
C
      IASOCT ( ) = IOR (
     S IOR ( IOR ( ISHFT (IOCT1, JPSHI1) , ISHFT (IOCT2, JPSHI2) ) ,
     S       IOR ( ISHFT (IOCT3, JPSHI3) , ISHFT (IOCT4, JPSHI4) ) ) ,
     S IOR ( IOR ( ISHFT (IOCT5, JPSHI5) , ISHFT (IOCT6, JPSHI6) ) ,
     S       IOR ( ISHFT (IOCT7, JPSHI7) ,        IOCT8          ) ) )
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
      IF (INDTYP.EQ.2.AND.LDBLOC.AND.KLONG.GT.JPLBUF.AND.
     S        CDTYPE.NE.'local') THEN
        WRITE (UNIT=CLAUXI,FMT='(''Fichier bloque/KLONG >'',I7)')
     S     JPLBUF
        KREP=-2
        GOTO 910
      ENDIF
C
      INCAMO=KNBIMO/JPNBIC
      ILONGD=1+(KLONG-1)/INCAMO
C
      IF (LDBLOC) THEN
C**
C     2.  -  CAS OU LE FICHIER EN SORTIE EST BLOQUE.
C-----------------------------------------------------------------------
C
        IF (INDTYP.LE.1) THEN
C*
C     2.1 -  ECRITURE DIRECTE DES DONNEES PASSEES EN ARGUMENT.
C-----------------------------------------------------------------------
C
          IF (MOD (KLONG,INCAMO).EQ.0) THEN
C
            WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON) CDCHAR(:KLONG)
C
          ELSE
C
            IRESTD=ILONGD*INCAMO-KLONG
            CLAUXI(:IRESTD)=' '
            WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON) CDCHAR(:KLONG),
     S                                                CLAUXI(:IRESTD)
C
          ENDIF
C
        ELSE
C*
C     2.2 -  CAS OU IL FAUT RETOURNER LES OCTETS, MOT PAR MOT.
C-----------------------------------------------------------------------
C
          ILONGB=KLONG/JPCBUF
          IRESTE=KLONG-ILONGB*JPCBUF
          IRESTD=ILONGD*INCAMO-ILONGB*JPCBUF
          IAUXIL=256/KNBIMO
C*
C     2.2.1 -  PREPARATION DU RELIQUAT EVENTUEL A LA FIN DES DONNEES.
C            (MOT INCOMPLET POUR LE SYSTEME ECRIVAIN OU DESTINATAIRE)
C-----------------------------------------------------------------------
C
          IF (IRESTE.EQ.0) THEN
C
            CLAUX2=' '
C
          ELSE
C
            CLAUX2=CDCHAR(KLONG-IRESTE+1:IRESTE)
C
          ENDIF
C
          IF (IRESTD.NE.0) THEN
C
            IDECH1=JPCBUF*ILONGB+INCAMO
            IDECH2=JPCBUF*ILONGB+IAUXIL
C
            CLAUXI=CLAUX2(IDECH1  :IDECH1  )//CLAUX2(IDECH1-1:IDECH1-1)
     S           //CLAUX2(IDECH1-2:IDECH1-2)//CLAUX2(IDECH1-3:IDECH1-3)
     S           //CLAUX2(IDECH2  :IDECH2  )//CLAUX2(IDECH2-1:IDECH2-1)
     S           //CLAUX2(IDECH2-2:IDECH2-2)//CLAUX2(IDECH2-3:IDECH2-3)
C
          ENDIF
C*
C     2.2.2 -  TRAITEMENT DES MOTS COMPLETS EN ENTREE.
C-----------------------------------------------------------------------
C
          IDECAL=0
          INFOIS=1+(KLONG-1)/JPLBUF
C
C   Si la taille de la zone a traiter depasse la dimension traitable
C   via le tableau CLBUFF, on decoupe en paquets. Ce fractionnement
C   suppose que le fichier est non bloque (cas teste plus haut).
C
          DO 222 JFOIS=1,INFOIS
C
          INBVAL=MIN (ILONGB-IDECAL,JPLBUF)
C
          DO 221 J=1,INBVAL
C
          IDECH1=JPCBUF*(IDECAL+J-1)+INCAMO
          IDECH2=JPCBUF*(IDECAL+J-1)+IAUXIL
C
          CLBUFF(J)=CDCHAR(IDECH1  :IDECH1  )//CDCHAR(IDECH1-1:IDECH1-1)
     S            //CDCHAR(IDECH1-2:IDECH1-2)//CDCHAR(IDECH1-3:IDECH1-3)
     S            //CDCHAR(IDECH2  :IDECH2  )//CDCHAR(IDECH2-1:IDECH2-1)
     S            //CDCHAR(IDECH2-2:IDECH2-2)//CDCHAR(IDECH2-3:IDECH2-3)
C
  221     CONTINUE
C*
C     2.2.3 -  ECRITURE DU TABLEAU REAGENCE.
C-----------------------------------------------------------------------
C
          IF (JFOIS.NE.INFOIS.OR.IRESTD.EQ.0) THEN
C
            WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON)
     S           (CLBUFF(J),J=1,INBVAL)
C
          ELSE
C
            WRITE (UNIT=KUNITE,ERR=903,IOSTAT=IREPON)
     S           (CLBUFF(J),J=1,INBVAL),CLAUXI(:IRESTD)
C
          ENDIF
C
          IDECAL=IDECAL+INBVAL
C
  222     CONTINUE
C
        ENDIF
C
      ELSE
C**
C     3.  -  CAS OU LE FICHIER EN SORTIE N'EST PAS BLOQUE.
C            ON TRANSFORME L'ARGUMENT EN ENTIER POUR POUVOIR L'ECRIRE.
C-----------------------------------------------------------------------
C
        IF (INDTYP.LE.1) THEN
C*
C     3.1 -  CAS "ENDIAN" COMPATIBLE.
C-----------------------------------------------------------------------
C
          IDECAL=0
          INFOIS=1+(KLONG-1)/JPLBUF
C
          DO 312 JFOIS=1,INFOIS
          INBVAL=MIN (KLONG-IDECAL,JPLBUF)/JPCAMO
C
          DO 311 J=1,INBVAL
C
          IOCT1 = ICHAR ( CDCHAR(IDECAL+1:IDECAL+1) )
          IOCT2 = ICHAR ( CDCHAR(IDECAL+2:IDECAL+2) )
          IOCT3 = ICHAR ( CDCHAR(IDECAL+3:IDECAL+3) )
          IOCT4 = ICHAR ( CDCHAR(IDECAL+4:IDECAL+4) )
          IOCT5 = ICHAR ( CDCHAR(IDECAL+5:IDECAL+5) )
          IOCT6 = ICHAR ( CDCHAR(IDECAL+6:IDECAL+6) )
          IOCT7 = ICHAR ( CDCHAR(IDECAL+7:IDECAL+7) )
          IOCT8 = ICHAR ( CDCHAR(IDECAL+8:IDECAL+8) )
C
          ICBUFF(J) = IASOCT ( )
C
          IDECAL=IDECAL+JPCAMO
C
  311     CONTINUE
C
          ILONGC=INBVAL*JPCAMO
          CALL PBWRITE (KUNITE,ICBUFF,ILONGC,IREPON)
C
          IF (IREPON.NE.ILONGC) THEN
            GOTO 908
          ENDIF
C
  312     CONTINUE
C
          IF (MOD (KLONG,JPCAMO).NE.0) THEN
C
C                  Reliquat: on a un mot incomplet a la fin.
C
            CLAUX2=CDCHAR(IDECAL+1:KLONG)
C
            IOCT1 = ICHAR ( CLAUX2(1:1) )
            IOCT2 = ICHAR ( CLAUX2(2:2) )
            IOCT3 = ICHAR ( CLAUX2(3:3) )
            IOCT4 = ICHAR ( CLAUX2(4:4) )
            IOCT5 = ICHAR ( CLAUX2(5:5) )
            IOCT6 = ICHAR ( CLAUX2(6:6) )
            IOCT7 = ICHAR ( CLAUX2(7:7) )
            IOCT8 = ICHAR ( CLAUX2(8:8) )
C
            ICBUFF(1) = IASOCT ( )
C
            ILONGC=KLONG-IDECAL
            CALL PBWRITE (KUNITE,ICBUFF,ILONGC,IREPON)
C
            IF (IREPON.NE.ILONGC) THEN
              GOTO 908
            ENDIF
C
          ENDIF
C
        ELSE
C*
C     3.2 -  CAS DE TYPE "ENDIAN" INVERSE.
C-----------------------------------------------------------------------
C
          IAUXIL=256/KNBIMO
          IDECAL=0
          INFOIS=1+(KLONG-1)/JPLBUF
C
          DO 322 JFOIS=1,INFOIS
          INBVAL=MIN (KLONG-IDECAL,JPLBUF)/JPCAMO
C
          DO 321 J=1,INBVAL
C
          IDECH1=IDECAL+INCAMO
          IDECH2=IDECAL+IAUXIL
C
          IOCT1 = ICHAR ( CDCHAR(IDECH1  :IDECH1  ) )
          IOCT2 = ICHAR ( CDCHAR(IDECH1-1:IDECH1-1) )
          IOCT3 = ICHAR ( CDCHAR(IDECH1-2:IDECH1-2) )
          IOCT4 = ICHAR ( CDCHAR(IDECH1-3:IDECH1-3) )
          IOCT5 = ICHAR ( CDCHAR(IDECH2  :IDECH2  ) )
          IOCT6 = ICHAR ( CDCHAR(IDECH2-1:IDECH2-1) )
          IOCT7 = ICHAR ( CDCHAR(IDECH2-2:IDECH2-2) )
          IOCT8 = ICHAR ( CDCHAR(IDECH2-3:IDECH2-3) )
C
          ICBUFF(J) = IASOCT ( )
C
          IDECAL=IDECAL+JPCAMO
C
  321     CONTINUE
C
          ILONGC=INBVAL*JPCAMO
          CALL PBWRITE (KUNITE,ICBUFF,ILONGC,IREPON)
C
          IF (IREPON.NE.ILONGC) THEN
            GOTO 908
          ENDIF
C
  322     CONTINUE
C
          IF (MOD (KLONG,JPCAMO).NE.0) THEN
C
C                  Reliquat: on a un "mot" incomplet a la fin.
C
            CLAUX2=CDCHAR(IDECAL+1:KLONG)
C
            IDECH1=INCAMO
            IDECH2=IAUXIL
C
            IOCT1 = ICHAR ( CLAUX2(IDECH1  :IDECH1  ) )
            IOCT2 = ICHAR ( CLAUX2(IDECH1-1:IDECH1-1) )
            IOCT3 = ICHAR ( CLAUX2(IDECH1-2:IDECH1-2) )
            IOCT4 = ICHAR ( CLAUX2(IDECH1-3:IDECH1-3) )
            IOCT5 = ICHAR ( CLAUX2(IDECH2  :IDECH2  ) )
            IOCT6 = ICHAR ( CLAUX2(IDECH2-1:IDECH2-1) )
            IOCT7 = ICHAR ( CLAUX2(IDECH2-2:IDECH2-2) )
            IOCT8 = ICHAR ( CLAUX2(IDECH2-3:IDECH2-3) )
C
            ICBUFF(J) = IASOCT ( )
C
            ILONGC=KLONG-IDECAL
            CALL PBWRITE (KUNITE,ICBUFF,ILONGC,IREPON)
C
            IF (IREPON.NE.ILONGC) THEN
              GOTO 908
            ENDIF
C
          ENDIF
C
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
      WRITE (UNIT=CLMESS,FMT='(''*** ECRCHA, Erreur WRITE'',I8,
     S       '' sur KUNITE='',I3,'', KLONG='',I8)') IREPON,KUNITE,KLONG
      KREP=ABS (IREPON)
      GOTO 990
C
  908 CONTINUE
      WRITE (UNIT=CLMESS,FMT='(''*** ECRCHA, Erreur PBWRITE'',I8,
     S       '' sur KUNITE='',I8,'', KLONG='',I8)') IREPON,KUNITE,KLONG
      GOTO 990
C
  910 CONTINUE
C
      WRITE (UNIT=CLMESS,FMT='(''*** ECRCHA,KREP/KUNITE/KLONG='',I2,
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
