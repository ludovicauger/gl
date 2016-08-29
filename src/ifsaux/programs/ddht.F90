!OPTIONS NODOUBLE
SUBROUTINE LONGA(CDCAR,KNIVV)
! --------------------------------------------------------------------------
! **** *LONGA  * Type d'article DDH > nombre de niveaux correspondant.
! --------------------------------------------------------------------------
! Sujet:
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! --------
! Externes: /
! ---------
! Original :
! ----------
! 92-12-07, J.M. Piriou.
!
! Modifications:
! --------------
!
! --------------------------------------------------------------------------
IMPLICIT NONE
CHARACTER*1 CDCAR
INTEGER(KIND=4) :: KNIVV

! Determination de la longueur de champ
IF(CDCAR == 'V') THEN
    ! Champ de type variable: N niveaux.
    KNIVV=0
ELSEIF(CDCAR == 'T') THEN
    ! Champ de type tendance: N niveaux.
    KNIVV=0
ELSEIF(CDCAR == 'F') THEN
    ! Champ de type flux    : N+1 niveaux.
    KNIVV=1
ELSEIF(CDCAR == 'P') THEN
    ! Champ de type cumul de masse: N niveaux.
    KNIVV=0
ELSE
    ! Attention: cas de champ non prevu.
    PRINT*,'ddht/LONGA/ATTENTION:'
    PRINT*,'cdcar=',CDCAR
    PRINT*,'Type de champ non prevu.'
    KNIVV=-1
ENDIF
END SUBROUTINE LONGA




PROGRAM DDHT
! --------------------------------------------------------------------------
! **** *ddht   * DDH-Transformations: utilitaires de somme, difference, etc.
! --------------------------------------------------------------------------
! Sujet:
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! --------
! Externes: /
! ---------
! Original :
! ----------
! 92-03-01, J.M. Piriou.
!
! Modifications:
! --------------
! 92-12-04, J.M. Piriou: adaptation au calcul sur CRAY.
! 94-10-27, J.M. Piriou: adaptation au calcul sur lfa.
! 96-02-14, J.M. Piriou: implémentation de la séparation
! en termes principal et complémentaire.
! 97-02-10, J.M. Piriou: implémentation de la fonctionnalité calculatrice
! dirigée par le fichier-liste.
! --------------------------------------------------------------------------
IMPLICIT NONE

#include "ddhpar.h"
#include "ddht_yom_ent.h"
CHARACTER*200 :: CGCONF
CHARACTER*200 :: CGNFE1
CHARACTER*200 :: CGNFE2
CHARACTER*200 :: CGNFLC,CLFICC
CHARACTER*200 :: CLLOC,CLI,CLLIS,CLLISDE,CGNFSO,CLC

LOGICAL :: LGDEBU
LOGICAL :: LGFILAF,LLEX
LOGICAL :: LGRENS
CHARACTER*240 CLARG(JPARG)
CHARACTER *80 CLLISCT(JPNOMCT)
CHARACTER *80 CLMOT(60)
CHARACTER *03 CLCONVS
INTEGER(KIND=4) :: IDIM
INTEGER(KIND=4) :: IERR
INTEGER(KIND=4) :: ILARG
INTEGER(KIND=4) :: ILLOC
INTEGER(KIND=4) :: JARG
LOGICAL :: LLPREMR
LOGICAL :: LLTOUS
INTEGER(KIND=4) :: ILISCT
INTEGER(KIND=4) :: IMES
INTEGER(KIND=4) :: IUL1
INTEGER(KIND=4) :: IUL2
INTEGER(KIND=4) :: IUL3
INTEGER(KIND=4) :: IULFICC
INTEGER(KIND=4) :: JPROD
CHARACTER*200 :: CLNAMX1
INTEGER(KIND=4) :: IFINL
INTEGER(KIND=4) :: ILISCT0
INTEGER(KIND=4) :: ILLIS
INTEGER(KIND=4) :: IPLUS
INTEGER(KIND=4) :: IREP
INTEGER(KIND=4) :: JLISCT
INTEGER(KIND=4) :: IBASE1
INTEGER(KIND=4) :: IDOM1
INTEGER(KIND=4) :: ILEV1
INTEGER(KIND=4) :: ILONG
CHARACTER*200 :: CLTYPE
INTEGER(KIND=4) :: IMAXV1
INTEGER(KIND=4) :: INDOMA
REAL(KIND=8) :: ZECH1
CHARACTER*200 :: CLADCOU
CHARACTER*200 :: CLNAMX2
INTEGER(KIND=4) :: JDOC
REAL(KIND=8) :: ZECHDV1
CHARACTER*200 :: CLNAMX3
CHARACTER*200 :: CLTITA
INTEGER(KIND=4) :: IBASE3
INTEGER(KIND=4) :: IDOM2
INTEGER(KIND=4) :: IDOM3
INTEGER(KIND=4) :: IECARTM
INTEGER(KIND=4) :: IERRD
INTEGER(KIND=4) :: ILC
INTEGER(KIND=4) :: ILEV2
INTEGER(KIND=4) :: ILEV3
INTEGER(KIND=4) :: ILMOT
INTEGER(KIND=4) :: JDATE
INTEGER(KIND=4) :: JINDOMA
INTEGER(KIND=4) :: IB
INTEGER(KIND=4) :: IDOMCOU
INTEGER(KIND=4) :: IERR1
INTEGER(KIND=4) :: IERR2
INTEGER(KIND=4) :: ILART
INTEGER(KIND=4) :: ILEV
INTEGER(KIND=4) :: ILEVCOU
INTEGER(KIND=4) :: ILONES
INTEGER(KIND=4) :: IMOD
INTEGER(KIND=4) :: IMODV
INTEGER(KIND=4) :: INIVV
INTEGER(KIND=4) :: INOMNS
INTEGER(KIND=4) :: IPROD3
INTEGER(KIND=4) :: J1
INTEGER(KIND=4) :: J2
INTEGER(KIND=4) :: JB
INTEGER(KIND=4) :: JLEV
REAL(KIND=8) :: ZNORM
REAL(KIND=8) :: ZSOM
REAL(KIND=8) :: ZTMP
REAL(KIND=8) :: ZVAL
INTEGER(KIND=4) :: JMOT
REAL(KIND=8) :: ZECH2
REAL(KIND=8) :: ZECH3
REAL(KIND=8) :: ZECHDV2
REAL(KIND=8) :: ZECHDV3

!
INTEGER(KIND=4) IDATEF1(11) ! documentation sur les dates.
INTEGER(KIND=4) IDATEF2(11)
INTEGER(KIND=4) IDATEF3(11),JDOM
!
INTEGER(KIND=4) IDOCFI1(17) ! documentation sur les dimensions des champs diag.
INTEGER(KIND=4) IDOCFI2(17)
INTEGER(KIND=4) IDOCFI3(17)
!
INTEGER(KIND=4) IDOMA(JPDOM) ! domaine a extraire (option -cEXTRAIT_DOMAIN).
!
REAL(KIND=8) ZDOCD1(JPDOC,JPDOM) ! documentation sur les domaines.
REAL(KIND=8) ZDOCD3(JPDOC,JPDOM) ! documentation sur les domaines.
REAL(KIND=8) ZDOCD(JPDOC) ! documentation sur les domaines: pour lfalec.
!
REAL(KIND=8) ZPROD1(JPPROD) ! donnees du fichier d'entree 1.
REAL(KIND=8) ZPROD2(JPPROD) ! donnees du fichier d'entree 2.
REAL(KIND=8) ZPROD3(JPPROD) ! donnees du fichier de sortie 3.
REAL(KIND=8) ZCUMT(JPPROD) ! tendance cumulee (cas separ_pr_compl).
REAL(KIND=8) ZCALCX(JPPROD) ! calculatrice: pile X.
REAL(KIND=8) ZCALCY(JPPROD) ! calculatrice: pile Y.
REAL(KIND=8) ZCALCZ(JPPROD) ! calculatrice: pile Z.
REAL(KIND=8) ZCALCT(JPPROD) ! calculatrice: pile T.
REAL(KIND=8) ZCALCU(JPPROD) ! calculatrice: pile U.
REAL(KIND=8) ZCALCV(JPPROD) ! calculatrice: pile V.
REAL(KIND=8) ZPRE_INI_1(JPPROD) ! VPP0 fichier 1.
REAL(KIND=8) ZPRE_FIN_1(JPPROD) ! VPP1 fichier 1.
REAL(KIND=8) ZPRE_CUM_1(JPPROD) ! PPP fichier 1.
REAL(KIND=8) ZPRE_INI_2(JPPROD) ! VPP0 fichier 2.
REAL(KIND=8) ZPRE_FIN_2(JPPROD) ! VPP1 fichier 2.
REAL(KIND=8) ZPRE_CUM_2(JPPROD) ! PPP fichier 2.
REAL(KIND=8) ZEP_INI_1(JPPROD) ! VEP0 fichier 1.
REAL(KIND=8) ZEP_INI_2(JPPROD) ! VEP0 fichier 2.
!
! Initialisation.
!
IDOMA=0
!
! **   Initialisation par defaut des variables d'entree.
!
IDOCFI1(16)=0 ; IDOCFI1(17)=0
;IDOCFI2(16)=0 ; IDOCFI2(17)=0
;IDOCFI3(16)=0 ; IDOCFI3(17)=0
;CGCONF='DIFFE_EXP_REFE'
CGNFE1='ddh1'
CGNFE2='ddh2'
CGNFLC='lc'
CGNFSO='ddht.lfa'
LGRENS=.TRUE.
LGDEBU=.FALSE.
CLCONVS='NON'
LLTOUS=.TRUE. ! vrai si tous les champs du fichier d'entrée à traiter.
LLPREMR=.TRUE. ! vrai si premier mot de la liste des opérations "calculatrice" rencontré.
CLLISDE='1,2,4' ! liste des domaines (resp niveaux) a extraire (option -cEXTRAIT_DOMAIN (resp -cEXTRAIT_NIVEAUX)).
!
! Obtention des parametres d'entree par ligne de commande.
!
IERR=0
DO JARG=1,JPARG
    CLARG(JARG)=' '
    CALL GETARGP(JARG,CLARG(JARG))
    ILARG=LEN_TRIM(CLARG(JARG))
    IF(CLARG(JARG)(1:1) /= ' ') THEN
        ! L'argument numero jarg est non vide.
        IF(CLARG(JARG)(1:2) == '-c') THEN
            CLLOC=CLARG(JARG)(3:)
            ILLOC=LEN_TRIM(CLLOC)
            IF(CLLOC(1:ILLOC) == 'SOMME_PONDEREE') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'SOMME_CONTIGUE') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'DIFFE_EXP_REFE') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'DIFFE_EC2_EC1') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'DIFFE_PONDEREE') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'SEPAR_PR_COMPL') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'MOY_VERTIC') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'MOY_HORIZ') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'EXTRAIT_DOMAIN') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'EXTRAIT_NIVEAUX') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'CALC') THEN
            ELSE
                IERR=1
                PRINT*,'ddht/ERREUR: argument -c errone!...'
            ENDIF
            CGCONF=CLLOC
        ELSEIF(CLARG(JARG)(1:2) == '-1') THEN
            CGNFE1=CLARG(JARG)(3:)
        ELSEIF(CLARG(JARG)(1:2) == '-2') THEN
            CGNFE2=CLARG(JARG)(3:)
        ELSEIF(CLARG(JARG)(1:2) == '-l') THEN
            LLTOUS=.FALSE.
            CGNFLC=CLARG(JARG)(3:)
        ELSEIF(CLARG(JARG)(1:2) == '-L') THEN
            CLLOC=CLARG(JARG)(3:)
            ILLOC=LEN_TRIM(CLLOC)
            IF(CLLOC(1:ILLOC) == 'TOUS') THEN
                LLTOUS=.TRUE.
            ELSEIF(CLLOC(1:ILLOC) == 'PAR_FICHIER') THEN
                LLTOUS=.FALSE.
            ELSE
                IERR=1
                PRINT*,'ddht/ERREUR: argument -L errone!...'
            ENDIF
        ELSEIF(CLARG(JARG)(1:2) == '-E') THEN
            CLLISDE=CLARG(JARG)(3:)
        ELSEIF(CLARG(JARG)(1:2) == '-s') THEN
            CGNFSO=CLARG(JARG)(3:)
        ELSEIF(CLARG(JARG)(1:2) == '-r') THEN
            CLLOC=CLARG(JARG)(3:)
            ILLOC=LEN_TRIM(CLLOC)
            IF(CLLOC(1:ILLOC) == 'OUI') THEN
                LGRENS=.TRUE.
            ELSEIF(CLLOC(1:ILLOC) == 'NON') THEN
                LGRENS=.FALSE.
            ELSE
                IERR=1
                PRINT*,'ddht/ERREUR: argument -r errone!...'
            ENDIF
        ELSEIF(CLARG(JARG)(1:2) == '-S') THEN
            CLLOC=CLARG(JARG)(3:)
            ILLOC=LEN_TRIM(CLLOC)
            IF(CLLOC(1:ILLOC) == 'OUI') THEN
            ELSEIF(CLLOC(1:ILLOC) == 'NON') THEN
            ELSE
                IERR=1
                PRINT*,'ddht/ERREUR: argument -S errone!...'
            ENDIF
            CLCONVS=CLLOC
        ELSEIF(CLARG(JARG)(1:2) == '-d') THEN
            CLLOC=CLARG(JARG)(3:)
            ILLOC=LEN_TRIM(CLLOC)
            IF(CLLOC(1:ILLOC) == 'OUI') THEN
                LGDEBU=.TRUE.
            ELSEIF(CLLOC(1:ILLOC) == 'NON') THEN
                LGDEBU=.FALSE.
            ELSE
                IERR=1
                PRINT*,'ddht/ERREUR: argument -d errone!...'
            ENDIF
        ELSE
            IERR=1
            PRINT*,'ddht/ERREUR: argument d''entree ' &
&               ,CLARG(JARG)(1:ILARG),' errone!...'
        ENDIF
    ENDIF
ENDDO
IF(CLARG(1)(1:1) == ' '.OR.IERR == 1) THEN
    ! L'utilisateur n'a tape aucun argument.
    PRINT*,' '
    PRINT*,'Transformation de fichiers de DDH.'
    PRINT* &
&       ,'Permet de calculer les somme ou difference de deux fichiers de DDH,'
    PRINT*,'effectuer des moyennes verticale ou horizontale,'
    PRINT*,'extraire des domaines ou niveaux,'
    PRINT*,'ou additionner n termes d''un bilan.'
    PRINT* &
&       ,'Les fichiers d''entrée et de sortie sont des fichiers de DDH.'
    PRINT*,' '
    PRINT*,'Utilisation: ddht -c -1 -2 -l -S -s -r -d'
    PRINT*,' '
    PRINT*,'avec'
    PRINT*,'  -c configuration (SOMME_PONDEREE, SOMME_CONTIGUE,'
    PRINT*,'                    DIFFE_EXP_REFE, DIFFE_EC2_EC1,'
    PRINT*,'                    DIFFE_PONDEREE, SEPAR_PR_COMPL,'
    PRINT*,'                    MOY_VERTIC,     MOY_HORIZ,'
    PRINT*,'                    EXTRAIT_DOMAIN, EXTRAIT_NIVEAUX, CALC).'
    PRINT*,'     Defaut: DIFFE_EXP_REFE.'
    PRINT* &
&       ,'     Les différences effectuent fichier 2 moins fichier 1,'
    PRINT*,'     au sens des arguments ci-dessous.'
    PRINT*,'  -1 fichier d''entree 1.'
    PRINT*,'     Defaut: ddh1.'
    PRINT*,'  -2 fichier d''entree 2.'
    PRINT*,'     Defaut: ddh2.'
    PRINT*,'  -L liste des champs a traiter (TOUS, PAR_FICHIER).'
    PRINT* &
&       ,'     TOUS: tous les champs du fichier d''entree seront traites.'
    PRINT* &
&       ,'       En ce cas l''option -S est inutile: elle est forcée à OUI.'
    PRINT* &
&       ,'     PAR_FICHIER: les champs dont la liste est dans le fichier'
    PRINT*,'       de nom fourni par -l ci-dessous seront traites.'
    PRINT*,'     Defaut: TOUS.'
    PRINT*,'  -l fichier-liste des champs a traiter'
    PRINT*,'     dans le cas -LPAR_FICHIER,'
    PRINT* &
&       ,'     ou liste des operations a effectuer dans le cas -cCALC.'
    PRINT*,'     Defaut: lc.'
    PRINT*,'     Les articles (VPP0, VPP1, PPP, VEP0, VEP1) '
    PRINT*,'     seront traites quelle que soit la liste d''entree.'
    PRINT*,'  -S traitement des champs sol (OUI, NON).'
    PRINT*,'     Defaut: NON.'
    PRINT*,'  -E dans le cas des options -cEXTRAIT_DOMAIN'
    PRINT* &
&       ,'     ou -cEXTRAIT_NIVEAUX, liste des domaines ou niveaux a extraire.'
    PRINT* &
&       ,'     On entre les niveaux ou domaines sous la forme 1,2,4'
    PRINT*,'     pour avoir les domaines 1, 2 et 4,'
    PRINT*,'     ou 7-11 pour avoir les domaines 7 a 11.'
    PRINT*,'     Defaut: 1,2,4.'
    PRINT*,'  -s fichier de sortie.'
    PRINT*,'     Defaut: ddht.lfa.'
    PRINT*,'  -r renseignements en clair (OUI, NON).'
    PRINT*,'     Defaut: OUI.'
    PRINT*,'  -d mode debug (OUI, NON).'
    PRINT*,'     Defaut: NON.'
    PRINT*,'Exemples:'
    PRINT*,'    ddht -cMOY_HORIZ -1monfic -sficsor -llc2 -rOUI.'
    PRINT*,'    ddht -cEXTRAIT_DOMAIN -1f1 -sresul -E5,6,7.'
    PRINT*,'    ddht -cCALC -1f1 -sresul -lliste_des_oper.'
    PRINT*,'------------------------------------------------------'
    STOP
ENDIF
LGRENS=LGRENS.OR.LGDEBU
!
! **   Impression des valeurs de namelist.
!
IF(LGRENS) THEN
    PRINT*, '----------------------'
    PRINT*, '------ddht------------'
    PRINT*, '----------------------'
    PRINT*, 'CGCONF   =',CGCONF(1:LEN_TRIM(CGCONF))
    PRINT*, 'LGRENS   =',LGRENS
    PRINT*, 'LGDEBU   =',LGDEBU
    PRINT*, 'CGNFE1   =',CGNFE1(1:INDEX(CGNFE1,' ')-1)
    PRINT*, 'CGNFE2   =',CGNFE2(1:INDEX(CGNFE2,' ')-1)
    PRINT*, 'CGNFLC   =',CGNFLC(1:INDEX(CGNFLC,' ')-1)
    PRINT*, 'CGNFSO   =',CGNFSO(1:INDEX(CGNFSO,' ')-1)
ENDIF
IF(CLLOC(1:ILLOC) == 'CALC') THEN
    !
    ! Calculatrice.
    ! Mise à zéro de la pile de calcul.
    !
    IDIM=0
    DO JPROD=1,JPPROD
        ZCALCX(JPROD)=0.
        ZCALCY(JPROD)=0.
        ZCALCZ(JPROD)=0.
        ZCALCT(JPROD)=0.
        ZCALCU(JPROD)=0.
        ZCALCV(JPROD)=0.
    ENDDO
ENDIF
!
! **   Initialisation.
!
! Unites logiques.
!
IULFICC=3 ! unite logique du fichier-liste des champs.
IUL1=13 ! fichier d'entree 1.
IUL2=14 ! fichier d'entree 2.
IUL3=15 ! fichier de sortie.
!
! **   Ouverture du fichier d'entree 1.
!
IMES=1 ! niveau de messagerie du logiciel lfa.
CALL LFAOUV(IUL1,CGNFE1,'R')
CALL LFAMES(IUL1,IMES)
!
! Fichier-liste des champs a estimer et(ou) tracer
! sur le tableau cllisct
!
ILISCT=0
IF(.NOT.LLTOUS) THEN
    !
    ! L'utilisateur fournit la liste des champs à traiter
    ! dans un fichier.
    !
    CLFICC=CGNFLC
    INQUIRE(FILE=CLFICC,EXIST=LLEX)
    IF(LLEX) THEN
        OPEN(IULFICC,FILE=CLFICC,FORM='formatted')
  635         CONTINUE
        READ(IULFICC,FMT='(a)',END=130) CLI
        !
        ! On cherche la position d'un éventuel caractère
        ! marquant le début d'une zone commentaire
        ! sur la ligne.
        !
        IF(CLI(1:1) /= '#'.AND.CLI(1:1) /= '	') THEN
            !
            ! Le premier caractère n'est ni un blanc, ni une tabulation
            ! ni un '#'. La ligne n'est donc pas commentée.
            !
            ! Y a-t-il un "#" sur cette ligne?
            !
            IREP=INDEX(CLI,'#')
            IF(IREP == 0) THEN
                !
                ! Pas de "#" sur la ligne.
                !
                IFINL=LEN_TRIM(CLI)
            ELSE
                !
                ! "#" sur la ligne.
                !
                IFINL=IREP-1
            ENDIF
            !
            ! Une ligne de plus sur la liste des champs à traiter.
            !
            ILISCT=ILISCT+1
            IF(ILISCT > JPNOMCT) THEN
                PRINT* &
&                   ,'ddht/ERREUR: recompiler avec une valeur plus grande de jpnomct!...'
                PRINT*,ILISCT,JPNOMCT
                STOP 'call abort'
            ENDIF
            !
            ! On saisit la ligne jusqu'à son éventuel commentaire.
            !
            CLLISCT(ILISCT)=CLI(1:IFINL)
        ENDIF
        GOTO 635
  130         CONTINUE
    ELSE
        PRINT*,'ddht/ERREUR: fichier-liste des champs inexistant!...'
        PRINT*,CLFICC
        STOP 'call abort'
    ENDIF
ELSE
    !
    ! L'utilisateur souhaite traiter tous les champs du fichier d'entrée.
    ! Etablissement de la liste de ces champs.
    !
    CALL LFALAFT(IUL1,CLLISCT,JPNOMCT,ILISCT0)
    !
    ! On va ne garder de cette liste que les noms différents
    ! au sens DDH du terme, i.e.
    ! ceux de nom tel que 'DATE' ne seront pas conservés.
    !
    ILISCT=0
    DO JLISCT=1,ILISCT0
        CLLIS=CLLISCT(JLISCT)
        ILLIS=LEN_TRIM(CLLIS)
        IF(CLLIS(1:ILLIS) /= 'DATE' &
&           .AND.CLLIS(1:ILLIS) /= 'DOCFICHIER' &
&           .AND.CLLIS(1:ILLIS) /= 'INDICE EXPERIENCE' &
&           .AND.CLLIS(1:ILLIS) /= 'SVGFS' &
&           .AND.CLLIS(1:ILLIS) /= 'SFGFS' &
&           .AND.CLLIS(1:4) /= 'DOCD' &
&           .AND.(CLLIS(1:1) /= 'S'.OR.CLLIS(4:4) /= '_'.OR.(CLLIS(5:5) &
&           /= '0'.AND.CLLIS(5:5) /= '1')) &
&           .AND.(CLLIS(1:1) /= 'G'.OR.ILLIS /= 3) &
&           .AND.CLLIS(1:ILLIS) /= 'ECHEANCE' &
&           .AND.CLLIS(1:ILLIS) /= 'ECHEANCEDV') THEN
            !
            ! Il s'agit d'un article de champ réel DDH.
            ! On le porte sur la liste de sortie.
            !
            ILISCT=ILISCT+1
            CLLISCT(ILISCT)=CLLISCT(JLISCT)
        ENDIF
    ENDDO
ENDIF
IF(LGRENS) THEN
    PRINT*,ILISCT,' articles lus sur le fichier-liste.'
ENDIF
IF (CGCONF(1:LEN_TRIM(CGCONF)) /= 'SEPAR_PR_COMPL'.AND.CGCONF(1:LEN_TRIM(CGCONF)) /= 'CALC'.AND..NOT.LLTOUS) THEN
    ! On ajoute systematiquement a la liste les articles de coordonnees
    ! car ils sont necessaires aux eventuels traces ulterieurs.
    IPLUS=5
    IF(ILISCT+IPLUS > JPNOMCT) THEN
        PRINT* &
&           ,'ddht/ERREUR "iplus": recompiler avec une valeur plus grande de jpnomct!...'
        PRINT*,ILISCT+IPLUS,JPNOMCT
        STOP 'call abort'
    ENDIF
    DO JLISCT=ILISCT,1,-1
        CLLISCT(JLISCT+IPLUS)=CLLISCT(JLISCT)
    ENDDO
    ILISCT=ILISCT+IPLUS
    CLLISCT(1)='VPP0         '
    CLLISCT(2)='VEP0         '
    CLLISCT(3)='VPP1         '
    CLLISCT(4)='VEP1         '
    CLLISCT(5)='PPP          '
ENDIF
!
! Lecture des articles de documentation.
!
! Lecture du premier article: indice en 4 lettres de l'experience.
!
CALL LFALECC(IUL1,'INDICE EXPERIENCE',1,CLNAMX1,ILONG,IREP)
!
! Lecture du 2eme    article: DATE.
!
CALL LFALECI(IUL1,'DATE',11,IDATEF1,ILONG,IREP)
IBASE1=IDATEF1(1)*1000000 &
&     +IDATEF1(2)*10000 &
&     +IDATEF1(3)*100 &
&     +IDATEF1(4)
!
! Lecture du 3eme    article: DOCFICHIER.
!
CALL LFALECI(IUL1,'DOCFICHIER',17,IDOCFI1,ILONG,IREP)
ILEV1=IDOCFI1(6)
IDOM1=IDOCFI1(15)
IMAXV1=IDOM1*ILEV1
IF(ILEV1 > JPLEV) THEN
    PRINT* &
&       ,'ddht/ERREUR: recompiler avec une valeur plus grande de jplev!...'
    PRINT*,ILEV1,JPLEV
    STOP 'call abort'
ENDIF
IF(IDOM1 > JPDOM) THEN
    PRINT* &
&       ,'ddht/ERREUR: recompiler avec une valeur plus grande de jpdom!...'
    PRINT*,IDOM1,JPDOM
    STOP 'call abort'
ENDIF
!
! Initialisation des domaines ou niveaux a extraire.
!
CALL INIDE(CLLISDE,IDOMA,JPDOM,INDOMA)
!
!-------------------------------------------------
! Contrôle que la demande d'extraction
! de l'utilisateur est compatible avec les domaines/niveaux
! effectivement présents dans le fichier.
!-------------------------------------------------
!
IF(CGCONF(1:LEN_TRIM(CGCONF)) == 'EXTRAIT_NIVEAUX') THEN
    IF(MAXVAL(IDOMA) > ILEV1) THEN
        PRINT*,'ddht/ERREUR: demande d''extraction de niveau impossible:'
        PRINT*,'    niveau ',MAXVAL(IDOMA),' demandé, or ',ILEV1,' niveaux dans le fichier!...'
        STOP 'call abort'
    ENDIF
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'EXTRAIT_DOMAIN') THEN
    IF(MAXVAL(IDOMA) > IDOM1) THEN
        PRINT*,'ddht/ERREUR: demande d''extraction de domaine impossible:'
        PRINT*,'    domaine ',MAXVAL(IDOMA),' demandé, or ',IDOM1,' domaines dans le fichier!...'
        STOP 'call abort'
    ENDIF
ENDIF
!
! Lecture du 4eme    article: ECHEANCE.
!
CALL LFALECR(IUL1,'ECHEANCE',1,ZECH1,ILONG,IREP)
!
! Echéance caractéristique des "delta de variables".
!
CALL LFACAS(IUL1,'ECHEANCEDV',CLTYPE,ILONG,IREP) ! on regarde si l'article est dans le fichier.
IF(IREP == 0) THEN
    !
    ! L'article est dans le fichier.
    ! On y lit l'échéance.
    !
    CALL LFALECR(IUL1,'ECHEANCEDV',1,ZECHDV1,ILONG,IREP)
ELSE
    !
    ! L'article n'est pas dans le fichier.
    ! L'échéance est prise égale à l'écheance nominale 'ECHEANCE'.
    !
    ZECHDV1=ZECH1
ENDIF
!
! Lecture des documentations sur les domaines.
!
DO JDOM=1,IDOM1
    WRITE(CLADCOU,FMT='(A4,I3.3)') 'DOCD',JDOM
    CALL LFALECR(IUL1,CLADCOU,JPDOC,ZDOCD,ILONG,IREP)
    DO JDOC=1,JPDOC
        ZDOCD1(JDOC,JDOM)=ZDOCD(JDOC)
        ZDOCD3(JDOC,JDOM)=ZDOCD(JDOC)
    ENDDO
ENDDO
!
! Lecture des champs de masse.
!
CALL LFALECR(IUL1,'VPP0',JPPROD,ZPRE_INI_1,ILONG,IREP)
CALL LFALECR(IUL1,'VPP1',JPPROD,ZPRE_FIN_1,ILONG,IREP)
CALL LFALECR(IUL1,'PPP',JPPROD,ZPRE_CUM_1,ILONG,IREP)
CALL LFALECR(IUL1,'VEP0',JPPROD,ZEP_INI_1,ILONG,IREP)
!
! On rend non fatale toute erreur de lecture du fichier.
!
CALL LFAERF(IUL1,.FALSE.)
!
! ** Ouverture du fichier d'entree 2.
!
IF (CGCONF(1:5) == 'SOMME'.OR.CGCONF(1:5) == 'DIFFE') THEN
    !
    ! Deux fichiers en entree.
    ! On ouvre le deuxieme.
    !
    CALL LFAOUV(IUL2,CGNFE2,'R')
    !
    ! Lecture des articles de documentation.
    !
    ! Lecture du premier article: indice en 4 lettres de l'experience.
    !
    CALL LFALECC(IUL2,'INDICE EXPERIENCE',1,CLNAMX2,ILONG,IREP)
    !
    ! Lecture du 2eme    article: DATE.
    !
    CALL LFALECI(IUL2,'DATE',11,IDATEF2,ILONG,IREP)
    !
    ! Lecture du 3eme    article: DOCFICHIER.
    !
    CALL LFALECI(IUL2,'DOCFICHIER',17,IDOCFI2,ILONG,IREP)
    ILEV2=IDOCFI2(6)
    IDOM2=IDOCFI2(15)
    !
    ! Test de cohérence de dimensions entre les deux fichiers
    ! d'entrée.
    !
    IERRD=0
    IF(ILEV1 /= ILEV2) THEN
        WRITE(*,'(a)') &
&           ' ddht/ERREUR: nombre de niveaux différent entre les deux fichiers d''entrée!...'
        PRINT*,ILEV1,ILEV2
        IERRD=1
    ENDIF
    IF(IDOM1 /= IDOM2) THEN
        WRITE(*,'(a)') &
&           ' ddht/ERREUR: nombre de domaines différent entre les deux fichiers d''entrée!...'
        PRINT*,IDOM1,IDOM2
        IERRD=1
    ENDIF
    IF(IERRD == 1) STOP 'call abort'
    !
    ! Lecture du 4eme    article: ECHEANCE.
    !
    CALL LFALECR(IUL2,'ECHEANCE',1,ZECH2,ILONG,IREP)
    !
    ! Echéance caractéristique des "delta de variables".
    !
    CALL LFACAS(IUL2,'ECHEANCEDV',CLTYPE,ILONG,IREP) ! on regarde si l'article est dans le fichier.
    IF(IREP == 0) THEN
        !
        ! L'article est dans le fichier.
        ! On y lit l'échéance.
        !
        CALL LFALECR(IUL2,'ECHEANCEDV',1,ZECHDV2,ILONG,IREP)
    ELSE
        !
        ! L'article n'est pas dans le fichier.
        ! L'échéance est prise égale à l'écheance nominale 'ECHEANCE'.
        !
        ZECHDV2=ZECH2
    ENDIF
    !
    ! Lecture des champs de masse.
    !
    CALL LFALECR(IUL2,'VPP0',JPPROD,ZPRE_INI_2,ILONG,IREP)
    CALL LFALECR(IUL2,'VPP1',JPPROD,ZPRE_FIN_2,ILONG,IREP)
    CALL LFALECR(IUL2,'PPP',JPPROD,ZPRE_CUM_2,ILONG,IREP)
    CALL LFALECR(IUL2,'VEP0',JPPROD,ZEP_INI_2,ILONG,IREP)
    !
    ! On rend non fatale toute erreur de lecture du fichier.
    !
    CALL LFAERF(IUL2,.FALSE.)
    !
    ! Nouvel indice experience.
    !
    IF(CLNAMX1 == CLNAMX2) THEN
        CLNAMX3=CLNAMX1
    ELSE
        CLNAMX3=CGCONF
    ENDIF
ELSE
    !
    ! Un seul fichier en entree.
    !
    ! Nouvel indice experience.
    !
    CLNAMX3=CLNAMX1
ENDIF
!
! ** Combinaison des articles de documentation.
!
! * Determination de la base du fichier resultant.
!
IF(CGCONF(1:LEN_TRIM(CGCONF)) == 'DIFFE_EC2_EC1') THEN
    !
    ! Nouvelle base: celle du fichier 1 + echeance 1.
    !
    IECARTM=NINT(ZECH1/3600.) ! ecart en heures.
    CALL DAPLUS(IBASE1,2,IECARTM,IBASE3)
ELSE
    !
    ! Nouvelle base: celle du fichier 1.
    !
    IBASE3=IBASE1
ENDIF
!
! * Determination des articles idatef et idocfi.
!
DO JDATE=1,11
    IDATEF3(JDATE)=IDATEF1(JDATE)
ENDDO
DO JDOC=1,17
    IDOCFI3(JDOC)=IDOCFI1(JDOC)
ENDDO
IDOM3=IDOM1
ILEV3=ILEV1
IF(CGCONF(1:LEN_TRIM(CGCONF)) == 'DIFFE_PONDEREE' &
&     .OR.CGCONF(1:LEN_TRIM(CGCONF)) == 'DIFFE_EC2_EC1') THEN
    ! Difference des articles extensifs dans le temps.
    IDATEF3(7)=IDATEF2(7)-IDATEF1(7)
    IDATEF3(10)=IDATEF2(10)-IDATEF1(10)
    IDOCFI3(5)=IDOCFI2(5)-IDOCFI1(5)
ELSEIF(CGCONF(1:5) == 'SOMME') THEN
    ! Somme des articles extensifs dans le temps.
    IDATEF3(7)=IDATEF2(7)+IDATEF1(7)
    IDATEF3(10)=IDATEF2(10)+IDATEF1(10)
    IDOCFI3(5)=IDOCFI2(5)+IDOCFI1(5)
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_VERTIC') THEN
    ILEV3=1 ! on porte a 1 le nombre de niveaux verticaux.
    IDOCFI3(6)=ILEV3
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_HORIZ') THEN
    IF(IDOCFI1(1) == 5) THEN
        !
        ! L'utilisateur veut faire un profil vertical
        ! d'un fichier deja global, operation
        ! denuee de sens...
        !
        ! print*,'ddht/ERREUR: profil vertical de fichier global!...'
        ! stop 'call abort'
        IDOM3=1
        IDOCFI3(1)=5
        IDOCFI3(15)=IDOM3
        DO JDOC=1,JPDOC
            ZDOCD3(JDOC,1)=0.
        ENDDO
    ELSEIF(IDOCFI1(1) == 6) THEN
        !
        ! Profil vertical de fichier zonal.
        ! Le resultat est un fichier global.
        !
        IDOM3=1
        IDOCFI3(1)=5
        IDOCFI3(15)=IDOM3
        DO JDOC=1,JPDOC
            ZDOCD3(JDOC,1)=0.
        ENDDO
    ELSEIF(IDOCFI1(1) == 1) THEN
        !
        ! Profil vertical de fichier domaine limite.
        ! Le resultat est un fichier limite a 1 domaine.
        !
        IDOM3=1
        IDOCFI3(1)=1
        IDOCFI3(15)=IDOM3
        DO JDOC=1,JPDOC
            ZDOCD3(JDOC,1)=0.
        ENDDO
        DO JDOC=1,JPDOC
            DO JDOM=1,IDOM1
                ZDOCD3(JDOC,1)=ZDOCD3(JDOC,1) &
&                     +ZDOCD1(JDOC,JDOM)/IDOM1
            ENDDO
        ENDDO
    ENDIF
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'EXTRAIT_DOMAIN') THEN
    IDOM3=INDOMA
    IDOCFI3(1)=1 ! le fichier de sortie devient un fichier type "domaines limites".
    IDOCFI3(15)=INDOMA ! nombre de domaines presents dans le fichier de sortie.
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'EXTRAIT_NIVEAUX') THEN
    IDOCFI3(6)=INDOMA ! le fichier de sortie devient un fichier a indoma niveaux.
ENDIF
IDATEF3(4)=MOD(IBASE3,100)
IBASE3=IBASE3/100
IDATEF3(3)=MOD(IBASE3,100)
IBASE3=IBASE3/100
IDATEF3(2)=MOD(IBASE3,100)
IDATEF3(1)=IBASE3/100
!
! * Determination de la nouvelle echeance.
!
IF(CGCONF(1:LEN_TRIM(CGCONF)) == 'SOMME_PONDEREE') THEN
    ZECH3=ZECH1+ZECH2 ! flux/tendances ajoutés.
    ZECHDV3=(ZECHDV1*ZECH1+ZECHDV2*ZECH2)/(ZECH1+ZECH2) ! variables moyennées.
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'SOMME_CONTIGUE') THEN
    ZECH3=ZECH1+ZECH2 ! flux/tendances ajoutés.
    ZECHDV3=ZECHDV1+ZECHDV2 ! variables recopiées.
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'DIFFE_EXP_REFE') THEN
    !
    ! Difference de fichiers de meme echeance.
    !
    ZECH3=ZECH1 ! flux/tendances.
    ZECHDV3=ZECHDV1 ! variables différenciées.
    IF(CGCONF(1:LEN_TRIM(CGCONF)) == 'DIFFE_EXP_REFE') THEN
        !
        !-------------------------------------------------
        ! On effectue le test d'égalité des écheances.
        !-------------------------------------------------
        !
        IF(ABS((ZECH2-ZECH1)/ZECH1) > 1.E-5) THEN
            PRINT*,'ddht/ERREUR: DIFFE_EXP_REFE de deux fichiers d''échéances différentes!...'
            PRINT*,ZECH1,ZECH2
            STOP 'call abort'
        ENDIF
    ENDIF
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'DIFFE_PONDEREE') THEN
    ZECH3=ZECH2-ZECH1 ! flux/tendances retranchés.
    ZECHDV3=ZECHDV2-ZECHDV1 ! variables retranchées.
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'DIFFE_EC2_EC1') THEN
    ZECH3=ZECH2-ZECH1 ! flux/tendances retranchés.
    ZECHDV3=ZECHDV2-ZECHDV1 ! variables retranchées.
ELSE
    ZECH3=ZECH1
    ZECHDV3=ZECHDV1
ENDIF
!
! * Determination des articles de documentation des domaines.
!
IF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_VERTIC') THEN
    !
    ! Les articles de documentation des domaines
    ! sont a modifier.
    !
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_HORIZ') THEN
    !
    ! Les articles de documentation des domaines
    ! sont a modifier.
    !
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'EXTRAIT_DOMAIN') THEN
    !
    ! Les articles de documentation des domaines
    ! sont a modifier.
    !
    DO JINDOMA=1,INDOMA
        !
        ! Le domaine courant est a recopier dans le fichier de sortie.
        !
        DO JDOC=1,JPDOC
            ZDOCD3(JDOC,JINDOMA)=ZDOCD1(JDOC,IDOMA(JINDOMA))
        ENDDO
    ENDDO
ELSE
    !
    ! Dans tous les autres cas, la documentation
    ! des domaines est celle du fichier d'entree 1.
    !
    IDOM3=IDOM1
    DO JDOM=1,IDOM3
        DO JDOC=1,JPDOC
            ZDOCD3(JDOC,JDOM)=ZDOCD1(JDOC,JDOM)
        ENDDO
    ENDDO
ENDIF
!
! ** Ecriture des articles documentaires du fichier de sortie.
!
CALL LFAOUV(IUL3,CGNFSO,'W')
CALL LFAPRECI(IUL3,JPPRECINT)
CALL LFAPRECR(IUL3,JPPRECREE)
CALL LFAMES(IUL3,IMES)
CALL LFAECRC(IUL3,'INDICE EXPERIENCE',CLNAMX3,1)
CALL LFAECRI(IUL3,'DATE',IDATEF3,11)
CALL LFAECRI(IUL3,'DOCFICHIER',IDOCFI3,17)
CALL LFAECRR(IUL3,'ECHEANCE',ZECH3,1)
CALL LFAECRR(IUL3,'ECHEANCEDV',ZECHDV3,1)
DO JDOM=1,IDOM3
    DO JDOC=1,JPDOC
        ZDOCD(JDOC)=ZDOCD3(JDOC,JDOM)
    ENDDO
    WRITE(CLADCOU,FMT='(A4,I3.3)') 'DOCD',JDOM
    CALL LFAECRR(IUL3,CLADCOU,ZDOCD,JPDOC)
ENDDO
IF(CGCONF(1:LEN_TRIM(CGCONF)) == 'SEPAR_PR_COMPL') THEN
    !
    ! On écrit sur le lfa de sortie les articles
    ! de coordonnées permettant le tracé
    ! ultérieur.
    !
    CLADCOU='VPP0'
    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE_INI_1,ILONG,IREP)
    CALL LFAECRR(IUL3,CLADCOU,ZPRE_INI_1,ILONG)
    CLADCOU='VEP0'
    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
    CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
    CLADCOU='VPP1'
    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE_FIN_1,ILONG,IREP)
    CALL LFAECRR(IUL3,CLADCOU,ZPRE_FIN_1,ILONG)
    CLADCOU='VEP1'
    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
    CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
    CLADCOU='PPP'
    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE_CUM_1,ILONG,IREP)
    CALL LFAECRR(IUL3,CLADCOU,ZPRE_CUM_1,ILONG)
ENDIF
!
! ** Traitement des articles scientifiques.
!
! Boucle sur les champs.
!
DO JLISCT=1,ILISCT
    CLC=CLLISCT(JLISCT)
    IF((CLC(2:3) == 'A1'.AND.IDOCFI3(3) == 0) &
        &.OR.(CLC(2:3) == 'A2'.AND.IDOCFI3(3) == 0) &
        &.OR.(CLC(2:3) == 'A3'.AND.IDOCFI3(3) == 0) &
        &.OR.(CLC(2:3) == 'SS'.AND.IDOCFI3(4) == 0) &
        &.OR.CLC(1:9) == 'DYNAMIQUE' &
        &.OR.CLC(1:1) == 'S' &
        &) THEN
        !
        ! L'utilisateur a demandé de traiter
        ! des champs qui, d'après l'autodocumentation
        ! du fichier, ne peuvent y être.
        ! Afin de ne pas lancer de lecture inutile,
        ! on passe directement au champ suivant.
        !
        IF(CLC(1:5) /= 'SVGFS' .AND. CLC(1:5) /= 'SFGFS') THEN
            PRINT*,'ddht: ATTENTION: champ ',CLC(1:13),' ignoré.'
        ENDIF
        GOTO 755
    ENDIF
    IF (CGCONF(1:LEN_TRIM(CGCONF)) == 'SEPAR_PR_COMPL') THEN
        !
        ! Separation de la tendance totale en termes
        ! principal et complementaire.
        ! Le terme principal est celui
        ! donne explicitement par la
        ! liste des champs cllisct().
        ! Le terme complementaire est (Vxx1-Vxx0-principal).
        !
        IF(LLTOUS) THEN
            PRINT* &
&                 ,'ddht/ERREUR: pour les séparations de tendance il faut fournir'
            PRINT*,'une liste explicite de champs. L''option -LTOUS'
            PRINT*,'n''est donc pas autorisée!...'
            STOP 'call abort'
        ENDIF
        IF(JLISCT == 1) THEN
            !
            ! Debut de liste des champs a traiter.
            !
            CLADCOU=CLLISCT(1)(1:4)
            CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
            CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
            CLADCOU=CLLISCT(2)(1:4)
            CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD2,ILONG,IREP)
            CALL LFAECRR(IUL3,CLADCOU,ZPROD2,ILONG)
            !
            ! Il faut initialiser a zero le tableau de cumul.
            !
            DO JPROD=1,JPPROD
                ZCUMT(JPROD)=0.
            ENDDO
        ELSE
            IF(CLC(1:1) == 'T'.AND.CLC(4:9) == 'DELTAP') THEN
                !
                ! L'article à cumuler est la tendance
                ! due a la variation de masse:
                ! -0.5*(Vx0/VPP0+Vx1/VPP1)*(VPP1-VPP0)*t_flux/t_var.
                !
                DO JPROD=1,IMAXV1
                    ZPROD3(JPROD)=-0.5*(ZPROD1(JPROD)/ZPRE_INI_1(JPROD)+ &
&                       ZPROD2(JPROD)/ZPRE_FIN_1(JPROD))*(ZPRE_FIN_1(JPROD)-ZPRE_INI_1(JPROD))*ZECH1/ &
&                       ZECHDV1
                ENDDO
                !
                ! Cumul de l'article de ddh dans le tableau de tendance zcumt.
                !
                CALL CUMUL(CLC,JPPROD,ZPROD3,IMAXV1,IDOM1,ILEV1,ZCUMT)
            ELSEIF(CLC(1:1) == 'F'.OR.CLC(1:1) == 'T') THEN
                !
                ! Lecture de l'article.
                !
                CALL LFALECR(IUL1,CLC,JPPROD,ZPROD3,ILONG,IREP)
                IF(IREP /= 0) THEN
                    !
                    !-------------------------------------------------
                    ! L'article n'existe pas. On le met à une valeur nulle.
                    !-------------------------------------------------
                    !
                    ZPROD3=0.
                    !
                    !-------------------------------------------------
                    ! Afin de fournir la valeur correcte de ilong, on la prend
                    ! sur une variable ou un flux.
                    !-------------------------------------------------
                    !
                    IF(CLC(1:1) == 'F') THEN
                        CALL LFACAS(IUL1,'FCTRAYSOL1',CLTYPE,ILONG,IREP)
                    ELSEIF(CLC(1:1) == 'T') THEN
                        CALL LFACAS(IUL1,'TCTDIVFLUHOR',CLTYPE,ILONG,IREP)
                    ELSE
                        WRITE(*,FMT=*) 'ddht/ERREUR: type de variable non attendu!...'
                        WRITE(*,FMT=*) CLC(1:1)
                        STOP 'call abort'
                    ENDIF
                ENDIF
                !
                ! Cumul de l'article de ddh dans le tableau de tendance zcumt.
                !
                CALL CUMUL(CLC,JPPROD,ZPROD3,ILONG,IDOM1,ILEV1,ZCUMT)
            ENDIF
        ENDIF
        IF(JLISCT == ILISCT) THEN
            !
            ! On a lu le dernier article de la liste des champs.
            ! Le resultat courant est donc a porter dans le fichier de DDH.
            !
            WRITE(CLTITA,FMT='(A1,A2,A10)') 'T',CLLISCT(1)(2:3) &
&                 ,'PRINCIPAL '
            CALL LFAECRR(IUL3,CLTITA,ZCUMT,IMAXV1)
            !
            ! Calcul du terme complementaire: COMPLEMENT =  Xfinal-Xinitial-PRINCIPAL
            !
            DO JPROD=1,IMAXV1
                ZPROD2(JPROD)=(ZPROD2(JPROD)/ZPRE_FIN_1(JPROD)-ZPROD1(JPROD)/ &
&                     ZPRE_INI_1(JPROD))/ZECHDV1*ZPRE_CUM_1(JPROD)-ZCUMT(JPROD)
            ENDDO
            WRITE(CLTITA,FMT='(A1,A2,A10)') 'T',CLLISCT(1)(2:3) &
&                 ,'COMPLEMENT'
            CALL LFAECRR(IUL3,CLTITA,ZPROD2,IMAXV1)
        ENDIF
  669         CONTINUE
    ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'CALC') THEN
        !
        ! Fonction calculatrice.
        ! On rend fatale toute erreur de lecture du fichier.
        !
        CALL LFAERF(IUL1,.TRUE.)
        !
        ! On casse la chaîne en ses différents mots:
        ! il peut y avoir plusieurs ordres par ligne.
        !
        CALL CASC(CLC,1,CLMOT,ILMOT)
        !
        ! Boucle sur les différents ordres de la ligne.
        !
        DO JMOT=1,ILMOT
            CLC=CLMOT(JMOT)
            ILC=LEN_TRIM(CLC)
            IF(JMOT == 1.AND.LLPREMR) THEN
                !
                ! Premier mot de la première ligne rencontré.
                !
                IF(CLC(1:ILC) == 'NCOORD') THEN
                    !
                    ! L'utilisateur veut que les coordonnées
                    ! (champs VPP0, 1, PPP, etc...)
                    ! ne soient pas recopiées dans le fichier de sortie.
                    !
                ELSE
                    !
                    ! L'utilisateur veut que les coordonnées
                    ! (champs VPP0, 1, PPP, etc...)
                    ! soient recopiées dans le fichier de sortie.
                    !
                    ! On écrit sur le lfa de sortie les articles
                    ! de coordonnées permettant le tracé
                    ! ultérieur.
                    !
                    CLADCOU='VPP0'
                    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE_INI_1,ILONG,IREP)
                    CALL LFAECRR(IUL3,CLADCOU,ZPRE_INI_1,ILONG)
                    CLADCOU='VEP0'
                    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
                    CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
                    CLADCOU='VPP1'
                    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE_FIN_1,ILONG,IREP)
                    CALL LFAECRR(IUL3,CLADCOU,ZPRE_FIN_1,ILONG)
                    CLADCOU='VEP1'
                    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
                    CALL LFAECRR(IUL3,CLADCOU,ZPROD1,ILONG)
                    CLADCOU='PPP'
                    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPRE_CUM_1,ILONG,IREP)
                    CALL LFAECRR(IUL3,CLADCOU,ZPRE_CUM_1,ILONG)
                ENDIF
                LLPREMR=.FALSE.
            ENDIF
            IF(CLC(1:ILC) == 'NCOORD') THEN
            ELSEIF(CLC(1:ILC) == '+') THEN
                !
                ! Addition.
                !
                DO JPROD=1,JPPROD
                    ZCALCX(JPROD)=ZCALCX(JPROD)+ZCALCY(JPROD)
                    ZCALCY(JPROD)=ZCALCZ(JPROD)
                    ZCALCZ(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCV(JPROD)
                ENDDO
            ELSEIF(CLC(1:ILC) == '-') THEN
                !
                ! Soustraction.
                !
                DO JPROD=1,JPPROD
                    ZCALCX(JPROD)=ZCALCY(JPROD)-ZCALCX(JPROD)
                    ZCALCY(JPROD)=ZCALCZ(JPROD)
                    ZCALCZ(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCV(JPROD)
                ENDDO
            ELSEIF(CLC(1:ILC) == '/') THEN
                !
                ! Division.
                !
                DO JPROD=1,JPPROD
                    ZCALCX(JPROD)=ZCALCY(JPROD)/ZCALCX(JPROD)
                    ZCALCY(JPROD)=ZCALCZ(JPROD)
                    ZCALCZ(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCV(JPROD)
                ENDDO
            ELSEIF(CLC(1:ILC) == '*') THEN
                !
                ! Multiplication.
                !
                DO JPROD=1,JPPROD
                    ZCALCX(JPROD)=ZCALCY(JPROD)*ZCALCX(JPROD)
                    ZCALCY(JPROD)=ZCALCZ(JPROD)
                    ZCALCZ(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCV(JPROD)
                ENDDO
            ELSEIF(CLC(1:ILC) == 'X<>Y') THEN
                !
                ! Permutation d'X et Y.
                !
                DO JPROD=1,JPPROD
                    ZTMP=ZCALCX(JPROD)
                    ZCALCX(JPROD)=ZCALCY(JPROD)
                    ZCALCY(JPROD)=ZTMP
                ENDDO
            ELSEIF(CLC(1:ILC) == 'ECHEANCE') THEN
                DO JPROD=1,JPPROD
                    ZCALCV(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCZ(JPROD)
                    ZCALCZ(JPROD)=ZCALCY(JPROD)
                    ZCALCY(JPROD)=ZCALCX(JPROD)
                    ZCALCX(JPROD)=ZECH1
                ENDDO
            ELSEIF(CLC(1:ILC) == 'ECHEANCEDV') THEN
                DO JPROD=1,JPPROD
                    ZCALCV(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCZ(JPROD)
                    ZCALCZ(JPROD)=ZCALCY(JPROD)
                    ZCALCY(JPROD)=ZCALCX(JPROD)
                    ZCALCX(JPROD)=ZECHDV1
                ENDDO
            ELSEIF(CLC(1:4) == 'ECR"') THEN
                !
                ! La valeur de la pile X soit être portée sur fichier.
                !
                CLADCOU=CLC(5:ILC-1)
                CALL LFAECRR(IUL3,CLADCOU,ZCALCX,IDIM)
            ELSEIF(CLC(1:4) == 'F>V') THEN
                !
                ! Passage d'un flux à une tendance sur les niveaux de variables.
                !
                IF(IDIM /= (ILEV1+1)*IDOM1) THEN
                    PRINT* &
&                       ,'ddht/ERREUR: passage flux > tendance sur champ non de flux!...'
                    PRINT*,IDIM,CLC
                    STOP 'call abort'
                ENDIF
                !
                ! On initialise à 0 le tableau de cumul.
                !
                DO JPROD=1,JPPROD
                    ZCUMT(JPROD)=0.
                ENDDO
                !
                ! On cumule dedans le flux avec opération
                ! de différenciation verticale.
                !
                CALL CUMUL(CLC,JPPROD,ZCALCX,IDIM,IDOM1,ILEV1,ZCUMT)
                !
                ! Le résultat zcumt est porté sur la pile X.
                !
                DO JPROD=1,JPPROD
                    ZCALCX(JPROD)=ZCUMT(JPROD)
                ENDDO
                IDIM=ILEV1*IDOM1 ! dimension de sortie (variable).
            ELSEIF(CLC(1:1) == 'V'.OR.CLC(1:1) == 'T'.OR.CLC(1:1) == 'F') THEN
                !
                ! Lecture sur fichier d'un article de DDH.
                !
                DO JPROD=1,JPPROD
                    ZCALCV(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCZ(JPROD)
                    ZCALCZ(JPROD)=ZCALCY(JPROD)
                    ZCALCY(JPROD)=ZCALCX(JPROD)
                ENDDO
                IF(CLC(4:9) == 'DELTAP') THEN
                    !
                    ! L'article souhaité est la tendance
                    ! due a la variation de masse:
                    ! -0.5*(Vx0/VPP0+Vx1/VPP1)*(VPP1-VPP0)*t_flux/t_var.
                    !
                    CLADCOU='V'//CLC(2:3)//'0'
                    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
                    CLADCOU='V'//CLC(2:3)//'1'
                    CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD2,ILONG,IREP)
                    IDIM=ILONG
                    DO JPROD=1,IDIM
                        ZCALCX(JPROD)=-0.5*(ZPROD1(JPROD)/ZPRE_INI_1(JPROD)+ &
&                           ZPROD2(JPROD)/ZPRE_FIN_1(JPROD))*(ZPRE_FIN_1(JPROD)-ZPRE_INI_1(JPROD))*ZECH1/ &
&                           ZECHDV1
                    ENDDO
                    DO JPROD=IDIM+1,JPPROD
                        ZCALCX(JPROD)=0.
                    ENDDO
                ELSE
                    !
                    ! L'article souhaité est une simple
                    ! lecture sur fichier DDH.
                    !
                    CALL LFALECR(IUL1,CLC,JPPROD,ZCALCX,ILONG,IREP)
                    IDIM=ILONG
                ENDIF
            ELSEIF(CLC(1:ILC) == 'COMPLEMENT') THEN
                !
                ! Calcul du complément à l'aide
                ! des valeurs de la pile X, Y et Z,
                ! par PPP/echdv*(Y/VPP1-Z/VPP0)-X.
                !
                IF(IDIM /= ILEV1*IDOM1) THEN
                    PRINT* &
&                         ,'ddht/ERREUR: le champ en X doit être de dimension de variable!...'
                    STOP 'call abort'
                ENDIF
                DO JPROD=1,JPPROD
                    ZCALCX(JPROD)=(ZCALCY(JPROD)/ZPRE_FIN_1(JPROD)-ZCALCZ(JPROD) &
&                         /ZPRE_INI_1(JPROD))/ZECHDV1*ZPRE_CUM_1(JPROD)-ZCALCX(JPROD)
                    ZCALCZ(JPROD)=ZCALCT(JPROD)
                    ZCALCY(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCV(JPROD)
                ENDDO
            ELSE
                !
                ! Entrée numérique.
                !
                CALL CARREE(CLC,ILC,ZVAL)
                DO JPROD=1,JPPROD
                    ZCALCV(JPROD)=ZCALCU(JPROD)
                    ZCALCU(JPROD)=ZCALCT(JPROD)
                    ZCALCT(JPROD)=ZCALCZ(JPROD)
                    ZCALCZ(JPROD)=ZCALCY(JPROD)
                    ZCALCY(JPROD)=ZCALCX(JPROD)
                    ZCALCX(JPROD)=ZVAL
                ENDDO
                IF(IDIM == 0) IDIM=1 ! cas d'une entrée numérique avant celle d'un champ DDH.
            ENDIF
        ENDDO
    ELSE
        !
        ! On n'est pas dans le cas d'une separation de tendance
        ! ni de la calculatrice.
        ! Lecture d'article sur le fichier d'entree 1.
        !
        CLADCOU=CLC
        CALL LONGA(CLADCOU(1:1),INIVV)
        ILEV1=INIVV+IDOCFI1(6)
        CALL LFALECR(IUL1,CLADCOU,JPPROD,ZPROD1,ILONG,IREP)
        IF(IREP == 0.AND.INIVV >= 0) THEN
            !
            ! L'article existe dans le fichier 1.
            ! On le lit eventuellement dans le fichier 2.
            !
            IF (CGCONF(1:5) == 'SOMME'.OR.CGCONF(1:5) == 'DIFFE') THEN
                !
                ! Il faut lire l'article du fichier 2.
                !
                CALL LFALECR(IUL2,CLADCOU,JPPROD,ZPROD2,ILONG,IREP)
                IF(IREP == 0) CALL SOMD_ALT(ZPROD1,ZPROD2,JPPROD,ILONG,ILEV1 &
&                     ,IDOM1 &
&                     ,CLADCOU,CGCONF,LEN_TRIM(CGCONF),ZECH1,ZECH2,IUL3 &
&                     ,ZPRE_INI_1,ZPRE_FIN_1,ZPRE_CUM_1 &
&                     ,ZPRE_INI_2,ZPRE_FIN_2,ZPRE_CUM_2 &
&                     )
            ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_VERTIC') THEN
                !
                ! Profil horizontal.
                ! On va moyenner sur la verticale.
                !
                IB=0
                IMODV=ILONG/IDOM1 ! nombre de niveaux verticaux du champ courant.
                IF(CLADCOU(1:1) == 'F') THEN
                    !
                    ! Flux sur les inter-niveaux;
                    ! on conserve les deux valeurs sommet et base.
                    !
                    DO JB=1,ILONG
                        IMOD=MOD(JB-1,IMODV)
                        IF(IMOD == 0.OR.IMOD == IMODV-1) THEN
                            IB=IB+1
                            ZPROD3(IB)=ZPROD1(JB)
                        ENDIF
                    ENDDO
                ELSE
                    !
                    ! Variables ou tendances sur les niveaux;
                    ! on effectue la somme verticale.
                    !
                    DO JB=1,ILONG
                        IMOD=MOD(JB-1,IMODV)
                        IF(IMOD == 0) ZSOM=0.
                        ZSOM=ZSOM+ZPROD1(JB)
                        IF(IMOD == IMODV-1) THEN
                            IB=IB+1
                            ZPROD3(IB)=ZSOM
                        ENDIF
                    ENDDO
                ENDIF
                !
                ! Ecriture du tableau resultat.
                !
                CALL LFAECRR(IUL3,CLADCOU,ZPROD3,IB)
            ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_HORIZ') THEN
                !
                ! Profil vertical.
                ! On va moyenner sur l'horizontale.
                !
                IMODV=ILONG/IDOM1 ! nombre de niveaux verticaux du champ courant.
                ZNORM=1./FLOAT(IDOM1)
                DO JLEV=1,IMODV
                    ZPROD3(JLEV)=0.
                ENDDO
                DO JB=1,ILONG
                    ILEV=MOD(JB-1,IMODV)+1
                    ZPROD3(ILEV)=ZPROD3(ILEV)+ZPROD1(JB)*ZNORM
                ENDDO
                !
                ! Ecriture du tableau resultat.
                !
                CALL LFAECRR(IUL3,CLADCOU,ZPROD3,IMODV)
            ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'EXTRAIT_DOMAIN') THEN
                !
                ! Extraction de certains domaines du fichier lfa d'entree.
                !
                IMODV=ILONG/IDOM1 ! nombre de niveaux verticaux du champ courant.
                ILONES=IMODV*INDOMA ! longueur a ecrire en sortie.
                DO JB=1,ILONG
                    IDOMCOU=(JB-1)/ILEV1+1 ! numero du domaine courant.
                    DO JINDOMA=1,INDOMA
                        IF(IDOMCOU == IDOMA(JINDOMA)) THEN
                            !
                            ! Le domaine courant est a recopier dans le fichier de sortie.
                            !
                            ILEV=MOD(JB-1,IMODV)+1 ! niveau vertical du point courant.
                            IPROD3=(JINDOMA-1)*ILEV1+ILEV ! abscisse du point courant dans le tableau de cumul unidimensionnel.
                            ZPROD3(IPROD3)=ZPROD1(JB)
                        ENDIF
                    ENDDO
                ENDDO
                !
                ! Ecriture du tableau resultat.
                !
                CALL LFAECRR(IUL3,CLADCOU,ZPROD3,ILONES)
            ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'EXTRAIT_NIVEAUX') THEN
                !
                ! Extraction de certains niveaux du fichier lfa d'entree.
                !
                IMODV=ILONG/IDOM1 ! nombre de niveaux verticaux du champ courant.
                INOMNS=INDOMA+INIVV ! nombre de niveaux en sortie.
                ILONES=IDOM1*INOMNS ! longueur a ecrire en sortie.
                IPROD3=0
                DO J1=1,IDOM1
                    DO J2=1,INOMNS
                        IPROD3=IPROD3+1
                        IF(J2 == INOMNS.AND.INIVV == 1) THEN
                            ILEVCOU=IDOMA(INDOMA)+1
                        ELSE
                            ILEVCOU=IDOMA(J2)
                        ENDIF
                        IB=(J1-1)*IMODV+ILEVCOU
                        ZPROD3(IPROD3)=ZPROD1(IB)
                    ENDDO
                ENDDO
                !
                ! Ecriture du tableau resultat.
                !
                CALL LFAECRR(IUL3,CLADCOU,ZPROD3,ILONES)
            ENDIF
        ENDIF
    ENDIF
  755     CONTINUE
ENDDO
IF(CLCONVS == 'OUI'.OR.LLTOUS) THEN
    !
    !-------------------------------------------------
    ! Traitement des champs sol.
    !-------------------------------------------------
    !
    !
    IF(LGRENS) PRINT*,'CHAMPS SOL'
    CALL LFACAS(IUL1,'S01_0',CLTYPE,ILART,IERR1)
    IF(CGCONF(1:5) == 'SOMME'.OR.CGCONF(1:5) == 'DIFFE') THEN
        !
        ! Il faut lire le deuxieme fichier.
        !
        CALL LFACAS(IUL2,'S01_0',CLTYPE,ILART,IERR2)
    ELSE
        IERR2=0
    ENDIF
    IF(IERR1 == 0.AND.IERR2 == 0) THEN
        !
        ! Les champs sol sont présents dans les deux fichiers.
        !
        CALL SOMD_SOL(IUL1,IUL2,IUL3,IDOCFI1(12),IDOCFI1(14),ZECH1,ZECH2,IDOM1)
    ELSE
        !
        ! Les champs sol sont absents d'au moins un des deux fichiers.
        !
        PRINT*,'ddht/ATTENTION: champs sol absents de l''un au moins des fichiers!...'
    ENDIF
    !
    !-------------------------------------------------
    ! Traitement des champs libres.
    !-------------------------------------------------
    !
    !
    IF(LGRENS) PRINT*,'CHAMPS LIBRES'
    CALL LFACAS(IUL1,'SVGFS01',CLTYPE,ILART,IERR1)
    IF(CGCONF(1:5) == 'SOMME'.OR.CGCONF(1:5) == 'DIFFE') THEN
        !
        ! Il faut lire le deuxieme fichier.
        !
        CALL LFACAS(IUL2,'SVGFS01',CLTYPE,ILART,IERR2)
    ELSE
        IERR2=0
    ENDIF
    IF(IERR1 == 0.AND.IERR2 == 0) THEN
        !
        ! Les champs libres sont présents dans les deux fichiers.
        !
        CALL SOMD_LIBRES(IUL1,IUL2,IUL3,IDOCFI1(16),IDOCFI1(17),ZECH1,ZECH2,IDOM1)
    ELSE
        !
        ! Les champs libres sont absents d'au moins un des deux fichiers.
        !
        PRINT*,'ddht/ATTENTION: champs libres absents de l''un au moins des fichiers!...'
    ENDIF
ENDIF
!
! ** Fermeture du fichier d'entree.
!
CALL LFAFER(IUL1)
!
! ** Fermeture du fichier de sortie.
!
CALL LFAFER(IUL3)
END PROGRAM DDHT

SUBROUTINE CUMUL(CDC,KPROD,PPROD,KLONG,KDOM1,KLEV1,PCUMT)
! --------------------------------------------------------------------------
! **** *CUMUL* Cumul de tendances ou flux sur un tableau 2D.
! --------------------------------------------------------------------------
! Sujet:
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! --------
! Externes: /
! ---------
! Original :
! ----------
! 96-02-14, J.M. Piriou.
!
! Modifications:
! --------------
! --------------------------------------------------------------------------
! En entree:
! cdc       nom de l'article à cumuler.
! kprod     dimension du tableau pprod.
! pprod     tableau des réels à cumuler.
! klong     nombre de réels à lire sur pprod.
! kdom1     nombre de domaines du champ à cumuler.
! klev1     nombre de niveaux du champ à cumuler.
!
! En sortie:
! pcumt     tableau recevant le cumul.
! --------------------------------------------------------------------------
IMPLICIT NONE
INTEGER(KIND=4) :: KDOM1
INTEGER(KIND=4) :: KLEV1
INTEGER(KIND=4) :: KPROD
INTEGER(KIND=4) :: IFLUX
INTEGER(KIND=4) :: ILEV
INTEGER(KIND=4) :: IPROD
INTEGER(KIND=4) :: JDOM
INTEGER(KIND=4) :: JLEV
INTEGER(KIND=4) :: KLONG

REAL(KIND=8) PPROD(KPROD)
REAL(KIND=8) PCUMT(KPROD)
REAL(KIND=8) ZINTERM(KDOM1,KLEV1+1)
CHARACTER*(*) CDC
IF(CDC(1:1) == 'F') THEN
    !
    ! Champ de flux.
    !
    ILEV=KLEV1+1
    IFLUX=1
ELSE
    !
    ! Champ de tendance.
    !
    ILEV=KLEV1
    IFLUX=0
ENDIF
!
! On copie le tableau 1D lu sur le fichier
! sur un tableau 2D afin de faciliter la différenciation.
!
IPROD=0
DO JDOM=1,KDOM1
    DO JLEV=1,ILEV
        IPROD=IPROD+1
        ZINTERM(JDOM,JLEV)=PPROD(IPROD)
    ENDDO
ENDDO
IF(IPROD /= KLONG) THEN
    PRINT*,'ddht/CUMUL/ERREUR: longueurs fausses: ',IPROD,KLONG
    STOP 'call abort'
ENDIF
IF(IFLUX == 1) THEN
    !
    ! Champ de flux.
    ! On opère la différenciation sur la verticale.
    !
    DO JDOM=1,KDOM1
        DO JLEV=1,KLEV1
            ZINTERM(JDOM,JLEV)=ZINTERM(JDOM,JLEV)-ZINTERM(JDOM,JLEV+1)
        ENDDO
    ENDDO
ENDIF
!
! Cumul sur le tableau de sortie.
!
IPROD=0
DO JDOM=1,KDOM1
    DO JLEV=1,KLEV1
        IPROD=IPROD+1
        PCUMT(IPROD)=PCUMT(IPROD)+ZINTERM(JDOM,JLEV)
    ENDDO
ENDDO
END SUBROUTINE CUMUL

SUBROUTINE INIDE(CDLISDE,KDOMA,KDOM,KNDOMA)
! --------------------------------------------------------------------------
! **** *INIDE* Initialisation des domaines a extraire.
! --------------------------------------------------------------------------
! Sujet:
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! --------
! Externes: /
! ---------
! Original :
! ----------
! 95-03-15, J.M. Piriou.
!
! Modifications:
! --------------
! --------------------------------------------------------------------------
! En entree:
! cdlisde   chaine contenant les domaines a extraire.
!
! En sortie:
! kdoma     tableau contenant les domaines a extraire.
! kdom      dimension physique de kdoma.
! kndoma    nombre d'entiers ecrits sur kdoma (i.e. nombre total de domaines a extraire).
!
! Exemple:
! cdlisde='1,2,4' ==> kndoma=3, kdom(1)=1, kdom(2)=2, kdom(3)=4.
! cdlisde='7-9' ==> kndoma=3, kdom(1)=7, kdom(2)=8, kdom(3)=9.
!
! Remarque:
! Les chiffres sont separes par l'algorithme par des caracteres "non chiffres", donc
! cdlisde='1,2,4' ou cdlisde='#1  2._004' conduisent au meme resultat.
! --------------------------------------------------------------------------
IMPLICIT NONE
INTEGER(KIND=4) :: KDOM
CHARACTER*(*) CDLISDE
CHARACTER*1 CL1
INTEGER(KIND=4) KDOMA(KDOM)
LOGICAL LLCARCNC
LOGICAL LLMOINS
INTEGER(KIND=4) :: IDOM1
INTEGER(KIND=4) :: ITMP
INTEGER(KIND=4) :: J1
INTEGER(KIND=4) :: J2
INTEGER(KIND=4) :: JC
INTEGER(KIND=4) :: JDOM
INTEGER(KIND=4) :: KNDOMA

KNDOMA=0
LLCARCNC=.TRUE. ! vrai si le caractere precedent est un non chiffre.
!
! llmoins: vrai si l'utilisateur a fourni la liste des niveaux de la façon "7-9".
! llmoins: faux si l'utilisateur a fourni la liste des niveaux de la façon "7,8,9".
!
LLMOINS=.FALSE.
DO JC=1,LEN(CDLISDE)
    CL1=CDLISDE(JC:JC)
    IF(CL1 >= '0'.AND.CL1 <= '9') THEN
        IF(LLCARCNC) THEN
            KNDOMA=KNDOMA+1
            KDOMA(KNDOMA)=ICHAR(CL1)-48
        ELSE
            KDOMA(KNDOMA)=KDOMA(KNDOMA)*10+ICHAR(CL1)-48
        ENDIF
        LLCARCNC=.FALSE.
    ELSEIF(CL1 == ',') THEN
        LLCARCNC=.TRUE.
        LLMOINS=.FALSE.
    ELSEIF(CL1 == '-') THEN
        LLCARCNC=.TRUE.
        LLMOINS=.TRUE.
    ELSEIF(CL1 == ' ') THEN
    ELSE
        PRINT* &
&           ,'ddht/INIDE/ERREUR: caractère non attendu dans la liste des niveaux/domaines.'
        PRINT*,CL1
        STOP 'call abort'
    ENDIF
ENDDO
!
! Tri de la liste.
!
DO J1=1,KNDOMA
    DO J2=J1,KNDOMA
        IF(KDOMA(J1) > KDOMA(J2)) THEN
            ITMP=KDOMA(J1)
            KDOMA(J1)=KDOMA(J2)
            KDOMA(J2)=ITMP
        ENDIF
    ENDDO
ENDDO
IF(LLMOINS) THEN
    !
    ! L'utilisateur a fourni une liste de type 27-34.
    ! Or à ce niveau on n'a que 2 valeurs dans kdoma,
    ! 27 et 34. On restaure ci-dessous la liste complète.
    !
    IF(KNDOMA /= 2) THEN
        PRINT* &
&           ,'ddht/INIDE/ERREUR: fourniture de niveaux avec un moins,'
        PRINT* &
&           ,'or le nombre de niveaux de part et d''autre de ce moins '
        PRINT*,'n''est pas égal à 2!...'
        STOP 'call abort'
    ENDIF
    KNDOMA=KDOMA(2)-KDOMA(1)+1
    IDOM1=KDOMA(1)
    DO JDOM=1,KNDOMA
        KDOMA(JDOM)=IDOM1+JDOM-1
    ENDDO
ENDIF
END SUBROUTINE INIDE

SUBROUTINE SOMD_ALT(PPROD1,PPROD2,KPROD,KLONG,KLEV1,KDOM1 &
&   ,CDADCOU,CDCONF,KLCONF,PECH1,PECH2,KUL3 &
&   ,PPRE_INI_1,PPRE_FIN_1,PPRE_CUM_1 &
&   ,PPRE_INI_2,PPRE_FIN_2,PPRE_CUM_2 &
&   )
! --------------------------------------------------------------------------
! **** *somd_alt* Somme ou difference de deux fichiers de DDH, champs d'altitude.
! --------------------------------------------------------------------------
! Sujet:
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! --------
! Externes: /
! ---------
! Original :
! ----------
! 92-03-01, J.M. Piriou.
!
! Modifications:
! --------------
! 92-12-04, J.M. Piriou: adaptation au calcul sur CRAY.
! 94-10-27, J.M. Piriou: adaptation au calcul sur lfa.
!
! --------------------------------------------------------------------------
! En entree:
! pprod1, pprod2: champs scientifiques a additionner
! ou retrancher.
! kprod: taille physique de ces tableaux.
! klong: taille reelle de ces tableaux.
! klev1: nombre de niveaux.
! kdom1: nombre de domaines.
! cdadcou: nom de l'article.
! cdconf: configuration de travail a effectuer.
! klconf: nb de car. ecrits sur cdconf.
! pech1: echeance du fichier 1.
! pech2: echeance du fichier 2.
! kul3: unite logique de sortie.
! ppre_ini_1 VPP0 fichier 1.
! ppre_fin_1 VPP1 fichier 1.
! ppre_cum_1 PPP fichier 1.
! ppre_ini_2 VPP0 fichier 2.
! ppre_fin_2 VPP1 fichier 2.
! ppre_cum_2 PPP fichier 2.
! En sortie:
! ecriture d'un article sur l'unite logique kul3.
! --------------------------------------------------------------------------
IMPLICIT NONE
#include "ddhpar.h"
INTEGER(KIND=4) :: KPROD
INTEGER(KIND=4) :: JPROD
INTEGER(KIND=4) :: KDOM1
INTEGER(KIND=4) :: KLCONF
INTEGER(KIND=4) :: KLEV1
INTEGER(KIND=4) :: KLONG
INTEGER(KIND=4) :: KUL3
REAL(KIND=8) :: PECH1
REAL(KIND=8) :: PECH2
REAL(KIND=8) :: ZCORR
REAL(KIND=8) :: ZDENO
REAL(KIND=8) :: ZPOIE1
REAL(KIND=8) :: ZPOIE2
REAL(KIND=8) :: ZPOIV1
REAL(KIND=8) :: ZPOIV2

REAL(KIND=8) PPROD1(KPROD)
REAL(KIND=8) PPROD2(KPROD)
REAL(KIND=8) ZPROD3(JPPROD)
REAL(KIND=8) PPRE_INI_1(KPROD) ! VPP0 fichier 1.
REAL(KIND=8) PPRE_FIN_1(KPROD) ! VPP1 fichier 1.
REAL(KIND=8) PPRE_CUM_1(KPROD) ! PPP fichier 1.
REAL(KIND=8) PPRE_INI_2(KPROD) ! VPP0 fichier 2.
REAL(KIND=8) PPRE_FIN_2(KPROD) ! VPP1 fichier 2.
REAL(KIND=8) PPRE_CUM_2(KPROD) ! PPP fichier 2.
CHARACTER*(*) CDADCOU,CDCONF
!
! Calcul des poids à appliquer lors de sommes ou différences.
!
CALL CALPASD(CDCONF,KLCONF,PECH1,PECH2,ZPOIV1,ZPOIV2,ZDENO,ZPOIE1 &
&   ,ZPOIE2)
IF(CDADCOU(1:1) == 'V'.AND.CDCONF(1:LEN_TRIM(CDCONF)) == 'DIFFE_EXP_REFE') THEN
    !
    ! Article de type variable, configuration="DIFFE_EXP_REFE".
    !
    DO JPROD=1,KLONG
        IF(CDADCOU(4:4) == '0') THEN
            ZCORR=PPRE_INI_1(JPROD)/PPRE_INI_2(JPROD)
        ELSEIF(CDADCOU(4:4) == '1') THEN
            ZCORR=PPRE_FIN_1(JPROD)/PPRE_FIN_2(JPROD)
        ELSE
            PRINT*,'DDHT/ERREUR: caractère 4 non attendu dans ',CDADCOU(1:LEN_TRIM(CDADCOU))
            STOP 'call abort'
        ENDIF
        ZPROD3(JPROD)=(PPROD1(JPROD)*ZPOIV1+PPROD2(JPROD)*ZPOIV2*ZCORR)/ZDENO
    ENDDO
ELSEIF(CDADCOU(1:1) == 'V') THEN
    !
    ! Article de type variable, autres configurations.
    !
    DO JPROD=1,KLONG
        ZPROD3(JPROD)=(PPROD1(JPROD)*ZPOIV1+PPROD2(JPROD)*ZPOIV2)/ZDENO
    ENDDO
ELSE
    !
    ! Article de type extensif dans le temps.
    !
    DO JPROD=1,KLONG
        ZPROD3(JPROD)=PPROD1(JPROD)*ZPOIE1+PPROD2(JPROD)*ZPOIE2
    ENDDO
ENDIF
!
! Ecriture du champ combine sur le fichier de sortie.
! ---------------------------------------------------
!
IF(CDADCOU(1:3) == 'VPP'.OR.CDADCOU(1:3) == 'VEP') THEN
    !
    ! Variables de coordonnees instantanees.
    !
    IF(CDCONF(1:14) == 'SOMME_PONDEREE' &
&     .OR.CDCONF(1:14) == 'DIFFE_PONDEREE') THEN
        CALL LFAECRR(KUL3,CDADCOU,ZPROD3,KLONG)
    ELSEIF(CDCONF(1:14) == 'DIFFE_EC2_EC1 ' &
&     .AND.CDADCOU(4:4) == '1') THEN
        CALL LFAECRR(KUL3,CDADCOU,PPROD2,KLONG)
        CDADCOU(4:4)='0'
        CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
    ELSEIF(CDCONF(1:14) == 'DIFFE_EC2_EC1 ' &
&     .AND.CDADCOU(4:4) == '0') THEN
        !
        ! Rien a faire: ce champ n'a pas sa place
        ! dans le fichier resultant.
        !
    ELSEIF(CDCONF(1:14) == 'DIFFE_EXP_REFE') THEN
        CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
    ELSEIF(CDCONF(1:14) == 'SOMME_CONTIGUE' &
&     .AND.CDADCOU(4:4) == '0') THEN
        CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
    ELSEIF(CDCONF(1:14) == 'SOMME_CONTIGUE' &
&     .AND.CDADCOU(4:4) == '1') THEN
        CALL LFAECRR(KUL3,CDADCOU,PPROD2,KLONG)
    ELSE
        PRINT*,'DDHT/SOMDD/ERREUR: var. non coord.'
        STOP 'call abort'
    ENDIF
ELSEIF(CDADCOU(1:1) == 'V') THEN
    !
    ! Variables non de coordonnees instantanees.
    !
    IF(CDCONF(1:14) == 'DIFFE_EXP_REFE' &
&     .OR.CDCONF(1:14) == 'DIFFE_PONDEREE' &
&     .OR.CDCONF(1:14) == 'SOMME_PONDEREE') THEN
        CALL LFAECRR(KUL3,CDADCOU,ZPROD3,KLONG)
    ELSEIF(CDCONF(1:14) == 'DIFFE_EC2_EC1 ' &
&     .AND.CDADCOU(4:4) == '1') THEN
        CALL LFAECRR(KUL3,CDADCOU,PPROD2,KLONG)
        CDADCOU(4:4)='0'
        CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
    ELSEIF(CDCONF(1:14) == 'DIFFE_EC2_EC1 ' &
&     .AND.CDADCOU(4:4) == '0') THEN
        ! Rien a lfare: ce champ n'a pas sa place
        ! dans le fichier resultant.
    ELSEIF(CDCONF(1:14) == 'SOMME_CONTIGUE' &
&    .AND.CDADCOU(4:4) == '0') THEN
        CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
    ELSEIF(CDCONF(1:14) == 'SOMME_CONTIGUE' &
&    .AND.CDADCOU(4:4) == '1') THEN
        CALL LFAECRR(KUL3,CDADCOU,PPROD2,KLONG)
    ELSE
        PRINT*,'DDHT/SOMDD/ERREUR: var. ccord.'
        STOP 'call abort'
    ENDIF
ELSEIF(CDADCOU(1:1) == 'P') THEN
    !
    ! Masse cumulee.
    !
    IF(CDCONF(1:14) == 'DIFFE_EXP_REFE') THEN
        CALL LFAECRR(KUL3,CDADCOU,PPROD1,KLONG)
    ELSE
        CALL LFAECRR(KUL3,CDADCOU,ZPROD3,KLONG)
    ENDIF
ELSEIF(CDADCOU(1:1) == 'F'.OR.CDADCOU(1:1) == 'T') THEN
    !
    ! Flux ou tendance.
    !
    CALL LFAECRR(KUL3,CDADCOU,ZPROD3,KLONG)
ELSE
    !
    ! Erreur: type de champ non prevu.
    !
    PRINT* &
&       ,'DDHT/SOMDD/ERREUR: champ non prevu lors de somme/difference.'
    PRINT*,CDADCOU
    STOP 'call abort'
ENDIF
END SUBROUTINE SOMD_ALT

SUBROUTINE CALPASD(CGCONF,KLCONF,PECH1,PECH2,PPOIV1,PPOIV2,PDENO, &
&     PPOIE1,PPOIE2)
! --------------------------------------------------------------
! **** *calpasd* Calcul des poids à appliquer lors de sommes ou différences.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Externes:
! Auteur:   96-03, J.M. Piriou.
! Modifications:
! --------------------------------------------------------------
! En entree:
! cgconf(1:klconf): ex: 'DIFFE_PONDEREE'
! pech1, pech2: échéances des fichiers d'entrée.
! En sortie:
! ppoiv1, ppoiv2: poids à appliquer aux variables des fichiers 1 et 2 pour les combiner.
! pdeno: dénominateur de normalisation.
! ppoie1, ppoie2: poids à appliquer aux champs extensifs dans le temps des fichiers 1 et 2 pour les combiner.
! --------------------------------------------------------------
IMPLICIT NONE
INTEGER(KIND=4) :: KLCONF
REAL(KIND=8) :: PDENO
REAL(KIND=8) :: PECH1
REAL(KIND=8) :: PECH2
REAL(KIND=8) :: PPOIE1
REAL(KIND=8) :: PPOIE2
REAL(KIND=8) :: PPOIV1
REAL(KIND=8) :: PPOIV2
CHARACTER*(*) CGCONF
IF(CGCONF(1:KLCONF) == 'DIFFE_PONDEREE') THEN
    !
    ! On effectue la difference ponderee entre les deux fichiers.
    !
    PPOIV1=-PECH1
    PPOIV2=PECH2
    PDENO=PPOIV1+PPOIV2
    PPOIE1=-1.
    PPOIE2= 1.
ELSEIF(CGCONF(1:5) == 'DIFFE') THEN
    !
    ! On effectue la difference entre les deux fichiers.
    !
    PPOIV1=-1.
    PPOIV2= 1.
    PDENO= 1.
    PPOIE1=-1.
    PPOIE2= 1.
ELSEIF(CGCONF(1:5) == 'SOMME') THEN
    PPOIV1=PECH1
    PPOIV2=PECH2
    PDENO=PPOIV1+PPOIV2
    PPOIE1= 1.
    PPOIE2= 1.
ELSE
    PRINT*,'ddht/ERREUR dans calpasd: options de combinee.'
    STOP 'call abort'
ENDIF
END SUBROUTINE CALPASD

SUBROUTINE SOMD_SOL(KUL1,KUL2,KUL3,KNOMVIF,KNOMF,PECH1,PECH2,KDOM)
! --------------------------------------------------------------------------
! **** *somd_sol* Traitement des champs sol.
! --------------------------------------------------------------------------
! Sujet:
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! --------
! Externes: /
! ---------
! Original :
! ----------
! 94-11-16, J.M. Piriou.
!
! Modifications:
! --------------
! 96-03-26, J.M. Piriou: autres options que DIFFE_EC2_EC1.
! --------------------------------------------------------------------------
! En entree:
! kul1     unite logique du fichier d'entree 1.
! kul2     unite logique du fichier d'entree 2.
! kul3     unite logique du fichier de sortie 3.
! knomvif  nombre de variables initiales ou finales.
! knomf    nombre de flux.
! pech1    échéance du fichier 1.
! pech2    échéance du fichier 2.
! En sortie:
! ecriture des champs sol modifies sur le fichier de sortie kul3.
! --------------------------------------------------------------------------
IMPLICIT NONE
#include "ddhpar.h"
#include "ddht_yom_ent.h"
!
INTEGER(KIND=4) :: KUL1
INTEGER(KIND=4) :: KUL2
INTEGER(KIND=4) :: KUL3
INTEGER(KIND=4) :: KNOMF
INTEGER(KIND=4) :: KNOMVIF
REAL(KIND=8) :: PECH1
INTEGER(KIND=4) :: KDOM
REAL(KIND=8) :: PECH2
REAL(KIND=8) :: ZPOIV1
REAL(KIND=8) :: ZDENO
REAL(KIND=8) :: ZPOIE1
REAL(KIND=8) :: ZPOIV2
INTEGER(KIND=4) :: INOMVS
INTEGER(KIND=4) :: JVAR
REAL(KIND=8) :: ZPOIE2
CHARACTER*200 :: CLSOL
INTEGER(KIND=4) :: ILONG
INTEGER(KIND=4) :: JCHAMP
INTEGER(KIND=4) :: IREP
INTEGER(KIND=4) :: JDOM
REAL(KIND=8) :: ZMOY

CHARACTER*200 :: CGCONF
CHARACTER*200 :: CGNFE1
CHARACTER*200 :: CGNFE2
CHARACTER*200 :: CGNFLC
CHARACTER*200 :: CGNFSO
LOGICAL :: LGDEBU
LOGICAL :: LGFILAF
LOGICAL :: LGRENS

REAL(KIND=8) ZSOLS1(JPDOM) ! tableau de donnees au sol.
REAL(KIND=8) ZSOLS2(JPDOM) ! tableau de donnees au sol.
REAL(KIND=8) ZSOLS3(JPDOM) ! tableau de donnees au sol.
!
! On rend fatale toute erreur de lecture du fichier.
!
CALL LFAERF(KUL1,.TRUE.)
IF(CGCONF(1:5) == 'SOMME'.OR.CGCONF(1:5) == 'DIFFE') THEN
    !
    ! Il faut lire le deuxieme champ.
    !
    CALL LFAERF(KUL2,.TRUE.)
    !
    ! Calcul des poids à appliquer lors de sommes ou différences.
    !
    CALL CALPASD(CGCONF,LEN_TRIM(CGCONF),PECH1,PECH2,ZPOIV1,ZPOIV2,ZDENO, &
&       ZPOIE1,ZPOIE2)
    !
    ! Traitement des variables.
    !
    INOMVS=KNOMVIF ! nombre de variables initiales ou finales.
    DO JVAR=0,1
        DO JCHAMP=1,INOMVS
            !
            ! Lecture des deux champs d'entrée.
            !
            WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',JVAR
            CALL LFALECR(KUL1,CLSOL,JPDOM,ZSOLS1,ILONG,IREP)
            CALL LFALECR(KUL2,CLSOL,JPDOM,ZSOLS2,ILONG,IREP)
            !
            ! On combine les deux champs d'entrée.
            !
            DO JDOM=1,KDOM
                ZSOLS3(JDOM)=(ZSOLS1(JDOM)*ZPOIV1+ZSOLS2(JDOM)*ZPOIV2)/ZDENO
            ENDDO
            IF(CGCONF(1:14) == 'DIFFE_EXP_REFE' &
&             .OR.CGCONF(1:14) == 'DIFFE_PONDEREE' &
&             .OR.CGCONF(1:14) == 'SOMME_PONDEREE') THEN
                WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',JVAR
                CALL LFAECRR(KUL3,CLSOL,ZSOLS3,KDOM)
            ELSEIF(CGCONF(1:14) == 'DIFFE_EC2_EC1 '.AND.JVAR == 1) THEN
                WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',1
                CALL LFAECRR(KUL3,CLSOL,ZSOLS2,KDOM)
                WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',0
                CALL LFAECRR(KUL3,CLSOL,ZSOLS1,KDOM)
            ELSEIF(CGCONF(1:14) == 'DIFFE_EC2_EC1 '.AND.JVAR == 0) THEN
                ! Rien a lfare: ce champ n'a pas sa place
                ! dans le fichier resultant.
            ELSEIF(CGCONF(1:14) == 'SOMME_CONTIGUE'.AND.JVAR == 0) THEN
                WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',0
                CALL LFAECRR(KUL3,CLSOL,ZSOLS1,KDOM)
            ELSEIF(CGCONF(1:14) == 'SOMME_CONTIGUE'.AND.JVAR == 1) THEN
                WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',1
                CALL LFAECRR(KUL3,CLSOL,ZSOLS2,KDOM)
            ELSE
                !
                ! Autres cas; ils sont non prevus.
                !
                PRINT*,'ddht/ATTENTION: traitement des champs sol de l''option ', &
&                   CGCONF(1:LEN_TRIM(CGCONF)),' non encore implemente.'
                RETURN
            ENDIF
        ENDDO
    ENDDO
    !
    ! Traitement des flux.
    !
    INOMVS=KNOMF ! nombre de flux.
    DO JCHAMP=1,INOMVS
        !
        ! Lecture des deux champs d'entrée.
        !
        WRITE(CLSOL,FMT='(a,i2.2)') 'G',JCHAMP
        CALL LFALECR(KUL1,CLSOL,JPDOM,ZSOLS1,ILONG,IREP)
        CALL LFALECR(KUL2,CLSOL,JPDOM,ZSOLS2,ILONG,IREP)
        !
        ! On combine les deux champs d'entrée.
        !
        DO JDOM=1,KDOM
            ZSOLS3(JDOM)=ZSOLS1(JDOM)*ZPOIE1+ZSOLS2(JDOM)*ZPOIE2
        ENDDO
        CALL LFAECRR(KUL3,CLSOL,ZSOLS3,KDOM)
    ENDDO
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_HORIZ') THEN
    !
    ! Traitement des variables.
    !
    INOMVS=KNOMVIF ! nombre de variables initiales ou finales.
    DO JVAR=0,1
        DO JCHAMP=1,INOMVS
            WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',JVAR
            CALL LFALECR(KUL1,CLSOL,JPDOM,ZSOLS1,ILONG,IREP)
            !
            ! Operation a effectuer sur le champ sol
            ! et reecriture d'icelui sur
            ! le fichier de sortie.
            !
            ! On va moyenner selon l'horizontale.
            !
            ZMOY=0.
            DO JDOM=1,ILONG
                ZMOY=ZMOY+ZSOLS1(JDOM)/FLOAT(ILONG)
            ENDDO
            CALL LFAECRR(KUL3,CLSOL,ZMOY,1)
        ENDDO
    ENDDO
    !
    ! Traitement des flux.
    !
    INOMVS=KNOMF ! nombre de flux.
    DO JCHAMP=1,INOMVS
        WRITE(CLSOL,FMT='(a,i2.2)') 'G',JCHAMP
        CALL LFALECR(KUL1,CLSOL,JPDOM,ZSOLS1,ILONG,IREP)
        !
        ! Operation a effectuer sur le champ sol
        ! et reecriture d'icelui sur
        ! le fichier de sortie.
        !
        ! On va moyenner selon l'horizontale.
        !
        ZMOY=0.
        DO JDOM=1,ILONG
            ZMOY=ZMOY+ZSOLS1(JDOM)/FLOAT(ILONG)
        ENDDO
        CALL LFAECRR(KUL3,CLSOL,ZMOY,1)
    ENDDO
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_VERTIC') THEN
    !
    ! Traitement des variables.
    !
    INOMVS=KNOMVIF ! nombre de variables initiales ou finales.
    DO JVAR=0,1
        DO JCHAMP=1,INOMVS
            WRITE(CLSOL,FMT='(a,i2.2,a,i1.1)') 'S',JCHAMP,'_',JVAR
            !
            !-------------------------------------------------
            ! Simple recopie d'un article d'un fichier à l'autre.
            !-------------------------------------------------
            !
            CALL LFACOP(KUL1,CLSOL,CLSOL,KUL3)
        ENDDO
    ENDDO
    !
    ! Traitement des flux.
    !
    INOMVS=KNOMF ! nombre de flux.
    DO JCHAMP=1,INOMVS
        WRITE(CLSOL,FMT='(a,i2.2)') 'G',JCHAMP
        !
        !-------------------------------------------------
        ! Simple recopie d'un article d'un fichier à l'autre.
        !-------------------------------------------------
        !
        CALL LFACOP(KUL1,CLSOL,CLSOL,KUL3)
    ENDDO
ELSE
    !
    ! Autres cas; ils sont non prevus.
    !
    PRINT* &
&       ,'ddht/ATTENTION: traitement des champs sol de l''option ', &
&       CGCONF(1:LEN_TRIM(CGCONF)),' non encore implemente.'
    RETURN
ENDIF
END SUBROUTINE SOMD_SOL

SUBROUTINE SOMD_LIBRES(KUL1,KUL2,KUL3,KNOMVIF,KNOMF,PECH1,PECH2,KDOM)
! --------------------------------------------------------------------------
! **** *somd_libres* Traitement des champs libres.
! --------------------------------------------------------------------------
! Sujet:
! ------
! Arguments explicites: /
! ---------------------
! Arguments implicites: /
! ---------------------
! Methode:
! --------
! Externes: /
! ---------
! Original :
! ----------
! 2003-10-29, J.M. Piriou.
!
! Modifications:
! --------------
! --------------------------------------------------------------------------
! En entree:
! kul1     unite logique du fichier d'entree 1.
! kul2     unite logique du fichier d'entree 2.
! kul3     unite logique du fichier de sortie 3.
! knomvif  nombre de variables finales.
! knomf    nombre de flux.
! pech1    échéance du fichier 1.
! pech2    échéance du fichier 2.
! En sortie:
! ecriture des champs libres modifies sur le fichier de sortie kul3.
! --------------------------------------------------------------------------
IMPLICIT NONE
#include "ddhpar.h"
#include "ddht_yom_ent.h"
!
CHARACTER*200 :: CGCONF
CHARACTER*200 :: CGNFE1
CHARACTER*200 :: CGNFE2
CHARACTER*200 :: CGNFLC
CHARACTER*200 :: CGNFSO
LOGICAL :: LGDEBU
LOGICAL :: LGFILAF
LOGICAL :: LGRENS
INTEGER(KIND=4) :: KNOMF
INTEGER(KIND=4) :: KNOMVIF
INTEGER(KIND=4) :: KUL1
INTEGER(KIND=4) :: KUL2
INTEGER(KIND=4) :: KUL3
REAL(KIND=8) :: PECH1
REAL(KIND=8) :: PECH2
INTEGER(KIND=4) :: INOMVS
INTEGER(KIND=4) :: KDOM
REAL(KIND=8) :: ZDENO
REAL(KIND=8) :: ZPOIE1
REAL(KIND=8) :: ZPOIE2
REAL(KIND=8) :: ZPOIV1
REAL(KIND=8) :: ZPOIV2
CHARACTER*200 :: CLLIBRE
INTEGER(KIND=4) :: ILONG
INTEGER(KIND=4) :: IREP
INTEGER(KIND=4) :: JCHAMP
INTEGER(KIND=4) :: JDOM
REAL(KIND=8) :: ZMOY

REAL(KIND=8) ZLIBRES1(JPDOM)
REAL(KIND=8) ZLIBRES2(JPDOM)
REAL(KIND=8) ZLIBRES3(JPDOM)
!
! On rend fatale toute erreur de lecture du fichier.
!
CALL LFAERF(KUL1,.TRUE.)
IF(CGCONF(1:5) == 'SOMME'.OR.CGCONF(1:5) == 'DIFFE') THEN
    !
    ! Il faut lire le deuxieme champ.
    !
    CALL LFAERF(KUL2,.TRUE.)
    !
    ! Calcul des poids à appliquer lors de sommes ou différences.
    !
    CALL CALPASD(CGCONF,LEN_TRIM(CGCONF),PECH1,PECH2,ZPOIV1,ZPOIV2,ZDENO, &
&       ZPOIE1,ZPOIE2)
    !
    ! Traitement des variables.
    !
    INOMVS=KNOMVIF ! nombre de variables initiales ou finales.
    DO JCHAMP=1,INOMVS
        !
        ! Lecture des deux champs d'entrée.
        !
        WRITE(CLLIBRE,FMT='(a,i2.2)') 'SVGFS',JCHAMP
        CALL LFALECR(KUL1,CLLIBRE,JPDOM,ZLIBRES1,ILONG,IREP)
        CALL LFALECR(KUL2,CLLIBRE,JPDOM,ZLIBRES2,ILONG,IREP)
        !
        ! On combine les deux champs d'entrée.
        !
        DO JDOM=1,KDOM
            ZLIBRES3(JDOM)=(ZLIBRES1(JDOM)*ZPOIV1+ZLIBRES2(JDOM)*ZPOIV2)/ZDENO
        ENDDO
        IF(CGCONF(1:14) == 'DIFFE_EXP_REFE' &
&         .OR.CGCONF(1:14) == 'DIFFE_PONDEREE' &
&         .OR.CGCONF(1:14) == 'SOMME_PONDEREE') THEN
            WRITE(CLLIBRE,FMT='(a,i2.2)') 'SVGFS',JCHAMP
            CALL LFAECRR(KUL3,CLLIBRE,ZLIBRES3,KDOM)
        ELSEIF(CGCONF(1:14) == 'DIFFE_EC2_EC1 ') THEN
            WRITE(CLLIBRE,FMT='(a,i2.2)') 'SVGFS',JCHAMP
            CALL LFAECRR(KUL3,CLLIBRE,ZLIBRES2,KDOM)
        ELSEIF(CGCONF(1:14) == 'SOMME_CONTIGUE') THEN
            WRITE(CLLIBRE,FMT='(a,i2.2)') 'SVGFS',JCHAMP
            CALL LFAECRR(KUL3,CLLIBRE,ZLIBRES2,KDOM)
        ELSE
            !
            ! Autres cas; ils sont non prevus.
            !
            PRINT*,'ddht/ATTENTION: traitement des champs libres de l''option ', &
&                   CGCONF(1:LEN_TRIM(CGCONF)),' non encore implemente.'
            RETURN
        ENDIF
    ENDDO
    !
    ! Traitement des flux.
    !
    INOMVS=KNOMF ! nombre de flux.
    DO JCHAMP=1,INOMVS
        !
        ! Lecture des deux champs d'entrée.
        !
        WRITE(CLLIBRE,FMT='(a,i2.2)') 'SFGFS',JCHAMP
        CALL LFALECR(KUL1,CLLIBRE,JPDOM,ZLIBRES1,ILONG,IREP)
        CALL LFALECR(KUL2,CLLIBRE,JPDOM,ZLIBRES2,ILONG,IREP)
        !
        ! On combine les deux champs d'entrée.
        !
        DO JDOM=1,KDOM
            ZLIBRES3(JDOM)=ZLIBRES1(JDOM)*ZPOIE1+ZLIBRES2(JDOM)*ZPOIE2
        ENDDO
        CALL LFAECRR(KUL3,CLLIBRE,ZLIBRES3,KDOM)
    ENDDO
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_HORIZ') THEN
    !
    ! Traitement des variables.
    !
    INOMVS=KNOMVIF ! nombre de variables initiales ou finales.
    DO JCHAMP=1,INOMVS
        WRITE(CLLIBRE,FMT='(a,i2.2)') 'SVGFS',JCHAMP
        CALL LFALECR(KUL1,CLLIBRE,JPDOM,ZLIBRES1,ILONG,IREP)
        !
        ! Operation a effectuer sur le champ libre
        ! et reecriture d'icelui sur
        ! le fichier de sortie.
        !
        ! On va moyenner selon l'horizontale.
        !
        ZMOY=0.
        DO JDOM=1,ILONG
            ZMOY=ZMOY+ZLIBRES1(JDOM)/FLOAT(ILONG)
        ENDDO
        CALL LFAECRR(KUL3,CLLIBRE,ZMOY,1)
    ENDDO
    !
    ! Traitement des flux.
    !
    INOMVS=KNOMF ! nombre de flux.
    DO JCHAMP=1,INOMVS
        WRITE(CLLIBRE,FMT='(a,i2.2)') 'SVGFS',JCHAMP
        CALL LFALECR(KUL1,CLLIBRE,JPDOM,ZLIBRES1,ILONG,IREP)
        !
        ! Operation a effectuer sur le champ libre
        ! et reecriture d'icelui sur
        ! le fichier de sortie.
        !
        ! On va moyenner selon l'horizontale.
        !
        ZMOY=0.
        DO JDOM=1,ILONG
            ZMOY=ZMOY+ZLIBRES1(JDOM)/FLOAT(ILONG)
        ENDDO
        CALL LFAECRR(KUL3,CLLIBRE,ZMOY,1)
    ENDDO
ELSEIF(CGCONF(1:LEN_TRIM(CGCONF)) == 'MOY_VERTIC') THEN
    !
    ! Traitement des variables.
    !
    INOMVS=KNOMVIF ! nombre de variables initiales ou finales.
    DO JCHAMP=1,INOMVS
        WRITE(CLLIBRE,FMT='(a,i2.2)') 'SVGFS',JCHAMP
        !
        !-------------------------------------------------
        ! Simple recopie d'un article d'un fichier à l'autre.
        !-------------------------------------------------
        !
        CALL LFACOP(KUL1,CLLIBRE,CLLIBRE,KUL3)
    ENDDO
    !
    ! Traitement des flux.
    !
    INOMVS=KNOMF ! nombre de flux.
    DO JCHAMP=1,INOMVS
        WRITE(CLLIBRE,FMT='(a,i2.2)') 'SFGFS',JCHAMP
        !
        !-------------------------------------------------
        ! Simple recopie d'un article d'un fichier à l'autre.
        !-------------------------------------------------
        !
        CALL LFACOP(KUL1,CLLIBRE,CLLIBRE,KUL3)
    ENDDO
ELSE
    !
    ! Autres cas; ils sont non prevus.
    !
    PRINT* &
&       ,'ddht/ATTENTION: traitement des champs libres de l''option ', &
&       CGCONF(1:LEN_TRIM(CGCONF)),' non encore implemente.'
    RETURN
ENDIF
END SUBROUTINE SOMD_LIBRES
