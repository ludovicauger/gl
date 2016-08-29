!OPTIONS NODOUBLE
PROGRAM DDHR
! --------------------------------------------------------------------------
! **** *DDHR* Renseignements sur le type de fichier de DDH.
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
IMPLICIT NONE
CHARACTER*200 :: CLARG
CHARACTER*200 :: CLART
CHARACTER*200 :: CLECH
CHARACTER*200 :: CLFDOC
CHARACTER*200 :: CLFDTA
CHARACTER*200 :: CLNFE
CHARACTER*200 :: CLPRI
CHARACTER*200 :: CLPRINT
CHARACTER*200 :: CLSAUT
CHARACTER*200 :: CLTYPE
CHARACTER*200 :: CLZE
CHARACTER*200 :: CLZUE
INTEGER(KIND=4) :: IARG
INTEGER(KIND=4) :: IARGC
INTEGER(KIND=4) :: IDATE
INTEGER(KIND=4) :: IDATE_LOC
INTEGER(KIND=4) :: IDATEBJ
INTEGER(KIND=4) :: IDATECOU
INTEGER(KIND=4) :: IDELTA
INTEGER(KIND=4) :: IDOM
INTEGER(KIND=4) :: IECART
INTEGER(KIND=4) :: IERR
INTEGER(KIND=4) :: IFICDDH
INTEGER(KIND=4) :: ILARG
INTEGER(KIND=4) :: ILECH
INTEGER(KIND=4) :: ILEV
INTEGER(KIND=4) :: ILNAMX
INTEGER(KIND=4) :: ILONG
INTEGER(KIND=4) :: ILPRI
INTEGER(KIND=4) :: ILSAUT
INTEGER(KIND=4) :: ILZE
INTEGER(KIND=4) :: IQUANT
INTEGER(KIND=4) :: IULDOC
INTEGER(KIND=4) :: IULDTA
INTEGER(KIND=4) :: IULENT
INTEGER(KIND=4) :: JARG
INTEGER(KIND=4) :: JDOM
INTEGER(KIND=4) :: JFICDDH
INTEGER(KIND=4) :: JLEV
LOGICAL :: LLB
LOGICAL :: LLBA
LOGICAL :: LLBE
LOGICAL :: LLBJ
LOGICAL :: LLBM
LOGICAL :: LLBQ
LOGICAL :: LLBS
LOGICAL :: LLD
LOGICAL :: LLDC
LOGICAL :: LLDDD
LOGICAL :: LLE
LOGICAL :: LLECH2
LOGICAL :: LLEH
LOGICAL :: LLEJ
LOGICAL :: LLEP
LOGICAL :: LLES
LOGICAL :: LLG
LOGICAL :: LLI
LOGICAL :: LLLFA
LOGICAL :: LLN
LOGICAL :: LLNNN
LOGICAL :: LLTOUT
LOGICAL :: LLTYPE
LOGICAL :: LLVAR
REAL(KIND=8) :: Z180,ZM180
REAL(KIND=8) :: ZANR
REAL(KIND=8) :: ZCONRD
REAL(KIND=8) :: ZDATECOU
REAL(KIND=8) :: ZECART
REAL(KIND=8) :: ZECH
REAL(KIND=8) :: ZECHDV
REAL(KIND=8) :: ZECHDVO
REAL(KIND=8) :: ZECHHEURES
REAL(KIND=8) :: ZECHO
REAL(KIND=8) :: ZLAT
REAL(KIND=8) :: ZLAT1
REAL(KIND=8) :: ZLAT2
REAL(KIND=8) :: ZLAT3
REAL(KIND=8) :: ZLAT4
REAL(KIND=8) :: ZLON
REAL(KIND=8) :: ZLON1
REAL(KIND=8) :: ZLON2
REAL(KIND=8) :: ZLON3
REAL(KIND=8) :: ZLON4
REAL(KIND=8) :: ZMODYX
REAL(KIND=8) :: ZMOISR
REAL(KIND=8) :: ZPRESL
REAL(KIND=8) :: ZPRESSION

CHARACTER*200 :: CGCONF
CHARACTER*200 :: CGNFE1
CHARACTER*200 :: CGNFE2
CHARACTER*200 :: CGNFLC
CHARACTER*200 :: CGNFSO
LOGICAL :: LGDEBU
LOGICAL :: LGFILAF
LOGICAL :: LGRENS

#include "ddhpar.h"
#include "ddht_yom_ent.h"
CHARACTER*200 CLNAMX
CHARACTER*200 CLFICDDH(JPARG) ! nom des fichiers de DDH d'entrée.
INTEGER(KIND=4) IDATEF(11)
INTEGER(KIND=4) IDOCFI(17)
REAL(KIND=8) ZDOCD(11)
REAL(KIND=8) ZVPP0(JPPROD)
REAL(KIND=8) ZPRES(JPLEV)
IARG=IARGC() ! nombre d'arguments.
IF(IARG == 0) THEN
    ! L'utilisateur n'a tape aucun argument.
    WRITE(*,FMT='(a)') ' '
    WRITE(*,FMT='(a)') 'Renseignements sur un(plusieurs) fichier(s) de DDH-LFA.'
    WRITE(*,FMT='(a)') ' '
    WRITE(*,FMT='(a)') 'Utilisation: ddhr [-i] [-b] [-bq] [-bm] [-bj] &
         &[-be] [-ech2] [-e] [-es] [-ej] [-eh] [-ep] [-var] [-d] [-dc] [-ddd] &
         &[-n] [-nnn] [-g] F1 [F2 ... Fn]'
    WRITE(*,FMT='(a)') ' '
    WRITE(*,FMT='(a)') 'avec'
    WRITE(*,FMT='(a)') '    F1 [F2 ... Fn] nom du(des) fichier(s) de DDH.'
    WRITE(*,FMT='(a)') '    -i sortie de l''indice de l''expérience du fichier (4 caractères).'
    WRITE(*,FMT='(a)') '    -b sortie de la base du fichier au format AAAA-MM-QQ-HH:MM.'
    WRITE(*,FMT='(a)') '    -bs sortie de la base du fichier au format AAAAMMQQ.'
    WRITE(*,FMT='(a)') '    -bq sortie de la base du fichier, donnée par son quantième de l''année.'
    WRITE(*,FMT='(a)') '    -bm sortie de la base du fichier, donnée par son mois réel: MM+(QQ-1)/31.'
    WRITE(*,FMT='(a)') '    -ba sortie de la base du fichier, donnée par son année réelle:'
    WRITE(*,FMT='(a)') '        AAAA + (MM-1)/12. + (QQ-1)/365.2425 + HH/8765.82 + MM/525949.2.'
    WRITE(*,FMT='(a)') '    -be sortie de la base et de l''échéance du fichier.'
    WRITE(*,FMT='(a)') '    -bjAAAAMMQQ sortie de la base en jours depuis une date donnée.'
    WRITE(*,FMT='(a)') '        La date est alors à fournir au format AAAAMMQQ ci-dessus.'
    WRITE(*,FMT='(a)') '    -ech2 si on veut que la base utilisée ci-dessus soit celle "moyenne" de la prévision,'
    WRITE(*,FMT='(a)') '          i.e. base+(échéance du fichier)/2.'
    WRITE(*,FMT='(a)') '    -e sortie de l''échéance du fichier en jours en mode texte.'
    WRITE(*,FMT='(a)') '    -es sortie de l''échéance du fichier en secondes.'
    WRITE(*,FMT='(a)') '    -ep sortie de l''échéance du fichier en pas de temps.'
    WRITE(*,FMT='(a)') '    -eh sortie de l''échéance du fichier en heures,'
    WRITE(*,FMT='(a)') '        arrondie à l''entier le plus proche.'
    WRITE(*,FMT='(a)') '    -ej sortie de l''échéance du fichier en jours.'
    WRITE(*,FMT='(a)') '    -var si on veut que les échéances ci-dessus soient celles des variables (ECHEANCEDV).'
    WRITE(*,FMT='(a)') '         Par défaut l''écheance utilisée est celle de la prévision (ECHEANCE).'
    WRITE(*,FMT='(a)') '    -d   domaines: sortie de leur nombre.'
    WRITE(*,FMT='(a)') '    -dc  domaines: renseignements en clair sur chacun.'
    WRITE(*,FMT='(a)') '    -ddd domaines: tracé de ces domaines sur fichier type "dd".'
    WRITE(*,FMT='(a)') '    -n sortie du nombre de niveaux du fichier.'
    WRITE(*,FMT='(a)') '    -nnn sortie de la courbe p=f(niveaux) en moyenne sur tous les domaines.'
    WRITE(*,FMT='(a)') '    -g grille (i.e. domaines + niveaux) du fichier.'
    WRITE(*,FMT='(a)') '    -type: fournit lfa sur output standard si le fichier est lfa, NON_lfa sinon.'
    STOP
ENDIF
!
! Initialisation par défaut.
!
LLI=.FALSE.
LLB=.FALSE.
LLBS=.FALSE.
LLBQ=.FALSE.
LLBM=.FALSE.
LLBA=.FALSE.
LLBJ=.FALSE.
LLBE=.FALSE.
LLECH2=.FALSE.
LLE=.FALSE.
LLES=.FALSE.
LLEJ=.FALSE.
LLEP=.FALSE.
LLEH=.FALSE.
LLD=.FALSE.
LLDC=.FALSE.
LLDDD=.FALSE.
LLN=.FALSE.
LLNNN=.FALSE.
LLG=.FALSE.
LLTYPE=.FALSE.
LLTOUT=.TRUE.
CLNFE='DZ.lfa'
LLVAR=.FALSE.
IFICDDH=0 ! nombre de fichiers de DDH à traiter.
!
! Obtention des parametres d'entree par ligne de commande.
!
IERR=0
DO JARG=1,IARG
    CLARG=' '
    CALL GETARGP(JARG,CLARG)
    ILARG=LEN_TRIM(CLARG)
    IF(CLARG(1:ILARG) == '-i') THEN
        LLI=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-b') THEN
        LLB=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-bs') THEN
        LLBS=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-bq') THEN
        LLBQ=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-bm') THEN
        LLBM=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-ba') THEN
        LLBA=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:3) == '-bj') THEN
        LLBJ=.TRUE.
        READ(CLARG,FMT='(3x,i8)') IDATEBJ
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-be') THEN
        LLBE=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-ech2') THEN
        LLECH2=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-e') THEN
        LLE=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-es') THEN
        LLES=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-ej') THEN
        LLEJ=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-ep') THEN
        LLEP=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-eh') THEN
        LLEH=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-d') THEN
        LLD=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-dc') THEN
        LLDC=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-ddd') THEN
        LLDDD=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-n') THEN
        LLN=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-nnn') THEN
        LLNNN=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-g') THEN
        LLG=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-type') THEN
        LLTYPE=.TRUE.
        LLTOUT=.FALSE.
    ELSEIF(CLARG(1:ILARG) == '-var') THEN
        LLVAR=.TRUE.
    ELSE
        !
        !-------------------------------------------------
        ! L'argument est un nom de fichier de DDH.
        !-------------------------------------------------
        !
        IFICDDH=IFICDDH+1
        IF(IFICDDH > JPARG) THEN
            !
            ! On va déborder physiquement le tableau clficddh.
            !
            PRINT*,'DDHR/ERREUR: trop de fichiers d''entrée.'
            PRINT*,'Recompiler avec une valeur plus grande de jparg!...'
            PRINT*,JPARG
            STOP 'call abort'
        ENDIF
        CLFICDDH(IFICDDH)=CLARG(1:ILARG)
    ENDIF
ENDDO
!
!-------------------------------------------------
! Constantes.
!-------------------------------------------------
!
Z180=180.
ZM180=-180.
!
! -------------------------------------------------
! Boucle sur les ificddh fichiers de DDH à traiter.
! -------------------------------------------------
!
DO JFICDDH=1,IFICDDH
    CLNFE=CLFICDDH(JFICDDH)
    IF(LLTOUT) THEN
        PRINT*,'------------------------------------------------------'
        PRINT*,'Fichier ',CLNFE(1:INDEX(CLNFE,' ')-1)
    ENDIF
    !
    ! --------------------------------------------------------------------------
    ! **   Ouverture.
    !
    IULENT=14
    IF(LLTYPE) THEN
        !
        ! Teste si le fichier est bien lfa.
        !
        CALL LFATEST(IULENT,CLNFE,LLLFA)
        IF(LLLFA) THEN
            WRITE(*,FMT='(a)') 'lfa'
        ELSE
            WRITE(*,FMT='(a)') 'NON_lfa'
        ENDIF
        STOP
    ENDIF
    CALL LFAOUV(IULENT,CLNFE,'R')
    !
    ! --------------------------------------------------------------------------
    ! **   Lecture des articles de documentation.
    !
    ! Lecture du premier article: indice en 4 lettres de l'experience.
    !
    CALL LFALECC(IULENT,'INDICE EXPERIENCE',1,CLNAMX,ILONG,IERR)
    !
    ! DATE.
    !
    CALL LFALECI(IULENT,'DATE',11,IDATEF,ILONG,IERR)
    !
    ! DOCFICHIER.
    !
    CALL LFALECI(IULENT,'DOCFICHIER',17,IDOCFI,ILONG,IERR)
    IDOM=IDOCFI(15) ! nombre de domaines.
    ILEV=IDOCFI(6) ! nombre de niveaux.
    !
    !-------------------------------------------------
    ! ECHEANCE.
    !-------------------------------------------------
    !
    CALL LFALECR(IULENT,'ECHEANCE',1,ZECH,ILONG,IERR)
    !
    !-------------------------------------------------
    ! ECHEANCEDV.
    !-------------------------------------------------
    !
    CALL LFACAS(IULENT,'ECHEANCEDV',CLTYPE,ILONG,IERR)
    IF(IERR == 0) THEN
        !
        ! Cet article existe bien dans le fichier.
        ! On le lit.
        !
        CALL LFALECR(IULENT,'ECHEANCEDV',1,ZECHDV,ILONG,IERR)
    ELSE
        !
        ! Cet article n'existe pas dans le fichier.
        ! On assimile cette échéance à l'article ECHEANCE.
        !
        ZECHDV=ZECH
    ENDIF
    !
    !-------------------------------------------------
    ! Si l'utilisateur souhaite que l'échéance du fichier
    ! soit celle des variables, on force la 1ère
    ! à la valeur de la seconde.
    !-------------------------------------------------
    !
    IF(LLVAR) THEN
        ZECH=ZECHDV
    ENDIF
    IF(LLECH2) THEN
        !
        !-------------------------------------------------
        ! L'utilisateur souhaite utiliser comme base
        ! la date "moyenne" du run, soit base+ech/2.
        !-------------------------------------------------
        !
        IDATE_LOC=10000*IDATEF(1)+100*IDATEF(2)+IDATEF(3)
        IDELTA=INT(0.5*ZECH/86400.)
        CALL DAPLUSJ(IDATE_LOC,IDELTA,IDATE)
        IDATEF(3)=MOD(IDATE,100) ; IDATE=IDATE/100
;        IDATEF(2)=MOD(IDATE,100) ; IDATE=IDATE/100
;        IDATEF(1)=IDATE
    ENDIF
    IF(ZECH >= 259200.) THEN
        ! Cas de runs de plus de 3 jours >> commentaire en jours
        ZECHO=ZECH/86400.
        CLZUE=' J'
    ELSE
        ! Cas de runs de moins de 3 jours >> commentaire en heures
        ZECHO=ZECH/3600.
        CLZUE=' H'
    ENDIF
    !
    ! Affichage de l'echeance avec deux chiffres apres la virgule.
    ! Si l'echeance est voisine d'un entier a mieux que 10**-5 pres,
    ! on l'affiche au format entier.
    !
    CALL REECAR(ZECHO,2,2,CLZE,ILZE)
    CLECH=CLZE(1:ILZE)//CLZUE
    ILECH=LEN_TRIM(CLECH)
    IF(ZECHDV >= 259200.) THEN
        ! Cas de runs de plus de 3 jours >> commentaire en jours
        ZECHDVO=ZECHDV/86400.
        CLZUE=' J'
    ELSE
        ! Cas de runs de moins de 3 jours >> commentaire en heures
        ZECHDVO=ZECHDV/3600.
        CLZUE=' H'
    ENDIF
    !
    ! Affichage de l'echeance avec deux chiffres apres la virgule.
    ! Si l'echeance est voisine d'un entier a mieux que 10**-5 pres,
    ! on l'affiche au format entier.
    !
    CALL REECAR(ZECHDVO,2,2,CLZE,ILZE)
    !
    ! Impression de la valeur de ces articles documentaires.
    !
    IF(LLI) THEN
        !
        ! Impression de l'indice expérience.
        !
        ILNAMX=LEN_TRIM(CLNAMX)
        WRITE(*,'(a)') CLNAMX(1:ILNAMX)
    ENDIF
    IF(LLB) THEN
        !
        ! Impression de la base.
        !
        WRITE(*,'(i4.4,4(a,i2.2),a,f5.1,a)') IDATEF(1),'-',IDATEF(2),'-',IDATEF(3),'-',IDATEF(4),':',IDATEF(5)
    ENDIF
    IF(LLBS) THEN
        !
        ! Impression de la base.
        !
        WRITE(*,'(i4.4,2(i2.2))') IDATEF(1),IDATEF(2),IDATEF(3)
    ENDIF
    IF(LLBQ) THEN
        !
        ! Impression de la base, donnée par son quantième de l'année.
        !
        IDATE=10000*IDATEF(1)+100*IDATEF(2)+IDATEF(3)
        CALL QUANT(IDATE,IQUANT)
        WRITE(*,'(i3.3)') IQUANT
    ENDIF
    IF(LLBM) THEN
        !
        ! Impression de la base, donnée par son mois réel: MM+(QQ-1)/31.
        !
        ZMOISR=REAL(IDATEF(2))+REAL(IDATEF(3)-1)/31.
        IF(ZMOISR >= 10.) THEN
            WRITE(*,'(f7.4)') ZMOISR
        ELSE
            WRITE(*,'(f6.4)') ZMOISR
        ENDIF
    ENDIF
    IF(LLBA) THEN
        !
        ! Impression de la base, donnée par son année réelle: AAAA+(MM-1)/12.+(QQ-1)/365.2425+...
        !
        ZANR=REAL(IDATEF(1))+REAL(IDATEF(2)-1)/12.+REAL(IDATEF(3)-1)/365.2425 &
        & +REAL(IDATEF(4))/8765.82+REAL(IDATEF(5))/525949.2
        WRITE(*,'(f11.6)') ZANR
    ENDIF
    IF(LLBJ) THEN
        !
        ! Impression de la base en jours depuis une date donnée.
        !
        IDATECOU=IDATEF(1)*10000+IDATEF(2)*100+IDATEF(3)
        ZDATECOU=REAL(IDATEF(4))/24.+REAL(IDATEF(5))/1440.
        CALL ECARTDJ(IDATEBJ,IDATECOU,IECART)
        IF(ZDATECOU == 0.) THEN
            !
            !-------------------------------------------------
            ! L'heure est nulle.
            ! Ecriture du nombre de jours sous forme d'un entier.
            !-------------------------------------------------
            !
            WRITE(*,'(i5.5)') IECART
        ELSE
            !
            !-------------------------------------------------
            ! L'heure est non nulle.
            ! Ecriture du nombre de jours sous forme d'un réel.
            !-------------------------------------------------
            !
            ZECART=IECART+ZDATECOU
            IF(ZECART >= 0.) THEN
                WRITE(*,'(es13.7)') ZECART
            ELSE
                WRITE(*,'(es14.7)') ZECART
            ENDIF
        ENDIF
    ENDIF
    IF(LLBE) THEN
        !
        ! Impression de la base-échéance.
        !
        WRITE(*,'(a,i4.4,4(a,i2.2),2a)') 'BASE ',IDATEF(1),'-',IDATEF(2) &
&         ,'-',IDATEF(3),' ',IDATEF(4),':',IDATEF(5),' ECH ',CLECH(1:ILECH)
    ENDIF
    IF(LLE) THEN
        !
        ! Impression de l'échéance.
        !
        WRITE(*,'(a)') CLECH(1:ILECH)
    ENDIF
    IF(LLES) THEN
        !
        ! Impression de l'échéance en secondes.
        !
        WRITE(CLECH,FMT='(f11.2)') ZECH
        CALL FILLZERO(CLECH,CLPRINT)
        WRITE(*,'(a)') CLPRINT(1:LEN_TRIM(CLPRINT))
    ENDIF
    IF(LLEJ) THEN
        !
        ! Impression de l'échéance en jours.
        !
        WRITE(CLECH,FMT=*) ZECH/86400.
        CALL FILLZERO(CLECH,CLPRINT)
        WRITE(*,'(a)') CLPRINT(1:LEN_TRIM(CLPRINT))
    ENDIF
    IF(LLEP) THEN
        !
        ! Impression de l'échéance en pas de temps.
        !
        WRITE(*,FMT='(i4.4)') IDOCFI(5)
    ENDIF
    IF(LLEH) THEN
        !
        ! Impression de l'échéance en heures.
        !
        ZECHHEURES=ZECH/3600.
        WRITE(CLECH,FMT='(f10.4)') ZECHHEURES
        CALL FILLZERO(CLECH,CLPRINT)
        WRITE(*,'(a)') CLPRINT(1:LEN_TRIM(CLPRINT))
    ENDIF
    IF(LLD) THEN
        !
        ! Impression du nombre de domaines.
        !
        CALL INTCAR(IDOCFI(15),CLPRI,ILPRI)
        WRITE(*,'(a)') CLPRI(1:ILPRI)
    ENDIF
    IF(LLDC.OR.LLDDD) THEN
        !
        ! Impression de renseignements sur chacun des domaines.
        !
        ZCONRD=45./ATAN(1.)
        IF(IDOCFI(1) == 1) THEN
            PRINT*,'DOMAINES LIMITES'
        ELSEIF(IDOCFI(1) == 5) THEN
            PRINT*,'DOMAINE GLOBAL'
            STOP
        ELSEIF(IDOCFI(1) == 6) THEN
            PRINT*,'BANDES ZONALES'
        ELSE
            PRINT*,'ddhr ERREUR: type de domaine inconnu!...'
            STOP
        ENDIF
        IF(LLDDD) THEN
            CLFDOC=CLNFE(1:INDEX(CLNFE,' ')-1)//'.tmp.dom.doc'
            CLFDTA=CLNFE(1:INDEX(CLNFE,' ')-1)//'.tmp.dom.dta'
            IULDOC=22
            IULDTA=23
            OPEN(IULDOC,FILE=CLFDOC,FORM='formatted')
            OPEN(IULDTA,FILE=CLFDTA,FORM='formatted')
            CLSAUT='999.999 999.999' ! saut de plume.
            ILSAUT=LEN_TRIM(CLSAUT)
            WRITE(IULDOC,FMT='(9a)') '#FORMAT=LLT'
            WRITE(IULDOC,'(a,i4.4,4(a,i2.2),3a)') '#DATE=',IDATEF(1),'-' &
&             ,IDATEF(2),'-',IDATEF(3),' ',IDATEF(4),':',IDATEF(5) &
&             ,' ECH ',CLECH(1:ILECH),'.'
            WRITE(IULDOC,FMT='(9a)') '#TITRE=Domaines DDH de ',CLNFE(1:INDEX(CLNFE,' ')-1)
            WRITE(IULDOC,FMT='(9a)') '#ORIGINE=',CLNFE(1:INDEX(CLNFE,' ')-1)
            WRITE(IULDOC,FMT='(9a)') '#LEGENDE_X=longitude (deg)'
            WRITE(IULDOC,FMT='(9a)') '#LEGENDE_Y=latitude (deg)'
        ENDIF
        DO JDOM=1,IDOM
            PRINT*,'Domaine ',JDOM,':'
            !
            ! On lit la documentation du domaine jdom.
            !
            WRITE(CLART,FMT='(a,i3.3)') 'DOCD',JDOM
            CALL LFALECR(IULENT,CLART(1:7),11,ZDOCD,ILONG,IERR)
            !
            ! Pour chaque type de domaine, on affiche
            ! ses caractéristiques.
            !
            IF(NINT(ZDOCD(11)) == 1.OR.NINT(ZDOCD(11)) == 4) THEN
                !
                ! Type point.
                !
                ZLON=ZCONRD*ZDOCD(3)
                ZLAT=ZCONRD*ASIN(ZDOCD(4))
                ZLON=ZMODYX(ZLON,ZM180,Z180)
                PRINT*,'    type point, longitude=',ZLON,', latitude=',ZLAT
                IF(LLDDD) THEN
                    WRITE(IULDTA,FMT='(a)') CLSAUT(1:ILSAUT)
                    WRITE(IULDTA,*) ZLON,ZLAT
                    WRITE(IULDTA,*) ZLON,ZLAT
                ENDIF
            ELSEIF(NINT(ZDOCD(11)) == 2) THEN
                !
                ! Type quadrilatère.
                !
                ZLON1=ZCONRD*ZDOCD(3)
                ZLON2=ZCONRD*ZDOCD(5)
                ZLON3=ZCONRD*ZDOCD(7)
                ZLON4=ZCONRD*ZDOCD(9)
                !
                ZLAT1=ZCONRD*ASIN(ZDOCD(4))
                ZLAT2=ZCONRD*ASIN(ZDOCD(6))
                ZLAT3=ZCONRD*ASIN(ZDOCD(8))
                ZLAT4=ZCONRD*ASIN(ZDOCD(10))
                !
                ZLON1=ZMODYX(ZLON1,ZM180,Z180)
                ZLON2=ZMODYX(ZLON2,ZM180,Z180)
                ZLON3=ZMODYX(ZLON3,ZM180,Z180)
                ZLON4=ZMODYX(ZLON4,ZM180,Z180)
                !
                PRINT*,'    type quadrilatère'
                PRINT*,'    coin1: longitude=',ZLON1,', latitude=',ZLAT1
                PRINT*,'    coin2: longitude=',ZLON2,', latitude=',ZLAT2
                PRINT*,'    coin3: longitude=',ZLON3,', latitude=',ZLAT3
                PRINT*,'    coin4: longitude=',ZLON4,', latitude=',ZLAT4
                IF(LLDDD) THEN
                    WRITE(IULDTA,FMT='(a)') CLSAUT(1:ILSAUT)
                    WRITE(IULDTA,*) ZLON1,ZLAT1
                    WRITE(IULDTA,*) ZLON2,ZLAT2
                    WRITE(IULDTA,*) ZLON3,ZLAT3
                    WRITE(IULDTA,*) ZLON4,ZLAT4
                    WRITE(IULDTA,*) ZLON1,ZLAT1
                ENDIF
            ELSEIF(NINT(ZDOCD(11)) == 3) THEN
                !
                ! Type rectangle.
                !
                ZLON1=ZCONRD*ZDOCD(3)
                                ZLAT1=ZCONRD*ASIN(MIN(1._8,MAX(-1._8,ZDOCD(4))))
                                ZLON2=ZCONRD*ZDOCD(5)
                                ZLAT2=ZCONRD*ASIN(MIN(1._8,MAX(-1._8,ZDOCD(8))))
                !
                ZLON1=ZMODYX(ZLON1,ZM180,Z180)
                ZLON2=ZMODYX(ZLON2,ZM180,Z180)
                IF(ZLON2 < ZLON1) ZLON2=ZLON2+360.
                !
                PRINT*,'    type rectangle'
                PRINT*,'    coin1: longitude=',ZLON1,', latitude=',ZLAT1
                PRINT*,'    coin2: longitude=',ZLON2,', latitude=',ZLAT2
                IF(LLDDD) THEN
                    WRITE(IULDTA,FMT='(a)') CLSAUT(1:ILSAUT)
                    WRITE(IULDTA,*) ZLON1,ZLAT1
                    WRITE(IULDTA,*) ZLON2,ZLAT1
                    WRITE(IULDTA,*) ZLON2,ZLAT2
                    WRITE(IULDTA,*) ZLON1,ZLAT2
                    WRITE(IULDTA,*) ZLON1,ZLAT1
                ENDIF
            ELSEIF(NINT(ZDOCD(11)) == 5) THEN
                !
                ! Type globe.
                !
                PRINT*,'    type globe entier'
            ELSEIF(NINT(ZDOCD(11)) == 6) THEN
                !
                ! Type bande zonale.
                !
                ZLAT=ZCONRD*ASIN(ZDOCD(4))
                ZLAT1=ZCONRD*ASIN(1.-(FLOAT(JDOM-1))*2./FLOAT(IDOCFI(15)))
                ZLAT2=ZCONRD*ASIN(1.-(FLOAT(JDOM))*2./FLOAT(IDOCFI(15)))
                PRINT*,'    type bande zonale, de latitude nord ',ZLAT1,', moyenne ',ZLAT,', sud ',ZLAT2
                IF(LLDDD) THEN
                    WRITE(IULDTA,FMT='(a)') CLSAUT(1:ILSAUT)
                    WRITE(IULDTA,*) ZM180,ZLAT1
                    WRITE(IULDTA,*)  Z180,ZLAT1
                    WRITE(IULDTA,*)  Z180,ZLAT2
                    WRITE(IULDTA,*) ZM180,ZLAT2
                    WRITE(IULDTA,*) ZM180,ZLAT1
                ENDIF
            ELSE
                PRINT*,'ddhr ERREUR: le type de domaine ',NINT(ZDOCD(11)),' n''est pas traité actuellement!...'
                STOP
            ENDIF
        ENDDO
        IF(LLDDD) THEN
            CLOSE(IULDOC)
            CLOSE(IULDTA)
            PRINT*,'Tracé des domaines porté sur les fichiers'
            PRINT*,CLFDOC(1:INDEX(CLFDOC,' ')-1)
            PRINT*,CLFDTA(1:INDEX(CLFDTA,' ')-1)
        ENDIF
    ENDIF
    IF(LLN) THEN
        !
        ! Impression du nombre de niveaux.
        !
        CALL INTCAR(ILEV,CLPRI,ILPRI)
        WRITE(*,'(a)') CLPRI(1:ILPRI)
    ENDIF
    IF(LLNNN) THEN
        !
        ! Sortie de la courbe p=f(niveaux).
        !
        CALL LFALECR(IULENT,'VPP0',JPPROD,ZVPP0,ILONG,IERR)
        CLFDOC=CLNFE(1:INDEX(CLNFE,' ')-1)//'.tmp.niv.doc'
        CLFDTA=CLNFE(1:INDEX(CLNFE,' ')-1)//'.tmp.niv.dta'
        IULDOC=22
        IULDTA=23
        OPEN(IULDOC,FILE=CLFDOC,FORM='formatted')
        OPEN(IULDTA,FILE=CLFDTA,FORM='formatted')
        WRITE(IULDOC,FMT='(9a)') '#FORMAT=XV'
        WRITE(IULDOC,'(a,i4.4,4(a,i2.2),3a)') '#DATE=',IDATEF(1),'-' &
&         ,IDATEF(2),'-',IDATEF(3),' ',IDATEF(4),':',IDATEF(5) &
&         ,' ECH ',CLECH(1:ILECH),'.'
        WRITE(IULDOC,FMT='(9a)') '#TITRE=Coordonnée pression de ',CLNFE(1:INDEX(CLNFE,' ')-1)
        WRITE(IULDOC,FMT='(9a)') '#ORIGINE=',CLNFE(1:INDEX(CLNFE,' ')-1)
        WRITE(IULDOC,FMT='(9a)') '#UNITE=hPa'
        WRITE(IULDOC,FMT='(9a)') '#LEGENDE_X=niveaux'
        WRITE(IULDOC,FMT='(9a)') '#LEGENDE_Y=pression (hPa)'
        DO JLEV=1,ILEV
            ZPRES(JLEV)=0.
        ENDDO
        DO JDOM=1,IDOM
            ZPRESL=0.
            DO JLEV=1,ILEV
                !
                ! On intègre le champ VPP0
                ! moyen sur tous les domaines sur la verticale
                ! en le multipliant par g/100 pour avoir
                ! des hPa.
                !
                ZPRESL=ZPRESL+ZVPP0(JLEV)*9.80665/100.
                ZPRES(JLEV)=ZPRES(JLEV)+ZPRESL/IDOM
            ENDDO
        ENDDO
        DO JLEV=1,ILEV
            IF(JLEV == 1) THEN
                ZPRESSION=0.5*ZPRES(JLEV)
            ELSE
                ZPRESSION=0.5*(ZPRES(JLEV)+ZPRES(JLEV-1))
            ENDIF
            WRITE(IULDTA,FMT='(i3,f8.2)') JLEV,ZPRESSION
        ENDDO
        CLOSE(IULDOC)
        CLOSE(IULDTA)
        PRINT*,'Tracé des niveaux moyens porté sur les fichiers'
        PRINT*,CLFDOC(1:INDEX(CLFDOC,' ')-1)
        PRINT*,CLFDTA(1:INDEX(CLFDTA,' ')-1)
    ENDIF
    IF(LLG) THEN
        !
        ! Impression de la grille.
        !
        WRITE(*,*) IDOCFI(15),' dom., ',ILEV,' niv.'
    ENDIF
    IF(LLTYPE) THEN
        !
        ! Teste si le fichier est bien lfa.
        !
        WRITE(*,*) IDOCFI(15),' dom., ',ILEV,' niv.'
    ENDIF
    IF(LLTOUT) CALL PRIDOCF(IDOCFI,IDATEF,CLNAMX,ZECH,ZECHDV,6)
    !
    ! --------------------------------------------------------------------------
    ! **   Fermeture des fichiers d'entree.
    !
    CALL LFAFER(IULENT)
ENDDO
END PROGRAM DDHR
