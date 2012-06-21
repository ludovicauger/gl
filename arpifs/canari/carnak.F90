SUBROUTINE CARNAK( POBS , KTYP , KPRE )
!****-------------------------------------------------------------------
!**** CARNAK : Controle de qualite des observations par coherence spatiale
!**** called by CAPPOK
!     modif  :  LG 03/00 QC for snow 
!-----------------------------------------------------------------------
!  Arguments d'entree   :
!  ------------------
!    POBS : tableau contenant l'observation
!    KTYP : type de l'observation traitee
!    KPRE : nombre maximum de predicteurs a traiter (=KWAG*2 si SATEM)

!  Arguments de sortie  :
!  -------------------
!    les flags relatifs au controle de qualite dans le tableau d'obs.

!  Sous-programmes aval : CANEVA
!  --------------------
!  COMMON utilises      : PARDIMO pour YOMVNMB, QADORE
!  ---------------        QAPABL pour QACOST
!                         YOMANCS pour RMDI
!                         YOMCMHDR pour NCM...(header=loco)
!                         YOMCMBDY pour NCM...(body=wagon)
!                         QAKEKI pour les NFL...
!                         QAPREX pour NKxx, JPCHEK, NPREK, NBPREK
!                         QADORE pour MINM, NMXGSL, NMXGQ, QDISTR, QDISTV
!                         QAVARA pour NVXINV
!                         QAVARI pour FSIGDZ
!  Algorithme :
!  ----------
!   On trie les predicteurs selon le modele statistique qui leur est associe
!   On procede a la selection geographique, puis apres en regroupant ZUV on
!   procede a la selection statistique par verticale et a l'analyse par niveau
!   On utilise le fait qu'il y a autant de U que de V et aux memes niveaux.
!   Pour les epaisseurs on fait l'analyse du geopotentiel haut et bas.
!   Si toutes les variables regroupees pour une analyse ont ete declarees
!   mauvaises (ICFINA<=2) precedemment, on autorise l'utilisation des OBS.
!   declarees mauvaises (ICFINA>=2 voir CASPIA) afin de pouvoir les "racheter".
!   Le "flag de checking" est positionne selon la valeur du rapport :
!               ABS( increment analyse - residu observe )
!     ZRAPPW = ------------------------------------------
!                          ecart-type d'erreur
! si ZRAPPW =< coef1                            IFLAGW = 5  parametre correct
! si           coef1 < ZRAPPW < coef2           IFLAGW = 3  parametre douteux
! si                            coef2 =< ZRAPPW IFLAGW = 2  parametre incorrect
! si ZVARAN > 0.9 * ZVAGUE ou pas de controle   IFLAGW = 0
!-----------------------------------------------------------------------
! interdistance minimale entre deux niveaux selectionnes d'un meme message
! correlation minimale pour la selection d'un predicteur
! coefficients intervenant dans l'evaluation de la qualite de la valeur observee
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE QALORI   , ONLY : QCAOBS
USE QAPAVU   , ONLY : JPNVX    ,JPPXZ    ,JPPXT    ,JPPXU    ,&
           &JPPXV    ,JPPXDZ   ,JPPXHU   ,JPPXST   ,JPPXSN  ,&
           &JPPXT2   ,JPPXH2   ,JPPXU1   ,JPPXV1   ,JPPXQ
USE YOMANCS  , ONLY : RMDI
USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,&
            &NCMONM   ,NCMNLV   ,NCMLAT   ,NCMLON
USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMPRL   ,NCMOMF   ,&
            &NCMOER   ,NCMRER   ,NCMFGE   ,NCMFGC2  ,NCMRBPIO ,&
            &NCMRBOE
USE QAKEKI   , ONLY : NCQFPI   ,NCQKCO   ,NCQKPC   ,NCQKPI   ,NCQKIN
USE QAPREX   , ONLY : JPCHEK   ,NJPP     ,NPREK    ,NBPREK   ,&
            &NKZV     ,NKTT     ,NKHU     ,NKDZ     ,NKST     ,NKSN,&
            &NKT2     ,NKH2     ,NKV1     ,NKQQ
USE QADORE   , ONLY : MINM     ,NMXGSL   ,NMXGQ    ,QDISTR   ,QDISTV
USE QACOST   , ONLY : QPOVZ
USE QAMCOK   , ONLY : RCOEFK
USE QAVARA   , ONLY : NVXINV


IMPLICIT NONE

!     LOCAL REAL PARAMETERS
REAL_B :: PPECNIV
REAL_B :: PPRMIN

PARAMETER ( PPECNIV = 1000._JPRB, PPRMIN = 0.1_JPRB)

INTEGER_M ::   KTYP, KPRE
REAL_B ::      POBS(*)

!  INWAG1 : nombre de wagons pour un modele statistique donne
!  IJW    : numero du wagon retenu comme Neme pour un modele statistique donne
!  IADW   : adresse de ce wagon
!  INWAG2 : nombre de wagons pour un analyse donnee
!  IINMS  : numero des modeles statistiques des predictands pour une analyse
!  INBMS  : nombre de ces modeles statistiques
!  INPBYP : nombre de predicteurs a retenir pour un type de predictand
!  LLOK   = .TRUE. si il y a des variables associees a ce modele statistique

INTEGER_M ::   INWAG1(JPNVX), IJW(KPRE,JPNVX), IADW(KPRE,JPNVX)
INTEGER_M ::   INWAG2(JPCHEK), IINMS(JPNVX), INBMS, INPBYP(JPNVX)
LOGICAL   LLOK(JPCHEK)

!  IPOS   : position du jeme wagon pour l'analyse (type de modele stats, niveau)
!  IFLAGW : "flag" du controle de qualite
!  ZNIV   : pressions des predictands
!  ZSIGG  : ecarts-types d'erreur du guess
!  ZRESA : residus analyses par CANEVA
!  ZSIGA  : ecarts-types d'erreur d'analyse associes
!  ZSTRET : parametres pour tenir compte de l'etirement

INTEGER_M ::   IPOS(KPRE), IFLAGW(KPRE), INPR(KPRE)
REAL_B ::      ZNIV(KPRE), ZSIGG(KPRE*2), ZRESA(KPRE*2), ZSIGA(KPRE*2)
REAL_B ::      ZSTRET(2)
INTEGER_B :: IONM, IVAL

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, I2, IBP, ICMBFL, ICMBLN, ICMBRIL, ICMHLN,&
             &IFINA, IFLAG, IFLG, IGPTSK, II, IJWFLG, ILEN, &
             &INBNIV, INDICE, INLV, IPABON, IPPXX, IQUOI, &
             &ITASK, ITYP, IVNM, IW, IWAG, IWU, IWV, IX, &
             &Ixx, JJ, JJK, JW

!     LOCAL REAL SCALARS
REAL_B :: PKZ1, ZKZ, ZLAT, ZLON, ZRAPPW, ZVAGUE, ZVARAN, ZVAROB, Zxxx


#include "fcobs.h"
#include "qastat.h"
#include "qavari.h"
#include "qabitu.h"

!--------------------------------------------------------------------
!  - 0 -  Initialisations
!         ---------------

ICMHLN    = INTREA(POBS(NCMHLN))
ICMBLN    = INTREA(POBS(NCMBLN))
ICMBFL    = INTREA(POBS(NCMBFL))
ICMBRIL   = INTREA(POBS(NCMBRIL))
IONM      = POBS(NCMONM)
INLV      = INTREA(POBS(NCMNLV))
IVAL      = 1000000
INDICE    = MOD( IONM , IVAL )
ZSTRET(1) = QCAOBS(1,INDICE)
ZSTRET(2) = QCAOBS(2,INDICE)
ZLAT      = POBS(NCMLAT)
ZLON      = POBS(NCMLON)

INWAG1    = 0
IGPTSK    = 0
ILEN      = 1

!--------------------------------------------------------------------
!  - 1 -  Preparation du controle
!         -----------------------

!  selection des parametres pouvant etre controles
DO JW = 1, INLV
  IWAG = ICMHLN + ICMBLN * (JW-1)
  IVNM = INTREA(POBS(IWAG+NCMVNM))
  IX   = NVXINV(IVNM)
  IF ( POBS(IWAG+NCMFGE) == RMDI .OR. IX == 0 ) THEN
!    pas de controle  : IFLAG en NFLGK1 mis a 0.
    IFLAGW(JW) = 0
  ELSE
    INWAG1(IX)          = INWAG1(IX) + 1
    IJW(INWAG1(IX),IX)  = JW
    IADW(INWAG1(IX),IX) = IWAG
  ENDIF
ENDDO

IF (INWAG1(JPPXU) /= INWAG1(JPPXV)) CALL ABOR1('Pb Nb U <> Nb V')
INWAG2(NKZV) = INWAG1(JPPXZ) + INWAG1(JPPXU) + INWAG1(JPPXV)
INWAG2(NKTT) = INWAG1(JPPXT)
INWAG2(NKHU) = INWAG1(JPPXHU)
INWAG2(NKDZ) = INWAG1(JPPXDZ)
INWAG2(NKST) = INWAG1(JPPXST)
INWAG2(NKSN) = INWAG1(JPPXSN)
INWAG2(NKQQ) = INWAG1(JPPXQ)
INWAG2(NKT2) = INWAG1(JPPXT2)
INWAG2(NKH2) = INWAG1(JPPXH2)
INWAG2(NKV1) = INWAG1(JPPXU1) + INWAG1(JPPXV1)
LLOK(NKZV)   = INWAG2(NKZV)  >  0
LLOK(NKTT)   = INWAG2(NKTT)  >  0
LLOK(NKHU)   = INWAG2(NKHU)  >  0
LLOK(NKDZ)   = INWAG2(NKDZ)  >  0
LLOK(NKST)   = INWAG2(NKST)  >  0
LLOK(NKSN)   = INWAG2(NKSN)  >  0
LLOK(NKQQ)   = INWAG2(NKQQ)  >  0
LLOK(NKT2)   = INWAG2(NKT2)  >  0
LLOK(NKH2)   = INWAG2(NKH2)  >  0
LLOK(NKV1)   = INWAG2(NKV1)  >  0

!-----------------------------------------------------------------------
!  - 2 -  Selection geographique
!         ----------------------

IF ( LLOK(NKZV) .OR. LLOK(NKTT) .OR. LLOK(NKHU) .OR.&
    &LLOK(NKDZ) .OR. LLOK(NKST) .OR. LLOK(NKSN) .OR.&
    &LLOK(NKT2) .OR. LLOK(NKH2) .OR. LLOK(NKV1) .OR. LLOK(NKQQ) ) THEN
  IQUOI = 0
  CALL TSKVAL (ITASK,IGPTSK)
  CALL CANEVA (IQUOI,KTYP,IGPTSK,QDISTR(1,KTYP),&
   &QDISTV(1,KTYP),Zxxx,NMXGSL(1,KTYP),NMXGQ(1,KTYP),&
   &Zxxx,ZSTRET,ZLAT,ZLON,Zxxx,1,1,&
   &Ixx,1,Ixx,1,Ixx,Zxxx,Zxxx,Zxxx,INPR)
ENDIF

!-----------------------------------------------------------------------
! - 3 -  Boucle sur les classes de parametres
!        ------------------------------------

DO JJK = 1 , JPCHEK
  IF ( .NOT. LLOK(JJK) ) CYCLE
  IPABON = 0

!  - 3.1 -  determination des modeles statistiques associes aux predictands

  INBMS = 0
  IPPXX = NJPP(JJK)

  IF ( INWAG1(IPPXX) > 0 ) THEN
    INBMS         = INBMS + 1
    IINMS(INBMS)  = IPPXX
!lg        
!   IF ( JJK == NKSN ) IINMS(INBMS) = JPPXHU
    INPBYP(INBMS) = MINM(IPPXX,KTYP)
  ENDIF

  IF ( JJK == NKZV ) THEN
    IF ( INWAG1(JPPXU) > 0 ) THEN
      INBMS         = INBMS + 1
      IINMS(INBMS)  = JPPXU
      INPBYP(INBMS) = MINM(JPPXU,KTYP)
      INBMS         = INBMS + 1
      IINMS(INBMS)  = JPPXV
      INPBYP(INBMS) = MINM(JPPXV,KTYP)
    ENDIF
  ENDIF
  IF ( JJK.EQ.NKV1 ) THEN
    IF ( INWAG1(JPPXV1) > 0 ) THEN
      INBMS = INBMS+1
      IINMS(INBMS) = JPPXV1
      INPBYP(INBMS) = MINM(JPPXV1,KTYP)
    ENDIF
  ENDIF

!  - 3.2 -  determination des niveaux (on a toujours U et V au meme niveau)

  INBNIV = INWAG1(IPPXX)

  DO JW = 1 , INBNIV
    IW = IJW(JW,IPPXX)
    IPOS(IW) = 1 + INBMS * (JW-1)
    ZNIV(JW) = POBS(IADW(JW,IPPXX)+ICMBFL+ICMBRIL+NCMRBPIO)
    ZSIGG(IPOS(IW)) = POBS(IADW(JW,IPPXX)+NCMFGE)
    IFLG  = INTREA(POBS(IADW(JW,IPPXX)+NCMFLG))
    IFINA = KBITLU(IFLG,NCQFPI,ILEN)
    IF ( IFINA == 1 ) IPABON = IPABON + 1
  ENDDO

  IF ( JJK == NKZV ) THEN

    IF ( INBMS == 3 ) THEN
      DO JJ = 1,INWAG1(JPPXZ)
        ZSIGG(2+INBMS*(JJ-1)) = _ZERO_
        ZSIGG(3+INBMS*(JJ-1)) = _ZERO_
      ENDDO
    ENDIF

    DO JW = 1 , INWAG1(JPPXU)
      IWU = IJW(JW,JPPXU)
      IWV = IJW(JW,JPPXV)

      DO JJ = 1 , INWAG1(JPPXZ)
        IF ( POBS(IADW(JW,JPPXU)+ICMBFL+ICMBRIL+NCMRBPIO)== ZNIV(JJ) ) THEN
          IPOS(IWU) = 2 + INBMS * (JJ-1)
          IPOS(IWV) = 3 + INBMS * (JJ-1)
          GOTO 304
        ENDIF
      ENDDO

      INBNIV = INBNIV + 1
!  on remplit par la fin pour le cas ou INBMS vaut 2 !!!
      IPOS(IWU) = INBMS * INBNIV - 1
      IPOS(IWV) = INBMS * INBNIV
      ZNIV(INBNIV)=POBS(IADW(JW,JPPXU)+ICMBFL+ICMBRIL+NCMRBPIO)
      IF ( INBMS == 3 ) ZSIGG(INBMS*INBNIV - 2) = _ZERO_
      304 ZSIGG(IPOS(IWU)) = POBS(IADW(JW,JPPXU)+NCMFGE)
      ZSIGG(IPOS(IWV)) = POBS(IADW(JW,JPPXV)+NCMFGE)
      IFLG  = INTREA(POBS(IADW(JW,JPPXU)+NCMFLG))
      IFINA = KBITLU(IFLG,NCQFPI,ILEN)
      IF ( IFINA == 1 ) IPABON = IPABON + 2
    ENDDO

  ENDIF

  IF (JJK == NKDZ) THEN
    IINMS(1) = JPPXZ

    LOOP_WAG: DO JW = 1 , INWAG1(JPPXDZ)
      IW = IJW(JW,JPPXDZ)

      DO JJ = 1 , INBNIV
        IF ( POBS(IADW(JW,JPPXDZ)+NCMPRL)  ==  ZNIV(JJ) ) THEN
          IPOS(INWAG1(JPPXDZ)+IW) = JJ
          CYCLE LOOP_WAG
        ENDIF
      ENDDO

      INBNIV = INBNIV + 1
      IPOS(INWAG1(JPPXDZ)+IW) = INBNIV
      ZNIV(INBNIV) =POBS(IADW(JW,JPPXDZ)+NCMPRL)
      ZSIGG(INBNIV)=POBS(IADW(JW,JPPXDZ)+ICMBFL+ICMBRIL+NCMRBOE)
    ENDDO LOOP_WAG

  ENDIF

  IF ( JJK == NKV1) THEN
     IF (INWAG1(JPPXU1) /= INWAG1(JPPXV1))&
     &CALL ABOR1('nwag(u)<>nwag(v)')
       DO JW=1,INBNIV
          IWV = IJW(JW,JPPXV1)
          IPOS(IWV) = 2 + INBMS * (JW - 1)
          ZSIGG(IPOS(IWV)) = POBS(IADW(JW,JPPXV1)+NCMFGE)
          IFLG = INTREA(POBS(IADW(JW,JPPXV1) + NCMFLG ))
          IFINA = KBITLU(IFLG,NCQFPI,ILEN)
          IF (IFINA == 1 ) IPABON = IPABON + 1
       ENDDO
  ENDIF

!  - 3.3 -  ityp est incremente de 10 si on veut utiliser les obs. douteuses

  IF ( IPABON == INWAG2(JJK) )  THEN
    ITYP = KTYP + 10
  ELSE
    ITYP = KTYP
  ENDIF

!  - 3.4 -  selection statisque par verticale et analyse par niveau

  IQUOI = -2

  CALL CANEVA (IQUOI,ITYP,IGPTSK,Zxxx,&
   &QDISTV(1,KTYP),PPECNIV,Ixx,Ixx,&
   &PPRMIN,ZSTRET,ZLAT,ZLON,ZNIV(1),1,INBNIV,&
   &IINMS(1),INBMS,NPREK(1,JJK),NBPREK(JJK),&
   &INPBYP(1),ZSIGG(1),ZRESA(1),ZSIGA(1),INPR)

!  - 3.5 -  calcul des residus et ecart-types analyses pour chaque wagon

  308 DO JW = 1 , INWAG1(IPPXX)
    IW     = IJW(JW,IPPXX)
    I      = IADW(JW,IPPXX)
    ZVAROB = POBS(I+NCMOER)**2 + POBS(I+NCMRER)**2
    II     = IPOS(IW)
    ZRAPPW = RMDI

    IF ( JJK == NKDZ ) THEN
      I2    = IPOS(INWAG1(JPPXDZ)+IW)
      ZKZ   = ( QPOVZ(II,IGPTSK) + QPOVZ(I2,IGPTSK) ) * _HALF_
      ZVARAN=FSIGDZ(ZSIGA(II),ZSIGA(I2),ZNIV(II),ZNIV(I2),ZKZ)**2
      ZRAPPW= ABS( ZRESA(II)-ZRESA(I2)-POBS(I+NCMOMF) )/ SQRT(ZVAROB+ZVARAN)
      ZVAGUE= FSIGDZ(&
       &POBS(I+NCMFGE), POBS(I+ICMBFL+ICMBRIL+NCMRBOE),&
       &ZNIV(II), ZNIV(I2), ZKZ ) **2
    ELSE
      ZVARAN = ZSIGA(II)**2
      ZRAPPW = ABS(ZRESA(II)-POBS(I+NCMOMF))/SQRT(ZVAROB+ZVARAN)
      ZVAGUE = POBS(I+NCMFGE)**2
    ENDIF

    POBS(I+NCMFGC2) = ZRAPPW

    IF ( ZVARAN > 0.9_JPRB*ZVAGUE ) THEN
      IFLAGW(IW) = 0
    ELSEIF ( ZRAPPW <= 0.7_JPRB*RCOEFK(KTYP,JJK) ) THEN
      IFLAGW(IW) = 5
    ELSEIF ( ZRAPPW <= RCOEFK(KTYP,JJK) ) THEN
      IFLAGW(IW) = 3
    ELSE
      IFLAGW(IW) = 2
    ENDIF
  ENDDO

  IF ( JJK == NKZV .AND. IPPXX == JPPXZ ) THEN
    IPPXX = JPPXU
    GOTO 308
  ELSEIF ( JJK == NKZV .AND. IPPXX == JPPXU ) THEN
    IPPXX = JPPXV
    GOTO 308
  ELSEIF ( JJK == NKZV .AND. IPPXX == JPPXV ) THEN
! if we reject one wind component the other is probably incorrect too
    DO JW=1,INWAG1(JPPXU)
       IWU = IJW(JW,JPPXU)
       IWV = IJW(JW,JPPXV)
       IF (IFLAGW(IWU) <= 3.OR.IFLAGW(IWV) <= 3) THEN
          IFLAGW(IWU) = MIN(IFLAGW(IWU),IFLAGW(IWV))
          IFLAGW(IWV) = MIN(IFLAGW(IWU),IFLAGW(IWV))
       ENDIF
    ENDDO
  ELSEIF (JJK == NKV1.AND.IPPXX == JPPXU1) THEN
    IPPXX = JPPXV1
    GOTO 308
  ELSEIF (JJK == NKV1.AND.IPPXX == JPPXV1) THEN
! if we reject one wind component the other is probably incorrect too
    DO JW=1,INWAG1(JPPXU1)
       IWU = IJW(JW,JPPXU1)
       IWV = IJW(JW,JPPXV1)
       IF (IFLAGW(IWU) <= 3.OR.IFLAGW(IWV) <= 3) THEN
           IFLAGW(IWU) = MIN(IFLAGW(IWU),IFLAGW(IWV))
           IFLAGW(IWV) = MIN(IFLAGW(IWU),IFLAGW(IWV))
       ENDIF
    ENDDO
  ENDIF
ENDDO

!-----------------------------------------------------------------------
! - 4 -  Saisie du code controle de coherence spatiale
!        ---------------------------------------------

DO JW = 1 , INLV
  IJWFLG = ICMHLN + ICMBLN * (JW-1) + NCMFLG
  IFLG   = INTREA(POBS(IJWFLG))
  IFLAG  = 0
  IFLG   = KBIT1OU0(IFLG,IFLAG,NCQKCO)
  IFLG   = KBIT1OU0(IFLG,IFLAG,NCQKPC)
  IFLG   = KBIT1OU0(IFLG,IFLAG,NCQKPI)
  IFLG   = KBIT1OU0(IFLG,IFLAG,NCQKIN)

  IF ( IFLAGW(JW) == 0 ) THEN
    IBP = NCQKIN
  ELSEIF ( IFLAGW(JW) == 5 ) THEN
    IBP = NCQKCO
  ELSEIF ( IFLAGW(JW) == 3 ) THEN
    IBP = NCQKPC
  ELSEIF ( IFLAGW(JW) == 2 ) THEN
    IBP = NCQKPI
  ELSE
    CYCLE
  ENDIF

  IFLAG = 1
  IFLG  = KBIT1OU0(IFLG,IFLAG,IBP)

  POBS(IJWFLG) = REAINT(IFLG)
ENDDO

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE CARNAK
