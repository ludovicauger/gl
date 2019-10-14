SUBROUTINE CARNAK(YDODB)
!****-------------------------------------------------------------------
!****   CARNAK : Controle de qualite des observations par coherence spatiale
!****   ------   (called by CAVODK)
!****
!****   auteur : P. Caille   F.Taillefer CMAFOC --> ODB
!****-------------------------------------------------------------------

!  Arguments d'entree :
!  ------------------
!  Algorithme :
!  ----------
!   Chargement en memoire de toutes les observations (depuis ODB - 12/2000).
!   Boucle sur les obs puis les parametres associes de mon processeur.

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
! Modifications : 
!   D.Puech     03/2019  Cleaning 
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB   , JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIMO  , ONLY : JPNOTP, JPXVAR
USE YOMCT0   , ONLY : LELAM
USE YOMANCS  , ONLY : RMDI
USE QALORI   , ONLY : LMESCAN, RCALPH, RC2M1, RC2P1, ZUS2C
USE QAPAVU   , ONLY : JPNVX    
USE QAKEKI   , ONLY : NFLFINAL ,NFLDEPAR 
USE QAPREX   , ONLY : JPCHEK   ,NPREK    ,NBPREK, NJPP   
USE QADORE   , ONLY : MINM     ,NMXGSL   ,NMXGQ    ,QDISTR   ,QDISTV
USE QACOST   , ONLY : TYPE_QACOST
USE QAMCOK   , ONLY : RCOEFK
USE QAVARA   , ONLY : NVXINV, NCLPAR
USE YOMMP0   , ONLY : MYPROC
USE VARNO_MODULE, ONLY : VARNO, NVNUMAX

USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

!-----------------------------------------------------------------------

IMPLICIT NONE

CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(IFS_DBASE_VIEW)      :: ROBHDR, ROBODY
TYPE(LL)              :: WHERE_CONDS

REAL(KIND=JPRB) :: PPECNIV
REAL(KIND=JPRB) :: PPRMIN

PARAMETER ( PPECNIV = 1000._JPRB, PPRMIN = 0.1_JPRB)

! petit rappel sur le contenu des tableaux locaux d'observations

!  INWAG1 : nombre de wagons pour un modele statistique donne
!  INWAG2 : nombre de wagons pour un analyse donnee
!  IINMS  : numero des modeles statistiques des predictands pour une analyse
!  INBMS  : nombre de ces modeles statistiques
!  INPBYP : nombre de predicteurs a retenir pour un type de predictand

INTEGER(KIND=JPIM) :: INWAG1(JPNVX), IAV, JBODY, ISQ
INTEGER(KIND=JPIM) :: INWAG2(JPCHEK), IINMS(JPNVX), INBMS, INPBYP(JPNVX)
LOGICAL :: LLOKT

!  IPOS   : position du jeme wagon pour l'analyse (type de modele stats, niveau)
!  IFLAGW : "flag" du controle de qualite
!  ZNIV   : pressions des predictands
!  ZSIGG  : ecarts-types d'erreur du guess
!  ZRESA  : residus analyses par CANEVA
!  ZSIGA  : ecarts-types d'erreur d'analyse associes
!  ZSTRET : parametres pour tenir compte de l'etirement

INTEGER(KIND=JPIM) :: IPOS(JPXVAR), IFLAGW(JPXVAR), INPR(JPXVAR), IPRE
REAL(KIND=JPRB) :: ZNIV(JPXVAR), ZSIGG(JPXVAR*2), ZRESA(JPXVAR*2), ZSIGA(JPXVAR*2)
REAL(KIND=JPRB) :: ZSTRET(2), ZRMU, ZMUDEN, ZGM

INTEGER(KIND=JPIM) :: IBP, IFINA, IFLG, IGPTSK, II, &
 & INBNIV, IPABON, IPPXX, IQUOI, ISZ, ITYP, IVNM, IW1, IX, IY, &
 & IXX(JPNOTP), JJK, JW, JOBS, IRET, IRETB
REAL(KIND=JPRB), ALLOCATABLE :: ZW(:,:,:)

TYPE(TYPE_QACOST),ALLOCATABLE :: YLCOST(:)

REAL(KIND=JPRB) :: ZLAT(1), ZLON(1), ZRAPPW, ZVAGUE, ZVARAN, ZVAROB, ZXXX(JPNOTP)
REAL(KIND=JPRB) :: ZDUM
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZMORO(1), ZMLSM(1)

!-----------------------------------------------------------------------

#include "caneva.intfb.h"
#include "caratk.intfb.h"

#include "qastat.func.h"
#include "qavari.func.h"
#include "qabitu.func.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARNAK',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
ZMORO(:)=0._JPRB
ZMLSM(:)=0._JPRB
CALL CARATK
!--------------------------------------------------------------------
!  - 1 -  Chargement global des observations
!         ----------------------------------

CALL WHERE_CONDS%APPEND('replicate_PE', -1._JPRD) ! global
IRET = YDODB%SELECT('canada_robhdr',  ROBHDR,  PARAMS_LL=WHERE_CONDS)
IRETB = YDODB%SELECT('canada_robody',  ROBODY,  PARAMS_LL=WHERE_CONDS)
CALL ROBHDR%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_REPORT_INDICES()
ALLOCATE(ZW(2,IRET,NVNUMAX)) ! seqno/varno unique pour surface
ZW(:,:,:) = RMDI

!--------------------------------------------------------------------
!  - 2 -  Boucle sur les observations de mon processeur
!         ---------------------------------------------

ISZ=1
ALLOCATE(YLCOST(ISZ))

DO JOBS = 1, IRET ! 19707 

  IF (INT(ROBHDR%INDEX%PROCID(JOBS)) /= MYPROC) CYCLE ! données du proc
  IF (LELAM .AND. ROBHDR%HDR%TRLAT(JOBS) == RMDI) CYCLE
  ISQ = INT(ROBHDR%HDR%SEQNO(JOBS))
  ZGM = 3.5_JPRB
  IF ( .NOT. LELAM ) THEN
    ZRMU   = SIN(ROBHDR%HDR%TRLAT(JOBS))
    ZMUDEN = RC2P1 + ZRMU * RC2M1
    ZGM    = ZMUDEN * ZUS2C
  ENDIF
  ZSTRET(2) = EXP( RCALPH * (1.0_JPRB/ZGM - ZGM) )
  ZSTRET(1) = ZSTRET(2)**2
  ZLAT(1)   = ROBHDR%HDR%LAT(JOBS)
  ZLON(1)   = ROBHDR%HDR%LON(JOBS)
  IF (LMESCAN) THEN
    ZMORO(1) = ROBHDR%MODSURF%OROGRAPHY(JOBS)
    ZMLSM(1) = ROBHDR%MODSURF%LSM(JOBS)
  ENDIF

  IGPTSK = 1
  INWAG1 = 0
  INWAG2 = 0

!--------------------------------------------------------------------
!  - 3 -  Preparation du controle
!         -----------------------

!  selection des parametres pouvant etre controles
  LLOKT = .FALSE.
  DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
    JW = JBODY - ROBODY%REPORT_START_ROW(JOBS) + 1
    IVNM = ROBODY%BODY%VARNO(JBODY)
    IX = NVXINV(IVNM)
    IF ( ROBODY%ERRSTAT%FG_ERROR(JBODY) == RMDI .OR. IX == 0 ) THEN
      IFLAGW(JW) = 0    ! pas de controle  : IFLAG en NFLGK1 mis a 0.
    ELSE
      LLOKT = .TRUE.
      IY = NCLPAR(IVNM) ! classe de paramètre
      INWAG1(IX)          = INWAG1(IX) + 1 ! varno
      INWAG2(IY)          = INWAG2(IY) + 1 ! classe  JPPXSN=%depth,%rr,%fall
    ENDIF
  ENDDO
  IPRE = ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)

!-----------------------------------------------------------------------
!  - 4 -  Selection geographique
!         ----------------------

  IF (LLOKT) THEN
    IQUOI = 0
    ZDUM=0.
    ITYP = INT(ROBHDR%HDR%OBSTYPE(JOBS))
    CALL CANEVA(ROBHDR,ROBODY,IQUOI,ITYP,IGPTSK,QDISTR(1,ITYP), &
     & QDISTV(1,ITYP),ZDUM,NMXGSL(1,ITYP), &
     & NMXGQ(1,ITYP),ZDUM,ZSTRET,ZLAT,ZLON,ZMORO,ZMLSM,ZXXX, &
     & ISZ,1,IXX,1,IXX,1,IXX,ZXXX,ZXXX,ZXXX,INPR(1:IPRE),YLCOST)
  ENDIF

!-----------------------------------------------------------------------
!  - 5 -  Boucle sur les classes de parametres
!         ------------------------------------

  IW1 = 0 
  DO JJK = 1 , JPCHEK
    IF ( INWAG2(JJK) <= 0 ) CYCLE
    IPABON = 0

!  - 5.2 -  determination des niveaux (on a toujours U et V au meme niveau)

    INBMS = 0
    INBNIV = 0
    DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
      IVNM = ROBODY%BODY%VARNO(JBODY)
      JW = JBODY - ROBODY%REPORT_START_ROW(JOBS) + 1
      IF (NCLPAR(IVNM) == JJK) THEN
        IF (IW1 == 0) THEN
          INPR(:)=0 ; ZRESA(:)=0. ; ZSIGA(:)=0. ; ZSIGG(:)=0.
        ENDIF
        IW1 = IW1 + 1
        IPOS(JW) = 1 + INBMS !  * (jw-1)  jw // jjk
!        IF (JJK == NKDZ) THEN
!          ZNIV(JW) =  ROBODY(JBODY,MDBPRL)
!          ZSIGG(IPOS(IW1)) = ROBODY(JBODY,MDBRBOE)
!        ELSE
        ZNIV(IW1) =  ROBODY%BODY%MF_LOG_P(JBODY) ! que 1 ? 
        ZSIGG(IPOS(JW)) = ROBODY%ERRSTAT%FG_ERROR(JBODY) ! que 1 ?
        INBMS = INBMS + 1
        IINMS(INBMS) = NVXINV(IVNM)
        INPBYP(INBMS) = MINM(NVXINV(IVNM),INT(ROBHDR%HDR%OBSTYPE(JOBS)))
        INBNIV = INBNIV + 1
        IFLG  = ROBODY%BODY%DATUM_ANFLAG(JBODY)
        IFINA = KBITLU(IFLG,NFLFINAL+3,1)
        IF ( IFINA == 1 ) IPABON = IPABON + 1
      ENDIF
    ENDDO

!  - 5.3 -  ityp est incremente de 10 si on veut utiliser les obs. douteuses

    ITYP = INT(ROBHDR%HDR%OBSTYPE(JOBS))
    IF ( IPABON == INWAG2(JJK) )  ITYP = ITYP + 10

!  - 5.4 -  selection statisque par verticale et analyse par niveau

    IQUOI = -2

    CALL CANEVA (ROBHDR,ROBODY,IQUOI,ITYP,IGPTSK,ZXXX,&
     & QDISTV(1,INT(ROBHDR%HDR%OBSTYPE(JOBS))),PPECNIV,IXX,IXX,&
     & PPRMIN,ZSTRET,ZLAT,ZLON,ZMORO,ZMLSM,ZNIV(1),ISZ,INBNIV,&
     & IINMS(1),INBMS,NPREK(1,JJK),NBPREK(JJK),&
     & INPBYP(1),ZSIGG(1),ZRESA(1),ZSIGA(1),INPR,YLCOST)

!  - 5.5 -  calcul des residus et ecart-types analyses pour chaque wagon

    IAV = 0
    IPPXX = NJPP(JJK)
    DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
      JW = JBODY - ROBODY%REPORT_START_ROW(JOBS) + 1
      IVNM = ROBODY%BODY%VARNO(JBODY)
      IF (NCLPAR(IVNM) == JJK) THEN
        ZVAROB = ROBODY%ERRSTAT%OBS_ERROR(JBODY)**2 + ROBODY%ERRSTAT%REPRES_ERROR(JBODY)**2 ! MDBOER   MDBRER
        II     = IPOS(JW)
        ZVARAN = ZSIGA(II)**2
        ZRAPPW = ABS(ZRESA(II)-ROBODY%BODY%FG_DEPAR(JBODY))/SQRT(ZVAROB+ZVARAN)
        ZVAGUE = ROBODY%ERRSTAT%FG_ERROR(JBODY)**2

!      IF ( JJK == NKDZ ) THEN
!        I2     = IPOS(INWAG1(JPPXDZ)+IW)
!        ZKZ    = ( YLCOST(1)%PPOVZ(II) + YLCOST(1)%PPOVZ(I2) ) * 0.5_JPRB
!        ZVARAN = FSIGDZ(ZSIGA(II),ZSIGA(I2),ZNIV(II),ZNIV(I2),ZKZ)**2
!        ZRAPPW = ABS(ZRESA(II)-ZRESA(I2)-POBODY(I,7)) &
!         & / SQRT(ZVAROB+ZVARAN)  
!        ZVAGUE = FSIGDZ(POBODY(I,1),POBODY(I,4),&
!         & ZNIV(II),ZNIV(I2),ZKZ)**2  
        ! ROBODY(JBODY,MDB_QC_L) = ZRAPPW   
        ZW(1,ISQ,IVNM) = ZRAPPW

        IF ( ZVARAN > 0.9_JPRB*ZVAGUE ) THEN
          IFLAGW(JW) = 0
        ELSEIF ( ZRAPPW <= 0.7_JPRB*RCOEFK(INT(ROBHDR%HDR%OBSTYPE(JOBS)),IPPXX) ) THEN
          IFLAGW(JW) = 5
        ELSEIF ( ZRAPPW <= RCOEFK(INT(ROBHDR%HDR%OBSTYPE(JOBS)),IPPXX) ) THEN
          IFLAGW(JW) = 3
        ELSE
          IFLAGW(JW) = 2
        ENDIF
        IF (IAV > 0) THEN ! 2ème niveau de vent
          IFLAGW(JW) = MIN(IFLAGW(IAV),IFLAGW(JW))
          IFLAGW(IAV) = MIN(IFLAGW(IAV),IFLAGW(JW))
        ENDIF
        IF (ANY(IVNM == (/VARNO%U,VARNO%V,VARNO%U10M,VARNO%V10M/))) IAV=JW !1er niveau de vent
      ENDIF
    ENDDO ! body / varno
  ENDDO  ! classes 

!-----------------------------------------------------------------------
!  - 6 -  Saisie du code controle de coherence spatiale
!         ---------------------------------------------

  DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
    IFLG   = ROBODY%BODY%DATUM_ANFLAG(JBODY)
    CALL MVBITS(0,0,4,IFLG,NFLDEPAR)
    IFLG   = KBIT1OU0(IFLG,0,9)
    IFLG   = KBIT1OU0(IFLG,0,10)
    IFLG   = KBIT1OU0(IFLG,0,11)
    IFLG   = KBIT1OU0(IFLG,0,12)
    JW = JBODY - ROBODY%REPORT_START_ROW(JOBS) + 1

    IVNM = INT(ROBODY%BODY%VARNO(JBODY)) 
    IF ( IFLAGW(JW) == 0 ) THEN
      IBP = NFLDEPAR+4
    ELSEIF ( IFLAGW(JW) == 5 ) THEN
      IBP = NFLDEPAR+1
    ELSEIF ( IFLAGW(JW) == 3 ) THEN
      IBP = NFLDEPAR+2
    ELSEIF ( IFLAGW(JW) == 2 ) THEN
      IBP = NFLDEPAR+3
    ELSE
      CYCLE
    ENDIF

    IFLG  = KBIT1OU0(IFLG,1,IBP)
    IF (ROBODY%BODY%DATUM_ANFLAG(JBODY) /= IFLG) ZW(2,ISQ,IVNM)=IFLG

  ENDDO

!-----------------------------------------------------------------------
ENDDO  !  - 7 -  Fin boucle sur les obs du proc a controler

! canada = update ROBODY%BODY%DATUM_ANFLAG
!IRET = YDODB%PUT(ROBHDR)   pas de sauvegardes
!IRETB = YDODB%PUT(ROBODY)
CALL WHERE_CONDS%DESTROY()

! remise à jour de ROBODY%BODY%DATUM_ANFLAG
IRETB = YDODB%SELECT('carnak',  ROBODY,  PARAMS_LL=WHERE_CONDS)
CALL ROBODY%SETUP_COL_POINTERS()
DO JBODY = 1, IRETB
  ISQ = INT(ROBODY%HDR%SEQNO(JBODY))
  IVNM = INT(ROBODY%BODY%VARNO(JBODY))
  IF (ZW(1,ISQ,IVNM) >= 0) ROBODY%BODY%QC_L(JBODY)=ZW(1,ISQ,IVNM)
  IF (ZW(2,ISQ,IVNM) > 0) ROBODY%BODY%DATUM_ANFLAG(JBODY)=ZW(2,ISQ,IVNM)
ENDDO
IRETB = YDODB%PUT(ROBODY)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CARNAK',1,ZHOOK_HANDLE)

END SUBROUTINE CARNAK
