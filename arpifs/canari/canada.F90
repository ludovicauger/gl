SUBROUTINE CANADA (KQUOI, KANTY, KTASK, PDISTR, PDELTA, PDELPI,&
 & KMXGSL, KMXGQ, PCORMIN, PSTRET, PLATA, PLONA, PMORO, PMLSM, PRESSS, KNBPH, KNBPV,&
 & KNX, KNLX, LDFLAI, LDFLAJ, KNM, PSIGPS, PRESIA, PSIGA, KNPR, YDCOST)
!-----------------------------------------------------------------------
!   CANADA : Pour une liste de variables en un ensemble de points,
!   ------   selection geographique, statistique et/ou analyse
!
!   auteur : YD 09/89
!-----------------------------------------------------------------------
!  ENTREES:
!  -------
!    KQUOI   : -3 a 3 (>=0 GEO, 3 STA+ANA VERT, 2 STA VERT ANA, 1 STA+ANA)
!    KTYPA   : type d'analyse (0 ou 1-20 si controle du type d'obs 1-10)
!    KTASK   : numero de la tache
!    PDISTR  : distance horizontale max. de recherche des obs.
!    PDELTA  : distance verticale max. (en Pa) de recherche des predicteurs
!    PDELPI  : interdistances vert. min. entre les predicteurs d'une meme obs.
!    KMXGSL  : nombre maximum d'obs. par type
!    KMXGQ   : nombre maximum d'obs. par type et par secteur
!    PCORMIN : correlation min. pour qu'un predicteur soit retenu
!    PSTRET  : fonction de stretching pour les portees horizontales
!    PLAT    : latitude en radian sur la sphere reelle
!    PLON    : longitude en radian sur la sphere reelle
!    PRESSS  : pression des points a analyser
!    KNBPH   : nombre de points sur l'horizontale
!    KNBPV   : nombre de points sur la verticale
!    KNX     : numero des modeles statistiques des predictants
!    KNLX    : nombre de types de predictants (taille de KNX)
!    LDFLAI  : indicateur logique des types de predictants a analyser
!    LDFLAJ  : indicateur logique des types de predicteurs admis
!    KNM     : tableau du nombre max. de predicteurs par predictants
!    PSIGPS  : ecart-type d'erreur de l'ebauche

!  SORTIES:
!  -------
!    PRESIA  : residus analyses
!    PSIGA   : ecart-type d'erreur d'analyse
!    KNPR    : nombre de predicteurs utilises en un point
!    YDCOST  : parametres statistiques (CAINSU)

!  SOUS-PROGRAMMES: CASGVA, CASSVA, CASELA, CATRMA, CALINA, CAIMMA
!  ---------------  CAINSU, MXMAOP

!  REMARQUES:
!  ---------
!   KQUOI = 1,2 ou 3 ou bien KQUOI = 0 puis -1,-2 ou -3

!  MODIFICATIONS:
!  -------------
!   M. Hamrud    01-10-2003 CY28 Cleaning
!   R. El Khatib 04-09-2011 optimization
!   F. Taillefer 11-01-2012 add YDCOST to avoid previous modif for optimization
!                           (replace internal common arrays from QACOST)
!   C. Soci      28-02-2012 add arrays for Mesan corr fct. 
!-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE QAPABL   , ONLY : JPNPM    ,JPKZMA   ,JPNPM2
USE QAPAVU   , ONLY : JPNVX    ,JPNVY    ,JPPXZ   ,&
 & JPPXT    ,JPPXU    ,JPPXV    ,JPPXHU  ,JPPXT2   ,&
 & JPPXH2   ,JPPXU1   ,JPPXV1   ,JPPXST  ,JPPXSN
USE PARDIMO  , ONLY : JPNOTP
USE YOMDB
USE YOMLUN   , ONLY : NULOUT
USE QACOST   , ONLY : TYPE_QACOST
USE QAKEKI   , ONLY : NCUPS    ,NCUUVT   ,NCUHU    ,NCUT2M   ,&
 & NCUH2M   ,NCUV10   ,NCUSST   ,NCUSN
USE QANADA   , ONLY : MUTILW
USE VARNO_MODULE, ONLY : NVNUMAX 

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KNBPH
INTEGER(KIND=JPIM),INTENT(IN)    :: KNBPV
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLX
INTEGER(KIND=JPIM),INTENT(IN)    :: KQUOI
INTEGER(KIND=JPIM),INTENT(IN)    :: KANTY
INTEGER(KIND=JPIM),INTENT(IN)    :: KTASK
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDISTR(JPNOTP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELTA(JPNOTP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELPI
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXGSL(JPNOTP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KMXGQ(JPNOTP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORMIN
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTRET(2,KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATA(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLONA(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMORO(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMLSM(KNBPH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRESSS(KNBPH,KNBPV)
INTEGER(KIND=JPIM),INTENT(IN)    :: KNX(KNLX)
LOGICAL           ,INTENT(IN)    :: LDFLAI(0:JPNVX)
LOGICAL           ,INTENT(IN)    :: LDFLAJ(0:NVNUMAX)
INTEGER(KIND=JPIM),INTENT(IN)    :: KNM(KNLX)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSIGPS(KNBPH,KNLX,KNBPV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRESIA(KNBPH,KNLX,KNBPV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSIGA(KNBPH,KNLX,KNBPV)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KNPR(KNBPH,KNBPV)
TYPE(TYPE_QACOST), INTENT(OUT)   :: YDCOST(KNBPH)

INTEGER(KIND=JPIM) :: IZNM(KNLX)
REAL(KIND=JPRB) :: ZLPRESS(KNBPV,KNBPH), ZSIGP(JPNVX,KNBPV,KNBPH)
REAL(KIND=JPRB) :: ZDXMB(JPNPM,KNLX,KNBPV*2,KNBPH), ZPOIDS(JPNPM2,KNLX,KNBPV)
REAL(KIND=JPRB) :: ZDXMBV(JPNPM,KNLX,KNBPV*2,KNBPH)

!  Variables statiques sauvegardees
!     1) resultats de la selection statistique
!     2) constituant du systeme lineaire
!     3) matrice du systeme lineaire et residus observes
!     4) indicateur de sortie de message sur le listing
! 1)
INTEGER(KIND=JPIM) :: IASELV(JPNVY,JPKZMA,KNBPH), INSELV(JPNVY,KNBPH)
INTEGER(KIND=JPIM) :: IOSELV(JPNVY,JPKZMA,KNBPH), INPRV(KNBPH)
REAL(KIND=JPRB) :: ZDSELV(JPNVY,JPKZMA,KNBPH)
! 2)
INTEGER(KIND=JPIM) :: IASELS(JPNVY,JPKZMA,KNBPH), INSELS(JPNVY,KNBPH)
INTEGER(KIND=JPIM) :: IOSELS(JPNVY,JPKZMA,KNBPH), INPRS(KNBPH)
REAL(KIND=JPRB) :: ZDSELS(JPNVY,JPKZMA,KNBPH)
REAL(KIND=JPRB) :: ZDZORO(JPNVY,JPKZMA,KNBPH), ZDZLSM(JPNVY,JPKZMA,KNBPH)
! 3)
REAL(KIND=JPRB) :: ZMATBI(JPNPM2,JPNPM2,KNBPH), ZRESID(JPNPM2,KNBPH)

INTEGER(KIND=JPIM) :: II(KNBPH)
INTEGER(KIND=JPIM) :: IAD, IBP, IFLG, IITER, IIV, JH, JO, JSEL, JV, JVAR
INTEGER(KIND=JPIM) :: JX, IL, IS

LOGICAL :: LLBP
CHARACTER(LEN=150) :: CL_FMT1, CL_FMT2, CL_FMT3, CL_FMT4, CL_FMT5 

REAL(KIND=JPRB) :: ZA2, ZKZ, ZNU2, ZVAR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "mxmaop.h"

#include "abor1.intfb.h"
#include "caimma.intfb.h"
#include "cainsu.intfb.h"
#include "calina.intfb.h"
#include "camera.intfb.h"
#include "casgva.intfb.h"
#include "cassva.intfb.h"
#include "catrma.intfb.h"
#include "casela.intfb.h"

#include "qabitu.func.h"
#include "qavari.func.h"
#include "openmp_obs.h"

!--------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANADA',0,ZHOOK_HANDLE)

!-----------------------------------------------------------------------
!  - Formats
!         -------
CL_FMT1="(' ! CANADA: divergence de l''algorithme de resolution ',&
 & 'du systeme lineaire')"
CL_FMT2="(' lat:',F7.2,' lon:',F7.2,I3,' mod.stat:',10I4)"
CL_FMT3="(' verticale a analyser:',I3,' niveaux de pressions:')"
CL_FMT4="(' pression du point:',F10.2)"
CL_FMT5="(' ! CANADA: il a fallu',I2,' iterations pour resoudre ',&
 & 'le systeme lineaire')"

!--------------------------------------------------------------------
!  - 1 -  Initialisations
!         ---------------

! attention : si 1.5 change, il convient de le changer dans CANEVA

IF ( IABS(KQUOI) == 2 ) THEN

  DO JX = 1 , KNLX
    IZNM(JX) = KNM(JX) * 1.5_JPRB
  ENDDO

ENDIF

INPRS(:) = 0
INPRV(:) = 0

LLBP=.TRUE.
! qapavu JPPXZ=1 JPPXT=2 JPPXU=3 JPPXV=4 JPPXHU=6 JPPXST=7 
!        JPPXT2=10 JPPXH2=11 JPPXU1=12 JPPXV1=13 JPPXSN=8
! qakeki / casino   NCUPS=21 NCUUVT=22 NCUHU=23 NCUSST=29
!        NCUT2M=24 NCUH2M=25 NCUV10=26 NCUSN=28
IF ( LDFLAI(JPPXZ) ) THEN
  IBP = NCUPS
ELSEIF ( LDFLAI(JPPXT) .OR. LDFLAI(JPPXU) .OR. LDFLAI(JPPXV)) THEN
  IBP = NCUUVT
ELSEIF ( LDFLAI(JPPXHU) ) THEN
  IBP = NCUHU
ELSEIF ( LDFLAI(JPPXST) ) THEN
  IBP = NCUSST
ELSEIF ( LDFLAI(JPPXT2) ) THEN
  IBP = NCUT2M
ELSEIF ( LDFLAI(JPPXH2) ) THEN
  IBP = NCUH2M
ELSEIF ( LDFLAI(JPPXU1) .OR. LDFLAI(JPPXV1) ) THEN
  IBP = NCUV10
ELSEIF ( LDFLAI(JPPXSN) ) THEN
  IBP = NCUSN
ELSE
  LLBP=.FALSE.
ENDIF

!-----------------------------------------------------------------------
!  - 2 -  Pour chaque point sur l'horizontale
!         -----------------------------------

!=========================
!  TRAVAIL PAR VERTICALE
!=========================

!  - 2.1 - selection geographique par verticale
!          ------------------------------------

IF ( KQUOI >= 0 ) THEN
  CALL CASGVA (KANTY,PDISTR,KMXGSL,KMXGQ,PLATA,PLONA,PMORO,PMLSM,KNBPH,KTASK)
ENDIF

!  - 2.2 - initialisation du tableau ZLPRESS (pressions predictants)
!          definition de ZSIGP (ecarts-types d'erreur du guess)
!          + modif PSIGPS eventuelle

IF ( KQUOI /= 0 ) THEN

  DO JV = 1 , KNBPV
    DO JH = 1 , KNBPH ! // NPROMA
      ZLPRESS(JV,JH) = PRESSS(JH,JV)
    ENDDO
  ENDDO

  DO JH = 1 , KNBPH
    CALL CAINSU (PLATA(JH),ZLPRESS(:,JH),PSTRET(1,JH),KNBPV,YDCOST(JH))
  ENDDO

  DO JH = 1 , KNBPH
    DO JV = 1 , KNBPV
      DO JX = 1 , KNLX
        ZSIGP(KNX(JX),JV,JH) = PSIGPS(JH,JX,JV)
      ENDDO
      IF ( KANTY == 0 ) THEN
        ZA2  = YDCOST(JH)%PPOHZ(JV) ** 2
        ZNU2 = YDCOST(JH)%PRNU(JV) ** 2
        ZKZ  = YDCOST(JH)%PPOVZ(JV)
!       modif des ecart-types d'erreur pour les composantes du vent et la temperature
        IF ( LDFLAI(JPPXU) ) ZSIGP(JPPXU,JV,JH)=FSIGU(ZSIGP(JPPXU,JV,JH),ZA2,ZNU2)
        IF ( LDFLAI(JPPXV) ) ZSIGP(JPPXV,JV,JH)=FSIGU(ZSIGP(JPPXV,JV,JH),ZA2,ZNU2)
        IF ( LDFLAI(JPPXT) ) ZSIGP(JPPXT,JV,JH)=FSIGT(ZSIGP(JPPXT,JV,JH),ZKZ)
        DO JX = 1 , KNLX
          PSIGPS(JH,JX,JV) = ZSIGP(KNX(JX),JV,JH)
        ENDDO
      ENDIF
    ENDDO
  ENDDO

ENDIF

!  - 2.3 - selection statistique par verticale et mise a jour des flags

IF ( IABS(KQUOI) == 2 .OR. IABS(KQUOI) == 3 ) THEN

!  ZDXMBV contient les covariances normees (le second membre)
!  et les valeurs absolues des correlations

  CALL CASSVA (KTASK, KANTY, KNBPH, LDFLAJ, PDELTA, PDELPI, &
   & PRESSS, KNBPV, IASELV, IOSELV, ZDSELV, ZDZORO, ZDZLSM, INSELV, II)

!  initialisation du code d'utilisation et fabrication de la matrice 
!  du systeme lineaire par verticale

  DO JH = 1 , KNBPH

    IF ( II(JH) == 0 ) THEN
      INPRV(JH) = 0
    ELSE
      CALL CASELA (KTASK, LDFLAI, KNLX, KNM, PCORMIN, PLATA(JH), PLONA(JH), &
       & ZLPRESS(:,JH), ZSIGP(:,:,JH), KNBPV, 0, IASELV(:,:,JH), IOSELV(:,:,JH), &
       & ZDSELV(:,:,JH), ZDZORO(:,:,JH), ZDZLSM(:,:,JH), INSELV(:,JH), ZDXMBV(:,:,:,JH), &
       & II(JH), INPRV(JH), YDCOST(JH))
    ENDIF

    IF ( IABS(KQUOI) == 3 .AND. INPRV(JH) /= 0 ) THEN

      IF ( KANTY == 0 ) THEN
        IF (LLBP) THEN
          DO JVAR = 1 , JPNVY
!cdir nodep
            DO JSEL = 1 , INSELV(JVAR,JH)
              IAD  = IASELV(JVAR,JSEL,JH)
              IFLG = ROBODY(IAD,MDBFLG)
              IFLG = KBIT1OU0(IFLG,1,IBP)
              IF (ROBODY(IAD,MDBFLG) /= IFLG) MUTILW(IAD) = IFLG
              ROBODY(IAD,MDBFLG) = IFLG
            ENDDO
          ENDDO
        ENDIF
      ENDIF

      CALL CATRMA (KTASK, IASELV(:,:,JH), IOSELV(:,:,JH), INSELV(:,JH),&
       & INPRV(JH), ZMATBI(1,1,JH), ZRESID(1,JH), 0, YDCOST(JH))

    ENDIF

  ENDDO ! KNBPH

ENDIF

!  - 2.4 -  analyse par verticale

IF ( IABS(KQUOI) == 3 ) THEN

!  saisie du nombre de predicteurs utilises

  DO JV = 1 , KNBPV
    DO JH = 1 , KNBPH
      KNPR(JH,JV) = INPRV(JH)
    ENDDO
  ENDDO

  DO JH = 1 , KNBPH

!  resolution du systeme lineaire (initialisation de IITER )

    IF ( INPRV(JH) == 0 ) THEN

      DO JX = 1 , KNLX
        DO JV = 1 , KNBPV
          PRESIA(JH,JX,JV) = 0.0_JPRB
          PSIGA(JH,JX,JV) = PSIGPS(JH,JX,JV)
        ENDDO
      ENDDO

    ELSE

      IL=INPRV(JH)
      IITER = 0
      CALL CALINA (ZMATBI(1,1,JH), ZDXMBV(:,:,:,JH), ZPOIDS, JPNPM2,&
       & JPNPM, JPNPM2, IL, KNLX*KNBPV, IITER)  

      IF ( IITER < 1 ) THEN
        WRITE (NULOUT,CL_FMT1)
        WRITE (NULOUT,CL_FMT2) PLATA(JH),PLONA(JH),KNLX,KNX
        WRITE (NULOUT,CL_FMT3) KNBPV
        WRITE (NULOUT,*)   (PRESSS(JH,JV),JV=1,KNBPV)
        CALL CAIMMA (ZMATBI(1,1,JH), JPNPM2, ZDXMBV(:,:,:,JH), JPNPM,IL, KNLX*KNBPV)
        CALL ABOR1 (' Pbs dans CANADA: systeme lineaire ')
      ELSEIF ( IITER > 1 ) THEN
        WRITE(NULOUT,CL_FMT5) IITER
        WRITE(NULOUT,CL_FMT2) PLATA(JH),PLONA(JH),KNLX,KNX
        WRITE(NULOUT,CL_FMT3) KNBPV
        WRITE(NULOUT,*)   (PRESSS(JH,JV),JV=1,KNBPV)
      ENDIF

!  calcul des variances d'erreurs d'analyse

      DO JV = 1 , KNBPV
        DO JX = 1 , KNLX
          ZVAR = PSIGPS(JH,JX,JV)**2 &
           & - DOT_PRODUCT(ZPOIDS(1:IL,JX,JV),ZDXMBV(1:IL,JX,JV,JH))  
          IF ( ZVAR  <  0.0_JPRB ) THEN
            PSIGA(JH,JX,JV) = PSIGPS(JH,JX,JV)
            WRITE (NULOUT,*) ' CANADA: variance analysee <0 ',&
             & ZVAR,PLATA(JH),PLONA(JH),KNX(JX),IL
          ELSE
            PSIGA(JH,JX,JV) = SQRT(ZVAR)
          ENDIF
        ENDDO
      ENDDO

!  calcul des residus analyses

      CALL MXMAOP(ZPOIDS, JPNPM2, 1, ZRESID(1,JH), 1, 1,&
       & PRESIA(JH,1,1), KNBPH, 1, KNLX*KNBPV, IL, 1)

    ENDIF

  ENDDO ! KNBPH

ELSEIF ( IABS(KQUOI) == 1 .OR. IABS(KQUOI) == 2 ) THEN

!-----------------------------------------------------------------------
!  - 3 -  Pour chaque point sur la verticale
!         ----------------------------------

!===========================
!  TRAVAIL POINT PAR POINT
!===========================

  DO JV = 1 , KNBPV

!  - 3.1 - selection statistique point par point et mise a jour des flags

    IF ( IABS(KQUOI) == 1 ) THEN
      IIV = JV

!  selection statistique par points
!  ZDXMB  contient les covariances normees (le second membre)
!  et les valeurs absolues des correlations

      CALL CASSVA (KTASK, KANTY, KNBPH, LDFLAJ, PDELTA, PDELPI, &
       & PRESSS(:,JV), 1, IASELS, IOSELS, ZDSELS, ZDZORO, ZDZLSM, INSELS, II)

      DO JH = 1 , KNBPH
        IF ( II(JH) == 0 ) THEN
          INPRS(JH) = 0
        ELSE
          CALL CASELA (KTASK, LDFLAI, KNLX, KNM, PCORMIN, PLATA(JH), PLONA(JH), &
           & ZLPRESS(JV,JH), ZSIGP(:,JV,JH), 1, JV, IASELS(:,:,JH), &
           & IOSELS(:,:,JH), ZDSELS(:,:,JH), ZDZORO(:,:,JH), ZDZLSM(:,:,JH), &
           & INSELS(:,JH), ZDXMB(:,:,:,JH), II(JH), INPRS(JH), YDCOST(JH))
        ENDIF
      ENDDO

    ELSEIF ( IABS(KQUOI) == 2 ) THEN
      IIV = -JV

      DO JH = 1 , KNBPH

        IF ( INPRV(JH) > 0 ) THEN

          DO JVAR = 1 , JPNVY
            INSELS(JVAR,JH) = INSELV(JVAR,JH)
          ENDDO
          DO JVAR = 1 , JPNVY
            DO JX = 1 , INSELV(JVAR,JH)
              IASELS(JVAR,JX,JH) = IASELV(JVAR,JX,JH)
              IOSELS(JVAR,JX,JH) = IOSELV(JVAR,JX,JH)
              ZDSELS(JVAR,JX,JH) = ZDSELV(JVAR,JX,JH)
            ENDDO
          ENDDO

!  extraction parmis les predicteurs retenus des meilleurs pour le point donne

          CALL CAMERA (IASELS(1,1,JH),IOSELS(1,1,JH),ZDSELS(1,1,JH),&
           & ZDZORO(1,1,JH),ZDZLSM(1,1,JH),INSELS(1,JH),ZDXMBV(1,1,JV,JH),&
           & ZDXMBV(1,1,JV+KNBPV,JH),&
           & PCORMIN,IZNM,JPNPM,KNLX,1,INPRS(JH))  

          DO JX = 1 , KNLX
            DO JO = 1 , INPRS(JH)
              ZDXMB(JO,JX,JV,JH) = ZDXMBV(JO,JX,JV,JH)
            ENDDO
          ENDDO

        ELSE

          INPRS(JH) = 0

        ENDIF

      ENDDO ! KNBPH

    ENDIF

!  initialisation du code d'utilisation et fabrication de la matrice 
!  du systeme lineaire

    DO JH = 1 , KNBPH

      IF ( INPRS(JH) /= 0 ) THEN

        IF ( KANTY == 0 ) THEN
          IF (LLBP) THEN
            DO JVAR = 1 , JPNVY
!cdir nodep
              DO JSEL = 1 , INSELS(JVAR,JH)
                IAD  = IASELS(JVAR,JSEL,JH)
                IFLG = ROBODY(IAD,MDBFLG)
                IFLG = KBIT1OU0(IFLG,1,IBP)
				IF (ROBODY(IAD,MDBFLG) /= IFLG) MUTILW(IAD) =  IFLG
                ROBODY(IAD,MDBFLG) = IFLG
              ENDDO
            ENDDO
          ENDIF
        ENDIF

        CALL CATRMA (KTASK,IASELS(1,1,JH),IOSELS(1,1,JH),INSELS(1,JH),&
         & INPRS(JH),ZMATBI(1,1,JH),ZRESID(1,JH),IIV,YDCOST(JH))

      ENDIF

!  - 3.2 - analyse point par point

!   saisie du nombre de predicteurs utilises

      KNPR(JH,JV) = INPRS(JH)

!  resolution du systeme lineaire si il y a lieu

      IF ( INPRS(JH) == 0 ) THEN

        DO JX = 1 , KNLX
          PRESIA(JH,JX,JV) = 0.0_JPRB
          PSIGA(JH,JX,JV) = PSIGPS(JH,JX,JV)
        ENDDO

      ELSE

        IS=INPRS(JH)
        IITER = 0
        CALL CALINA (ZMATBI(1,1,JH), ZDXMB(1,1,JV,JH), ZPOIDS(1,1,JV),&
         & JPNPM2, JPNPM, JPNPM2, IS, KNLX, IITER)

        IF ( IITER < 1 ) THEN
          WRITE (NULOUT,CL_FMT1)
          WRITE (NULOUT,CL_FMT2) PLATA(JH),PLONA(JH),KNLX,KNX
          WRITE (NULOUT,CL_FMT4) PRESSS(JH,JV)
          CALL CAIMMA (ZMATBI(1,1,JH),JPNPM2,ZDXMB(1,1,JV,JH),JPNPM,IS,KNLX)
          CALL ABOR1 ('Erreur dans CANADA - syst. lineaire')
        ELSEIF ( IITER > 1 ) THEN
          WRITE (NULOUT,CL_FMT5) IITER
          WRITE (NULOUT,CL_FMT2) PLATA(JH),PLONA(JH),KNLX,KNX
          WRITE (NULOUT,CL_FMT4) PRESSS(JH,JV)
        ENDIF

!  calcul des variances d'erreur d'analyse sur ce point

        DO JX = 1 , KNLX
          ZVAR = PSIGPS(JH,JX,JV) **2 &
           & - DOT_PRODUCT(ZPOIDS(1:IS,JX,JV),ZDXMB(1:IS,JX,JV,JH))
          IF ( ZVAR < 0.0_JPRB ) THEN
            WRITE(NULOUT,*) 'CANADA: variance analysee <0 ',&
             & ZVAR,PLATA(JH),PLONA(JH), PRESSS(JH,JV),KNX(JX),IS
            PSIGA(JH,JX,JV) = PSIGPS(JH,JX,JV)
          ELSE
            PSIGA(JH,JX,JV) = SQRT(ZVAR)
          ENDIF
        ENDDO

!  calcul des residus analyses

        CALL MXMAOP(ZPOIDS(1,1,JV), JPNPM2, 1, ZRESID(1,JH), 1, 1,&
         & PRESIA(JH,1,JV), KNBPH, 1, KNLX, IS, 1)

      ENDIF

!-----------------------------------------------------------------------
!  - 4 -  Fin des boucles
!         ---------------

    ENDDO ! KNBPH

  ENDDO ! KNBPV

ENDIF

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANADA',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CANADA
