SUBROUTINE CABANE
!****---------------------------------------------------------------------------
!****   CABANE : INITIALISATION DES PARAMETRES DU MODELE STATISTIQUE
!****   ------
!****---------------------------------------------------------------------------
!  BUT : DEUXIEME ETAPE POUR L'INITIALISATION DES PARAMETRES DU MODELE
!  ---   STATISTIQUE, MISE A JOUR DE TOUS LES COEFFICIENTS.

!  ROUTINE APPELANTE :    *CALIFE*
!  -----------------
!  SOUS-PROGRAMMES APPELES :   GPPRE - CABINE -
!  -----------------------
!  ARGUMENTS D'ENTREE :   common  QAREF
!  ------------------
!  ARGUMENTS DE SORTIE Implicite : common  QACOSS
!  Modification       :  LG 03/00  XPOHSN added
!-------------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NDGENL   ,NDGENG   ,NDGSAG   ,NDSUR1
USE YOMGC    , ONLY : GELAT    ,GM
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH
USE YOMANCS  , ONLY : RADIANS  ,RDEGREES
USE YOMCT0   , ONLY : LELAM    ,LMESSP
USE YOMMP    , ONLY : NSTA     ,NONL     ,MYSETB   ,NPTRFLOFF
USE QALORI   , ONLY : QCAGUE   ,RCALPH
USE QAPASS   , ONLY : JPNVS    ,JPBLS
USE QAREF    , ONLY : REF_STAT ,REF_A_SST, REF_A_T2 , REF_A_H2,&
            &REF_A_VOR1 ,REF_A_DIV1 ,REF_NU_BL ,REF_KP_BL,&
            &REF_A_SN,&
            &REF_S_SN   ,REF_S_T2   ,REF_S_H2  ,REF_S_V1
  
USE QACOSS   , ONLY : XPPRS    ,XPLRS    ,XPOHZ    ,&
            &XPOHUD  ,XPOSST   ,XPOHHU   ,XRMU     ,XRNU     ,&
            &XPOVZ   ,XPOVH    ,XPOHT2   ,XPOHH2   ,&
            &XPOVORBL,XPODIVBL ,XNUBL    ,XKPBL    ,XPOHSN


IMPLICIT NONE


INTEGER_M , ALLOCATABLE :: ISTAGP(:)
REAL_B :: ZPHILO(JPNVS,-90:90), ZHULOC(JPNVS,-90:90)
REAL_B :: ZPRESH(0:NFLEVG), ZPRESF(NFLEVG)

REAL_B , DIMENSION(JPNVS)          :: ZEHU=(/&
     &.22_JPRB, .22_JPRB, .22_JPRB, .22_JPRB, .22_JPRB, .22_JPRB, .22_JPRB, .22_JPRB, .22_JPRB, .22_JPRB,&
     &.22_JPRB, .22_JPRB, .21_JPRB, .21_JPRB, .20_JPRB, .20_JPRB, .19_JPRB, .18_JPRB, .17_JPRB /)

SAVE ZEHU

!     LOCAL INTEGER SCALARS
INTEGER_M :: IENDLAT, ILAT, IND, INLON, IROF, ISLON, ISTLAT,&
             &JA, JB, JC, JGL, JL, JLIMNS, JLIMTR, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZCOEFN, ZCOEFS, ZCOEFT, ZFPHHU, ZFPHUD, &
          &ZFPHZ, ZFPVH, ZFPVZ, ZGM, ZXL, ZCOEF

! ecart-type d'erreur sur l'humidite relative

!**----------------------------------------------------------------------------
!**  - 1 - Initialisation de coefficients.
!**        ------------------------------

ZFPHZ  = 1.0_JPRB
ZFPHUD = 0.7_JPRB
ZFPHHU = 0.8_JPRB

ZFPVZ = 1.0_JPRB
ZFPVH = 6.0_JPRB

ZCOEFN = 1.2_JPRB
ZCOEFT = 0.6_JPRB
ZCOEFS = 1.4_JPRB

!**----------------------------------------------------------------------------
!**  - 2 - Initialisation des parametres du modele statistique.
!**        ---------------------------------------------------

DO JA = 1 , JPNVS
  XPPRS(JA) = REF_STAT(JPNVS+1-JA,1)
  XPLRS(JA) = LOG(REF_STAT(JPNVS+1-JA,1))
ENDDO
DO JB = 1 , JPNVS
  DO JL = -JPBLS , JPBLS+1
    XPOHZ(JL,JB)  = ZFPHZ  * REF_STAT(JPNVS+1-JB,6)
    XPOHUD(JL,JB) = ZFPHUD * REF_STAT(JPNVS+1-JB,6)
    XPOHHU(JL,JB) = ZFPHHU * REF_STAT(JPNVS+1-JB,6)
    ZXL  = REAL(JL,JPRB) - _HALF_
! rapport E.T. vent divergent / E.T. vent rotationnel par latitude
    XRMU(JL,JB) = (1.00_JPRB-MAX(_ZERO_,0.15_JPRB*(XPPRS(JB)-90000._JPRB)/ &
     &10000._JPRB))&
     &* SIN(RADIANS*ZXL*10._JPRB)
! coefficient d'ageostrophisme par latitude
    XRNU(JL,JB) = (0.3_JPRB+MAX(_ZERO_,0.6_JPRB*(XPPRS(JB)-90000._JPRB)/ &
     &10000._JPRB))&
     &* MAX(COS(RADIANS*ZXL*10._JPRB),SQRT(3._JPRB)*_HALF_)
    XPOVZ(JL,JB) = ZFPVZ * REF_STAT(JPNVS+1-JB,5)
    XPOVH(JL,JB) = ZFPVH * REF_STAT(JPNVS+1-JB,5)
  ENDDO
ENDDO

IF (LELAM) THEN
!pour neutraliser la multiplication en fin de programme et dans CABINE
  ZGM   = 3.5_JPRB
  ZCOEF = EXP(RCALPH*(ZGM-1.0_JPRB/ZGM))
ELSE
  ZCOEF = 1.0_JPRB
ENDIF

XPOSST   = REF_A_SST * ZCOEF
XPOHT2   = REF_A_T2  * ZCOEF
XPOHH2   = REF_A_H2  * ZCOEF
XPOHSN   = REF_A_SN  * ZCOEF
XPOVORBL = REF_A_VOR1* ZCOEF
XPODIVBL = REF_A_DIV1* ZCOEF
XNUBL    = REF_NU_BL
XKPBL    = REF_KP_BL

REF_S_SN = REF_S_SN * ZCOEF**2
REF_S_T2 = REF_S_T2 * ZCOEF**2
REF_S_H2 = REF_S_H2 * ZCOEF**2
REF_S_V1 = REF_S_V1 * ZCOEF**2

JLIMNS = 25
JLIMTR = 15

DO JC = 1 , JPNVS
  DO JL = -90 , -JLIMNS
    ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ZCOEFS
    ZHULOC(JC,JL) = ZEHU(JC)
  ENDDO
  DO JL = -(JLIMNS-1) , -(JLIMTR+1)
    ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ( ZCOEFS +&
     &(ZCOEFT-ZCOEFS) * REAL(JL+JLIMNS,JPRB) / REAL(JLIMNS-JLIMTR,JPRB) )
    ZHULOC(JC,JL) = ZEHU(JC)
  ENDDO
  DO JL = -JLIMTR , JLIMTR
    ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ZCOEFT
    ZHULOC(JC,JL) = ZEHU(JC)
  ENDDO
  DO JL = JLIMTR+1 , JLIMNS-1
    ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ( ZCOEFT +&
     &(ZCOEFN-ZCOEFT) * REAL(JL-JLIMTR,JPRB) / REAL(JLIMNS-JLIMTR,JPRB) )
    ZHULOC(JC,JL) = ZEHU(JC)
  ENDDO
  DO JL = JLIMNS , 90
    ZPHILO(JC,JL) = REF_STAT(JPNVS+1-JC,2) * ZCOEFN
    ZHULOC(JC,JL) = ZEHU(JC)
  ENDDO
ENDDO

!**----------------------------------------------------------------------------
!**  - 3 - Interpolations verticales.
!**        -------------------------

!  ILAT est l'indice de la latitude la plus proche dans ZPHILO et ZHULOC.
!  Calcul par GPPRE des niveaux pressions de la verticale de reference
!  ou calculer les ecart-types, et interpolations par CABINE.

! NB : cela fait que les data sont en niveaux sigma variable avec VAH et VBH !
ZPRESH(NFLEVG)=101325._JPRB
CALL GPPRE(1, 1, 1, NFLEVG, VAH, VBH, ZPRESH, ZPRESF)

IF (LMESSP) THEN
  ISTLAT=1
  IENDLAT=NDGENL
ELSE
  ISTLAT=NDGSAG
  IENDLAT=NDGENG
ENDIF
IF (LELAM.AND.LMESSP) THEN
  ALLOCATE(ISTAGP(ISTLAT:IENDLAT))
  IROF = 1
  DO JGL=ISTLAT,IENDLAT
    ISTAGP(JGL)=IROF
    IROF=IROF+NONL(NPTRFLOFF+JGL,MYSETB)
  ENDDO
ENDIF
DO JGL = ISTLAT , IENDLAT
  IF (LMESSP) THEN
    IROF=NSTAGP(JGL)-1
    IF (LELAM ) IROF=ISTAGP(JGL)-1
    ISLON=NSTA(NPTRFLOFF+JGL,MYSETB)
    INLON=NSTA(NPTRFLOFF+JGL,MYSETB)+NONL(NPTRFLOFF+JGL,MYSETB)-1
  ELSE
    IROF=NSTAGP(JGL)
    ISLON=0
    INLON=NLOEN(JGL)+NDSUR1-1
  ENDIF
  DO JLON = ISLON , INLON
    IND=IROF+JLON
    ZGM = GM(IND)
    IF (LELAM) ZGM = 3.5_JPRB
    QCAGUE(2,IND) = EXP( RCALPH * (_ONE_/ZGM - ZGM) )
    QCAGUE(1,IND) = QCAGUE(2,IND)**2
    ILAT = NINT(RDEGREES*GELAT(IND))
    CALL CABINE(ZPHILO(1,ILAT),ZHULOC(1,ILAT),ZPRESF,IND)
  ENDDO
ENDDO
IF (ALLOCATED(ISTAGP)) DEALLOCATE (ISTAGP)

RETURN
END SUBROUTINE CABANE
