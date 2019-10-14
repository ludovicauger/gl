!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACTKECLS ( KIDIA,KFDIA,KLON,KLEV,&
 !-----------------------------------------------------------------------
 ! - INPUT  2D .
 & PAPRS,PAPRSF,PCP,PQ,PT,PU,PV,&
 ! - INPUT  1D .
 & PCD,PCDN,PCDNH,PCH,PCPS,PDPHI,PDPHIT,PDPHIV,&
 & PQS,PSTAB,PTS,&
 ! - OUTPUT 1D .
 & PQCLS,PRHCLS,PTCLS,PUCLS,PVCLS,PNUCLS,PNVCLS,PZPCLS)

!**** *ACTKECLS * - INTERP. DES PARAMETRES U,V,T,Q AUX HAUTEURS CHOISIES:
!                   TOUCANS CASE

!     Sujet.
!     ------

!     - ROUTINE DE CALCUL ACTIF .
!          INTERPOLATION DES TEMPERATURES, HUMIDITES (SPECIFIQUES ET
!          RELATIVES) ET VENTS AUX HAUTEURS "METEO" .

!          TEMPERATURE, MOISTURE (SPECIFIC AND RELATIVE) AND WIND
!          INTERPOLATION AT STANDARD "METEOROLOGICAL" LEVELS .

!**   Interface.
!     ----------
!        *CALL* *ACTKECLS*

!     Modifications.
!     --------------
!       05-2018, J. Masek:
!       Always use drag coefficient based on effective dynamical roughness.

!-----------------------------------------------------------------------
! WARNING: THE ENGLISH VERSION OF VARIABLES' NAMES IS TO BE READ IN THE
!          "APLPAR" CODE.
!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
!     -------------------

! - NOM DES PARAMETRES DE DIMENSIONNEMENT DE LA PHYSIQUE.

! KIDIA      : INDICE DE DEPART DES BOUCLES VECTORISEES SUR L'HORIZONT..
! KFDIA      : INDICE DE FIN DES BOUCLES VECTORISEES SUR L'HORIZONTALE.
! KLON       : DIMENSION HORIZONTALE DES TABLEAUX.
! KLEV       : DIMENSION VERTICALE DES TABLEAUX "FULL LEVEL".

! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 2D (0:KLEV) .

! PAPRS      : PRESSION AUX DEMI-NIVEAUX.

! - 2D (1:KLEV) .

! PAPRSF     : PRESSION AUX NIVEAUX.
! PCP        : CHALEUR MASSIQUE A PRESSION CONSTANTE DE L'AIR.
! PQ         : HUMIDITE SPECIFIQUE DE LA VAPEUR D'EAU.
! PT         : TEMPERATURE.
! PU         : COMPOSANTE EN X DU VENT.
! PV         : COMPOSANTE EN Y DU VENT.
! PDPHI      : FULL LEVEL GEOPOTENTIAL RELATIVE TO SURFACE.

! - 1D (DIAGNOSTIQUE) .

! PCD        : COEFFICIENT D'ECHANGE EN SURFACE POUR U ET V.
! PCDN       : COEFFICIENT NEUTRE D'ECHANGE EN SURFACE.
! PCDNH      : COEFFICIENT THERMIQUE NEUTRE D'ECHANGE EN SURFACE.
! PCH        : COEFFICIENT D'ECHANGE EN SURFACE POUR T ET Q.
! PCPS       : CHALEUR MASSIQUE A PRESSION CONSTANTE DE L'AIR AU SOL.
! PQS        : HUMIDITE SPECIFIQUE DE SURFACE.
! PSTAB      : INDICE DE STABILITE A LA SURFACE.

! - 1D (PROGNOSTIQUE) .

! PTS        : TEMPERATURE DE SURFACE.

! - 1D (SPECIFIQUE) .

! PDPHIT     : HAUTEUR D INTERPOLATION POUR T ET Q (EN GEOPOTENTIEL).
! PDPHIV     : HAUTEUR D INTERPOLATION POUR U ET V (EN GEOPOTENTIEL).

!-----------------------------------------------------------------------

! -   ARGUMENTS DE SORTIE.
!     --------------------

! - NOM DES VARIABLES DE LA PHYSIQUE (PAR ORDRE ALPHABETIQUE DANS CHAQUE
!   CATEGORIE).

! - 1D (DIAGNOSTIQUE) .

! PQCLS      : SORTIE DIAGNOSTIQUE DE L'HUMIDITE SPECIFIQUE A HTQ METEO.
! PRHCLS     : SORTIE DIAGNOSTIQUE DE L'HUMIDITE RELATIVE A HTQ METEO.
! PTCLS      : SORTIE DIAGNOSTIQUE DE LA TEMPERATURE A HTQ METEO.
! PUCLS      : SORTIE DIAGNOSTIQUE DU VENT EN X A HUV METEO.
! PVCLS      : SORTIE DIAGNOSTIQUE DU VENT EN Y A HUV METEO.
! PNUCLS     : SORTIE DIAGNOSTIQUE DU VENT NEUTRE EN X A HUV METEO.
! PNVCLS     : SORTIE DIAGNOSTIQUE DU VENT NEUTRE EN Y A HUV METEO.
! PZPCLS     : SORTIE DIAGNOSTIQUE DE PRESSION A HTQ METEO.

!-----------------------------------------------------------------------

! -   ARGUMENTS IMPLICITES.
!     ---------------------

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!      92-05, J.F. Geleyn.

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      2008-11, C.Payan, Neutral Wind.
!      K. Yessad (Jul 2009): remove CDLOCK + some cleanings
!      2009-09, Correction of acntcls under LZ0HSREL - J.F. Gueremy
!      R. Brozkova   17-Nov-2014 Creation of ACTKECLS from ACNTCLS.
!      M. Dian          May-2016 New 2m interpolation in stable case.
!      J. Masek         Sep-2016 Correct interpolation when lowest model
!                                level is below observation height.
!      J. Masek         Sep-2018 Always use drag coefficient based on
!                                effective dynamical roughness.
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY   , ONLY : YRPHY
USE YOMCST   , ONLY : RV       ,RCPD     ,RCPV     ,RETV     ,&
 & RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,&
 & RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,&
 & RGAMS    ,RALPD    ,RBETD    ,RGAMD  
USE YOMPHY0  , ONLY : YRPHY0
USE YOMPHY1  , ONLY : YRPHY1

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRS(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCD(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCDN(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCDNH(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCH(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCPS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHI(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHIT(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPHIV(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSTAB(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQCLS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRHCLS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTCLS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUCLS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVCLS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNUCLS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PNVCLS(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZPCLS(KLON) 

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLON,JLEV
INTEGER(KIND=JPIM) :: ILEVT(KLON)  ! nearest full level above t, q measurement
INTEGER(KIND=JPIM) :: ILEVV(KLON)  ! nearest full level above wind measurement

REAL(KIND=JPRB) :: ZBD, ZBH, ZBN, ZBNH, ZCORS, ZCORU, ZCPVMD,&
 & ZDELTA, ZEW, ZIV, ZLOGS, ZLOGU, ZRS, ZRU, ZAH, ZSECU, ZDBHX, ZDBHN,&
 & ZCORSG, ZCORSK, ZCORSI, ZIDZDBH, ZWEIGHT,&
 & ZAUX, ZEPS1, ZEPS2, ZDS, ZGL, ZGZ0H
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "fcttrm.func.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ACTKECLS',0,ZHOOK_HANDLE)
ASSOCIATE(VKARMN=>YRPHY0%VKARMN, C3TKEFREE=>YRPHY0%C3TKEFREE, &
 & LBLVAR=>YRPHY%LBLVAR, LNEIGE=>YRPHY%LNEIGE, &
 & LCLS_HS=>YRPHY1%LCLS_HS,ACLS_HS=>YRPHY1%ACLS_HS)
!-----------------------------------------------------------------------

!*
!     ------------------------------------------------------------------
!     I - CONSTANTES AUXILIAIRES.

!         AUXILIARY CONSTANTS.

ZCPVMD=RCPV-RCPD

#ifdef PARKIND1_SINGLE
ZEPS1=1.E-35_JPRB             ! protection against division by zero
#else
ZEPS1=1.E-80_JPRB             ! protection against division by zero
#endif
ZEPS2=SQRT(EPSILON(1._JPRB))  ! protection of LOG(1 + X)
ZSECU=400._JPRB               ! maximum argument of EXP() function

ZAH=35.0_JPRB
ZDBHN=400._JPRB
ZDBHX=800._JPRB
ZIDZDBH=1.0_JPRB/(ZDBHX-ZDBHN)

!*
!     ------------------------------------------------------------------
!     II - INTERPOLATION.

!          FIND INTERPOLATION INTERVALS.
DO JLEV=1,KLEV
  DO JLON=KIDIA,KFDIA
    IF ( PDPHIT(JLON) <= PDPHI(JLON,JLEV) ) ILEVT(JLON)=JLEV
    IF ( PDPHIV(JLON) <= PDPHI(JLON,JLEV) ) ILEVV(JLON)=JLEV
  ENDDO
ENDDO

!          INTERPOLATION.

DO JLON=KIDIA,KFDIA

  !     CALCULS PREPARATOIRES.
  !     PREPARATORY CALCULATIONS.

  ZBN=VKARMN/SQRT(PCDN(JLON))
  ZBNH=C3TKEFREE*VKARMN*SQRT(PCDN(JLON))/PCDNH(JLON)
  ZBD=VKARMN/SQRT(PCD(JLON))
  ZBH=C3TKEFREE*VKARMN*SQRT(PCD(JLON))/PCH(JLON)
  ZRU=PDPHIV(JLON)/PDPHI(JLON,KLEV)
  ZRS=PDPHIT(JLON)/PDPHI(JLON,KLEV)

  ! neutrality term for wind and dry static energy
  ZLOGU=LOG(1.0_JPRB+ZRU*(EXP(ZBN)-1.0_JPRB))
  ZLOGS=LOG(1.0_JPRB+ZRS*(EXP(ZBNH)-1.0_JPRB))

  ! correction term for wind
  ZCORU=PSTAB(JLON)*ZRU*(ZBN-ZBD)+(1.0_JPRB-PSTAB(JLON))*LOG(1.0_JPRB+ZRU &
   & *(EXP(MAX(0.0_JPRB,ZBN-ZBD))-1.0_JPRB))

  ! correction term for dry static energy
  IF ( .NOT.LCLS_HS ) THEN
    ! stable case: mix of Geleyn 1988 and Kullmann 2009 solutions (oscillates)
    ZBH=MIN(ZBH,ZBNH+ZSECU*ZAH)
    ZCORSG=-ZRS*(ZBH-ZBNH)
    ZCORSK=-ZAH*LOG(1.0_JPRB+ZRS*(EXP(MAX(0.0_JPRB,(ZBH-ZBNH)/ZAH))-1.0_JPRB))
    ZWEIGHT=(MAX(ZDBHN,MIN(ZDBHX,ZBH-ZBNH))-ZDBHN)*ZIDZDBH
    ZWEIGHT=(3.0_JPRB-2.0_JPRB*ZWEIGHT)*ZWEIGHT*ZWEIGHT
    ZCORSI=ZWEIGHT*ZCORSG+(1.0_JPRB-ZWEIGHT)*ZCORSK
  ELSEIF ( ACLS_HS == 0._JPRB ) THEN
    ! stable case: Geleyn 1988 solution
    ZCORSI=ZRS*(ZBNH-ZBH)
  ELSE
    ! stable case: revised Kullmann 2009 solution
    ZDS=PCP(JLON,KLEV)*PT(JLON,KLEV)+PDPHI(JLON,KLEV)-PCPS(JLON)*PTS(JLON)
    ZGL=PCPS(JLON)*PTS(JLON)*PCD(JLON)*SQRT(PCD(JLON))*             &
     & (PU(JLON,KLEV)*PU(JLON,KLEV)+PV(JLON,KLEV)*PV(JLON,KLEV))/   &
     & (VKARMN*PCH(JLON)*MAX(ZDS,ZEPS1))        ! g.L
    ZGZ0H=PDPHI(JLON,KLEV)/(EXP(ZBNH)-1._JPRB)  ! g.z_0H
    ZAUX=MAX(ZEPS2,PDPHI(JLON,KLEV)*ACLS_HS/(ACLS_HS*ZGZ0H+ZGL))
    ZCORSI=(ZBNH-ZBH)*                                              &
     & LOG(1._JPRB+ZAUX*PDPHIT(JLON)/PDPHI(JLON,KLEV))/LOG(1._JPRB+ZAUX)
  ENDIF
  ZCORS=PSTAB(JLON)*ZCORSI+(1.0_JPRB-PSTAB(JLON))*LOG(1.0_JPRB+ZRS &
   & *(EXP(MAX(0.0_JPRB,ZBNH-ZBH))-1.0_JPRB))

  ! interpolation of wind components
  IF ( ILEVV(JLON) == KLEV ) THEN

    ! interpolation between lowest full level and surface
    ZIV=MAX(0.0_JPRB,MIN(1.0_JPRB,(ZLOGU-ZCORU)/ZBD))
    PUCLS(JLON)=PU(JLON,KLEV)*ZIV
    PVCLS(JLON)=PV(JLON,KLEV)*ZIV

  ELSE

    ! interpolation between full levels
    ZIV=(PDPHIV(JLON)-PDPHI(JLON,ILEVV(JLON)))/ &
     & (PDPHI(JLON,ILEVV(JLON)+1)-PDPHI(JLON,ILEVV(JLON)))
    PUCLS(JLON)=PU(JLON,ILEVV(JLON))+ &
     & ZIV*(PU(JLON,ILEVV(JLON)+1)-PU(JLON,ILEVV(JLON)))
    PVCLS(JLON)=PV(JLON,ILEVV(JLON))+ &
     & ZIV*(PV(JLON,ILEVV(JLON)+1)-PV(JLON,ILEVV(JLON)))

  ENDIF

  ! neutral wind components
  ZIV=MAX(0.0_JPRB,ZLOGU/ZBD)
  PNUCLS(JLON)=PU(JLON,KLEV)*ZIV
  PNVCLS(JLON)=PV(JLON,KLEV)*ZIV

  ! interpolation of thermodynamic variables
  IF (LBLVAR) THEN

    ! copy values from lowest full level

    PQCLS(JLON)=PQ(JLON,KLEV)
    PTCLS(JLON)=PT(JLON,KLEV)

  ELSEIF ( ILEVT(JLON) == KLEV ) THEN

    ! interpolation between lowest full level and surface

    ! specific humidity and temperature
    ZIV=MAX(0.0_JPRB,MIN(1.0_JPRB,(ZLOGS-ZCORS)/ZBH))
    PQCLS(JLON)=PQS(JLON)+ZIV*(PQ(JLON,KLEV)-PQS(JLON))
    PTCLS(JLON)=(PCPS(JLON)*PTS(JLON)+ZIV*(PCP(JLON,KLEV)&
     & *PT(JLON,KLEV)-PCPS(JLON)*PTS(JLON)+PDPHI(JLON,KLEV))&
     & -PDPHIT(JLON))/(RCPD+ZCPVMD*PQCLS(JLON))

    ! pressure
    PZPCLS(JLON)=PAPRS(JLON,KLEV)+ZRS*(PAPRSF(JLON,KLEV)-PAPRS(JLON,KLEV))

  ELSE

    ! interpolation between full levels

    ! specific humidity and temperature
    ZIV=(PDPHIT(JLON)-PDPHI(JLON,ILEVT(JLON)))/ &
     & (PDPHI(JLON,ILEVT(JLON)+1)-PDPHI(JLON,ILEVT(JLON)))
    PQCLS(JLON)=PQ(JLON,ILEVT(JLON))+ &
     & ZIV*(PQ(JLON,ILEVT(JLON)+1)-PQ(JLON,ILEVT(JLON)))
    PTCLS(JLON)=(PCP(JLON,ILEVT(JLON))*PT(JLON,ILEVT(JLON))+ &
     & PDPHI(JLON,ILEVT(JLON))+ZIV*(PCP(JLON,ILEVT(JLON)+1)* &
     & PT(JLON,ILEVT(JLON)+1)+PDPHI(JLON,ILEVT(JLON)+1)-     &
     & PCP(JLON,ILEVT(JLON))*PT(JLON,ILEVT(JLON))-           &
     & PDPHI(JLON,ILEVT(JLON))))/(RCPD+ZCPVMD*PQCLS(JLON))

   ! pressure
   PZPCLS(JLON)=PAPRSF(JLON,ILEVT(JLON))+ &
    & ZIV*(PAPRSF(JLON,ILEVT(JLON)+1)-PAPRSF(JLON,ILEVT(JLON)))

  ENDIF

  ! relative humidity
  IF (LNEIGE) THEN
    ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-PTCLS(JLON)))
  ELSE
    ZDELTA=0.0_JPRB
  ENDIF
  ZEW=FOEW(PTCLS(JLON),ZDELTA)
  PRHCLS(JLON)=(PZPCLS(JLON)*PQCLS(JLON)*(RETV+1.0_JPRB))/&
   & (ZEW*(1.0_JPRB+RETV*PQCLS(JLON)))
ENDDO

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ACTKECLS',1,ZHOOK_HANDLE)
END SUBROUTINE ACTKECLS
