SUBROUTINE CO2SLICING(KSENSOR,KEND,KPTNAV,PPRES,PANGL,PANGLA,&
 & PANGS,PANGSA,KSURF,KSAT,KCHPF,KCHID,KNCHU,PROF,&
 & PT2SAT,PH2SAT,PPSSAT,PUSSAT,PVSSAT,PTSKIN,PCTOP,PCAMT,&
 & PEMIS,PTAU,POBS,PRADM,PTBM,PRADOV,&
 & PLAT,PLON,POROG,PCT,PEM)
!****** CLDCO2 * - CALCUL DE LA PRESSION AU SOMMET DES NUAGES ET L'EMISSIVITE
!                  EFFECTIVE A PARTIR DES DONNEES SATELLITAIRES
!       Externes.
!       ---------
!           RTTOV : modele de transfert radiatif RTTOV
!           GETCPARAM
!       Methode.
!       --------
!           Methode CO2 slicing d'apres Menzel and Stewart (1983)
!       Auteur.
!       -------
!           M. Dahoui  (03/2003) a partir d'une version originale ecrite par
!               L. Lavanant (CMS/Meteo-France)
!       Proprietaire du code.
!       ---------------------
!           Meteo-France
!       Modifications
!       -------------
!       V.Guidard    08.Jul.2009   Cleaning (variables from sat) and mod. call to RTTOV_EC
!       R. El Khatib 27-Jul-2009 Interface to rttov_ec
!       N. Bormann   08-Mar-2011 RTTOV-10
!       V.Guidard    Summer-2012 Merge co2cldairs and co2cldiasi into a generic routine
!       C. Lupu      19-Nov-2014  Updates to sensors and platform lists from rttov_consts
!       C. Lupu      20-Nov-2014  Update RTTOV error checking
!       A. Geer      07-Aug-2015  Pre-OOPS cleaning. Apparently this routine unused?
!----------------------------------------------------------------------------------------
USE YOMLUN    , ONLY : NULERR
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMDIMO   , ONLY : NMXTCHU
USE YOMSATS   , ONLY : NJPPF, AIRSCHAN, M__NUMAIRSCHANS,&
 & IASICHAN, M__NUMIASICHANS 
USE RTTOV_CONST, ONLY : INST_ID_AIRS, INST_ID_IASI
USE SATS_MIX  , ONLY : NLSAT
USE RTTOV_EC_MOD, ONLY : RTTOV_EC_OPTS
USE RTTOV_CONST, ONLY : ERRORSTATUS_FATAL

IMPLICIT NONE

REAL(KIND=JPRB), INTENT(IN), DIMENSION(NLSAT) :: PPRES   ! Pression aux niveaux RTTOV
INTEGER(KIND=JPIM), INTENT(IN)   :: KPTNAV   ! Nombre de constituees dans les profils
INTEGER(KIND=JPIM), INTENT(IN)   :: KEND     ! Nombre de profils
INTEGER(KIND=JPIM), INTENT(IN)   :: KSENSOR  ! Sensor Id
INTEGER(KIND=JPIM), INTENT(IN)   :: KSAT     ! Nombre des satellites
INTEGER(KIND=JPIM), INTENT(IN)   :: KCHPF    ! Nombre de profils*radiances en entree
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND) :: PANGL,PANGS
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND) :: PANGLA,PANGSA
INTEGER(KIND=JPIM), INTENT(IN), DIMENSION(NJPPF*NMXTCHU) :: KCHID
INTEGER(KIND=JPIM), INTENT(IN), DIMENSION(KEND)         :: KSURF
INTEGER(KIND=JPIM), INTENT(IN), DIMENSION(KEND)          :: KNCHU    ! tableau du nb de radiances par profil
REAL(KIND=JPRB), INTENT(IN), DIMENSION(NLSAT,KPTNAV,KEND) :: PROF    ! Profils d'entree de RTTOV
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND)   :: PT2SAT !2m-temperature
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND)   :: PH2SAT !2m-humidity
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND)   :: PPSSAT !Surface pressure
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND)   :: PUSSAT !10m u wind
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND)   :: PVSSAT !10m v wind
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND)   :: PCTOP  !Cloud top pressure
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND)   :: PCAMT  !Cloud amount
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND)   :: PTSKIN  ! Surface skin temperature for RTTOV
REAL(KIND=JPRB),INTENT(IN), DIMENSION(NJPPF*NMXTCHU)     :: PEMIS
REAL(KIND=JPRB), INTENT(IN), DIMENSION(NLSAT,KCHPF)      :: PTAU     ! Transmittance totale
REAL(KIND=JPRB),INTENT(IN), DIMENSION(NJPPF*NMXTCHU)     :: POBS
REAL(KIND=JPRB), INTENT(IN), DIMENSION(NJPPF*NMXTCHU)    :: PRADM    ! rad claires calculees
REAL(KIND=JPRB), INTENT(IN), DIMENSION(NJPPF*NMXTCHU)    :: PTBM     ! TB claires calculees
REAL(KIND=JPRB), INTENT(IN), DIMENSION(NLSAT,KCHPF)  :: PRADOV   ! Radiances aux niveaux pression
REAL(KIND=JPRB), INTENT(IN), DIMENSION(KEND) :: PLAT,PLON,POROG

! SORTIES :
! ---------
REAL(KIND=JPRB), INTENT(OUT), DIMENSION(KEND)            :: PCT ! Pression au sommet des nuages
REAL(KIND=JPRB), INTENT(OUT), DIMENSION(KEND)            :: PEM ! Emissivite effective finale

! VARIABLES LOCALES :
! -------------------
REAL(KIND=JPRB), ALLOCATABLE    :: ZPRADCLR(:)      ! Radiances claires
REAL(KIND=JPRB), ALLOCATABLE    :: ZPRADOV(:,:)     ! Radiances aux niveaux pression
REAL(KIND=JPRB), ALLOCATABLE    :: ZTB(:)           ! Temperatures de brillances calculees
REAL(KIND=JPRB), ALLOCATABLE    :: ZTAU(:,:)        ! Transmittance totale
REAL(KIND=JPRB), ALLOCATABLE    :: ZTM(:,:)         ! Profil de temperature modele
REAL(KIND=JPRB), ALLOCATABLE    :: ZTBCLR(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZRADCLR(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZTBTOT(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZRADTOT(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZRADCLD(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZRADCLDLEV(:,:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZVAROUT(:,:)

REAL(KIND=JPRB), ALLOCATABLE    :: ZTBOBS(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZRADOBS(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZRAPG(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZDRAP(:,:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZPRES(:,:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZALT(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZDTAU(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZDB(:)
REAL(KIND=JPRB), ALLOCATABLE    :: ZTP(:)
REAL(KIND=JPRB)                 :: ZRAPD,ZCLDEMS
REAL(KIND=JPRB) :: ZTSTORE

INTEGER(KIND=JPIM)              :: IFMV_CHN
INTEGER(KIND=JPIM)              :: INBCAN    ! Nombre de canaux CO2
INTEGER(KIND=JPIM), DIMENSION(:), ALLOCATABLE :: ISETCAN
INTEGER(KIND=JPIM),ALLOCATABLE    ::ICHID(:)
INTEGER(KIND=JPIM),ALLOCATABLE    ::IPFID(:)
REAL(KIND=JPRB), DIMENSION(KEND)  :: ZCTOP  !Cloud top pressure
REAL(KIND=JPRB), DIMENSION(KEND)  :: ZCAMT  !Cloud amount
REAL(KIND=JPRB), ALLOCATABLE                 :: ZPRAD(:),ZTAUSFC(:),ZEMIS(:)
INTEGER(KIND=JPIM), ALLOCATABLE              :: INCH(:)
INTEGER(KIND=JPIM), ALLOCATABLE              :: JL_PN(:)
INTEGER(KIND=JPIM)                           :: IFAIL
REAL(KIND=JPRB), ALLOCATABLE                 :: ZCOEF_FF_CWN(:)
REAL(KIND=JPRB), ALLOCATABLE                 :: ZCOEF_FF_BCO(:)
REAL(KIND=JPRB), ALLOCATABLE                 :: ZCOEF_FF_BCS(:)
REAL(KIND=JPRB), ALLOCATABLE                 :: ZCOEF_PLANCK1(:)
REAL(KIND=JPRB), ALLOCATABLE                 :: ZCOEF_PLANCK2(:)
INTEGER(KIND=JPIM)                           :: INCHPF! Nb de tr ds le co2slicing
INTEGER(KIND=JPIM)                           :: I,IC, J, JLEV,J_MAX(KEND)
INTEGER(KIND=JPIM)                           :: ICHAN,ICPT
INTEGER(KIND=JPIM)                           :: JTOPLEVELS
REAL(KIND=JPRB), ALLOCATABLE                 :: ZFC(:,:)
REAL(KIND=JPRB)                              :: ZNMSEUIL
REAL(KIND=JPRB)                              :: ZDMIN, ZSEUILDIFFRAD, ZTEMPO
REAL(KIND=JPRB)                              :: ZB1, ZB2
REAL(KIND=JPRB), PARAMETER                   :: C1=1.191044E-05
REAL(KIND=JPRB), PARAMETER                   :: C2=1.438769
REAL(KIND=JPRB), ALLOCATABLE           :: ZWAVEN(:)
REAL(KIND=JPRB), ALLOCATABLE           :: ZWK(:)            ! Poids
REAL(KIND=JPRB)                        :: ZWKMAX           ! Poid maximal
REAL(KIND=JPRB)                        :: ZPOIDS
TYPE(RTTOV_EC_OPTS) :: EC_OPTS

REAL(KIND=JPRB)                        :: ZHOOK_HANDLE

#include "getcoef_field.h"

#include "abor1.intfb.h"
#include "rttov_ec.h"

  IF (LHOOK) CALL DR_HOOK('CO2SLICING',0,ZHOOK_HANDLE)

  EC_OPTS%LINTERP        = .FALSE.

  ! Initialisations
  ! ---------------

  SELECT CASE (KSENSOR)
     CASE(INST_ID_AIRS)
        INBCAN=120
        ALLOCATE(ISETCAN(INBCAN))
        ISETCAN = (/   &
             & 1,6,7,10,11,15,16,17,20,21,22,24,27,28,30,36,39,40,&  ! chan   1 ->  18
             & 42,51,52,54,55,56,59,62,63,68,69,71,72,73,74,75,76,&  ! chan  19 ->  35
             & 77,78,79,80,82,83,84,86,92,93,98,99,101,104,105,   &  ! chan  36 ->  50
             & 108,110,111,113,116,117,123,124,128,129,138,139,   &  ! chan  51 ->  62
             & 144,145,150,151,156,157,159,162,165,168,169,170,   &  ! chan  63 ->  74
             & 172,173,174,175,177,179,180,182,185,186,190,192,   &  ! chan  75 ->  86
             & 198,201,204,207,210,215,216,221,226,227,232,252,   &  ! chan  87 ->  98
             & 253,256,257,261,262,267,272,295,299,305,310,       &  ! chan  99 -> 109
             & 321,333,338,355,362,375,475,484,497,528,787/)         ! chan 110 -> 120
        ZNMSEUIL=0.3
        ZSEUILDIFFRAD=0.
     CASE(INST_ID_IASI)
        INBCAN=36
        ALLOCATE(ISETCAN(INBCAN))
        ISETCAN = (/   &
             &  49,159,167,170,161,173,193,199,205,212,217,219,&     ! chan   1 ->  12
             & 226,230,236,239,242,243,246,249,252,262,265,335,&     ! chan  13 ->  24
             & 377,379,371,389,381,559,428,404,416,434,457,867/)     ! chan  25 ->  36
        ZNMSEUIL=0.5
        ZSEUILDIFFRAD=0.5
     CASE DEFAULT
        WRITE(NULERR,*) "CO2SLICING: KSENSOR=",KSENSOR
        CALL ABOR1("CO2SLICING CALLED WITH UNAPPROPRIATE SENSOR")
  END SELECT

  CALL GETCOEF_FIELD(KMSAT=KSENSOR, KFMV_CHN=IFMV_CHN)

  ALLOCATE(ZCOEF_FF_CWN(IFMV_CHN))
  ALLOCATE(ZCOEF_FF_BCO(IFMV_CHN))
  ALLOCATE(ZCOEF_FF_BCS(IFMV_CHN))
  ALLOCATE(ZCOEF_PLANCK1(IFMV_CHN))
  ALLOCATE(ZCOEF_PLANCK2(IFMV_CHN))

  CALL GETCOEF_FIELD(KMSAT=KSENSOR, KFMV_CHN=IFMV_CHN, PFF_CWN=ZCOEF_FF_CWN, PFF_BCO=ZCOEF_FF_BCO,&
   & PFF_BCS=ZCOEF_FF_BCS, PPLANCK1=ZCOEF_PLANCK1, PPLANCK2=ZCOEF_PLANCK2)

  INCHPF=INBCAN*KEND
  ALLOCATE (ICHID(INCHPF))
  ALLOCATE (IPFID(INCHPF))
  ALLOCATE (ZPRADCLR(INCHPF))
  ALLOCATE (ZPRADOV(NLSAT,INCHPF))
  ALLOCATE (ZTB(INCHPF))
  ALLOCATE (ZTM(KEND,NLSAT))
  ALLOCATE (ZTBOBS(INCHPF))
  ALLOCATE (ZRADOBS(INCHPF))
  ALLOCATE (ZEMIS(INCHPF))
  ALLOCATE (ZTAU(NLSAT,INCHPF))
  ALLOCATE (ZDTAU(INBCAN))
  ALLOCATE (ZDB(INBCAN))
  ALLOCATE (ZTP(INBCAN))
  ALLOCATE (ZWAVEN(INBCAN))
  ALLOCATE (ZFC(INCHPF,NLSAT))
  ALLOCATE (INCH(KEND))
  ALLOCATE (ZPRES(NLSAT,KEND))


!    Methode CO2-slicing
!    -------------------

ZFC(:,:)=-9999.
PCT(:)=-9999.
PEM(:)=0.
ZCTOP=PCTOP
ZCAMT=PCAMT
ICPT=0
PACKET_LOOP0: DO I=1,KEND
  ZTM(I,:)=PROF(:,1,I)
  INCH(I)=INBCAN
  DO J=1,INBCAN
    SELECT CASE (KSENSOR)
    CASE(INST_ID_AIRS)
      DO IC=1, M__NUMAIRSCHANS
        IF (AIRSCHAN(IC) == ISETCAN(J)) THEN
          ICHAN=IC
          EXIT
        ENDIF
     ENDDO
    CASE(INST_ID_IASI)
      DO IC=1, M__NUMIASICHANS
        IF (IASICHAN(IC) == ISETCAN(J)) THEN
          ICHAN=IC
          EXIT
        ENDIF
      ENDDO
    ENDSELECT
    ICHID(INBCAN*(I-1)+J)=ICHAN !! ISETCAN(J)
    IPFID(INBCAN*(I-1)+J)=I
    ZWAVEN(J)=ZCOEF_FF_CWN(ICHAN)
    DO IC=1,KNCHU(I)
      IF (ICHAN == KCHID(IC+ICPT)) THEN
        ZTBOBS(J+(I-1)*INBCAN)=POBS(IC+ICPT)
        ZPRADCLR(J+(I-1)*INBCAN)=PRADM(IC+ICPT)
        ZTB(J+(I-1)*INBCAN)=PTBM(IC+ICPT)
        ZEMIS(J+(I-1)*INBCAN)=PEMIS(IC+ICPT)
        ZTAU(:,J+(I-1)*INBCAN)=PTAU(:,IC+ICPT)
        ZPRADOV(:,J+(I-1)*INBCAN)=PRADOV(:,IC+ICPT)
        IF ((POBS(IC+ICPT)>400).OR.(POBS(IC+ICPT)<100.)) &
             & CALL ABOR1('CO2SLICING: OBS out of bounds')
      ENDIF
    ENDDO
    ZTSTORE=ZCOEF_FF_BCO(ICHAN)+ZCOEF_FF_BCS(ICHAN)*ZTBOBS(J+(I-1)*INBCAN)
    IF (ABS(ZTSTORE)<0.000001) CALL ABOR1('CO2SLICING: ZTSTORE NEAR ZERO')
    ZTEMPO=EXP(ZCOEF_PLANCK2(ICHAN)/ZTSTORE)-1.0_JPRB
    IF (ABS(ZTEMPO)<0.000001)  CALL ABOR1('CO2SLICING: EXP() NEAR ZERO')
    ZRADOBS(J+(I-1)*INBCAN)=ZCOEF_PLANCK1(ICHAN)/ZTEMPO
  ENDDO
  ICPT=ICPT+KNCHU(I)
ENDDO PACKET_LOOP0

DO JLEV=1,NLSAT
   ZFC(:,JLEV) = ZPRADCLR(:) - ZPRADOV(JLEV,:)
ENDDO

DEALLOCATE (ZPRADOV)

!     1. Calcul du rapport gauche de l'Eq
!     -----------------------------------

ALLOCATE (ZRAPG(INBCAN-1))
ALLOCATE (ZDRAP(INBCAN-1,NLSAT))
ALLOCATE (ZALT(INBCAN))
ALLOCATE (JL_PN(INBCAN-1))
ALLOCATE (ZWK(INBCAN-1))

PACKET_LOOP1: DO I=1,KEND
  ZRAPG(:)=-9999.
  PCT(I)=-9999.
  ZDRAP(:,:)=9999.
  JL_PN(:)=-9999
  ZALT(:)=-9999.
  ZWK(:)=0.

  DO J=1, INBCAN-1
   IF ( ABS(ZTB(I*INBCAN)-ZTBOBS(I*INBCAN)) > ZNMSEUIL ) THEN 
      ! Pour ce double test dans le cas de AIRS et pas de IASI ?
      !& .AND. ABS(ZTB(J+(I-1)*INBCAN)-ZTBOBS(J+(I-1)*INBCAN)) > ZNMSEUIL ) THEN
      ZRAPG(J) = (ZPRADCLR(J+(I-1)*INBCAN)-ZRADOBS(J+(I-1)*INBCAN))/(ZPRADCLR(I*INBCAN)-ZRADOBS(I*INBCAN))
   ENDIF
  ENDDO
!     2. Calcul du rapport droit de l'Eq et de la diffrence des deux rapports
!     -----------------------------------------------------------------------
  DO J=1, INBCAN-1
    DO JLEV=16, NLSAT-1
      IF ( (ZFC(J+(I-1)*INBCAN,JLEV) > 0.) .AND. (ZFC(I*INBCAN,JLEV) > 0.)    &
         & .AND. ZRAPG(J) > -9000. ) THEN
         ZRAPD=ZFC(J+(I-1)*INBCAN,JLEV)/ZFC(INBCAN*I,JLEV)
         ZDRAP(J,JLEV)=ZRAPG(J)-ZRAPD
      ENDIF
    ENDDO
  ENDDO
!     3. Minimisation
!     ---------------
  DO J=1, INBCAN-1
     ZDMIN=MINVAL(ABS(ZDRAP(J,:)))
     IF ( ZDMIN < 9000. )  THEN
        DO JLEV=16, NLSAT-1
           IF ( ABS(ZDRAP(J,JLEV)) == ZDMIN ) THEN
              ZALT(J)=PPRES(JLEV)
              JL_PN(J)=JLEV
           ENDIF
        ENDDO
     ENDIF
  ENDDO
!      4. Calcul des poids
!     -------------------
  DO J=1, INBCAN-1
     IF ( ZALT(J) > -9000. ) THEN
        ! Les deux lignes suivantes seulement pour IASI, pourquoi ?
        SELECT CASE (KSENSOR)
        CASE(INST_ID_AIRS)
          ZCLDEMS = 1.0
        CASE(INST_ID_IASI)
          ZCLDEMS=(ZPRADCLR(J+(I-1)*INBCAN)-ZRADOBS(J+(I-1)*INBCAN))/(ZFC(J+(I-1)*INBCAN,JL_PN(J)))
        END SELECT
        IF ((ZCLDEMS>-0.1).AND.(ZCLDEMS<1.1)) THEN

           ZDTAU(J)=ZTAU(JL_PN(J)-1,J+(I-1)*INBCAN)-ZTAU(JL_PN(J),J+(I-1)*INBCAN)
           ZB1=C1*C2*ZWAVEN(J)**4
           ZB2=EXP(C2*ZWAVEN(J)/ZTM(I,JL_PN(J)))
           ZDB(J)=ZB1*ZB2/(ZTM(I,JL_PN(J))*(ZB2-1))**2
           ZTP(J)=(ZTM(I,JL_PN(J)-1) - ZTM(I,JL_PN(J)+1))/LOG(PPRES(JL_PN(J)-1)/PPRES(JL_PN(J)+1))

           ZDTAU(INBCAN) = ZTAU(JL_PN(J)-1,I*INBCAN)-ZTAU(JL_PN(J),I*INBCAN)
           ZB1=C1*C2*ZWAVEN(INBCAN)**4
           ZB2=EXP(C2*ZWAVEN(INBCAN)/ZTM(I,JL_PN(J)))
           ZDB(INBCAN)=ZB1*ZB2/(ZTM(I,JL_PN(J))*(ZB2-1))**2
           IF ( ZFC(I*INBCAN,JL_PN(J)) > 0. ) THEN
              ZWK(J)=ZTP(J)*(ZDTAU(J)*ZDB(J)*ZFC(I*INBCAN,JL_PN(J)) - &
                   & ZDTAU(INBCAN)*ZDB(INBCAN)*ZFC(J+(I-1)*INBCAN,JL_PN(J)))/   &
                   & ZFC(I*INBCAN,JL_PN(J))**2
           ENDIF
        ENDIF
     ENDIF
  ENDDO


  ZWKMAX = MAXVAL(ABS(ZWK))
  DO J=1, INBCAN-1
     IF (ZWKMAX == ZWK(J)) J_MAX(I)=JL_PN(J)
     IF ( ZWK(J) < 0.3*ZWKMAX)  ZWK(J)=0
  ENDDO

  PCT(I)=0
  ZPOIDS=0

  DO J=1, INBCAN-1
     IF ( ZALT(J) > -9000. .AND. ZWK(J) > 0. ) THEN
        PCT(I) = PCT(I) + ZALT(J)*ZWK(J)**2
        ZPOIDS  = ZPOIDS + ZWK(J)**2
     ENDIF
  ENDDO
  IF ( ZPOIDS > 0 ) THEN
     PCT(I) = PCT(I)/ZPOIDS
  ELSE
     PCT(I) = -9999.
  ENDIF
!      5.  Traitement de la pression du sommet des nuages
!          et Calcul de l'emissivite
!      --------------------------------------------------
  IF ( PCT(I) > -9999. ) THEN
     ZCTOP(I)=PCT(I)
     ZCAMT(I)=1.0      ! corps noir
  ENDIF
ENDDO PACKET_LOOP1

DEALLOCATE(ZDB,ZTP,ZWAVEN,ZDTAU,ZTM)

ALLOCATE (ZPRAD(INCHPF))
ALLOCATE (ZTAUSFC(INCHPF))
ALLOCATE (ZTBCLR(INCHPF))
ALLOCATE (ZRADCLR(INCHPF))
ALLOCATE (ZTBTOT(INCHPF))
ALLOCATE (ZRADTOT(INCHPF))
ALLOCATE (ZRADCLD(INCHPF))
ALLOCATE (ZRADCLDLEV(NLSAT,INCHPF))
ALLOCATE (ZVAROUT(4,INCHPF))

DO J = 1, KEND
  ZPRES(:,J) = PPRES(:)
ENDDO
! Appel de RTTOV pour le calcul de l'emissivite
JTOPLEVELS=0
CALL RTTOV_EC(IFAIL, KSAT, INCHPF, KEND, NLSAT, JTOPLEVELS, KPTNAV,  &
   &    ICHID, IPFID,                                         &
   &    ZPRES, PROF, PT2SAT,PH2SAT,PPSSAT,PUSSAT,PVSSAT,      &
   &    ZCTOP, ZCAMT, PTSKIN, KSURF, ZEMIS,                   &
   &    PANGL, PANGLA, PANGS, PANGSA, PLAT, PLON,POROG,       &
   &    EC_OPTS,                           &
   &    ZTBCLR, ZRADCLR, ZTBTOT, ZRADTOT, ZRADCLD, ZRADCLDLEV,&
   &    ZTAU, ZTAUSFC, .FALSE., ZTBOBS, ZVAROUT) 

      IF ( IFAIL >= ERRORSTATUS_FATAL) THEN
         WRITE(*,*) 'ERREUR DANS RTTOV ', IFAIL
         CALL EXIT(1)
      ENDIF

DEALLOCATE(ZTAUSFC,ZEMIS)

ZPRAD(:) = ZRADTOT(:)

! Emissivity computation

PACKET_LOOP2: DO I=1,KEND
      IF ( PCT(I) > -9999. ) THEN
       IF ( ABS(ZPRAD(I*INBCAN)-ZPRADCLR(I*INBCAN)) > ZSEUILDIFFRAD ) THEN
         PEM(I)=(ZRADOBS(I*INBCAN)-ZPRADCLR(I*INBCAN))/  &
         & (ZPRAD(I*INBCAN)-ZPRADCLR(I*INBCAN))
       ENDIF
      ENDIF
!     Test d'incoherences eventuelles et definition du flag nuage
!     ----------------------------------------------------------
! Clear Pixel
!    CLDFLG(I)=1
! Rejected pixel
    IF ( PCT(I) <  0. ) THEN
!     PCT(I)=-999.0_JPRB
     PCT(I)=500.0_JPRB
     PEM(I)=0.0_JPRB
!     CLDFLG(I)=0
    ENDIF

    IF ( PCT(I) > 900._JPRB .OR. PEM(I) < 0._JPRB ) THEN
       IF ( ZRADOBS(I*INBCAN)-ZPRADCLR(I*INBCAN) > -1.5  .AND. &
           & ZRADOBS(I*INBCAN)-ZPRADCLR(I*INBCAN) < 3.0 ) THEN
          PCT(I)=500.0_JPRB
          PEM(I)=0.0_JPRB
!          CLDFLG(I)=0
       ENDIF
    ENDIF
    IF ( PEM(I) < 0. ) PEM(I)=0._JPRB
    IF ( PEM(I) > 1. ) PEM(I)=1._JPRB

ENDDO PACKET_LOOP2

DEALLOCATE(ZTAU,ZPRADCLR,ZPRAD,ZTB)
DEALLOCATE(ZTBOBS,ZRADOBS)
DEALLOCATE(ZRAPG,ZDRAP,ZALT,JL_PN,ZWK)
DEALLOCATE(INCH,ZPRES,ISETCAN)
DEALLOCATE(ZCOEF_FF_CWN, ZCOEF_FF_BCO, ZCOEF_FF_BCS, ZCOEF_PLANCK1, ZCOEF_PLANCK2)
DEALLOCATE(ZTBCLR,IPFID,ZRADCLD,ICHID,ZFC,ZRADCLR,ZRADTOT,ZTBTOT,ZRADCLDLEV,ZVAROUT)

IF (LHOOK) CALL DR_HOOK('CO2SLICING',1,ZHOOK_HANDLE)

END SUBROUTINE CO2SLICING
