SUBROUTINE APL_HLRADIA &
& ( YDGEOMETRY                                         &
& , KSTEP  , KIDIA  ,  KFDIA, KLEV  , KLON,  KAER      &
& , PMU0                                               & 
& , PAPRSM , PAPRSFM                                   &
& , PTS    , PTM    ,  PLSM    , PDELPM                &
& , PALBP  , PALBD  ,  PEMIS                           &
& , PQV    , PQLIQ  ,  PQICE   , PTOTCOV               &
& , PFRSO  , PFRSOPS,  PFRSODS                         &
& , PRH    , PAER                                      &
& , PFRTH  , PFRTHDS,  PFRSOFS , PFRSOPT               &
& , PFRTHNS, PFRSONS,  PFRSOCS , PFRTHCS,   PTENT      &
& , PREFL, PREFI, PREFG, PREFS, PREFR                  &
& )

!     Purpose:
!     --------
!     *APL_HLRADIA* : An interface to plug the HIRLAM's radiation scheme 
!                     HLRADIA in AROME environment.

!     Interface of apl_arome:
!     ---------
!     KSTEP : TIME STEP NUMBER
!     KIDIA:  START POINT
!     KFDIA:  END POINT
!     KLEV :  END OF VERTICAL LOOP AND VERTICAL DIMENSION
!     KLON :  HORIZONTAL DIMENSION   
!     KAER :  NUMBER OF AEROSOL TYPES KAER=6 hardcoded
!     PMU0       : LOCAL COSINE OF INSTANTANEOUS SOLAR ZENITH ANGLE
!     PAPRSM     : PRESSURE ON HALF LEVELS
!     PAPRSFM    : PRESSURE ON FULL LEVELS
!     PTS         : SURFACE TEMPERATURE
!     PTM        : TEMPERATURE
!     PLSM       : -ATMOSPHERIC MODEL- LAND-SEA MASK (! MAY BE DIFFERENT FROM 
!              THE SURFACE ONE) 
!     PDELPM     : LAYER THICKNESS IN PRESSURE UNITS
!     PALBP      : MODEL SURFACE DIRECT SHORTWAVE ALBEDO
!     PALBD      : MODEL SURFACE DIFFUSE SHORTWAVE ALBEDO
!     PEMIS      : MODEL SURFACE LONGWAVE EMISSIVITY
!
!     PFRSO      : SHORTWAVE NET RADIATIVE FLUX
!     PSFSWDIR   : DIRECT SWDN IN SPECTRAL BANDS
!     PSFSWDIF   : DIFFUSE SWDN IN SPECTRAL  BANDS
!     PFRTH      : LONGWAVE NET RADIATIVE FLUX
!     PFRTHDS    : LONGWAVE RADIATIVE DOWNWARD FLUX SURFACE
!     PFRTHNS    : LONGWAVE RADIATIVE NET FLUX SURFACE
!     PFRSOFS    : SHORTWAVE RADIATIVE FLUX SURFACE DIFFUSE
!     PFRSOPS    : SHORTWAVE RADIATIVE FLUX SURFACE PARALLEL
!     PFRSODS    : SHORTWAVE RADIATIVE FLUX SURFACE GLOBAL
!     PFRSOCS    : SHORTWAVE RADIATIVE FLUX SURFACE CLEAR SKY DOWN
!     PFRTHCS    : LONGWAVE RADIATIVE FLUX SURFACE CLEAR SKY DOWN
!     PFRSOPT    : SHORTWAVE RADIATIVE FLUX TOA DIRECT (=GLOBAL)
!     PTENT      : dTdt_rad
!     PRH        : RELATIVE HUMIDITY AT MODEL LEVELS
!     PAER       : AEROSOL OPTICAL THICKNESSES AT MODEL LEVELS

! MODULES
  
USE GEOMETRY_MOD , ONLY : GEOMETRY  
USE PARKIND1  ,ONLY : JPIM  , JPRB   
USE YOMHOOK   ,ONLY : LHOOK , DR_HOOK
USE YOMPHY3  , ONLY : YRPHY3
USE YOESW    , ONLY : RSUN2
USE YOMVERT  , ONLY : VP00
USE YOMLSFORC, ONLY : LMUSCLFA, NMUSCLFA
USE YHLRAD   , ONLY : CAAK, CASK
USE YOERAD    ,ONLY : YRERAD
USE YOMCST   , ONLY : RGAMD, RETV, RV, RLSTT, RCS, RALPW, RTT,  RLVTT, RCPV, &
             &        RCW , RGAMS, RALPD, RBETD,  RBETS, RBETW, RGAMW, RALPS

IMPLICIT NONE
!
TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KAER
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU0(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSM(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSFM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELPM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALBP(KLON),PALBD(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQLIQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQICE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRH(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAER(KLON,KLEV,KAER)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTHDS(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTHCS(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTHNS(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOFS(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOPS(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOCS(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSODS(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSOPT(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENT(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRTH(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSO(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFRSONS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOTCOV(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREFL(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREFI(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREFG(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREFS(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREFR(KLON,KLEV)

!LOCAL
!===========================================================
!     Additional interface variables of hlradia:
!============================================================
!     variable         type         content
!     ========         ====         =======
!     zstrad           output       Sum of radiative temperature ten-
!                                  dencies for each layer.
!                                  ( for statistics )
!     zstdrad          output       Sum of squares of radiative tempe-
!                                  rature tendencies for each level.
!                                  ( for statistics )
!     zstclo           output       Sum of cloud covers for every layer.
!                                  ( for statistics )
!     zstdclo          output       Sum of squares of cloud covers
!                                  for each model layer.
!                                  ( for statistics )
!     zsswnet          output       Net surface shortwave radiation
!     zslwnet          output       Net surface longwave radiation
!     ztswnet          output       Net t.o.a shortwave radiation
!     ztlwnet          output       Net t.o.a longwave radiation
!     zreswe           output       Diagnostic SW cloud particle eff.radius

REAL(KIND=JPRB)    :: ZVETAH(0:KLEV)
REAL(KIND=JPRB)    :: ZVETAF(KLEV)
REAL(KIND=JPRB)    :: zalbedd(klon)
REAL(KIND=JPRB)    :: zalbedp(klon)

LOGICAL         :: ldstat
REAL(KIND=JPRB) :: zstrad(klev)
REAL(KIND=JPRB) :: zstdrad(klev)
REAL(KIND=JPRB) :: zstclo(klev)
REAL(KIND=JPRB) :: zstdclo(klev)
REAL(KIND=JPRB) :: zslwnet(klon)
REAL(KIND=JPRB) :: zsswnet(klon)
REAL(KIND=JPRB) :: ztlwnet(klon)
REAL(KIND=JPRB) :: ztswnet(klon)
REAL(KIND=JPRB) :: zswre(klon)
!
REAL(KIND=JPRB) :: ZAER(KLON,KLEV,KAER)
REAL(KIND=JPRB) :: ZATEST(KAER)
REAL(KIND=JPRB) :: ZRH(KLON,KLEV)
!
INTEGER(KIND=JPIM) :: IABOT(KLON)
INTEGER(KIND=JPIM) :: IATOP(KLON)
INTEGER(KIND=JPIM) :: IABOT2(KLON)
INTEGER(KIND=JPIM) :: IATOP2(KLON)
INTEGER(KIND=JPIM) :: IABOT3(KLON)
INTEGER(KIND=JPIM) :: IATOP3(KLON)
INTEGER(KIND=JPIM) :: ICLDBOT(KLON)
INTEGER(KIND=JPIM) :: ICLDTOP(KLON)
REAL   (KIND=JPRB) :: ZAER2(KLON,KLEV,KAER)
REAL   (KIND=JPRB) :: ZAER3(KLON,KLEV,KAER)
REAL   (KIND=JPRB) :: ZAERO2D(KLON,KLEV)
!
INTEGER(KIND=JPIM) :: JLEV,JL,JSW,JA
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "hltopbot.intfb.h"
#include "hlradia.intfb.h"
#include "fcttrm.func.h"
#include "ecr1d.intfb.h"

IF (LHOOK) CALL DR_HOOK('APL_HLRADIA',0,ZHOOK_HANDLE)

ASSOCIATE(YDSTA=> YDGEOMETRY%YRSTA)
ASSOCIATE(RII0    => YRPHY3%RII0,&
          STPREH  => YDSTA%STPREH, STPRE=>YDSTA%STPRE,&
          NAER    => YRERAD%NAER,&
          NAERHS  => YRERAD%NAERHS)

! INITIALISATION DE LA COORDONNEE ETA.

  ZVETAH(0)=STPREH(0)/VP00
  DO JLEV=1,KLEV
    ZVETAH(JLEV)=STPREH(JLEV)/VP00
    ZVETAF(JLEV)=STPRE (JLEV)/VP00
  ENDDO

  ZRH=PRH
  ZAER=PAER

!naerhs=1: Hannu Savijarvi (HS) aerosol coefficients for LW/SW
!          (default for hlradia)
!naerhs=2: aerosol SW IOP by KPN, LW coeff by HS
!naerhs=0: aerosol IOP by KPNielsen (KPN) for LW/SW
!          (only for testing, not recommended!)
  IF (NAER==1.AND.NAERHS==1) THEN
     DO JA=1,KAER
        ZATEST(JA)   = 0.0_JPRB
     	ZAER(:,:,JA) = ZATEST(JA)*ZAER(:,:,JA)
     ENDDO
  ENDIF

  
  IF (LMUSCLFA) THEN
      CALL WRSCMR(NMUSCLFA,'AER1LH',ZAER(:,:,1),KLON,KLEV)
      CALL WRSCMR(NMUSCLFA,'AER2SH',ZAER(:,:,2),KLON,KLEV)
      CALL WRSCMR(NMUSCLFA,'AER3DH',ZAER(:,:,3),KLON,KLEV)
      CALL WRSCMR(NMUSCLFA,'AER4UH',ZAER(:,:,4),KLON,KLEV)
      CALL WRSCMR(NMUSCLFA,'AER5VH',ZAER(:,:,5),KLON,KLEV)
      CALL WRSCMR(NMUSCLFA,'AER6SH',ZAER(:,:,6),KLON,KLEV)
  ENDIF

  CALL HLTOPBOT(    KLON   , KLEV , KIDIA  , KFDIA,                   &
     &              PTOTCOV, KAER , ZAER   ,                          &
     &              IABOT  , IATOP, IABOT2 ,IATOP2, IABOT3, IATOP3,   &
     &              ZAER2  , ZAER3, ZAERO2D,                          &
     &              ICLDBOT, ICLDTOP                            )

! statistics, local, not used in HARMONIE
  ldstat  = .false.
  zstrad  = 1._JPRB
  zstdrad = 1._JPRB
  zstclo  = 1._JPRB 
  zstdclo = 1._JPRB

  CALL HLRADIA (    KLON    , KLEV    , KIDIA   , KFDIA   , KAER    , &
     &              ZVETAF  , ZVETAH  , RII0    ,                     &
     &              PMU0    , PEMIS   , PALBD   , PALBP   ,           &
     &              PLSM    , PTS     , PTM     , PQV     , PQLIQ   , &
     &              PQICE   , PAPRSFM , PAPRSM  , PDELPM  , PTOTCOV , &
     &              ZRH     , ZAER    , IATOP   , IABOT   ,           &
     &              ICLDBOT , ZAER2   , IATOP2  , IABOT2  ,           &
     &              ICLDTOP , ZAER3   , IATOP3  , IABOT3  ,           &
     &              ZAERO2D , LDSTAT  ,                               &
     &              PREFL, PREFI, PREFG, PREFS, PREFR,                &
!    -- INPUT/OUTPUT --
     &              ZSTRAD  , ZSTDRAD , ZSTCLO  , ZSTDCLO ,           &
     &              PFRTHDS , &
!    -- OUTPUT --
     &              ZSWRE   , &
     &              PFRSOFS , PFRSODS , PFRTHNS , zsswnet ,           &
     &              PFRSOCS , PFRTHCS ,                   &
     &              PFRSOPT , ZTLWNET , ZTSWNET ,                     &
     &              PFRTH   , PFRSO   , PTENT   )

   DO JL = KIDIA,KFDIA
      PFRSOPS(JL) = PFRSODS(JL)-PFRSOFS(JL)
      PFRSONS(JL) = ZSSWNET(JL)
   ENDDO
!
   IF (LMUSCLFA) THEN   
      CALL ECR1D(NMUSCLFA,'ZSWRE ',zswre,1,KLON)     
!      CALL WRSCMR(NMUSCLFA,'HLWNET',PFRTH,KLON,KLEV)
!      CALL WRSCMR(NMUSCLFA,'HSWNET',PFRSO,KLON,KLEV)
   ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('APL_HLRADIA',1,ZHOOK_HANDLE)

END SUBROUTINE APL_HLRADIA

