SUBROUTINE RADPAR &
 &( KIDIA,  KFDIA,  KLON,   KLEVS,  KVRADF &
 &, KTDIA,  KLEV,   KSTART, KSTEP &
!-----------------------------------------------------------------------
! - INPUT .
 &, PAPRS,  PAPRSF, PT,     PQ  ,  PU    , PV  &
 &, PL,     PI,     PA &
 &, PSNS,   PTL,    PWL,    PWSA,   PVERVEL &
 &, PALBF,  PASN,   PEMISF, PLSM &
 &, PMU0M,  PGEMU,  PGZ0MCL &
 &, PTVH,   PTVL,   PCVH,   PCVL ,PCI &
! - UPDATED
 &, PNTOP,  PNBAS,  PACPR &
! - OUTPUT .
 &, LDLAND, PALBD,  PALBP,  PCCNL,  PCCNO  &
 &, PNEB,   PQICE,  PQLI,   PQSAT &
 &, PCCC,   PHCC,   PLCC,   PMCC,   PTCC,   PEMIR, PEMIW, PEMIT &
 &, PCLFR,  PCLLW,  PCLIW,  PGZ0M )

!**** *RADPAR * - CALL ECMWF PHYSICS (TO SUPPORT RADINT)

!     PURPOSE.
!     --------
!     - CALL THE SUBROUTINES OF THE E.C.M.W.F. PHYSICS PACKAGE,
!       THAT ARE NECESSARY TO SUPPORT THE CALL TO RADINT

!**   Interface.
!     ----------
!        *CALL* *RADPAR*

!-----------------------------------------------------------------------

! -   INPUT ARGUMENTS.
!     -------------------

! - DIMENSIONS ETC.

! KIDIA   : START OF HORIZONTAL LOOP  
! KFDIA   : START OF HORIZONTAL LOOP  
! KLON    : HORIZONTAL DIMENSION                  
! KLEVS   : NUMBER OF LEVELS IN SOIL 
! KTDIA   : START OF THE VERTICAL LOOP IN THE PHYSICS
!            (IF SOME LEVELS ARE SKIPPED AT THE TOP OF THE MODEL).
! KLEV    : END OF VERTICAL LOOP AND VERTICAL DIMENSION
! KSTART  : FIRST STEP OF MODEL
! KSTEP   : CURRENT TIME STEP

! - 2D (0:KLEV) .

! PAPRS      : PRESSURE ON HALF-LEVELS.

! - 2D (1:KLEV) .

! PAPRSF     : PRESSURE ON FULL LEVELS.
! PT         : TEMPERATURE.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOUR.
! PU         : ZONAL WIND
! PV         : MERIDIONAL WIND
! PL         : CLOUD WATER
! PI         : CLOUD ICE WATER
! PA         : CLOUD FRACTION
! PVERVEL    : VERTICAL VELOCITY

! - 1D (PROGNOSTIC QUANTITIES) .

! PSNS       : MASS OF SNOW PER UNIT SURFACE.
! PWSA       : MULTI-LAYER SOIL WETMESS
! PTL        : SKIN (BRIGHTNESS) TEMPERATURE
! PWL        : INTERCEPTION RESERVOIR CONTENT

! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! PALBF      : BACKGROUND SURFACE SHORTWAVE ALBEDO (SNOW-FREE).
! PASN       : SNOW ALBEDO
! PEMISF     : BACKGROUND SURFACE LONGWAVE EMISSIVITY (SNOW-FREE).
! PLSM       : LAND/SEA MASK.
! PMU0M      : LOCAL COSINE OF INSTANTANEOUS MEAN SOLAR ZENITH ANGLE.
! PGEMU      : SINE OF LATITUDE
! PGZ0MCL    : GRAVITY * ROUGHNESS LENGTH
! PTVH       : HIGH VEGETATION DOMINANT TYPE
! PTVL       : LOW VEGETATION DOMINANT TYPE
! PCVH       : HIGH VEGETATION COVER
! PCVL       : LOW VEGETATION COVER
! PCI        : SEA-ICE FRACTION


!-----------------------------------------------------------------------

! -   UPDATED ARGUMENTS.
!     --------------------

! - 2D (1:KLEV) .

! PTENV      : DYNAMICAL TENDENCY OF V-COMP. OF WIND.
! PNTOP      : CONVECTIVE CLOUD TOP INDEX (TO BE CONVERTED TO INTEGER)
! PNBAS      : CONVECTIVE CLOUD BASE INDEX (TO BE CONVERTED TO INTEGER)
! PACPR      : CONVECTIVE RAINFALL ACCUMULATED BETWEEN TWO
!              (FULL) RADIATION TIME STEPS
!-----------------------------------------------------------------------

! -   OUTPUT ARGUMENTS.
!     --------------------

! - 1D (DIAGNOSTIC) .

! PEMIR      : MODEL SURFACE LONGWAVE OUTSIDE WINDOW EMISSIVITY.
! PEMIW      : MODEL SURFACE LONGWAVE WINDOW EMISSIVITY.
! PEMIT      : MODEL SURFACE LONGWAVE EMISSIVITY.
! PCCC       : CONVECTIVE CLOUD COVER
! PLCC       : LOW CLOUD COVER
! PMCC       : MEDIUM CLOUD COVER
! PHCC       : HIGH CLOUD COVER
! PTCC       : TOTAL CLOUD COVER


! - 2D (1:KLEV) .

! PNEB       : FRACTIONAL CLOUDINESS FOR RADIATION.
! PQICE      : SPECIFIC HUMIDITY OF SOLID WATER FOR RADIATION.
! PQLI       : SPECIFIC HUMIDITY OF LIQUID WATER FOR RADIATION.
! PQSAT      : SPECIFIC HUMIDITY AT SATURATION.

! - 2D (CLOUD AND RADIATION I/O )

! PCLFR      : CLOUD FRACTIONAL COVER
! PCLLW      : CLOUD LIQUID WATER
! PCLIW      : CLOUD ICE WATER

! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! PGZ0M      : GRAVITY * ROUGHNESS LENGTH

! - 2D (DIAGNOSTIC) .

! PALBD      : DIFFUSE ALBEDO IN THE NTSW SW INTERVALS
! PALBP      : PARALLEL ALBEDO IN THE NTSW SW INTERVALS
! PCCNL      : CCN CONCENTRATION OVER LAND
! PCCNO      : CCN CONCENTRATION OVER OCEAN 


!-----------------------------------------------------------------------

!     Externals.  RADSRF -
!     ---------   SATUR  -
!                 CLOUD  -
!                 RADINT -

!     Method. See documentaion.
!     -------
!     Modifications.
!     --------------
!     ORIGINAL 94-12-5 G.MOZDZYNSKI (BASED ON CALLPAR)
!     Modified 99-03-26 P Viterbo: Tiling of the land-surface
!              01-10-15 JJMorcrette: CCNs
!-----------------------------------------------------------------------
!     ******************************************************************
!     ****** IDIOSYNCRASIES *** IDIOSYNCRASIES *** IDIOSYNCRASIES ******
!     ******************************************************************
!     ***  HEALTH WARNING:                                           ***
!     ***  ===============                                           ***
!     ***  NOTE THAT WITHIN THE E.C.M.W.F. PHYSICS HALF-LEVELS       ***
!     ***  ARE INDEXED FROM 1 TO NFLEVG+1 WHILE THEY ARE BETWEEN     ***
!     ***  0 AND NFLEVG IN THE REST OF THE MODEL. THE CHANGE IS TAKEN***
!     ***  CARE OF IN THE CALL TO THE VARIOUS SUBROUTINES OF THE     ***
!     ***  PHYSICS PACKAGE                                           ***
!     ***                                                            ***
!     ***    THIS IS SUPPOSED TO BE A "TEMPORARY" FEATURE TO BE      ***
!     ***    STRAIGHTENED OUT IN THE "NEAR" FUTURE                   ***
!     ******************************************************************
!     ******************************************************************


#include "tsmbkind.h"

USE YOMDPHY  , ONLY : NTILES
USE YOEPHY   , ONLY : LEDCLD   ,LERADS   ,LEPCLD
USE YOERAD   , ONLY : NSW      ,NTSW     ,RCCNLND  ,RCCNSEA
USE YOESOIL  , ONLY : RDAW
USE YOMCST   , ONLY : RG       ,RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLEVS
INTEGER_M :: KLON
INTEGER_M :: KSTART
INTEGER_M :: KSTEP
INTEGER_M :: KTDIA
INTEGER_M :: KVRADF


!*
!     ------------------------------------------------------------------

LOGICAL LDLAND(KLON)
REAL_B :: PAPRS(KLON,0:KLEV)
REAL_B :: PAPRSF(KLON,KLEV)
REAL_B :: PT(KLON,KLEV), PQ(KLON,KLEV), PU(KLON,KLEV), PV(KLON,KLEV)&
 &,   PL(KLON,KLEV), PI(KLON,KLEV), PA(KLON,KLEV)

REAL_B :: PSNS(KLON) , PTL(KLON)   ,PWL(KLON)
REAL_B :: PWSA(KLON,KLEVS)
REAL_B :: PALBF(KLON), PASN(KLON), PEMISF(KLON), PLSM(KLON)&
 &,   PMU0M(KLON), PGEMU(KLON),  PGZ0MCL(KLON)
REAL_B :: PTVH(KLON), PTVL(KLON), PCVH(KLON), PCVL(KLON), PCI(KLON)

REAL_B :: PACPR(KLON), PNTOP(KLON) , PNBAS(KLON)

REAL_B :: PVERVEL(KLON,KLEV)

REAL_B :: PNEB(KLON,KLEV) , PQLI(KLON,KLEV)&
 &,   PQSAT(KLON,KLEV), PQICE(KLON,KLEV) 

REAL_B :: PCLFR (KLON,0:KLEV),PCLLW (KLON,0:KLEV),PCLIW (KLON,0:KLEV)

REAL_B :: PALBD(KLON,NTSW), PALBP(KLON,NTSW)
REAL_B :: PCCNL(KLON)     , PCCNO(KLON)

REAL_B :: PEMIR(KLON), PEMIW(KLON), PEMIT(KLON)
REAL_B :: PTCC(KLON), PCCC(KLON), PLCC(KLON), PMCC(KLON), PHCC(KLON)
REAL_B :: PGZ0M(KLON)

!            0.2  LOCAL ARRAYS FOR ECMWF PHYSICS PACKAGE
!                 --------------------------------------

INTEGER_M :: ITOPC(KLON), IBASC(KLON)
INTEGER_M :: ITVH(KLON),ITVL(KLON)

LOGICAL LLSICE(KLON),LLNH(KLON)

REAL_B :: ZSNM1M(KLON),ZWSAM1M(KLON,KLEVS),ZAZ0M(KLON),ZWLM1M(KLON)
REAL_B :: ZWLMX(KLON),ZALB(KLON),ZWND(KLON)
REAL_B :: ZFRTI(KLON,NTILES),ZCVH(KLON),ZCVL(KLON)
REAL_B :: ZALBTI(KLON,NTILES)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLAG, JK, JL, JSW


!     ------------------------------------------------------------------

#include "fcttre.h"
!     ------------------------------------------------------------------

!*       1.1   FIRST TIME-STEP

IF (KSTEP == KSTART) THEN
  PNTOP(KIDIA:KFDIA) = _ONE_
  PNBAS(KIDIA:KFDIA) = _ONE_
  PACPR(KIDIA:KFDIA) = _ZERO_
  PGZ0M(KIDIA:KFDIA)=PGZ0MCL(KIDIA:KFDIA)
ENDIF

!*       1.2   CHANGE UNITS/SCALINGS

ZAZ0M(KIDIA:KFDIA)  = PGZ0M(KIDIA:KFDIA) /RG
ZSNM1M(KIDIA:KFDIA) = PSNS(KIDIA:KFDIA)*1.E-3_JPRB
ZWLM1M(KIDIA:KFDIA) = PWL (KIDIA:KFDIA)*1.E-3_JPRB

DO JK=1,KLEVS
  ZWSAM1M(KIDIA:KFDIA,JK)=(RDAW(1)/RDAW(JK))*PWSA(KIDIA:KFDIA,JK)*1.E-3_JPRB
ENDDO

!*      1.3   GLOBAL AUXILLIARY VARAIBLES

!*      1.3a   AUXILLIARY VARIABLES FOR VDF, SRF AND RADSRF

CALL VDFBC(KIDIA,KFDIA,KLON,NTILES &
           &,PTVL   ,PTVH   ,PCVL   ,PCVH &
           &,PLSM   ,PCI    ,PGEMU,ZSNM1M ,ZAZ0M  ,ZWLM1M &
           &,LDLAND ,LLSICE ,LLNH &
           &,ITVL   ,ITVH &
           &,ZCVL   ,ZCVH   ,ZWLMX  ,ZFRTI)

DO JL=KIDIA,KFDIA
  ITOPC(JL) = INT(PNTOP(JL)+0.01_JPRB)
  IBASC(JL) = INT(PNBAS(JL)+0.01_JPRB)
ENDDO

!     ------------------------------------------------------------------

!*         2.     RADIATION TRANSFER
!                 ------------------


!*         2.2 SURFACE BOUNDARY CONDITIONS

IF (LERADS) THEN
    
  DO JL=KIDIA,KFDIA
    ZWND(JL)=SQRT(PU(JL,KLEV)*PU(JL,KLEV)+PV(JL,KLEV)*PV(JL,KLEV))
  END DO  

  CALL RADSRF &
   &( KIDIA  , KFDIA  , KLON   , NTILES , NSW &
   &, LLNH &
   &, PALBF  , PASN   , PMU0M  , PTL    , ZWND &
   &, ZWSAM1M(1,1)    , ZFRTI &
   &, PALBD(:,1:NSW)  , PALBP(:,1:NSW) , ZALB &
   &, PEMIR  , PEMIW  , PEMIT &
   &, ZALBTI , PCCNL  , PCCNO &
   &)

  DO JSW=NSW+1,NTSW
    PALBD(KIDIA:KFDIA,JSW)=PALBF(KIDIA:KFDIA)
    PALBP(KIDIA:KFDIA,JSW)=PALBF(KIDIA:KFDIA)
  ENDDO
ELSE
  DO JSW=1,NTSW
    DO JL=KIDIA,KFDIA
      PALBD(JL,JSW)=PALBF(JL)
      PALBP(JL,JSW)=PALBF(JL)
    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    PEMIR(JL) = PEMISF(JL)
    PEMIW(JL) = PEMISF(JL)
    PEMIT(JL) = PEMISF(JL)
    PCCNL(JL) = RCCNLND
    PCCNO(JL) = RCCNSEA
  ENDDO
ENDIF


!*         2.3 CLOUD 

IFLAG=2
CALL SATUR  (KIDIA , KFDIA , KLON  , KTDIA , KLEV &
           &, PAPRSF, PT    , PQSAT , IFLAG)

IF (LEDCLD) THEN
  IF(LEPCLD) THEN
    CALL  CLDPP &
     &( KIDIA , KFDIA , KLON   , KTDIA , KLEV &
     &, PAPRS , PA    , PL     , PI &
     &, PCCC  , PHCC  , PLCC   , PMCC  , PTCC &
     &, PNEB  , PQICE , PQLI )
  ELSE
    CALL  CLOUD &
     &( KIDIA , KFDIA , KLON   , KTDIA , KLEV &
     &, IBASC , ITOPC &
     &, PAPRSF, PACPR &
     &, PQ    , PQSAT , PT     , PVERVEL &
     &, PCCC  , PHCC  , PLCC   , PMCC &
     &, PNEB  , PTCC  , PQICE , PQLI   )
  ENDIF

  IF(KVRADF >= 8) THEN
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PCLFR(JL,JK) = PNEB(JL,JK)
        PCLLW(JL,JK) = PQLI(JL,JK)
        PCLIW(JL,JK) = PQICE(JL,JK)
      ENDDO
    ENDDO
  ENDIF

  DO JL=KIDIA,KFDIA
    PACPR(JL) = _ZERO_
    IBASC(JL) = 1
    ITOPC(JL) = 1
  ENDDO

ELSE

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PNEB(JL,JK)  = _ZERO_
      PQLI(JL,JK)  = _ZERO_
      PQICE(JL,JK) = _ZERO_
    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    PCCC(JL) = _ZERO_
    PHCC(JL) = _ZERO_
    PLCC(JL) = _ZERO_
    PMCC(JL) = _ZERO_
    PTCC(JL) = _ZERO_
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RADPAR
