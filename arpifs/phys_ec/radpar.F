      SUBROUTINE RADPAR (KIDIA,KFDIA,KLON,KLEVS,KVRADF
     & , KTDIA,KLEV,KPOSI,KSTART,KSTEP
!-----------------------------------------------------------------------
! - INPUT .
     & , PAPRS,  PAPRSF, PDELP,  PT,     PQ
     & , PL,     PI,     PA,     PCP
     & , PSNS,   PTSA,   PWL,    PTL,    PVERVEL
     & , PCLON,  PSLON,  PALBF,  PEMISF, PLSM,   PVEG
     & , PMU0M,  PWORK,  KWORK
! - UPDATED
     & , PEMTD,  PEMTU,  PTRSO,  PNTOP,  PNBAS,  PACPR
! - OUTPUT .
     & , LDLAND, PALBD,  PALBP
     & , PNEB,   PQICE,  PQLI,   PQSAT
     & , PCCC,   PHCC,   PLCC,   PMCC,   PTCC,   PEMIS
     & , PCLFR,  PCLLW,  PCLIW )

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
! KWORK   : DIMENSION OF PWORK
! KPOSI   : AID TO DEBUG (OBSOLESCENT)

! - 2D (0:KLEV) .

! PAPRS      : PRESSURE ON HALF-LEVELS.

! - 2D (1:KLEV) .

! PAPRSF     : PRESSURE ON FULL LEVELS.
! PDELP      : LAYER THICKNESS IN PRESSURE UNITS.
! PT         : TEMPERATURE.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOUR.
! PL         : CLOUD WATER
! PI         : CLOUD ICE WATER
! PA         : CLOUD FRACTION
! PCP        : SPECIFIC HEAT AT CONSTANT PRESSURE FOR AIR.
! PVERVEL    : VERTICAL VELOCITY

! - 1D (PROGNOSTIC QUANTITIES) .

! PSNS       : MASS OF SNOW PER UNIT SURFACE.
! PTSA       : MULTI-LAYER SOIL TEMPERATURE
! PWL        : SKIN RESERVOIR WATER CONTENT
! PTL        : SKIN (BRIGHTNESS) TEMPERATURE

! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! PCLON      : COSINE OF LONGITUDE
! PSLON      : SINE   OF LONGITUDE
! PALBF      : BACKGROUND SURFACE SHORTWAVE ALBEDO (SNOW-FREE).
! PEMISF     : BACKGROUND SURFACE LONGWAVE EMISSIVITY (SNOW-FREE).
! PLSM       : LAND/SEA MASK.
! PVEG       : FRACTIONAL COVER BY VEGETATION.
! PMU0M      : LOCAL COSINE OF INSTANTANEOUS MEAN SOLAR ZENITH ANGLE.

! - 1D (OTHER) .

! PWORK      : WORK SPACE FOR FOURIER TRANSFORMS IN RADINT

!-----------------------------------------------------------------------

! -   UPDATED ARGUMENTS.
!     --------------------

! - 2D (1:KLEV) .

! PTENV      : DYNAMICAL TENDENCY OF V-COMP. OF WIND.
! PEMTD      : DOWNWARD LONGWAVE EMISSIVITY
! PEMTU      : UPWARD   LONGWAVE EMISSIVITY
! PTRSO      : SHORTWAVE TRANSMISSIVITY
! PNTOP      : CONVECTIVE CLOUD TOP INDEX (TO BE CONVERTED TO INTEGER)
! PNBAS      : CONVECTIVE CLOUD BASE INDEX (TO BE CONVERTED TO INTEGER)
! PACPR      : CONVECTIVE RAINFALL ACCUMULATED BETWEEN TWO
!              (FULL) RADIATION TIME STEPS
!-----------------------------------------------------------------------

! -   OUTPUT ARGUMENTS.
!     --------------------

! - 1D (DIAGNOSTIC) .

! PEMIS      : MODEL SURFACE LONGWAVE EMISSIVITY.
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


! - 2D (DIAGNOSTIC) .

! PALBD      : DIFFUSE ALBEDO IN THE 2 SW INTERVALS
! PALBP      : PARALLEL ALBEDO IN THE 2 SW INTERVALS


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


      USE YOEPHY   , ONLY : LEDCLD   ,LERADS   ,LEPCLD
      USE YOEVDF   , ONLY : RTFREEZ
      USE YOMCST   , ONLY : R        ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE

      IMPLICIT LOGICAL (L)
!*
!     ------------------------------------------------------------------

      REAL PAPRS(KLON,0:KLEV)
      REAL PAPRSF(KLON,KLEV)
      REAL PDELP(KLON,KLEV)
      REAL PT(KLON,KLEV), PQ(KLON,KLEV), PCP(KLON,KLEV),
     &     PL(KLON,KLEV), PI(KLON,KLEV), PA(KLON,KLEV)

      REAL PSNS(KLON),PWL(KLON),PTL(KLON)   
      REAL PTSA(KLON,KLEVS)  
      REAL PALBF(KLON),
     &     PEMISF(KLON),PLSM(KLON),
     &     PMU0M(KLON), 
     &     PVEG(KLON),
     &     PWORK(KWORK)

      REAL PCLON(KLON)  ,PSLON(KLON)
      REAL PACPR(KLON)  ,PNTOP(KLON)  ,PNBAS (KLON)

      REAL PEMTD (KLON,0:KLEV),PEMTU (KLON,0:KLEV),PTRSO (KLON,0:KLEV)
      REAL PVERVEL(KLON,KLEV)
      LOGICAL LDLAND(KLON)

      REAL PNEB(KLON,KLEV), PQLI(KLON,KLEV),
     &     PQSAT(KLON,KLEV),PQICE(KLON,KLEV) 

      REAL PCLFR (KLON,0:KLEV),PCLLW (KLON,0:KLEV),PCLIW (KLON,0:KLEV)

      REAL ZALB(KLON), PALBD(KLON,2), PALBP(KLON,2)

      REAL PEMIS(KLON)
      REAL PTCC(KLON), PCCC(KLON), PLCC(KLON), PMCC(KLON), PHCC(KLON)



!            0.2  LOCAL ARRAYS FOR ECMWF PHYSICS PACKAGE
!                 --------------------------------------

      INTEGER ITOPC(KLON), IBASC(KLON)

      LOGICAL LLSICE(KLON)

      REAL ZSNM1M(KLON),ZWLM1M(KLON)

!     ------------------------------------------------------------------


#include "fcttre.h"
!     ------------------------------------------------------------------

!*         1.     INITIAL COMPUTATIONS.
!                 ---------------------


!*       1.1   FIRST TIME-STEP

      IF (KSTEP.EQ.KSTART) THEN
        DO JL=KIDIA,KFDIA
          PNTOP(JL) = 1.
          PNBAS(JL) = 1.
          PACPR(JL) = 0.
        ENDDO 
      ENDIF

!*       1.2   CHANGE UNITS/SCALINGS

      DO JL=KIDIA,KFDIA
        ZSNM1M(JL) = PSNS(JL)*1.E-3
        ZWLM1M(JL) = PWL (JL)*1.E-3
      ENDDO

!*      1.3   GLOBAL AUXILLIARY VARAIBLES

      DO JL=KIDIA,KFDIA
        LDLAND(JL) = PLSM(JL).GT.0.5
        LLSICE(JL) = .NOT.LDLAND(JL).AND.PTSA(JL,1).LE.RTFREEZ
      ENDDO

      DO JL=KIDIA,KFDIA
        ITOPC(JL) = INT(PNTOP(JL)+0.01)
        IBASC(JL) = INT(PNBAS(JL)+0.01)
      ENDDO

!     ------------------------------------------------------------------

!*         2.     RADIATION TRANSFER
!                 ------------------


!*         2.2 SURFACE BOUNDARY CONDITIONS

      IF (LERADS) THEN
        CALL RADSRF
     &            ( KIDIA  , KFDIA  , KLON
     &            , LDLAND , LLSICE
     &            , PALBF  , PEMISF , PMU0M  , ZSNM1M 
     &            , PTL    , PVEG   , ZWLM1M
     &            , PALBD  , PALBP  , ZALB   , PEMIS  )
      ELSE
        DO JL=KIDIA,KFDIA
          PEMIS(JL) = PEMISF(JL)
          PALBD(JL,1) = PALBF(JL)
          PALBD(JL,2) = PALBF(JL)
          PALBP(JL,1) = PALBF(JL)
          PALBP(JL,2) = PALBF(JL)
        ENDDO 
      ENDIF

!*         2.3 CLOUD 

      CALL SATUR  (KIDIA , KFDIA , KLON  , KTDIA , KLEV 
     &           , PAPRSF, PT    , PQSAT )

      IF (LEDCLD) THEN
        IF(LEPCLD) THEN
          CALL  CLDPP
     &               ( KIDIA , KFDIA , KLON   , KTDIA , KLEV
     &               , PAPRS , PA    , PL     , PI
     &               , PCCC  , PHCC  , PLCC   , PMCC  , PTCC
     &               , PNEB  , PQICE , PQLI )
        ELSE
          CALL  CLOUD
     &               ( KIDIA , KFDIA , KLON   , KTDIA , KLEV
     &               , IBASC , ITOPC
     &               , PAPRSF, PACPR
     &               , PQ    , PQSAT , PT     , PVERVEL
     &               , PCCC  , PHCC  , PLCC   , PMCC
     &               , PNEB  , PTCC  , PQICE , PQLI   )
        ENDIF

        IF(KVRADF.GE.6) THEN
          DO JK=1,KLEV
            DO JL=KIDIA,KFDIA
              PCLFR(JL,JK) = PNEB(JL,JK)
              PCLLW(JL,JK) = PQLI(JL,JK)
              PCLIW(JL,JK) = PQICE(JL,JK)
            ENDDO
          ENDDO    
        ENDIF

        DO JL=KIDIA,KFDIA
          PACPR(JL) = 0.
          IBASC(JL) = 1
          ITOPC(JL) = 1
        ENDDO

      ELSE

        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PNEB(JL,JK)  = 0.
            PQLI(JL,JK)  = 0.
            PQICE(JL,JK) = 0.
          ENDDO
        ENDDO    

        DO JL=KIDIA,KFDIA
          PCCC(JL) = 0.0
          PHCC(JL) = 0.0
          PLCC(JL) = 0.0
          PMCC(JL) = 0.0
          PTCC(JL) = 0.0
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADPAR
