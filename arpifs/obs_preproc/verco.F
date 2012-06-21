      SUBROUTINE VERCO(KSET)

!**** SUBROUTINE VERCO - CHECK VERTICAL CONSISTENCY OF MULTILEVEL REPORTS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    METHOD
!     ------

!     ***CHECK VERTICAL CONSISTENCY OF MULTILEVEL REPORTS TEMP/PILOT/SATEM

!     - CHECK EACH VARIABLE SEPARATELY
!     - SEARCH FOR LAYERS WHERE THERE IS, AT LEAST, ONE VARIABLE WITH FLAG
!       VALUE GRATER THAN ZERO.
!       SUCH A LAYER IS CONSIDERED AS POTENTIALLY BAD. WHEN FOUR SUCCESSIVE
!       POTENTIALLY "BAD" LAYRS ARE FOUND, THEY BECOME "REALLY BAD". IN
!       SUCH A CASE FOR
!       * GEOPOTENTIAL: ALL DATA IN THOSE LAYERS AND ABOVE THESE FOUR ARE
!                       REJECTED AND A PROPER EVENT IS HIT
!       * WIND AND HUMIDITY VARIABLES: ONLY VARIABLES AT THOSE LAYERS
!                                      ARE REJECTED (AND AN EVENT SET)
!                                      (HUMIDITY VARIABLE USED IN TEMP-
!                                      REPORTS IS Q).
!       * TEMPERATURE : AS FOR WIND
!       * THICKNESS AND PWC: ALL VARIABLES OF THE REPORT ARE REJECTED

!     - SATEM THICKNESSES ARE A SPECIAL CASE: EVEN IF ONLY ONE FLAGGED
!       LAYER (OBSERVATION), THAT WOULD BE USED BY THE MINIMIZATION, IS
!       FOUND FROM THE PROFILE, THE WHOLE THICKNESS
!       PROFILE IS REJECTED. THIS IS REQUIRED BY THE MINIMIZATION STEP
!       WHERE ONLY COMPLETE SATEM PROFILES ARE ALLOWED.

!     - FOR SATEMS THERE ARE TWO SPECIAL MULTILEVEL CHECKS: (applied in ADVAR)
!       * MAKE A SUMMARY OF THE F.G. FLAGS FOR THE DIFFERENT LAYERS
!       * CHECK THE STABILITY WITHIN THE TROPOSPHERE. THE TWO LAYERS TO BE
!         USED BY THE STABILITY CHECK ARE SET IN SUBROUTINE SETLEV
!     - IF THE REPORT IS CONSIDERED BAD AFTER EITHER OF THESE CHECKS
!       THE WHOLE PROFILE IS REJECTED

!*    INTERFACE
!     ---------

!     ***CALL VERCO(KSET)
!     WHERE KOBS = NUMBER OF THE OBSERVATION SET

!        VERCO IS CALLED BY SUBROUTINE DECIS

!**   EXTERNALS
!     ---------

!        RDBFLD - GET THE (MAXIMUM) RDB-FLAG FOR DATUM
!        FLGDMX - GET THE MAXIMUM DATUM FLAG
!        FINDL  - FIND INDEX OF THE CLOSEST STD-PRESS LEVEL
!        CHDSTA - CHANGE DATUM STATUS
!        CHDEVE - CHANGE (ADD) DATUM EVENT

!**   MODIFICATIONS
!     -------------
!     97-10-30 Per Unden - Add vertical consistency check for temperature

!     ------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXDE2
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMESQN  ,NCMPPP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NTEMP    ,NPILOT   ,NSATEM
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMSCREE , ONLY : NDFLMN
      USE YOMLEVSE , ONLY : NSTDPL
      USE YOMNMEV  , ONLY : ND1EVENT

      IMPLICIT LOGICAL(L)


      INTEGER IDSTA(4),IFLAGS(5)
      LOGICAL LLGEO (NSTDPL)  ,LLTHI (NSTDPL)  ,LLPWC (NSTDPL)
     &       ,LLWND (NSTDPL)  ,LLHUM (NSTDPL)  ,LLTEM (NSTDPL)
     &       ,LLGEOF(NSTDPL)  ,LLTHIF(NSTDPL)  ,LLPWCF(NSTDPL)
     &       ,LLWNDF(NSTDPL)  ,LLHUMF(NSTDPL)  ,LLTEMF(NSTDPL)

#include "fcobs.h"
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

      IF(KSET.EQ.1)
     &WRITE(NULOUT,'('' *** VERTICAL CONSISTENCY CHECK '')')

!*          1.1   OBSERVATION TYPE

      IOBTYP = MOD(MTYPOB(KSET),100)

!*          1.2   SELECT TEMP/PILOT/SATEM

      IF(IOBTYP.NE.NTEMP  .AND.
     &   IOBTYP.NE.NPILOT .AND.
     &   IOBTYP.NE.NSATEM) GOTO 7
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER THE OBSERVATIONS
!                 --------------------------

      OBS_LOOP: DO JOBS = 1, MLNSET(KSET)

!*          2.1   FIND OUT OBSERVATION POINTER

        IABNOB = MABNOB(JOBS,KSET)
        ICURPO = MOBPNT(IABNOB)

!*          2.2   INITIALIZE SOME LOGICAL VARIABLES

        DO J = 1, NSTDPL
          LLGEO (J) = .FALSE.    ! GEOPOTENTIAL
          LLTHI (J) = .FALSE.    ! THICKNESS
          LLWND (J) = .FALSE.    ! WIND
          LLHUM (J) = .FALSE.    ! HUMIDITY
          LLPWC (J) = .FALSE.    ! PRECIPITABLE WATER CONTENT
          LLTEM (J) = .FALSE.    ! TEMPERATURE
          LLGEOF(J) = .FALSE.
          LLTHIF(J) = .FALSE.
          LLWNDF(J) = .FALSE.
          LLHUMF(J) = .FALSE.
          LLPWCF(J) = .FALSE.
          LLTEMF(J) = .FALSE.
        ENDDO
!*
!     ------------------------------------------------------------------

!        3.       SEARCH FOR POTENTIALLY BAD LAYERS
!                 ---------------------------------
!*
!           3.0   FIRST LOOP OVER THE REPORT

        IRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
        IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
        INLV = INTREA(ROBSAR(ICURPO+NCMNLV))
        IPOS = ICURPO + INTREA(ROBSAR(ICURPO+NCMHLN))
        FIRST_LOOP: DO JNLV = 1, INLV
          ILEV = IPOS+(JNLV-1)*IBLN
!*
!           3.1   VARIABLE AND THE MAXIMUM FLAGS

          ICMVNM = INTREA(ROBSAR(ILEV+NCMVNM))
          ISQN   = INTREA(ROBSAR(ILEV+NCMESQN))
!*
!              3.1.1   GET THE (MAXIMUM) RDB-FLAG FOR DATUM

          CALL RDBFLD(ILEV,IRDBMX,IFDPRE,IFDVAR)
!*
!              3.1.2   GET THE MAXIMUM DATUM FLAG

          CALL FLGDMX(ROBSAR(ICURPO+1),IRLN,ISQN,IDFLMX,IFLAGS)
!*
!           3.2   FIND INDEX OF THE CLOSEST STD-PRESS LEVEL

          ZCMPPP = ROBSAR(ILEV+NCMPPP)
          CALL FINDL(ZCMPPP,ILAYER,ZDIFF)
!*
!           3.3   CHECK VARIABLE FLAGS
!                 - CONSIDER MAXIMUM RDB-, FIRST GUESS AND
!                   AND DEPARTURE FLAGS (NO BLACKLIST FLAG)
!*
!             3.3.1   GEOPOTENTIAL

          IF(ICMVNM.EQ.NVNUMB( 3)) THEN
            IF(IRDBMX.GT.NDFLMN .OR.
     &       IFLAGS(2).GT.NDFLMN .OR.IFLAGS(3).GT.NDFLMN) THEN
              LLGEO(ILAYER) = .TRUE.
            ENDIF
!*
!             3.3.2   THICKNESS
!                     - SATEM, ONLY IF IT WOULD BE USED IN MINIMIZATION

          ELSEIF(ICMVNM.EQ.NVNUMB( 4)) THEN
            IF(IRDBMX.GT.NDFLMN .OR.
     &       IFLAGS(2).GT.NDFLMN .OR.IFLAGS(3).GT.NDFLMN) THEN
              IF(IOBTYP.EQ.NSATEM) THEN
                IRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
                CALL GEDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,INSTA,IDSTA)
                IF(IDSTA(4).EQ.0) LLTHI(ILAYER) = .TRUE.
              ELSE
                LLTHI(ILAYER) = .TRUE.
              ENDIF
            ENDIF
!*
!             3.3.3   PRECIPITABLE WATER CONTENT

          ELSEIF(ICMVNM.EQ.NVNUMB( 6)) THEN
            IF(IRDBMX.GT.NDFLMN .OR.
     &       IFLAGS(2).GT.NDFLMN .OR.IFLAGS(3).GT.NDFLMN) THEN
              LLPWC(ILAYER) = .TRUE.
            ENDIF
!*
!             3.3.4   WIND (U/V/U10M/V10M)

          ELSEIF(ICMVNM.EQ.NVNUMB( 1) .OR. ICMVNM.EQ.NVNUMB( 2)  .OR.
     &     ICMVNM.EQ.NVNUMB(56) .OR. ICMVNM.EQ.NVNUMB(57)) THEN
            IF(IRDBMX.GT.NDFLMN .OR.
     &       IFLAGS(2).GT.NDFLMN .OR.IFLAGS(3).GT.NDFLMN) THEN
              LLWND(ILAYER) = .TRUE.
            ENDIF
!*
!             3.3.5   HUMIDITY (Q)

          ELSEIF(ICMVNM.EQ.NVNUMB(63)) THEN
            IF(IRDBMX.GT.NDFLMN .OR.
     &       IFLAGS(2).GT.NDFLMN .OR.IFLAGS(3).GT.NDFLMN) THEN
              LLHUM(ILAYER) = .TRUE.
            ENDIF
!*
!             3.3.6   TEMPERATURE (T)

          ELSEIF(ICMVNM.EQ.NVNUMB(8)) THEN
            IF(IRDBMX.GT.NDFLMN .OR.
     &       IFLAGS(2).GT.NDFLMN .OR.IFLAGS(3).GT.NDFLMN) THEN
              LLTEM(ILAYER) = .TRUE.
            ENDIF
          ENDIF
!*
!           3.6   CLOSE THE FIRST LOOP

        ENDDO FIRST_LOOP
!*
!     ------------------------------------------------------------------

!*       4.       STUDY THE VERTICAL CONSISTENCY OF LAYERS
!                 ----------------------------------------
!*
!           4.0   INITILIZE SOME COUNTERS

        IGEO = 0
        IWND = 0
        IHUM = 0
        IPWC = 0
        ITHI = 0
        ITEM = 0
!*
!           4.1   GEOPOTENTIAL
!                 - LOOP FROM BOTTOM TO TOP OF ATMOSPHERE
!                 - IF 4 BAD LAYERS ARE FOUND, REJECT THOSE LAYERS AND
!                   ALSO THE ONES ABOVE THESE 4

        GEO_LOOP: DO J = NSTDPL, 1, -1
          IF(LLGEO(J)) THEN
            IGEO = IGEO + 1
          ELSE
            IGEO = 0
          ENDIF
          IF(IGEO.EQ.4) THEN
            DO JINN = J+3, 1, -1
              LLGEOF(JINN) = .TRUE.
            ENDDO
            EXIT GEO_LOOP
          ENDIF
        ENDDO GEO_LOOP
!*
!           4.2   THICKNESS
!                 - IF 4 BAD LAYERS FOUND, REJECT ALL LAYERS
!                 - IF 1 BAD LAYER IN SATEM, REJECT ALL LAYERS

        THI_LOOP: DO J = NSTDPL, 1, -1
          IF(LLTHI(J)) THEN
            IF(IOBTYP.EQ.NSATEM) THEN
              ITHI = 4
            ELSE
              ITHI = ITHI + 1
            ENDIF
          ELSE
            ITHI = 0
          ENDIF
          IF(ITHI.EQ.4) THEN
            DO JINN = NSTDPL, 1, -1
              LLTHIF(JINN) = .TRUE.
            ENDDO
            EXIT THI_LOOP
          ENDIF
        ENDDO THI_LOOP
!*
!           4.3   PRECIPITABLE WATER CONTENT
!                 - IF 4 BAD LAYERS FOUND, REJECT ALL LAYERS

        PWC_LOOP: DO J = NSTDPL, 1, -1
          IF(LLPWC(J)) THEN
            IPWC = IPWC + 1
          ELSE
            IPWC = 0
          ENDIF
          IF(IPWC.EQ.4) THEN
            DO JINN = NSTDPL, 1, -1
              LLPWCF(JINN) = .TRUE.
            ENDDO
            EXIT PWC_LOOP
          ENDIF
        ENDDO PWC_LOOP
!*
!           4.4   WIND
!                 - IF 4 BAD LAYERS FOUND, REJECT DATA IN THOSE LAYERS

        WND_LOOP: DO J = NSTDPL, 1, -1
          IF(LLWND(J)) THEN
            IWND = IWND + 1
          ELSE
            IWND = 0
          ENDIF
          IF(IWND.EQ.4) THEN
            DO JINN = J, J+3
              LLWNDF(JINN) = .TRUE.
            ENDDO
            IWND = 0
          ENDIF
        ENDDO WND_LOOP
!*
!           4.5   HUMIDITY
!                 - IF 4 BAD LAYERS FOUND, REJECT DATA IN THOSE LAYERS

        HUM_LOOP: DO J = NSTDPL, 1, -1
          IF(LLHUM(J)) THEN
            IHUM = IHUM + 1
          ELSE
            IHUM = 0
          ENDIF
          IF(IHUM.EQ.4) THEN
            DO JINN = J, J+3
              LLHUMF(JINN) = .TRUE.
            ENDDO
            IHUM = 0
          ENDIF
        ENDDO HUM_LOOP
!*
!           4.6   TEMPERATURE
!                 - IF 4 BAD LAYERS FOUND, REJECT DATA IN THOSE LAYERS
!
        TEM_LOOP: DO J = NSTDPL, 1, -1
          IF(LLTEM(J)) THEN
            ITEM = ITEM + 1
          ELSE
            ITEM = 0
          ENDIF
          IF(ITEM.EQ.4) THEN
            DO JINN = J, J+3
              LLTEMF(JINN) = .TRUE.
            ENDDO
            ITEM = 0
          ENDIF
        ENDDO TEM_LOOP
!*
!     ------------------------------------------------------------------

!*       5.       CLEAN THE PROFILES ACCORDINGLY (REJECT AND HIT AN EVENT)
!                 --------------------------------------------------------
!*
!           5.0   SECOND LOOP OVER THE REPORT

        SECOND_LOOP: DO JNLV = 1, INLV
          ILEV = IPOS+(JNLV-1)*IBLN
!*
!           5.1   VARIABLE

          ICMVNM = INTREA(ROBSAR(ILEV+NCMVNM))
          ISQN   = INTREA(ROBSAR(ILEV+NCMESQN))
!*
!           5.2   FIND INDEX OF THE CLOSEST STD-PRESS LEVEL

          ZCMPPP = ROBSAR(ILEV+NCMPPP)
          CALL FINDL(ZCMPPP,ILAYER,ZDIFF)
!*
!           5.3   GEOPOTENTIAL

          IF(ICMVNM.EQ.NVNUMB( 3)) THEN
            IF(LLGEOF(ILAYER)) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(22))
            ENDIF
!*
!           5.4   THICKNESS

          ELSEIF(ICMVNM.EQ.NVNUMB( 4)) THEN
            IF(LLTHIF(ILAYER)) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(22))
            ENDIF
!*
!           5.5   PRECIPITABLE WATER CONTENT

          ELSEIF(ICMVNM.EQ.NVNUMB( 6)) THEN
            IF(LLPWCF(ILAYER)) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(22))
            ENDIF
!*
!           5.6   WIND

          ELSEIF(ICMVNM.EQ.NVNUMB( 1) .OR. ICMVNM.EQ.NVNUMB( 2)  .OR.
     &     ICMVNM.EQ.NVNUMB(56) .OR. ICMVNM.EQ.NVNUMB(57)) THEN
            IF(LLWNDF(ILAYER)) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(22))
            ENDIF
!*
!           5.7   HUMIDITY

          ELSEIF(ICMVNM.EQ.NVNUMB(63)) THEN
            IF(LLHUMF(ILAYER)) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(22))
            ENDIF
C*
C           5.8   TEMPERATURE
C
          ELSEIF(ICMVNM.EQ.NVNUMB(8)) THEN
            IF(LLTEMF(ILAYER)) THEN
              CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
              CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(22))
            ENDIF
          ENDIF
!*
!           5.9   CLOSE THE SECOND LOOP

        ENDDO SECOND_LOOP

!*    ------------------------------------------------------------------

!*       6.       CLOSE THE LOOP OVER OBSERVATIONS
!                 --------------------------------

      ENDDO OBS_LOOP
!*
!     ------------------------------------------------------------------

!*       7.       RETURN
!                 ------
 7    CONTINUE
      RETURN
      END SUBROUTINE VERCO
