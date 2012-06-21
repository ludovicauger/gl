      SUBROUTINE REDMO(KSET,KOBS)

!**** SUBROUTINE REDMO - REDUNDANT MASS OBSERVATION

!          HEIKKI JARVINEN   ECMWF          15/OCT/1995

!*    PURPOSE
!     -------

!        IN SYNOP AND PAOB OBSERVATIONS, THERE MAY BE BOTH THE SURFACE
!     PRESSURE AND GEOPOTENTIAL.  ONE OF THESE IS MADE REDUNDANT. (IN THE
!     IFS THE PREFERENCE IS ON SURFACE PRESSURE.)

!**   INTERFACE
!     ---------

!        CALL REDMO(KSET,KOBS)
!     WHERE KSET    = NUMBER OF CURRENT OBSERVATION SET
!           KOBS    = POSITION OF REFERENCE REPORT IN KSET

!        REDMO IS CALLED BY SUBROUTINE REDUN

!*    METHOD
!     ------


!*    EXTERNALS
!     ---------

!        GEDSTA - GET DATUM STATUS
!        CHDSTA - CHANGE DATUM STATUS
!        CHDEVE - CHANGE DATUM EVENT

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------


      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOTP   ,
     &            NCMNLV
      USE YOMCMBDY , ONLY : NCMVNM
      USE YOMOBSET , ONLY : MABNOB
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNMEV  , ONLY : ND1EVENT

      IMPLICIT LOGICAL(L)


      INTEGER IDSTA(4)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.1   FIND OUT OBSERVATION POINTER TO THE REPORT

      IABNOB = MABNOB(KOBS,KSET)
      ICURPO = MOBPNT(IABNOB)
!*
!           1.2   COLLECT HEADER INFORMATION OF REFERENCE REPORT

      IOTP = INTREA(ROBSAR(ICURPO+NCMOTP))
      INLV = INTREA(ROBSAR(ICURPO+NCMNLV))
      IRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
      IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
      IHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
      IPOS = ICURPO + IHLN
      LLPS = .FALSE.
      LLZ  = .FALSE.
!*
!     ------------------------------------------------------------------

!        2.       USE ONLY ONE MASS OBSERVATION
!                 -----------------------------
!*
!           2.1   LOOP OVER THE REPORT

      DO JNLV = 1, INLV
        ILEV = IPOS+(JNLV-1)*IBLN
!*
!           2.2   ACTIVE GEOPOTENTIAL OBSERVATION

        IF(INTREA(ROBSAR(ILEV+NCMVNM)).EQ.NVNUMB( 3)) THEN
          CALL GEDSTA(ROBSAR(ICURPO+1),IRLN,JNLV,ICOUNT,IDSTA)
          IF(IDSTA(2).EQ.1 .OR. IDSTA(3).EQ.1 .OR.
     &       IDSTA(4).EQ.1                       ) GOTO 3
          LLZ = .TRUE.
          IIZ = JNLV
!*
!           2.3   ACTIVE SURFACE PRESSURE OBSERVATION

        ELSEIF(INTREA(ROBSAR(ILEV+NCMVNM)).EQ.NVNUMB(47)) THEN
          CALL GEDSTA(ROBSAR(ICURPO+1),IRLN,JNLV,ICOUNT,IDSTA)
          IF(IDSTA(2).EQ.1 .OR. IDSTA(3).EQ.1 .OR.
     &       IDSTA(4).EQ.1                       ) GOTO 3
          LLPS = .TRUE.
          IIPS = JNLV
        ENDIF
      ENDDO
!*
!           2.4   REJECT ONE MASS OBSERVATION (Z)

      IF(LLZ) THEN
        IF(LLPS) THEN
          CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,IIZ,  '  REJECT')
          CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,IIZ,ND1EVENT(13))
        ENDIF
      ENDIF
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
 3    CONTINUE
      RETURN
      END SUBROUTINE REDMO
