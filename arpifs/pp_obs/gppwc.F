      SUBROUTINE GPPWC(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP)

!**** *GPPWC* - Computes half level PWC.

!     Purpose.
!     --------
!           Computes half level PWC.

!**   Interface.
!     ----------
!        *CALL* *GPPWC(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP)

!        Explicit arguments :
!        --------------------
!        KPROMA                     - HORIZ. DIMENSIONING      (INPUT)
!        KSTART                     - START OF WORK            (INPUT)
!        KPROF                      - DEPTH OF WORK            (INPUT)
!        KFLEV                      - NUMBER OF LEVELS         (INPUT)
!        PWCH (KPROMA,0:KFLEV)      - HALF LEVEL PWC           (OUTPUT)
!        PQ  (KPROMA,KFLEV)         - HUMIDITY                 (INPUT)
!        PRXP(KPROMA,0:KFLEV,NPPM)  - HALF,FULL AND LN HALF LEVEL
!                                     PRESSURES (SEE PPINIT)   (INPUT)

!        Implicit arguments :    None.
!        --------------------

!     Method.
!     -------
!        See documentation.

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Erik Andersson, based on PP-routines by
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-06-08

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM
      USE YOMCST   , ONLY : RG

      IMPLICIT LOGICAL (L)
      REAL PWCH  (KPROMA,0:KFLEV)
      REAL PQ    (KPROMA,  KFLEV)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)

!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF LEVEL PWC
!              -----------------------

      ZRGI=1./RG
      DO JL=KSTART,KPROF
        PWCH(JL,0)=0.
      ENDDO
      DO JLEV=1,KFLEV
        DO JL=KSTART,KPROF
          ZDELP=PRXP(JL,JLEV,1)-PRXP(JL,JLEV-1,1)
          PWCH(JL,JLEV)=PWCH(JL,JLEV-1)+PQ(JL,JLEV)*ZDELP*ZRGI
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPPWC
