      SUBROUTINE GPPWCAD(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP
     &                                         ,PQ5,PRXP5)

!**** *GPPWCAD* - Computes half level PWC.

!     Purpose.
!     --------
!           Computes half level PWC, adjoint.

!**   Interface.
!     ----------
!        *CALL* *GPPWCAD(KPROMA,KSTART,KPROF,KFLEV,PWCH,PQ,PRXP
!                                              ,PQ5,PRXP5)

!        Explicit arguments :
!        --------------------
!        KPROMA                      - HORIZ. DIMENSIONING        (INPUT-C)
!        KSTART                      - START OF WORK              (INPUT-C)
!        KPROF                       - DEPTH OF WORK              (INPUT-C)
!        KFLEV                       - NUMBER OF LEVELS           (INPUT-C)
!        PWCH(KPROMA,0:KFLEV)        - HALF LEVEL PWC             (OUTPUT)
!        PQ  (KPROMA,KFLEV)          - HUMIDITY                   (INPUT)
!        PRXP(KPROMA,0:KFLEV,NPPM)  - HALF,FULL AND LN HALF LEVEL
!                                     PRESSURES (SEE PPINIT)   (INPUT)
!        PQ5 (KPROMA,KFLEV)          - HUMIDITY                   (INPUT-T)
!        PRXP5(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF LEVEL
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

      REAL PQ5   (KPROMA,  KFLEV)
      REAL PRXP5(KPROMA,0:KFLEV,NPPM)

!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF LEVEL PWC
!              -----------------------

      ZRGI=1./RG
      DO JLEV=KFLEV,1,-1
        DO JL=KSTART,KPROF
          ZDELP5=PRXP5(JL,JLEV,1)-PRXP5(JL,JLEV-1,1)

          PQ(JL,JLEV)=PQ(JL,JLEV)+ZRGI*ZDELP5*PWCH(JL,JLEV)
          ZDELP=ZRGI*PQ5(JL,JLEV)*PWCH(JL,JLEV)
          PWCH(JL,JLEV-1)=PWCH(JL,JLEV-1)+PWCH(JL,JLEV)
          PWCH(JL,JLEV)=0.

          PRXP(JL,JLEV,1)=PRXP(JL,JLEV,1)+ZDELP
          PRXP(JL,JLEV-1,1)=PRXP(JL,JLEV-1,1)-ZDELP
        ENDDO
      ENDDO
      DO JL=KSTART,KPROF
        PWCH(JL,0)=0.
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPPWCAD
