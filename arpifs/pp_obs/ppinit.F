      SUBROUTINE PPINIT(KPROMA,KSTART,KPROF,KFLEV,PRPRESH,PRPRESF,
     &                  PRXP,PRXPD)

!**** *PPINIT* - SET UP HELP-ARRAYS FOR VERTICAL INTERPOLATION

!     PURPOSE.
!     --------
!           SETS UP HELP-ARRAYS FOR PRESSURE LEVEL VERTICAL INTERPOLATION.
!           MUST BE CALLED BEFORE ANY INTEERPOLATION ROUTINES.

!**   INTERFACE.
!     ----------
!        *CALL* *PPINIT(KPROMA,KSTART,KPROF,KFLEV,PRPRESH,PRPRESF,
!                       PRXP,PRXPD)

!        EXPLICIT ARGUMENTS :
!        --------------------

!        KPROMA                  - HORIZONTAL DIMENSIONS.              (INPUT)
!        KSTART                  - START OF WORK                       (INPUT)
!        KPROF                   - DEPTH OF WORK                       (INPUT)
!        KFLEV                   - NUMBER OF INPUT PRESSURE LEVELS     (INPUT)
!        PRPRESH(KPROMA,0:KFLEV)  - INPUT HALF LEVEL PRESSURES          (INPUT)
!        PRPRESF(KPROMA,KFLEV)    - INPUT FULL LEVEL PRESSURES          (INPUT)

!        PRXP(KPROMA,0:KFLEV,NPPM)- HALF,FULL AND LN HALF,FULL LEVEL
!                                  PRESSURES                           (OUTPUT)
!        PRXPD(KPROMA,0:KFLEV,NPPM)- 1./D(P) AND 1./D(LN(P))           (OUTPUT)


!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     EXTERNALS.   NONE.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-12-05
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPPM

      IMPLICIT LOGICAL(L)

      REAL PRPRESH(KPROMA,0:KFLEV)
      REAL PRPRESF(KPROMA,KFLEV)
      REAL PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM)

!     ------------------------------------------------------------------

!*       1.    COMPUTE HELP VARIABLES RELATED TO INPUT GRID.
!              ---------------------------------------------


!*       1.1   PRESSURE/LN PRESSURE AT HALF AND FULL LEVELS


      DO JFLEV=1,KFLEV
        DO JL=KSTART,KPROF
          PRXP(JL,JFLEV,1)=PRPRESH(JL,JFLEV)
          PRXP(JL,JFLEV,2)=PRPRESF(JL,JFLEV)
          PRXP(JL,JFLEV,3)=LOG(PRPRESH(JL,JFLEV))
          PRXP(JL,JFLEV,4)=LOG(PRPRESF(JL,JFLEV))
        ENDDO
      ENDDO

      DO JL=KSTART,KPROF
        PRXP(JL,0,1)=PRPRESH(JL,0)
        PRXP(JL,0,2)=0.1
        PRXP(JL,0,3)=LOG(0.1)
        PRXP(JL,0,4)=LOG(0.1)
      ENDDO

!*       1.2   1/D(PRES) AND 1/D(LN(PRES))


      DO JSLCT=1,NPPM
        DO JFLEV=0,KFLEV-1
          DO JL=KSTART,KPROF
            PRXPD(JL,JFLEV,JSLCT)=1.0/
     &       (PRXP(JL,JFLEV+1,JSLCT)-PRXP(JL,JFLEV,JSLCT))
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPINIT
