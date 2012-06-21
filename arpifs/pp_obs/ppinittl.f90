      SUBROUTINE PPINITTL(KPROMA,KSTART,KPROF,KFLEV
     &                   ,PRPRESH,PRPRESF,PRXP,PRXPD
     &                   ,PRPRESH5,PRPRESF5,PRXP5)

!**** *PPINITTL* - SET UP HELP-ARRAYS FOR VERTICAL INTERPOLATION - T.L.

!     PURPOSE.
!     --------
!           SETS UP HELP-ARRAYS FOR PRESSURE LEVEL VERTICAL INTERPOLATION.
!           MUST BE CALLED BEFORE ANY INTERPOLATION ROUTINES.

!**   INTERFACE.
!     ----------
!        *CALL* *PPINITTL(KPROMA,KSTART,KPROF,KFLEV
!                        ,PRPRESH,PRPRESF,PRXP,PRXPD
!                        ,PRPRESH5,PRPRESF5,PRXP5)*

!        EXPLICIT ARGUMENTS :   NONE.
!        --------------------
!        KPROMA - FIRST DIMENSION FOR ARRAYS                           (INPUT-C)
!        KSTART - START OF WORK                                        (INPUT-C)
!        KPROF - NUMBER OF COLOMNS FOR INTERPOLATAION                  (INPUT-C)
!        KFLEV - NUMBER OF INPUT PRESSURE LEVELS                       (INPUT-C)
!        PRPRESH(KPROMA,0:KFLEV) - INPUT HALF LEVEL PRESSURES           (INPUT)
!        PRPRESF(KPROMA,KFLEV) - INPUT FULL LEVEL PRESSURES             (INPUT)
!        PRXP(KPROMA,0:KFLEV,NPPM) - HALF,FULL AND LN HALF,FULL LEVEL P.(OUTPUT)
!        PRXPD(KPROMA,0KFLEV,NPPM) - 1./D(P) AND 1./D(LN(P))           (OUTPUT)
!        PRPRESH5(KPROMA,0:KFLEV) - INPUT HALF LEVEL PRESSURES          (INPUT-C)
!        PRPRESF5(KPROMA,KFLEV) - INPUT FULL LEVEL PRESSURES            (INPUT-C)
!        PRXP5(KPROMA,0:KFLEV,NPPM)- HALF,FULL AND LN HALF,FULL LEVEL P.(INPUT-C)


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

      REAL PRPRESH(KPROMA,0:KFLEV),   PRXP(KPROMA,0:KFLEV,NPPM)
      REAL PRXPD(KPROMA,0:KFLEV,NPPM),  PRPRESF(KPROMA,KFLEV)
      REAL PRPRESH5(KPROMA,0:KFLEV),  PRXP5(KPROMA,0:KFLEV,NPPM)
      REAL PRPRESF5(KPROMA,KFLEV)

!     ------------------------------------------------------------------


!*       1.    COMPUTE HELPVARIABLES RELATED TO INPUT GRID.
!              --------------------------------------------


!*       1.1   PRESSURE AT HALF AND FULL LEVELS/LN PRESSURE AT HALF LEVELS.

      DO JFLEV=1,KFLEV
        DO JL=KSTART,KPROF
          PRXP(JL,JFLEV,1)=PRPRESH(JL,JFLEV)
          PRXP(JL,JFLEV,2)=PRPRESF(JL,JFLEV)
          PRXP(JL,JFLEV,3)=1./PRPRESH5(JL,JFLEV)*PRPRESH(JL,JFLEV)
          PRXP(JL,JFLEV,4)=1./PRPRESF5(JL,JFLEV)*PRPRESF(JL,JFLEV)
        ENDDO
      ENDDO
      DO JL=KSTART,KPROF
        PRXP(JL,0,1)=PRPRESH(JL,0)
        PRXP(JL,0,2)=0.0
        PRXP(JL,0,3)=0.0
        PRXP(JL,0,4)=0.0
      ENDDO

!*       1.2   1/D(PRES) AND 1/D(LN(PRES))
      DO JSLCT=1,NPPM
        DO JFLEV=0,KFLEV-1
          DO JL=KSTART,KPROF
            PRXPD(JL,JFLEV,JSLCT)=-1.0/
     &       (PRXP5(JL,JFLEV+1,JSLCT)-PRXP5(JL,JFLEV,JSLCT))**2*
     &       (PRXP(JL,JFLEV+1,JSLCT)-PRXP(JL,JFLEV,JSLCT))
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPINITTL
