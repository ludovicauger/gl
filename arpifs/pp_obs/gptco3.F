      SUBROUTINE GPTCO3(KPROMA,KSTART,KPROF,KFLEV,PDELP,PO3,PDTCO3)

!**** *GPTCO3* - COMPUTES TOTAL COLUMN OZONE

!     Purpose.
!     --------
!           Computes total column ozone.

!**   Interface.
!     ----------
!        *CALL* *GPTCO3(KPROMA,KSTART,KPROF,KFLEV,PDELP,PO3,PDTCO3)

!        Explicit arguments :
!        --------------------
!        KPROMA                     - HORIZ. DIMENSIONING      (INPUT)
!        KSTART                     - START OF WORK            (INPUT)
!        KPROF                      - DEPTH OF WORK            (INPUT)
!        KFLEV                      - NUMBER OF LEVELS         (INPUT)
!        PDELP(KPROMA,0:KFLEV+1)    - PRESSURE ACROSS LAYERS   (INPUT)
!        PO3  (KPROMA,KFLEV)        - OZONE MIXING RATIO       (INPUT)
!        PRXP(KPROMA)               - TOTAL COLUMN OZONE       (OUTPUT)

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
!        Agathe Untch, based on PP-routines by
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-05-22

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,R        ,RMO3

      IMPLICIT LOGICAL (L)
      REAL PDELP  (KPROMA,0:KFLEV+1)
      REAL PO3    (KPROMA,  KFLEV)
      REAL PDTCO3 (KPROMA)

!     ------------------------------------------------------------------

!*       1.    INTEGRATES THE OZONE MIXING RATIO IN THE VERTICAL
!              -------------------------------------------------

      ZRGI=1./RG
      DO JL=KSTART,KPROF
        PDTCO3(JL)=0.
      ENDDO
      DO JLEV=1,KFLEV
        DO JL=KSTART,KPROF
          PDTCO3(JL)=PDTCO3(JL)+PO3(JL,JLEV)*PDELP(JL,JLEV)
        ENDDO
      ENDDO

!        1.1   CHANGE TO DOBSON UNITS (1.e-5 m)


      ZCON=ZRGI*R*273.15/(RMO3*101325.)*1.e+8
      DO JL=KSTART,KPROF
        PDTCO3(JL)=PDTCO3(JL)*ZCON
      ENDDO      

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPTCO3
