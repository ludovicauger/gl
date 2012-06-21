      SUBROUTINE SIGAM(KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SIGAM* - Solve hydrostatic operator in semi-implicit

!     Purpose.
!     --------
!           Operator gamma to compute p.

!**   Interface.
!     ----------
!        *CALL* *SIGAM(KLEV,KLON,PD,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE       (output)
!        PT    : TEMPERATURE      (input)
!        PSP   : SURFACE PRESSURE (input)
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified 95-10-01 Adapted for Message Passing
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCST   , ONLY : RD
      USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIRPRG

      IMPLICIT LOGICAL(L)
      REAL PD(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PT(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PSP(KNLON)
      REAL ZSPHI(KNLON,0:NFLEVG)
!     ------------------------------------------------------------------

!*       1.    SUM GEOPOTENTIAL, COMPUTES P AND PUT IT IN PD.
!              ----------------------------------------------

      ZSPHI(:,NFLEVG)=0.

      DO JLEV=NFLEVG,1,-1
        DO JLON=1,KNLON
          IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
          ZSPHI(JLON,JLEV-1)=ZSPHI(JLON,JLEV)+RD*PT(IDT)*SILNPR(JLEV)
          PD(IDT)=ZSPHI(JLON,JLEV)+SIALPH(JLEV)*RD*PT(IDT)
     &            +PSP(JLON)*SIRPRG
        ENDDO
      ENDDO

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE SIGAM
