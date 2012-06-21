      SUBROUTINE SISCAL(KLEV,KLON,PT1,PSP1,PT2,PSP2,PSC,KNLON)

!**** *SISCAL*  - Scalar product for mass variable

!     Purpose.
!     --------
!           Evaluate the available potential energy
!**   Interface.
!     ----------
!        *CALL* *SISCAL(KLEV,KLON,PT1,PSP1,PT2,PSP2,PSC,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PT1,2 : TEMPERATURE
!        PSP1,2: SURFACE PRESSURE
!        PSC   : Scalar product
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 92-06-15
!        L. Isaksen : 96-04-04 Adapted for Message Passing
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCST   , ONLY : RCPD
      USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN

      IMPLICIT LOGICAL(L)
      REAL PT1(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PSP1(KNLON)
      REAL PT2(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PSP2(KNLON)
      REAL PSC(KNLON)
!     ------------------------------------------------------------------

!*       1.    Computes scalar product.
!              ------------------------

      DO JLON=1,KNLON
        PSC(JLON)=PSP1(JLON)*PSP2(JLON)*SIRPRG/SIRPRN*.5
      ENDDO
      DO JLEV=1,NFLEVG
        DO JLON=1,KNLON
          IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
          PSC(JLON)=PSC(JLON)+PT1(IDT)*PT2(IDT)*SIDELP(JLEV)*RCPD/
     &              SITR*.5
        ENDDO
      ENDDO
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SISCAL

