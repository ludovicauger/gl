      SUBROUTINE SITNUAD(KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SITNUAD*   - Continuity equation for semi-implicit.ADJOINT

!     Purpose.
!     --------
!           Evaluate operators Tau and Nu in semi-implicit.

!**   Interface.
!     ----------
!        *CALL* *SITNUA(KLEV,KLON,PD,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE
!        PT    : TEMPERATURE
!        PSP   : SURFACE PRESSURE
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
!        Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original :  89-12-12
!        P. Courtier 92-07-15 Optimisation
!        L. Isaksen  96-02-20 Adapted for Message Passing
!        E.Andersson 96-07-25 Fujitsu vectorisation
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCST   , ONLY : RKAPPA
      USE YOMDYN   , ONLY : SIALPH   ,SILNPR   ,SIDELP   ,SIRDEL   ,
     &            SITR     ,SIRPRN

      IMPLICIT LOGICAL(L)
      REAL PD(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PT(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PSP(KNLON)
      REAL ZSDIV(KNLON,0:NFLEVG)
!     ------------------------------------------------------------------

!*       2.    COMPUTES SURFACE PRESSURE.
!              --------------------------

      DO JLON=1,KNLON
        ZSDIV(JLON,NFLEVG)=SIRPRN*PSP(JLON)
        PSP(JLON)=0.
      ENDDO
!     ------------------------------------------------------------------

!*       1.    SUM DIVERGENCE.
!              ---------------

      DO JLEV=NFLEVG,1,-1
!OCL NOVREC
        DO JLON=1,KNLON
          IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
          PD(IDT)=PD(IDT)+RKAPPA*SITR*SIALPH(JLEV)*PT(IDT)
     &                   +SIDELP(JLEV)*ZSDIV(JLON,JLEV)
          ZSDIV(JLON,JLEV-1)=RKAPPA*SITR*
     &                       SIRDEL(JLEV)*SILNPR(JLEV)*PT(IDT)
     &                      +ZSDIV(JLON,JLEV)
          PT(IDT)=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SITNUAD

