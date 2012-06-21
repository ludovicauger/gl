      SUBROUTINE SUBMAT

!**** *SUBMAT*  Initialize vertical structure matrix

!     Purpose.
!     --------
!           Initialize vertical structure matrix used for semi-implicit
!         scheme and the normal mode initialization.

!**   Interface.
!     ----------
!        *CALL* *SUBMAT

!        Explicit arguments :  None
!        --------------------
!        Implicit arguments :
!        --------------------
!           Matrix SIB in YOMDYN
!     Method.
!     -------
!        See documentation

!     Externals.    SIGAM - gamma operator of the semi-implicit
!     ----------    SITNU - tau and nu operators of the semi-implicit

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDYN   , ONLY : SIB

      IMPLICIT LOGICAL(L)

!     ZD   : DIVERGENCE ARRAY
!     ZT   : TEMPERATURE ARRAY
!     ZSP  : SURFACE PRESSURE ARRAY

      REAL ZD(NFLEVG,NFLEVG)
      REAL ZT(NFLEVG,NFLEVG)
      REAL ZSP(NFLEVG)
!      ----------------------------------------------------------------

!*       1.    INITIALIZE.
!              -----------

      DO JLEV=1,NFLEVG
        DO JLON=1,NFLEVG
          ZD(JLON,JLEV)=1.-MIN(ABS(REAL(JLON-JLEV)),1.)
        ENDDO
      ENDDO

!      ---------------------------------------------------------------

!*       2.    COMPUTES THE MATRIX.
!              --------------------

      CALL SITNU(1,NFLEVG,ZD,ZT,ZSP,NFLEVG)
      CALL SIGAM(1,NFLEVG,ZD,ZT,ZSP,NFLEVG)
!      ----------------------------------------------------------------

!*       3.    STORAGE OF MATRIX.
!              ------------------

      DO JLEV=1,NFLEVG
        DO JLON=1,NFLEVG
          SIB(JLON,JLEV)=ZD(JLON,JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUBMAT
