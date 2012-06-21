      SUBROUTINE SUMSC(KULOUT)


      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN  ,NLOGLEN  ,NDBLLEN

#ifdef DOC

!**** *SUMSC * - Routine to initialize machine specific constants

!     Purpose.
!     --------
!           Initialize machine (compiler) constants

!**   Interface.
!     ----------
!        *CALL* *SUMSC(KULOUT)

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------
!        COMMON YOMMSC

!     Method.
!     -------
!        See documentation

!     Externals. N_PRECISION - returns number of bytes occupied by
!     ---------- variable of the type of its argument

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-20
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      REAL ZZ(2)
      INTEGER II(2)
      DOUBLE PRECISION DL(2)

!      1. INITIALIZE LENGHTS (IN BYTES) OF DIFFERENT TYPES

      ZZ(:) = 1.0
      II(:) = 1
      DL(:) = 1.0D+00
      NINTLEN = N_PRECISION(II)
      NREALEN = N_PRECISION(ZZ)
      NLOGLEN = 8
      NDBLLEN = N_PRECISION(DL)
      WRITE(KULOUT,'(4(1X,A,I3))')
     & 'NINTLEN=',NINTLEN,'NREALEN=',NREALEN,
     & 'NLOGLEN=',NLOGLEN,'NDBLLEN=',NDBLLEN

      RETURN
      END SUBROUTINE SUMSC





