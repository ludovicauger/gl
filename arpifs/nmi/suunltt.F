      SUBROUTINE SUUNLTT

!**** *SUUNLTT * - Release additional space for spectral tendencies.

!     Purpose.
!     --------
!           Release space for spectral tendencies (in case of stretching).

!**   Interface.
!     ----------
!        *CALL* *SUUNLTT*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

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
!        D. Giard * METEO-FRANCE * , from SUALLPT

!     Modifications.
!     --------------
!        Original : 93-03-19
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMSPTT  , ONLY : SPTVOR   ,SPTDIV   ,SPTT     ,SPTSP

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    PREAMBLE.
!              ---------


      WRITE(UNIT=NULOUT,FMT='(
     & ''  RELEASE SPACE FOR SPECTRAL TENDENCIES'')')

!*       2.    DESALLOCATION.
!              --------------


!** VORTICITY
      DEALLOCATE(SPTVOR)

!** DIVERGENCE
      DEALLOCATE(SPTDIV)

!** TEMPERATURE
      DEALLOCATE(SPTT)

!** SURFACE PRESSURE
      DEALLOCATE(SPTSP)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUUNLTT
