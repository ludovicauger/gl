SUBROUTINE DEALLMSE

!**** *DEALLMSE*  - Deallocate Surfex elementary surfaces

!     Purpose.
!     --------
!        Interface to deallocate Surfex elementary surfaces

!**   Interface.
!     ----------
!        *CALL* *DEALLMSE*

!        Explicit arguments :
!        --------------------
!           None.

!        Implicit arguments :
!        --------------------
!           None.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Author.
!     -------
!         RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 30-Apr-2010
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MODD_IO_SURF_ARO, ONLY : CPGD_SUFFIX,NSTA,NONL,               &
                           & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,     &
                           & NPRCIDS ,NGPSET2PE,NLOENG,NGPTOTL,   &
                           & N_REGIONS
USE MODI_DEALLOC_SURFEX

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALLMSE',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

CALL DEALLOC_SURFEX
IF (ALLOCATED(CPGD_SUFFIX))  DEALLOCATE(CPGD_SUFFIX)
IF (ALLOCATED(NSTA) )        DEALLOCATE(NSTA)
IF (ALLOCATED(NONL) )        DEALLOCATE(NONL)
IF (ALLOCATED(NPTRFRSTLAT) ) DEALLOCATE(NPTRFRSTLAT)
IF (ALLOCATED(NFRSTLAT) )    DEALLOCATE(NFRSTLAT)
IF (ALLOCATED(NLSTLAT) )     DEALLOCATE(NLSTLAT)
IF (ALLOCATED(NPRCIDS) )     DEALLOCATE(NPRCIDS)
IF (ALLOCATED(NGPSET2PE) )   DEALLOCATE(NGPSET2PE)
IF (ALLOCATED(NLOENG) )      DEALLOCATE(NLOENG)
IF (ALLOCATED(NGPTOTL) )     DEALLOCATE(NGPTOTL)
IF (ALLOCATED(N_REGIONS) )   DEALLOCATE(N_REGIONS)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DEALLMSE',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

END SUBROUTINE DEALLMSE
