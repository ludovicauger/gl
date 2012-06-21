      SUBROUTINE SUALMP0


      USE YOMCT0   , ONLY : NPROCA   ,NPROCB
      USE YOMMP    , ONLY : NPRCIDS  ,NUMLL    ,NPSURF

#ifdef DOC

!**** *SUALMP0 * - Routine to allocate space for some distributed memory arrays

!     Purpose.
!     --------
!           Allocate space for most of the distributed memory control arrays

!**   Interface.
!     ----------
!        *CALL* *SUALMP0*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL (L)

      ALLOCATE(NUMLL(NPROCB+1))
      ALLOCATE(NPSURF(NPROCB))
      ALLOCATE(NPRCIDS(NPROCA*NPROCB))

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUALMP0
