      SUBROUTINE SUALMP0


      USE YOMCT0   , ONLY : NPRGPNS  ,NPRGPEW  ,NPRTRV
      USE YOMMP    , ONLY : NPRCIDS  ,NUMLL    ,NPSURF

#ifdef DOC

!**** *SUALMP0 * - Routine to allocate space for some distributed memory arrays

!     Purpose.
!     --------
!           Allocate space for some of the distributed memory control arrays
!           that are required in the initial part of the distributed memory
!           setup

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

      ALLOCATE(NUMLL(NPRTRV+1))
      ALLOCATE(NPSURF(NPRTRV))
      ALLOCATE(NPRCIDS(NPRGPNS*NPRGPEW))

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUALMP0
