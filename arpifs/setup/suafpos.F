      SUBROUTINE SUAFPOS

#ifdef DOC

!**** *SUAFPOS*  - INITIALIZE FULL-POS (1st part)

!     PURPOSE.
!     --------
!        INITIALIZE RELATIVE POINTERS AND DESCRIPTORS
!        FOR POST-PROCESSING HELP ARRAYS

!**   INTERFACE.
!     ----------
!       *CALL* *SUAFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-11-08 R. El Khatib (initialisation of NFPROMA moved to SUFPSC2)
!     ------------------------------------------------------------------
#endif


!*    1. RELATIVE POINTERS AND DESCRIPTORS FOR POST-PROCESSING ARRAYS
!        ------------------------------------------------------------

      CALL SURFPDS
      CALL SUWFPDS
      CALL SUAFPDS


      RETURN
      END SUBROUTINE SUAFPOS


