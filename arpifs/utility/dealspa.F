      SUBROUTINE DEALSPA


      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPAUX    ,SP5A3    ,
     &            SP5A2    ,SP7A3    ,SP7A2    ,SPQPRIME ,SPA3SAVE ,
     &            SPA2SAVE ,SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SP7VOR   ,SP7DIV   ,SPHV     ,SPT      ,SPQ      ,
     &            SPO3     ,SPW      ,SPS      ,SPSPD    ,SPSVD    ,
     &            SP5HV    ,SP5T     ,SP5Q     ,SP5O3    ,SP5W     ,
     &            SP5S     ,SP5SPD   ,SP5SVD   ,SP7HV    ,SP7T     ,
     &            SP7Q     ,SP7O3    ,SP7W     ,SP7S     ,SP7SPD   ,
     &            SP7SVD   ,SPSV     ,SP5SV    ,SP7SV    ,SPD2D    ,
     &            SPSP     ,SP5D2D   ,SP5SP    ,SP7D2D   ,SP7SP    ,
     &            SPC2D    ,SPOR     ,SP5C2D   ,SP5OR    ,SP7C2D   ,
     &            SP7OR    ,SPEVELT1
      USE YOMLAP   , ONLY : NSPINDXG ,NVAINDX  ,NSPNSUM
      USE YOMSPT7  , ONLY : SPA3T7   ,SPA2T7

#ifdef DOC

!**** *DEALSPA*   - Routine to release spectral arrays

!     Purpose.
!     --------
!           To deallocate spectral arrays
!**   Interface.
!     ----------
!        *CALL* *DEALSPA

!        Explicit arguments :
!        --------------------
!        None.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by FREEMEM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 95-09-28
!        Modified JUN 1997 by K. YESSAD: add missing deallocations.
!        Modified 97-11-18 by E. Holm  : add ozone deallocations.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


!      ----------------------------------------------------------------

!*       1.    RELEASE SPECTRAL ARRAYS
!              -----------------------

      IF (ALLOCATED(SPA3    )) DEALLOCATE(SPA3)
      IF (ALLOCATED(SPA2    )) DEALLOCATE(SPA2)
      IF (ALLOCATED(SPA3SAVE)) DEALLOCATE(SPA3SAVE)
      IF (ALLOCATED(SPA2SAVE)) DEALLOCATE(SPA2SAVE)
      IF (ALLOCATED(SPAUX   )) DEALLOCATE(SPAUX)

      IF (ALLOCATED(SP7A3   )) DEALLOCATE(SP7A3)
      IF (ALLOCATED(SP7A2   )) DEALLOCATE(SP7A2)

      IF (ALLOCATED(SP5A3   )) DEALLOCATE(SP5A3)
      IF (ALLOCATED(SP5A2   )) DEALLOCATE(SP5A2)

      IF (ALLOCATED(SPQPRIME)) DEALLOCATE(SPQPRIME)

      IF (ALLOCATED(SPA3T7))   DEALLOCATE(SPA3T7)
      IF (ALLOCATED(SPA2T7))   DEALLOCATE(SPA2T7)

!*       2.    NULLIFY POINTERS
!              ----------------

      IF (ASSOCIATED(SPVOR    )) NULLIFY(SPVOR)
      IF (ASSOCIATED(SPDIV    )) NULLIFY(SPDIV)
      IF (ASSOCIATED(SPHV     )) NULLIFY(SPHV)
      IF (ASSOCIATED(SPT      )) NULLIFY(SPT)
      IF (ASSOCIATED(SPQ      )) NULLIFY(SPQ)
      IF (ASSOCIATED(SPO3     )) NULLIFY(SPO3)
      IF (ASSOCIATED(SPW      )) NULLIFY(SPW)
      IF (ASSOCIATED(SPS      )) NULLIFY(SPS)
      IF (ASSOCIATED(SPSV     )) NULLIFY(SPSV)
      IF (ASSOCIATED(SPSPD    )) NULLIFY(SPSPD)
      IF (ASSOCIATED(SPSVD    )) NULLIFY(SPSVD)
      IF (ASSOCIATED(SPD2D    )) NULLIFY(SPD2D)
      IF (ASSOCIATED(SPSP     )) NULLIFY(SPSP)
      IF (ASSOCIATED(SPEVELT1 )) NULLIFY(SPEVELT1)
      IF (ASSOCIATED(SPC2D    )) NULLIFY(SPC2D)
      IF (ASSOCIATED(SPOR     )) NULLIFY(SPOR)

      IF (ASSOCIATED(SP5VOR   )) NULLIFY(SP5VOR)
      IF (ASSOCIATED(SP5DIV   )) NULLIFY(SP5DIV)
      IF (ASSOCIATED(SP5HV    )) NULLIFY(SP5HV)
      IF (ASSOCIATED(SP5T     )) NULLIFY(SP5T)
      IF (ASSOCIATED(SP5Q     )) NULLIFY(SP5Q)
      IF (ASSOCIATED(SP5O3    )) NULLIFY(SP5O3)
      IF (ASSOCIATED(SP5W     )) NULLIFY(SP5W)
      IF (ASSOCIATED(SP5S     )) NULLIFY(SP5S)
      IF (ASSOCIATED(SP5SV    )) NULLIFY(SP5SV)
      IF (ASSOCIATED(SP5SPD   )) NULLIFY(SP5SPD)
      IF (ASSOCIATED(SP5SVD   )) NULLIFY(SP5SVD)
      IF (ASSOCIATED(SP5D2D   )) NULLIFY(SP5D2D)
      IF (ASSOCIATED(SP5SP    )) NULLIFY(SP5SP)
      IF (ASSOCIATED(SP5C2D   )) NULLIFY(SP5C2D)
      IF (ASSOCIATED(SP5OR    )) NULLIFY(SP5OR)

      IF (ASSOCIATED(SP7VOR   )) NULLIFY(SP7VOR)
      IF (ASSOCIATED(SP7DIV   )) NULLIFY(SP7DIV)
      IF (ASSOCIATED(SP7HV    )) NULLIFY(SP7HV)
      IF (ASSOCIATED(SP7T     )) NULLIFY(SP7T)
      IF (ASSOCIATED(SP7Q     )) NULLIFY(SP7Q)
      IF (ASSOCIATED(SP7O3    )) NULLIFY(SP7O3)
      IF (ASSOCIATED(SP7W     )) NULLIFY(SP7W)
      IF (ASSOCIATED(SP7S     )) NULLIFY(SP7S)
      IF (ASSOCIATED(SP7SV    )) NULLIFY(SP7SV)
      IF (ASSOCIATED(SP7SPD   )) NULLIFY(SP7SPD)
      IF (ASSOCIATED(SP7SVD   )) NULLIFY(SP7SVD)
      IF (ASSOCIATED(SP7D2D   )) NULLIFY(SP7D2D)
      IF (ASSOCIATED(SP7SP    )) NULLIFY(SP7SP)
      IF (ASSOCIATED(SP7C2D   )) NULLIFY(SP7C2D)
      IF (ASSOCIATED(SP7OR    )) NULLIFY(SP7OR)

      IF (ALLOCATED(NSPINDXG)) DEALLOCATE(NSPINDXG)
      IF (ALLOCATED(NVAINDX)) DEALLOCATE(NVAINDX)
      IF (ALLOCATED(NSPNSUM)) DEALLOCATE(NSPNSUM)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE DEALSPA
