      SUBROUTINE SPREORD(KFLEV,PSPOLD,PSPNEW)


      USE YOMDIM   , ONLY : NSMAX    ,NSEFRE   ,NSPEC2
      USE YOMLAP   , ONLY : NSPINDX  ,NSPZERO

#ifdef DOC

!**** *SPREORD*  - Reorder spectral data from old to new (grib-like) ordering

!     Purpose.
!     --------
!           Reorder spectral data structure 

!**   Interface.
!     ----------
!        *CALL* *SPREORD

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-06-10
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)


      REAL PSPOLD(KFLEV,NSEFRE)
      REAL PSPNEW(KFLEV,NSPEC2)

!     ------------------------------------------------------------------

!*       1.   Rearrange spectral data structure 
!             ---------------------------------

      DO JLEV=1,KFLEV
        DO JSP=1,NSEFRE
          PSPNEW(JLEV,NSPINDX(JSP))=PSPOLD(JLEV,JSP)
        ENDDO
        DO JN=0,NSMAX
          PSPNEW(JLEV,NSPZERO(JN))=0.
        ENDDO
      ENDDO
     

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPREORD
