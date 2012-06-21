      SUBROUTINE INIPEX(KGL,KDGL,KDGSUR,KX,KY)
#ifdef DOC

!      Purpose.
!      --------
!               Computes intermediate quantities for call to EXTPOLB.

!      Group: adiab
!      ------

!**   Interface.
!     ----------
!       *CALL*  *INIPEX(...)

!    Explicit arguments
!    -------------------
!        INPUT:

!          KGL     - Latitude currently used.
!          KDGL    - Number of latitudes.
!          KDGSUR  - Number of "extra-latitudes"

!        OUTPUT:

!          KX      - Origin latitude where information is available.
!          KY      - Extra-latitude where information has to be copied.

!     Implicit arguments :
!     --------------------
!          None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by CPG or CPG2

!     Reference.
!     ----------

!    Author.
!    -------
!        K. YESSAD
!        Original : 04-96

!     Modifications.
!     --------------
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - dummy argument LDPOLE and code under LDPOLE has been removed.

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      KX=-999
      KY=-999

      IF (KGL.GE.1.AND.KGL.LE.KDGSUR) THEN
        KX=KGL
        KY=1-KGL
      ELSEIF (KGL.GE.(KDGL+1-KDGSUR).AND.KGL.LE.KDGL) THEN
        KX=KGL
        KY=2*KDGL+1-KGL
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE INIPEX


