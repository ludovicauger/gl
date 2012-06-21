      SUBROUTINE SUGEM


      USE YOMCT0   , ONLY : NCONF    ,NPROCA   ,LMESSP
      USE YOMIOS   , ONLY : NLEI3D   ,NSPOLEGD

#ifdef DOC

!**** *SUGEM*  - Initialize geometry parameters - first part
!                and Legendre polynomials

!     Purpose.
!     --------
!           Initialize geometry and Legendre polynomials

!**   Interface.
!     ----------
!        *CALL* *SUGEM

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!              COMMON YOMCT0
!              COMMON YOMCT0B
!              COMMON YOMDIM
!              COMMON YOMIOS

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                   SULEG  -  initialize Legendre polynomials
!                   SUGEM1 -  Initialize geometry parameters - first part
!                   SULEG2 -  write Legendre polynomials on workfile or LFI file
!                   Called by SU0YOMB.
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad el Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 94-02-03
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------
      REAL ZPNM(NLEI3D,NSPOLEGD)

!     ------------------------------------------------------------------

!*       1.    Initialize Legendre polynomials
!              -------------------------------

      IF (NCONF.NE.911.AND.NCONF.NE.912) CALL SULEG(ZPNM)

!     ------------------------------------------------------------------

!*       2.    Initialize geometry parameters - first part - b
!              -----------------------------------------------

      CALL SUGEM1B

!     ------------------------------------------------------------------

!*       3.    write Legendre polynomials on workfile or LFI file
!              --------------------------------------------------

      IF (NCONF.NE.911.AND.NCONF.NE.912) CALL SULEG2(ZPNM)


!     ------------------------------------------------------------------

!*       3.    Transpose Legendre Polynomials (DM version)
!              -------------------------------------------

      IF(LMESSP) THEN
        IF(NPROCA.GT.1) THEN
          CALL SUTRLE(ZPNM)
        ENDIF
        CALL SUCOPYLE(ZPNM)
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGEM
