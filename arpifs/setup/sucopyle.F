      subroutine sucopyle(pnm)

!**** *sucopyle * - local copy of Legendre polynomials during set-up

!     Purpose.
!     --------
!           local copy of Legendre polynomials during set-up

!**   Interface.
!     ----------
!        *call* *sucopyle*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NTMAX    ,NUMP
      USE YOMIOS   , ONLY : NLEI3D   ,NSPOLEGD
      USE YOMLEG   , ONLY : RPNM     ,NPMT     ,NPMG
      USE YOMLAP   , ONLY : MYMS
      USE YOMMP    , ONLY : MYSETA   ,NLATLS   ,NLATLE

      IMPLICIT LOGICAL (L)
      real pnm(nlei3d,nspolegd)
!     ------------------------------------------------------------------

!*    copy data from pnm to rpnm

      do jmloc=1,nump
        im = myms(jmloc)
        do jgl=nlatls(myseta),nlatle(myseta)
          iglloc = jgl-nlatls(myseta)+1
          do jn=1,ntmax-im+2
            rpnm(jgl,npmt(im)+jn) = pnm(iglloc,npmg(im)+jn)
          enddo
        enddo
      enddo 

      end
