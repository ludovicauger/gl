      SUBROUTINE GATHERCOST1(KDIM,PJBCOST,PJCCOST,PFJBCOSTG,PFJCCOSTG)

!**** *GATHERCOST1*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays

!**   Interface.
!     ----------
!        *CALL* *GATHERCOST1(PJBCOST,PJCCOST,PFJBCOSTG,PFJCCOSTG)

!        Explicit arguments :
!        --------------------
!        KDIM  ( NF3D+NFD2D or NF3D+NFD2D+NFC2D ) : Dimension
!        PJBCOST(KDIM,NUMP)      : Local contribution to JB
!        PJCCOST(KDIM,NUMP)      : Local contribution to JC
!        PFJBCOSTG(KDIM,0:NSMAX) : Global version of JB
!        PFJCCOSTG(KDIM,0:NSMAX) : Global version of JC

!        Implicit arguments :
!        --------------------
!        None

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
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-04-04
!        L. Isaksen : 96-07-07 Fix and cleaning
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NSMAX    ,NUMP
      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMLAP   , ONLY : MYMS
      USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,NUMPP    ,NPTRMS   ,
     &            NALLMS   ,MYSENDG  ,MYRECVG
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGCOST

      IMPLICIT LOGICAL(L)
      REAL PJBCOST(:,:)
      REAL PJCCOST(:,:)
      REAL PFJBCOSTG(KDIM,0:NSMAX)
      REAL PFJCCOSTG(KDIM,0:NSMAX)
      END SUBROUTINE GATHERCOST1
