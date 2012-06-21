      SUBROUTINE GATHERCOST2(PFSPALT,PFSPSUR,PSPALTG,PSPSURG)

!**** *GATHERCOST2*  - Gather partitioned spectral cost function contributions

!     Purpose.
!     --------
!           Build up global spectral cost function arrays.
!           The global versions will be available on all PE's.
!           This is done in a reproducible manner.

!**   Interface.
!     ----------
!        *CALL* *GATHERCOST2(PFSPALT,PFSPSUR,PSPALTG,PSPSURG)

!        Explicit arguments :
!        --------------------
!        PFSPALT(NFLEVL,NF3D,NUMP)    : Local part of ALT cost function
!        PFSPSUR(NFD2D,NUMP)          : Local part of SUR cost function
!        PSPALTG(NFLEVL,NF3D,0:NSMAX) : Global version of cost function
!        PSPSURG(NFD2D,0:NSMAX)       : Global version of cost function

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  Communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original   : 96-04-04
!        L. Isaksen : 96-07-07
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NF3D     ,NFD2D    ,
     &            NSMAX    ,NUMP
      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMLAP   , ONLY : MYMS
      USE YOMMP    , ONLY : NPRCIDS  ,NCOSTLAG ,NUMPP    ,NPTRMS   ,
     &            NALLMS   ,NUMLL    ,NPTRLL   ,MYLEVS   ,MYSENDG  ,
     &            MYRECVG
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGCOST

      IMPLICIT LOGICAL(L)
      REAL,INTENT(IN)  :: PFSPALT(:,:,:)
      REAL,INTENT(IN)  :: PFSPSUR(:,:)
      REAL,INTENT(OUT) :: PSPALTG(NFLEVG,NF3D,0:NSMAX)
      REAL,INTENT(OUT) :: PSPSURG(NFD2D,0:NSMAX)
      END SUBROUTINE GATHERCOST2
