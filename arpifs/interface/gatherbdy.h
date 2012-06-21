      SUBROUTINE GATHERBDY(PRBDY,PRBDYG)

!**** *GATHERBDY*  - Gather a partitioned boundary array to global form

!     Purpose.
!     --------
!           Gather global version of a boundary field RXXX(NBDYSZ) array
!           on each PE

!**   Interface.
!     ----------
!        *CALL* *GATHERBDY(PRBDY,PRBDYG)

!        Explicit arguments :
!        --------------------
!        PRBDY (NBDYSZ)  : Local version of PRBDY (input)
!        PRBDYG(NGPTOTG) : Global version of PRBDY (output)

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
!        Original  : 96-05-05
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,LMESSP
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,MYSETB   ,NLAGBDY  ,
     &            MYSENDG  ,MYRECVG  ,NSTA     ,NONL     ,NPTRFRSTLAT,
     &            NFRSTLAT ,NLSTLAT
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGBDY
      USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NGPTOT   ,NGPTOTMX   ,
     &            NGPTOTG
      USE YOMLUN   , ONLY : NULERR

      IMPLICIT LOGICAL(L)
      REAL ,INTENT(IN)  :: PRBDY(:)
      REAL ,INTENT(OUT) :: PRBDYG(:)
      END SUBROUTINE GATHERBDY
