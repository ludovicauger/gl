      SUBROUTINE SUMPLAT(KMEDIAP,KRESTM,KDGSA,KDGL,KPROCA,KMYSETA,
     &                   KFRSTLAT,KLSTLAT,KFRSTLOFF,KPTRLAT,
     &                   KPTRFRSTLAT,KPTRLSTLAT,KPTRFLOFF,
     &                   KULTPP,KPROCL,KPTRLS,LDSPLIT,LDSPLITLAT)

!**** *SUMPLAT * - Routine to initialize parallel environment

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUMPLAT *

!     Explicit arguments - input :
!     -------------------- 
!                          KDGSA      -first latitude (grid-space)
!                          KDGL       -last  latitude
!                          KPROCA     -number of processors in A direction
!                          KMYSETA    -process number in A direction
!                          LDSPLIT    -true for latitudes shared between sets

!     Explicit arguments - output:
!     -------------------- 
!                          KMEDIAP    -mean number of grid points per PE
!                          KRESTM     -number of PEs with one extra point
!                          KFRSTLAT   -first latitude row on processor
!                          KLSTLAT    -last  latitude row on processor
!                          KFRSTLOFF  -offset for first latitude in set
!                          KPTRLAT    -pointer to start of latitude    
!                          KPTRFRSTLAT-pointer to first latitude
!                          KPTRLSTLAT -pointer to last  latitude
!                          KPTRFLOFF  -offset for pointer to first latitude
!                          KULTPP     -number of latitudes in process
!                                      (in Fourier space)
!                          KPROCL     -process responsible for latitude
!                                      (in Fourier space)
!                          KPTRLS     -pointer to first global latitude
!                                      of process (in Fourier space)
!                          LDSPLITLAT -true for latitudes which are split

!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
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
!        David Dent:97-06-02 parameters KFRSTLAT etc added
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPRINTLEV,LOUTPUT
      USE YOMMP    , ONLY : NULTPP   ,NPROCL   ,NPTRFRSTLAT,NPTRLSTLAT,
     &            NPTRLAT  ,NFRSTLAT ,NLSTLAT  ,LSPLITLAT,NFRSTLOFF,
     &            NPTRFLOFF
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGSAG
      USE YOMGEM   , ONLY : NLOENG
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

      INTEGER         :: KMEDIAP
      INTEGER         :: KRESTM 
      INTEGER         :: KDGSA  
      INTEGER         :: KDGL  
      INTEGER         :: KPROCA
      INTEGER         :: KMYSETA
      INTEGER         :: KFRSTLAT(:)
      INTEGER         :: KLSTLAT(:)
      INTEGER         :: KFRSTLOFF 
      INTEGER         :: KPTRLAT(:)
      INTEGER         :: KPTRFRSTLAT(:)
      INTEGER         :: KPTRLSTLAT(:)
      INTEGER         :: KPTRFLOFF
      INTEGER         :: KULTPP(:)
      INTEGER         :: KPROCL(NDGSA:)
      INTEGER         :: KPTRLS(:)
      LOGICAL         :: LDSPLIT
      LOGICAL         :: LDSPLITLAT(:)
      END SUBROUTINE SUMPLAT
