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
!                                      (may be different from NDGSAG)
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

!     Externals.   SUMPLATB and SUEMPLATB.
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
!        JF. Estrade:97-11-13 Adaptation to ALADIN case
!        J.Boutahar: 98-07-06  phasing with CY19
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option + cleanings
!         (correct computation of extrapolar latitudes for KPROCL).
!        Modified 98-12-07 by K. YESSAD and C. FISCHER: cleaning.
!         - merge old sumplat.F and suemplat.F
!         - gather 'lelam' code and 'not lelam' code.
!         - clean (useless duplication of variables, non doctor features).
!         - remodularise according to lelam/not lelam
!           -> lelam features in new routine suemplatb.F,
!              not lelam features in new routine sumplatb.F
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LELAM
      USE YOMDIM   , ONLY : NDGSAG   ,NDGSUR
      USE YOMGEM   , ONLY : NLOENG

      IMPLICIT LOGICAL (L)

!     * DUMMY:
      INTEGER,INTENT(OUT) :: KMEDIAP
      INTEGER,INTENT(OUT) :: KRESTM 
      INTEGER,INTENT(IN)  :: KDGSA  
      INTEGER,INTENT(IN)  :: KDGL  
      INTEGER,INTENT(IN)  :: KPROCA
      INTEGER,INTENT(IN)  :: KMYSETA
      INTEGER,INTENT(OUT) :: KFRSTLAT(:)
      INTEGER,INTENT(OUT) :: KLSTLAT(:)
      INTEGER,INTENT(OUT) :: KFRSTLOFF 
      INTEGER,INTENT(OUT) :: KPTRLAT(:)
      INTEGER,INTENT(OUT) :: KPTRFRSTLAT(:)
      INTEGER,INTENT(OUT) :: KPTRLSTLAT(:)
      INTEGER,INTENT(OUT) :: KPTRFLOFF
      INTEGER,INTENT(OUT) :: KULTPP(:)
      INTEGER,INTENT(OUT) :: KPROCL(NDGSAG:)
      INTEGER,INTENT(OUT) :: KPTRLS(:)
      LOGICAL,INTENT(IN)  :: LDSPLIT
      LOGICAL,INTENT(OUT) :: LDSPLITLAT(:)
      END SUBROUTINE SUMPLAT
