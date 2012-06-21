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
! === END OF INTERFACE BLOCK ===

!     * LOCAL:
      INTEGER INDIC(KPROCA),ILAST(KPROCA)

!      -----------------------------------------------------------------

!*       1.    CODE DEPENDING ON 'LELAM': COMPUTATION OF
!              KMEDIAP, KRESTM, INDIC, ILAST.
!              -----------------------------------------

      IF (LELAM) THEN

        CALL SUEMPLATB(KDGSA,KDGL,KPROCA,NLOENG(KDGSA),LDSPLIT,
     &   KMEDIAP,KRESTM,INDIC,ILAST)

      ELSE

        CALL SUMPLATB(KDGSA,KDGL,KPROCA,NLOENG(KDGSA),LDSPLIT,
     &   KMEDIAP,KRESTM,INDIC,ILAST)

      ENDIF

!      -----------------------------------------------------------------

!*       2.    CODE NOT DEPENDING ON 'LELAM': COMPUTATION OF
!              KFRSTLAT TO LDSPLITLAT.
!              ---------------------------------------------


!     * Computation of first and last latitude of processor sets
!       -----------  in grid-point-space -----------------------

      KFRSTLAT(1) = KDGSA
      KLSTLAT(KPROCA) = KDGL
      DO JA=1,KPROCA-1
        IF ((.NOT. LDSPLIT) .OR. INDIC(JA).EQ.0) THEN
          KFRSTLAT(JA+1) = ILAST(JA) + 1
          KLSTLAT(JA) = ILAST(JA)
        ELSE
          KFRSTLAT(JA+1) = INDIC(JA)
          KLSTLAT(JA) = INDIC(JA)
        ENDIF
      ENDDO
      KFRSTLOFF=KFRSTLAT(KMYSETA)-1

!     * Initialise following data structures:-
!       NPTRLAT     (pointer to the start of each latitude)
!       LSPLITLAT   (TRUE if latitude is split over two A sets)
!       NPTRFRSTLAT (pointer to the first latitude of each A set)
!       NPTRLSTLAT  (pointer to the last  latitude of each A set)

      DO JGL=KDGSA,KDGL
        KPTRLAT  (JGL)=-999
        LDSPLITLAT(JGL)=.FALSE.
      ENDDO
      IPTRLATITUDE=0
      DO JA=1,KPROCA
        DO JGL=KFRSTLAT(JA),KLSTLAT(JA)
          IPTRLATITUDE=IPTRLATITUDE+1
          LDSPLITLAT(JGL)=.TRUE.
          IF( KPTRLAT(JGL).EQ.-999 )THEN
            KPTRLAT(JGL)=IPTRLATITUDE
            LDSPLITLAT(JGL)=.FALSE.
          ENDIF
        ENDDO
      ENDDO
      DO JA=1,KPROCA
        IF( LDSPLITLAT(KFRSTLAT(JA)) )THEN
          KPTRFRSTLAT(JA)=KPTRLAT(KFRSTLAT(JA))+1
        ELSE
          KPTRFRSTLAT(JA)=KPTRLAT(KFRSTLAT(JA))
        ENDIF
        KPTRLSTLAT(JA)=KPTRLAT(KLSTLAT(JA))
      ENDDO
      KPTRFLOFF=KPTRFRSTLAT(KMYSETA)-1

!     * Definitions related to distribution of latitudes along sets
!       ------------ in fourier-space -----------------------------
      ISTART = 0
      KULTPP(1) = ILAST(1)
      DO JA=1,KPROCA
        IF(JA.GT.1) THEN
          IF(ILAST(JA).NE.0) THEN
            KULTPP(JA) = ILAST(JA)-ILAST(JA-1)
          ELSE
            KULTPP(JA) = 0
          ENDIF
        ENDIF
        DO JLTLOC=1,KULTPP(JA)
          ILAT = ISTART + JLTLOC
          KPROCL(ILAT) = JA
        ENDDO
        ISTART = ISTART + KULTPP(JA)
      ENDDO

!     * Extend definition of nprocl to handle extrapolar latitudes

      IF(NDGSUR.GE.1)THEN
!DIR$ IVDEP
!OCL NOVREC
        DO JGLSUR=1,NDGSUR
          KPROCL(1-JGLSUR)=KPROCL(JGLSUR)
          KPROCL(KDGL+JGLSUR)=KPROCL(KDGL+1-JGLSUR)
        ENDDO
      ENDIF

!     * Computes KPTRLS.

      IA = KPROCL(1)
      KPTRLS(IA) = 1
      DO JA=IA+1,KPROCA
        KPTRLS(JA) = KPTRLS(JA-1) + KULTPP(JA-1)
      ENDDO

      RETURN
      END SUBROUTINE SUMPLAT
