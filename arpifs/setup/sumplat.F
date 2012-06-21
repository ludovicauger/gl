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
! === END OF INTERFACE BLOCK ===


      INTEGER ILAST(KPROCA),IPP1(KPROCA),ILAST1(KPROCA)
      INTEGER IPP(KPROCA), IBRAKE(KPROCA), INDIC(KPROCA)
      INTEGER IFIRST(KPROCA)

!      -----------------------------------------------------------------

!*       1.    Partitioning of latitudes
!              -------------------------

      DO JA=1,KPROCA
        INDIC(JA) = 0
      ENDDO

      IMEDIA = 0
      DO JGL=KDGSA,KDGL
        IMEDIA = IMEDIA + NLOENG(JGL)
      ENDDO
      IMEDIAL = IMEDIA / (KDGL-KDGSA+1)
      KMEDIAP = IMEDIA / KPROCA
      IF (KMEDIAP .LT. NLOENG(NDGL/2)) THEN
        CALL ABOR1 ('SUMPLAT: KPROCA TOO BIG FOR THIS RESOLUTION')
      ENDIF
      KRESTM = IMEDIA - KMEDIAP * KPROCA

      IF (LDSPLIT) THEN

        IF (KRESTM .GT. 0) KMEDIAP = KMEDIAP + 1
        IGL = KDGSA
        DO JA=1,KPROCA
          ILAST1(JA) = 0
          IPP1(JA) = 0
        ENDDO
        ITOT = 0
        ICOMP = 0
        DO JA=1,KPROCA
          IF (JA .LE. KRESTM .OR. KRESTM .EQ. 0) THEN
            ICOMP = ICOMP + KMEDIAP
          ELSE
            ICOMP = ICOMP + KMEDIAP - 1
          ENDIF
  450     IF (ITOT+NLOENG(IGL).LT.ICOMP) THEN
            IPP1(JA) = IPP1(JA) + NLOENG(IGL)
            ITOT = ITOT + NLOENG(IGL)
            IGL = IGL + 1
            IF (IGL .GT. KDGL) THEN
              ILAST1(JA) = IGL - 1
              GO TO 460
            ENDIF
          ELSE
            IF (ITOT+NLOENG(IGL).EQ.ICOMP) THEN
              IBRAKE(JA) = 0
              INDIC(JA) = 0
              IPP1(JA) = IPP1(JA) + NLOENG(IGL)
              ILAST1(JA) = IGL
            ELSE
              IBRAKE(JA) = NLOENG(IGL)
              INDIC(JA) = IGL
              ILAST1(JA) = IGL - 1
            ENDIF
            ITOT = ITOT + NLOENG(IGL)
            IGL = IGL + 1
            IF (IGL .GT. KDGL) GO TO 460
            GO TO 440
          ENDIF
          GO TO 450
  440     continue
        ENDDO
  460   IMAXI = KMEDIAP
  530   CONTINUE
        DO JA=1,KPROCA
          IPP(JA) = IPP1(JA)
          ILAST(JA) = ILAST1(JA)
        ENDDO
        DO JA=1,KPROCA-1
          IF (IPP(JA)+IBRAKE(JA).LE.IMAXI) THEN
            IPP(JA) = IPP(JA) + IBRAKE(JA)
            IF (INDIC(JA) .NE. 0) ILAST(JA) = INDIC(JA)
          ELSEIF (IPP(JA+1)+IBRAKE(JA).LE.IMAXI) THEN
            IPP(JA+1) = IPP(JA+1) + IBRAKE(JA)
          ELSE
            IMAXI = IMAXI + 1
            GO TO 530
          ENDIF
        ENDDO

      ELSE

        IGL = KDGL
        DO JA=1,KPROCA
          ILAST(JA) = 0
          IPP(JA) = 0
          IPP1(JA) = 0
          ILAST1(JA) = 0
        ENDDO
        IMAXI = 0
        DO JA=KPROCA,1,-1
  451     IF (IPP(JA).LT.KMEDIAP) THEN
            IPP(JA) = IPP(JA) + NLOENG(IGL)
            IF(ILAST(JA) .EQ. 0) ILAST(JA) = IGL
            IMAXI = MAX (IMAXI,IPP(JA))
            IGL = IGL - 1
            IF (IGL .EQ. 0) GO TO 461
          ELSE
            GO TO 442
          ENDIF
          GO TO 451
  442     continue
        ENDDO
  461   IMAXIOL = IMAXI
        IND = 0
  531   IF (IMAXI .GE. IMAXIOL .AND. IND .EQ. 1) GO TO 481
        IND = 1
        IMAXIOL = IMAXI
        IMAXI = 0
        IGL = KDGL
        DO JA=KPROCA,1,-1
  511     IF (IPP1(JA)+NLOENG(IGL) .GE. IMAXIOL) GO TO 508
          IPP1(JA) = IPP1(JA) + NLOENG(IGL)
          IF(ILAST1(JA) .EQ. 0) ILAST1(JA) = IGL
          IMAXI = MAX(IMAXI,IPP1(JA))
          IGL = IGL - 1
          IF (IGL .EQ. 0) GO TO 521
          GO TO 511
  508     CONTINUE
        ENDDO
  521   CONTINUE
        IF (IGL.EQ.0) THEN
          DO JA=1,KPROCA
            IPP(JA) = IPP1(JA)
            IPP1(JA) = 0
            ILAST(JA) = ILAST1(JA)
            ILAST1(JA) = 0
          ENDDO
        ELSE
          DO JGL= IGL,1,-1
            IPP1(1) = IPP1(1) + NLOENG(JGL)
            IF(ILAST1(1) .EQ. 0) ILAST1(1) = JGL
          ENDDO
          IMAXI = MAX(IMAXI,IPP1(1))
        ENDIF
        GO TO 531
  481   CONTINUE

!        make the distribution more uniform
!        ----------------------------------
        IFIRST(1) = 0
        IF (ILAST(1).GT.0) IFIRST(1) = 1
        DO JA=2,KPROCA
          IF (IPP(JA).GT.0) THEN
            IFIRST(JA) = ILAST(JA-1)+1
          ELSE
            IFIRST(JA) = 0
          ENDIF
        ENDDO
        IND = 0
  603   CONTINUE
        IF (IND.EQ.1) GO TO 601
        IND  = 1
        DO JA=1,KPROCA-1
          IF (IPP(JA).GT.IPP(JA+1)) THEN
            IF (IPP(JA)-IPP(JA+1) .GT. IPP(JA+1) + 2 *
     &          NLOENG(ILAST(JA)) -IPP(JA) ) THEN
              IPP(JA) = IPP(JA) - NLOENG(ILAST(JA))
              IPP(JA+1) = IPP(JA+1) + NLOENG(ILAST(JA))
              IF (ILAST(JA+1) .EQ. 0) ILAST(JA+1) = ILAST(JA)
              IFIRST(JA+1) = ILAST(JA)
              ILAST(JA) = ILAST(JA) - 1
              IF (ILAST(JA).EQ.0) IFIRST(JA) = 0
              IND = 0
            ENDIF
          ELSE
            IF( IFIRST(JA+1).GT.0 )THEN
              IF (IPP(JA+1)-IPP(JA) .GE. IPP(JA) + 2 *
     &            NLOENG(IFIRST(JA+1)) -IPP(JA+1) ) THEN
                IPP(JA) = IPP(JA) + NLOENG(IFIRST(JA+1))
                IPP(JA+1) = IPP(JA+1) - NLOENG(IFIRST(JA+1))
                ILAST(JA) = IFIRST(JA+1)
                IF (IFIRST(JA).EQ.0) IFIRST(JA) = ILAST(JA)
                IF (ILAST(JA+1) .EQ. ILAST(JA)) THEN
                  ILAST(JA+1) = 0
                  IFIRST(JA+1) = 0
                ELSE
                  IFIRST(JA+1) = IFIRST(JA+1) + 1
                ENDIF
                IND = 0
              ENDIF
            ENDIF
          ENDIF
        ENDDO
        GO TO 603
  601   CONTINUE

        IF (KRESTM .GT. 0) KMEDIAP = KMEDIAP + 1
     
      ENDIF

!    Computation of first and last latitude of processor sets
!    -----------  in grid-point-space -----------------------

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

!    Initialise following data structures:-
!    NPTRLAT     (pointer to the start of each latitude)
!    LSPLITLAT   (TRUE if latitude is split over two A sets)
!    NPTRFRSTLAT (pointer to the first latitude of each A set)
!    NPTRLSTLAT  (pointer to the last  latitude of each A set)

      DO JGL=KDGSA,KDGL
        KPTRLAT  (JGL)=-999
        LDSPLITLAT(JGL)=.FALSE.
      ENDDO
      IPTRLAT=0
      DO JA=1,KPROCA
        DO JGL=KFRSTLAT(JA),KLSTLAT(JA)
          IPTRLAT=IPTRLAT+1
          LDSPLITLAT(JGL)=.TRUE.
          IF( KPTRLAT(JGL).EQ.-999 )THEN
            KPTRLAT(JGL)=IPTRLAT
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

!    Definitions related to distribution of latitudes along sets
!    ------------ in fourier-space -----------------------------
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

! Extend definition of nprocl to handle poles

      IF (NDGSAG.LE.0) THEN
        KPROCL(-1)=KPROCL(2)
        KPROCL(0)=KPROCL(1)
        KPROCL(KDGL+1)=KPROCL(KDGL)
        KPROCL(KDGL+2)=KPROCL(KDGL-1)
      ENDIF

      IA = KPROCL(1)
      KPTRLS(IA) = 1
      DO JA=IA+1,KPROCA
        KPTRLS(JA) = KPTRLS(JA-1) + KULTPP(JA-1)
      ENDDO

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT=
     &    '('' OUTPUT FROM SUMPLAT WITH ''I4,'' PROCESSORS'')'
     &                                         ) KPROCA
        WRITE(UNIT=NULOUT,FMT='('' NULTPP '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KULTPP(1:KPROCA)
        WRITE(UNIT=NULOUT,FMT='('' NPROCL '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KPROCL(KDGSA:KDGL)
        WRITE(UNIT=NULOUT,FMT='('' NFRSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KFRSTLAT(1:KPROCA)
        WRITE(UNIT=NULOUT,FMT='('' NLSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KLSTLAT(1:KPROCA)
        WRITE(UNIT=NULOUT,FMT='('' NFRSTLOFF  NPTRFLOFF '')')
        WRITE(UNIT=NULOUT,FMT='(2(1X,I6))') KFRSTLOFF, KPTRFLOFF
        WRITE(UNIT=NULOUT,FMT='('' NPTRLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KPTRLAT(KDGSA:KDGL)
        WRITE(UNIT=NULOUT,FMT='('' LSPLITLAT '')')
        WRITE(UNIT=NULOUT,FMT='(50(1X,L1))') LDSPLITLAT(KDGSA:KDGL)
        WRITE(UNIT=NULOUT,FMT='('' NPTRFRSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KPTRFRSTLAT(1:KPROCA)
        WRITE(UNIT=NULOUT,FMT='('' NPTRLSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KPTRLSTLAT(1:KPROCA)
      ENDIF

      RETURN
      END SUBROUTINE SUMPLAT
