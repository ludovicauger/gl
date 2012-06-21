      SUBROUTINE SUEMPLAT(KMEDIAP,KRESTM,KDGSA,KDGL,KPROCA,KMYSETA,
     &                   KFRSTLAT,KLSTLAT,KFRSTLOFF,
     &                   KPTRFRSTLAT,KPTRLSTLAT,KPTRFLOFF,
     &                   KULTPP,KPROCL,KPTRLS,LDSPLIT,LDSPLITLAT)

!**** *SUEMPLAT * - Routine to initialize parallel environment

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUEMPLAT *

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
!        JF. Estrade:97-11-13 Adaptation to ALADIN case
!        J.Boutahar: 98-07-06  phasing with CY19
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPRINTLEV,LOUTPUT  ,LELAM
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGSAG   ,NDGUXG
      USE YOMGEM   , ONLY : NLOENG
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM

      IMPLICIT LOGICAL (L)
#include "nempar.h"

      INTEGER         :: KMEDIAP
      INTEGER         :: KRESTM 
      INTEGER         :: KDGSA  
      INTEGER         :: KDGL  
      INTEGER         :: KPROCA
      INTEGER         :: KMYSETA
      INTEGER         :: KFRSTLAT(:)
      INTEGER         :: KLSTLAT(:)
      INTEGER         :: KFRSTLOFF 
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
      INTEGER IPTRLAT(NDGL)

!      -----------------------------------------------------------------

!*       1.    Partitioning of latitudes
!              -------------------------

      TCDIS=0.5

      IF (LELAM) THEN
        CALL POSNAM(NULNAM,'NEMPAR')
        READ(NULNAM,NEMPAR)
      ENDIF

      DO JA=1,KPROCA
        INDIC(JA) = 0
      ENDDO

      IMEDIA = 0
      IMEDIAR = 0
      DO JGL=KDGSA,KDGL
        IMEDIA = IMEDIA + NLOENG(JGL)
      ENDDO
      IMEDIAL = IMEDIA / (KDGL-KDGSA+1)
      KMEDIAP = IMEDIA / KPROCA
      IF (LELAM) THEN
        DO JGL=KDGSA,NDGUXG
          IMEDIAR = IMEDIAR + NLOENG(JGL)
        ENDDO
        DO JGL=NDGUXG+1,KDGL
          IMEDIAR = IMEDIAR + TCDIS*NLOENG(JGL)
        ENDDO
        KMEDIAPR = IMEDIAR / KPROCA
      ENDIF

      IF (KMEDIAP .LT. NLOENG(NDGL/2)) THEN
        CALL ABOR1 ('SUEMPLAT: KPROCA TOO BIG FOR THIS RESOLUTION')
      ENDIF
      KRESTM = IMEDIA - KMEDIAP * KPROCA
      IF (LELAM) THEN
        KRESTMR = IMEDIAR -KMEDIAPR/KPROCA
        KMEDIAP = KMEDIAPR
        KRESTM = KRESTMR
      ENDIF

      IF (LDSPLIT) THEN

        IF (.NOT.LELAM) THEN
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
  450       IF (ITOT+NLOENG(IGL).LT.ICOMP) THEN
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
  440       CONTINUE
          ENDDO
  460     IMAXI = KMEDIAP
  530     CONTINUE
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
        ELSE  !LELAM
          IGL = KDGSA
          DO JA=1,KPROCA
            ILAST(JA) = 0
            IPP(JA) = 0
            IFIRST(JA) = 0
            INDIC(JA) = 0
          ENDDO
          IFIRST(1)=1
          ITOT = 0
          IF (KRESTMR.NE.0) KRESTML=1
          DO JA=1,KPROCA
            IF (KRESTMR.NE.0.AND.KRESTML.NE.0) THEN
              KRESTML=KRESTMR-1
              ICOMP=1
            ELSE
              ICOMP=0
            ENDIF
            IF (IPP(JA).LT.NLOENG(IGL-1).AND.JA.NE.1) THEN
              IF (INDIC(JA-1).EQ.0) IFIRST(JA)=IGL
              IF (INDIC(JA-1).NE.0) IFIRST(JA)=IGL-1
            ENDIF
  462       IF (IPP(JA).LT.KMEDIAPR+ICOMP) THEN
              IPP(JA) = IPP(JA) + NLOENG(IGL)
              IGL = IGL + 1
              IF (IGL .EQ. NDGUXG+1) GO TO 471
            ELSE
              IPP(JA+1)= IPP(JA)-(KMEDIAPR+ICOMP)
              IF (IPP(JA+1).NE.0) INDIC(JA)=IGL-1
              ILAST(JA)=IGL-1
              GO TO 441
            ENDIF
            GO TO 462
  441       CONTINUE
          ENDDO
  471     IPROCA=JA
          IF (IPROCA.EQ.KPROCA) THEN
            DO JGL=NDGUXG+1,KDGL
              IPP(IPROCA) = IPP(IPROCA) + NLOENG(JGL)
            ENDDO
            ILAST(IPROCA)=KDGL
          ELSE
            WRITE(NULOUT,*)'this configuration is not yet implemented'
            WRITE(NULOUT,*)'the E zone is splitted!!!!'
            CALL ABOR1 ('SUEMPLAT: EZONE NOT SPLITTED')
          ENDIF
        ENDIF  !LELAM

      ELSE   ! .NOT. LSPLIT

        IF (.NOT.LELAM) THEN
          IGL = KDGL
          DO JA=1,KPROCA
            ILAST(JA) = 0
            IPP(JA) = 0
            IPP1(JA) = 0
            ILAST1(JA) = 0
          ENDDO
          IMAXI = 0
          DO JA=KPROCA,1,-1
  451       IF (IPP(JA).LT.KMEDIAP) THEN
              IPP(JA) = IPP(JA) + NLOENG(IGL)
              IF(ILAST(JA) .EQ. 0) ILAST(JA) = IGL
              IMAXI = MAX (IMAXI,IPP(JA))
              IGL = IGL - 1
              IF (IGL .EQ. 0) GO TO 461
            ELSE
              GO TO 442
            ENDIF
            GO TO 451
  442       CONTINUE
          ENDDO
  461     IMAXIOL = IMAXI
          IND = 0
  531     IF (IMAXI .GE. IMAXIOL .AND. IND .EQ. 1) GO TO 481
          IND = 1
          IMAXIOL = IMAXI
          IMAXI = 0
          IGL = KDGL
          DO JA=KPROCA,1,-1
  511       IF (IPP1(JA)+NLOENG(IGL) .GE. IMAXIOL) GO TO 508
            IPP1(JA) = IPP1(JA) + NLOENG(IGL)
            IF(ILAST1(JA) .EQ. 0) ILAST1(JA) = IGL
            IMAXI = MAX(IMAXI,IPP1(JA))
            IGL = IGL - 1
            IF (IGL .EQ. 0) GO TO 521
            GO TO 511
  508       CONTINUE
          ENDDO
  521     CONTINUE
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
  481     CONTINUE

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
  603     CONTINUE
          IF (IND.EQ.1) GO TO 601
          IND  = 1
          DO JA=1,KPROCA-1
            IF (IPP(JA).GT.IPP(JA+1)) THEN
              IF (IPP(JA)-IPP(JA+1) .GT. IPP(JA+1) + 2 *
     &            NLOENG(ILAST(JA)) -IPP(JA) ) THEN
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
     &              NLOENG(IFIRST(JA+1)) -IPP(JA+1) ) THEN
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
  601     CONTINUE

          IF (KRESTM .GT. 0) KMEDIAP = KMEDIAP + 1
        ELSE  !LELAM
          IGL=KDGSA
          DO JA=1,KPROCA
            ILAST(JA) = 0
            IPP(JA) = 0
            IFIRST(JA) = 0
          ENDDO
          IFIRST(1)=1
          DO JA=1,KPROCA
            IF (JA.NE.1) THEN
              IF (IPP(JA).LT.NLOENG(IGL-1)) IFIRST(JA)=IGL
            ENDIF
  551       IF (IPP(JA).LT.KMEDIAPR) THEN
              IPP(JA) = IPP(JA) + NLOENG(IGL)
              IGL = IGL + 1
              IF (IGL .EQ. NDGUXG+1) GO TO 561
            ELSE
              IPP(JA+1)= IPP(JA)-KMEDIAPR
              ILAST(JA)=IGL-1
              GO TO 542
            ENDIF
            GO TO 551
  542       CONTINUE
          ENDDO
  561     IPROCA=JA
          IF (IPROCA.EQ.KPROCA) THEN
            DO JGL=NDGUXG+1,KDGL
              IPP(IPROCA) = IPP(IPROCA) + NLOENG(JGL)
            ENDDO
            ILAST(IPROCA)=KDGL
          ELSE
            WRITE(NULOUT,*)'this configuration is not yet implemented'
            WRITE(NULOUT,*)'the E zone is splitted!!!!'
            CALL ABOR1 ('SUEMPLAT: EZONE NOT SPLITTED')
          ENDIF
        ENDIF  !LELAM
      ENDIF   !LSPLIT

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
!    NPTRLSTLAT  (pointer to the last  latitude of each A set)

      DO JGL=KDGSA,KDGL
        IPTRLAT  (JGL)=-999
        LDSPLITLAT(JGL)=.FALSE.
      ENDDO
      IPTRLATITUDE=0
      DO JA=1,KPROCA
        DO JGL=KFRSTLAT(JA),KLSTLAT(JA)
          IPTRLATITUDE=IPTRLATITUDE+1
          LDSPLITLAT(JGL)=.TRUE.
          IF( IPTRLAT(JGL).EQ.-999 )THEN
            IPTRLAT(JGL)=IPTRLATITUDE
            LDSPLITLAT(JGL)=.FALSE.
          ENDIF
        ENDDO
      ENDDO
      DO JA=1,KPROCA
        IF( LDSPLITLAT(KFRSTLAT(JA)) )THEN
          KPTRFRSTLAT(JA)=IPTRLAT(KFRSTLAT(JA))+1
        ELSE
          KPTRFRSTLAT(JA)=IPTRLAT(KFRSTLAT(JA))
        ENDIF
        KPTRLSTLAT(JA)=IPTRLAT(KLSTLAT(JA))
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
     &    '('' OUTPUT FROM SUEMPLAT WITH '',I4,'' PROCESSORS'')'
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
        WRITE(UNIT=NULOUT,FMT='('' LSPLITLAT '')')
        WRITE(UNIT=NULOUT,FMT='(50(1X,L1))') LDSPLITLAT(KDGSA:KDGL)
        WRITE(UNIT=NULOUT,FMT='('' NPTRFRSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KPTRFRSTLAT(1:KPROCA)
        WRITE(UNIT=NULOUT,FMT='('' NPTRLSTLAT '')')
        WRITE(UNIT=NULOUT,FMT='(20(1X,I4))') KPTRLSTLAT(1:KPROCA)
      ENDIF

      RETURN
      END SUBROUTINE SUEMPLAT
