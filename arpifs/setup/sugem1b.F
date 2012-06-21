      SUBROUTINE SUGEM1B


      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGLL    ,NDGNH    ,
     &            NDGSUR   ,NDGSA    ,NDGSAG   ,NDGENG   ,NDGENL   ,
     &            NSMAX    ,NTCMAX   ,NDSUR1
      USE YOMGEM   , ONLY : RATATH   ,RATATX   ,NLOEN    ,NLOENG   ,
     &            NMEN     ,NMENTC   ,NMENG    ,NDGLU    ,NSTAGP   ,
     &            NSTTYP   ,NHTYP    ,NBDYSZ   ,NBDYSZG  ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,R4JP     ,RC2P1    ,RC2M1    ,
     &            RCOR0    ,RCOR1    ,RCOR2    ,TEQA     ,TEQREF   ,
     &            RNLGINC  
      USE YOMCT0   , ONLY : NCONF    ,NQUAD    ,NPRINTLEV,LRPOLE   ,
     &            LMESSP   ,LOUTPUT  ,LALLOPR  ,LRETC    ,LWRTC
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NPTRLS   ,NSTA     ,
     &            NONL     ,MYLATS   ,NPTRFLOFF

#ifdef DOC

!**** *SUGEM1B*  - Initialize geometry parameters - first part - b

!     Purpose.
!     --------
!           Initialize geometry

!**   Interface.
!     ----------
!        *CALL* *SUGEM1B

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMGEM
!        COMMON YOMARG

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!                   SUGAW -  calculate Gaussian Latitudes
!     Reference
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        Modified : 95-11-24 Patrick Le Moigne (default value for TEQREF)
!        Modified : 97-11-14 M. Janiskova (initialization of NMENTC) 
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

#include "namgem.h"
!     ------------------------------------------------------------------

      DOUBLE PRECISION DLMU(NDGLG), DLSTRET
      REAL ZSQM2(NDGSAG:NDGENG),ZW(NDGLG)
      INTEGER IDGLU(0:NSMAX,NDGSA:NDGNH)

!     ------------------------------------------------------------------

!*       1.    Return when init. of rotation and stretching matrices.
!              ------------------------------------------------------

      IF (NCONF.EQ.911.OR.NCONF.EQ.912) RETURN

!     ------------------------------------------------------------------

!*       2.    Initialize NLOEN and NMEN.
!              --------------------------

      IF (LMESSP) THEN
        ISTAL=1
        IENDL=NDGLL
      ELSE
        ISTAL=NDGSAG
        IENDL=NDGENG
      ENDIF
      DO JGL=ISTAL,IENDL
        IGLGLO = NPTRLS(MYSETA)+JGL-1
        NMEN(JGL) = NMENG(IGLGLO)
        NLOEN(JGL) = NLOENG(IGLGLO)
        IF (LRETC.OR.LWRTC) THEN
          NMENTC(JGL)=MIN(NMENG(IGLGLO),NTCMAX)
        ENDIF
      ENDDO

!*       2.1    Print NLOEN, NMEN

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN

        WRITE(UNIT=NULOUT,FMT='('' (JGL,NLOEN,NMEN) '')')
        WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')
     &      (JGL,NLOEN(JGL),NMEN(JGL),JGL=ISTAL,IENDL)
      ENDIF

!     ------------------------------------------------------------------

!*       3.    Initialize NDGLU.
!              -----------------

      DO JGL=NDGSA,NDGNH
        DO JM=NMENG(JGL)+1,NSMAX
          IDGLU(JM,JGL)=0
        ENDDO
      ENDDO
      DO JGL=NDGSA,NDGNH
        DO JM=0,NMENG(JGL)
          IDGLU(JM,JGL)=1
        ENDDO
      ENDDO
      IF(LRPOLE) THEN
        ISGL=MAX(NDGSA,0)
      ELSE
        ISGL=1
      ENDIF
      DO JM=0,NSMAX
        NDGLU(JM)=0
        DO JGL=ISGL,NDGNH
          NDGLU(JM)=NDGLU(JM)+IDGLU(JM,JGL)
        ENDDO
      ENDDO
      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JM,NDGLU) '')')
        WRITE(UNIT=NULOUT,FMT='(10(1X,''('',I4,I4,'')''))')
     &      (JM,NDGLU(JM),JM=0,NSMAX)
      ENDIF

!     ------------------------------------------------------------------


!    ALLOCATE AND COMPUTE START POSITION OF LATITUDES IN GRID POINT 
!    ARRAYS LIKE RATATH

      IF (LMESSP) THEN
        ISTALAT=1
        IENDLAT=NDGENL
      ELSE
        ISTALAT=NDGSAG
        IENDLAT=NDGENG
      ENDIF
      LLP = NPRINTLEV.GE.1 .OR. LALLOPR
      IU = NULOUT
      ALLOCATE(NSTAGP(ISTALAT:IENDLAT))
      IF(LLP)WRITE(IU,9) 'NSTAGP   ',SIZE(NSTAGP ),SHAPE(NSTAGP )

      IROF=1
      IF (LMESSP) THEN
        DO JGL=ISTALAT,IENDLAT
          IF (NONL(NPTRFLOFF+JGL,MYSETB).GT.0) THEN
            NSTAGP(JGL)=IROF
            IROF=IROF+NONL(NPTRFLOFF+JGL,MYSETB)
          ELSE
            NSTAGP(JGL)=0
          ENDIF
        ENDDO
      ELSE
        DO JGL=ISTALAT,IENDLAT
          NSTAGP(JGL)=IROF
          IROF=IROF+NLOENG(JGL)+NDSUR1
        ENDDO
        NBDYSZG=IROF-1
      ENDIF
      NBDYSZ=IROF-1

      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' NSTAGP'')')
        WRITE(UNIT=NULOUT,FMT='(16(1X,I6))')
     &     (NSTAGP(JGL),JGL=ISTALAT,IENDLAT)
      ENDIF

!*        ALLOCATE SPACE FOR AND INITIALIZE CURVATURE TERMS RATATH, RATATX
!         ----------------------------------------------------------------

      ALLOCATE(RATATH (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'RATATH   ',SIZE(RATATH   ),SHAPE(RATATH   )
      ALLOCATE(RATATX (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'RATATX   ',SIZE(RATATX   ),SHAPE(RATATX   )
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      CALL SUGAW(-999,NQUAD,NDGLG,ZSQM2(1),DLMU,ZW)

      DLSTRET=DBLE(RSTRET)

      IF (LMESSP) THEN
        ISTALAT=1
        IENDLAT=NDGENL
      ELSE
        ISTALAT=1
        IENDLAT=NDGLL
      ENDIF

      IROF=0
      DO JGLLOC = ISTALAT,IENDLAT
        IGL=MYLATS(JGLLOC)
        IF( LMESSP )THEN
          IROF=NSTAGP(JGLLOC)-1
        ELSE
          IROF=NSTAGP(JGLLOC)
        ENDIF
        DO JLON = NSTA(NPTRFLOFF+JGLLOC,MYSETB),
     &            NSTA(NPTRFLOFF+JGLLOC,MYSETB)+
     &            NONL(NPTRFLOFF+JGLLOC,MYSETB)-1
          IROF=IROF+1
          RATATH(IROF)=SNGL(((DLSTRET**2-1.D0)+DLMU(IGL)*(DLSTRET**2
     &       +1.D0))/(DLSTRET*DSQRT(1.D0-DLMU(IGL)*DLMU(IGL))
     &       *DBLE(RA)))
          RATATX(IROF) = 0.
        ENDDO
      ENDDO

!  The RATAT_ data structure requires an extension zone in the SM version

      IF (.NOT.LMESSP) THEN
        DO JGL=1,NDGLG
          RATATH (0+NSTAGP(JGL))=  RATATH (NLOENG(JGL)+NSTAGP(JGL))
          RATATH (NLOENG(JGL)+1+NSTAGP(JGL))=RATATH (1+NSTAGP(JGL))
          RATATH (NLOENG(JGL)+2+NSTAGP(JGL))=RATATH (2+NSTAGP(JGL))
          RATATX (0+NSTAGP(JGL))=  RATATX (NLOENG(JGL)+NSTAGP(JGL))
          RATATX (NLOENG(JGL)+1+NSTAGP(JGL))=RATATX (1+NSTAGP(JGL))
          RATATX (NLOENG(JGL)+2+NSTAGP(JGL))=RATATX (2+NSTAGP(JGL))
        ENDDO 
        IF(NDGSA.LE.-1)THEN
          IF(LRPOLE)THEN
            DO JLON = 0, NLOEN(0) + 2
              RATATH(JLON+NSTAGP(0))=HUGE(ZZZ)
            ENDDO
            DO JLON = 0, NLOEN(NDGL+1) + 2
              RATATH(JLON+NSTAGP(NDGL+1))=HUGE(ZZZ)
            ENDDO
            DO JGLSUR=2,NDGSUR
              DO JLON = 0, NLOEN(1-JGLSUR) + 2
                RATATH(JLON+NSTAGP(1-JGLSUR))=RATATH(JLON+NSTAGP(JGLSUR-
     &           1))
              ENDDO
            ENDDO
            DO JGLSUR=2,NDGSUR
              DO JLON = 0, NLOEN(NDGL+JGLSUR) + 2
                RATATH(JLON+NSTAGP(NDGL+JGLSUR))=RATATH(JLON+
     &           NSTAGP(NDGL+2-JGLSUR))
              ENDDO
            ENDDO
          ELSE
            DO JGLSUR=1,NDGSUR
              DO JLON = 0, NLOEN(1-JGLSUR) + 2
                RATATH(JLON+NSTAGP(1-JGLSUR))=RATATH(JLON+
     &           NSTAGP(JGLSUR))
              ENDDO
            ENDDO
            DO JGLSUR=1,NDGSUR
              DO JLON = 0, NLOEN(NDGL+JGLSUR) + 2
                RATATH(JLON+NSTAGP(NDGL+JGLSUR))=RATATH(JLON+
     &           NSTAGP(NDGL+1-JGLSUR))
              ENDDO
            ENDDO
          ENDIF

          DO JGLSUR=1,NDGSUR
            DO JLON = 0, NLOEN(1-JGLSUR) + 2
              RATATX(JLON+NSTAGP(1-JGLSUR))=0.
            ENDDO
          ENDDO
          DO JGLSUR=1,NDGSUR
            DO JLON = 0, NLOEN(NDGL+JGLSUR) + 2
              RATATX(JLON+NSTAGP(NDGL+JGLSUR))=0.
            ENDDO
          ENDDO

        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       4.     Initialize constants
!                --------------------

      R4JP=(4.*REAL(NDGLG)+2)/(4.*RPI)
      ZC=RSTRET
      RC2P1=ZC*ZC+1.
      RC2M1=ZC*ZC-1.
! f/(2*omega) = sin(latP) *(a*mu+b)/(a+b*mu)
!             + cos(latP) *cos(lon) *sqrt(1-mu*mu)/(a+b*mu)
!             # RCOR0 +RCOR1*sqrt(3)*mu +RCOR2*sqrt(3/2)*sqrt(1-mu*mu)*2cos(lon)
! if c > 1. :
! RCOR0/sin(latP)= a/b + (1-(a/b)**2)*ln(sqrt((a+b)/(a-b)))
! RCOR1/sin(latP)= sqrt(3)* (1-(a/b)**2) * (1-(a/b)*ln(sqrt((a+b)/(a-b))) )
! RCOR2/cos(latP)= sqrt(3/2)/2b * (a/b+(1-(a/b)**2)*ln(sqrt((a+b)/(a-b)))
! if c = 1. :
! RCOR0= 0
! RCOR1= sin(latP)/sqrt(3)
! RCOR2= cos(latP)/sqrt(3/2)/2
! a=(c+1/c)/2 ; b=(c-1/c)/2 ; latP = latitude of the pole on the real sphere
      IF (ABS(RSTRET-1.).LT.1.E-14) THEN
        RCOR0=0.
        RCOR1=RMUCEN/SQRT(3.)
        RCOR2=SQRT(1.-RMUCEN*RMUCEN)/SQRT(3./2.)/2.
      ELSE
        ZX=RC2P1/RC2M1
        RCOR0=RMUCEN*(ZX+(1.-ZX*ZX)*LOG(ZC))
        RCOR1=RMUCEN*SQRT(3.)*(1.-ZX*ZX)*(1.-ZX*LOG(ZC))
        RCOR2=SQRT(1.-RMUCEN*RMUCEN)*ZC*SQRT(3./2.)/RC2M1
     &                           *(ZX+(1.-ZX*ZX)*LOG(ZC))
      ENDIF
      WRITE(UNIT=NULOUT,FMT='('' CORIOLIS EXPANSION : (N,M)= '',
     & ''(0,0) : '',E13.7,''  (1,0) : '',E13.7,''  (1,1) : '',E13.7)')
     & RCOR0,RCOR1,RCOR2

!     Constant TEQA used as a threshold in the physics for inhibating
!     convection.
!     WARNING: THIS EXPRESSION OF TEQA IS INITIALIZED IN THE
!     PRESENT ROUTINE FOR ARPEGE-IFS AND IN SUEGEO FOR ALADIN.
!     IN CASE OF MODIFICATION YOU HAVE TO CONTROL CONSISTENCY
!     BETWEEN THE TWO EXPRESSIONS.
      TEQA=SQRT(REAL(NSMAX*(NSMAX+1)))/TEQREF

      WRITE(UNIT=NULOUT,FMT='(2(A,E16.7))')
     &' TEQREF= ',TEQREF,' TEQA= ',TEQA

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGEM1B
