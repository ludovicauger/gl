      SUBROUTINE SUGEM1B


      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMDIM   , ONLY : NDGLG    ,NDGLL    ,NDGNH    ,
     &            NDGSUR   ,NDGSAG   ,NDGENG   ,NDGSAL   ,NDGENL   ,
     &            NSMAX    ,NTCMAX   ,NDSUR1   ,NDLON
      USE YOMGEM   , ONLY : RATATH   ,RATATX   ,NLOEN    ,NLOENG   ,
     &            NMEN     ,NMENTC   ,NMENG    ,NDGLU    ,NSTAGP   ,
     &            NHTYP    ,NBDYSZ   ,RMUCEN   ,RLOCEN   ,RSTRET   ,
     &            R4JP     ,RC2P1    ,RC2M1    ,RCOR0    ,RCOR1    ,
     &            RCOR2    ,RNLGINC  ,REFLCAPE ,REFLKUO  ,TEQC     ,
     &            TEQK
      USE YOMCT0   , ONLY : NCONF    ,NPRINTLEV,
     &            LMESSP   ,LOUTPUT  ,LALLOPR  ,LRETC    ,LWRTC
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : MYSETB   ,MYSETW   ,NPTRLS   ,NSTA     ,
     &            NONL     ,MYLATS   ,NPTRFLOFF
      USE YOMLEG   , ONLY : RMU      ,RSQM2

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
!        None
!        Is called by SUGEM.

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
!        Modified 98-08-10 by K. YESSAD: 
!          - removal of LRPOLE option.
!            * removal of LRPOLE in YOMCT0.
!            * removal of code under LRPOLE.
!          - cleanings and optimisations:
!            * use RMU, RSQM2, RC2P1 and RC2M1 to compute RATATH (so part 4
!              is done before computation of RATATH), removal of useless
!              call to SUGAW.
!            * for SM, simplification of the computation of the extrapolar
!              values of RATATH and RATATX, since these values do not depend
!              on computational sphere longitude.
!            * use only NDGLG or NDGLL, but not NDGL.
!            * use only NDGSAG or NDGSAL, but not NDGSA.
!            * use only NDGENG or NDGENL, but not NDGEN.
!        Modified: 98-08-11 L. Gerard (replacement TEQREF and TEQA by
!                                      REFLKUO, TEQK, REFLCAPE, TEQC)
!        Modified: 99-01-04 J.M. Piriou (initialize TEQK and TEQC from NDLON).
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

#include "namgem.h"
!     ------------------------------------------------------------------

      INTEGER IDGLU(0:NSMAX,NDGSAG:NDGNH)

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
        IGLGLO = NPTRLS(MYSETW)+JGL-1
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

      DO JGL=NDGSAG,NDGNH
        DO JM=NMENG(JGL)+1,NSMAX
          IDGLU(JM,JGL)=0
        ENDDO
      ENDDO
      DO JGL=NDGSAG,NDGNH
        DO JM=0,NMENG(JGL)
          IDGLU(JM,JGL)=1
        ENDDO
      ENDDO
      DO JM=0,NSMAX
        NDGLU(JM)=0
        DO JGL=1,NDGNH
          NDGLU(JM)=NDGLU(JM)+IDGLU(JM,JGL)
        ENDDO
      ENDDO
      IF (LOUTPUT.AND.NPRINTLEV.GE.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' (JM,NDGLU) '')')
        WRITE(UNIT=NULOUT,FMT='(10(1X,''('',I4,I4,'')''))')
     &      (JM,NDGLU(JM),JM=0,NSMAX)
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

!     Constant TEQC, TEQK used as a threshold in the physics for
!     inhibating convection.
!     WARNING: THIS EXPRESSION OF TEQC, TEQK  IS INITIALIZED IN THE
!     PRESENT ROUTINE FOR ARPEGE-IFS AND IN SUEBIG FOR ALADIN.
!     IN CASE OF MODIFICATION YOU HAVE TO CONTROL CONSISTENCY
!     BETWEEN THE TWO EXPRESSIONS.
      TEQK=REFLKUO*NDLON/(2.*RPI*RA)
      TEQC=REFLCAPE*NDLON/(2.*RPI*RA)

      WRITE(UNIT=NULOUT,FMT='(4(A,E16.7))')
     &' REFLKUO= ',REFLKUO,' TEQK= ',TEQK,
     &' REFLCAPE= ',REFLCAPE,' TEQC= ',TEQC

!     ------------------------------------------------------------------

!*       5.     Compute NSTAGP, NBDYSZ, NBDYSZG.
!               --------------------------------

      IF (LMESSP) THEN
        ISTALAT=NDGSAL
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

!     ------------------------------------------------------------------

!*       6.     Compute the curvature terms RATATH and RATATX.
!               ----------------------------------------------

!*       6.1    allocation of RATATH and RATATX.

      ALLOCATE(RATATH (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'RATATH   ',SIZE(RATATH   ),SHAPE(RATATH   )
      ALLOCATE(RATATX (NBDYSZ))
      IF(LLP)WRITE(IU,9) 'RATATX   ',SIZE(RATATX   ),SHAPE(RATATX   )
 9    FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!*       6.2    computation of RATATH and RATATX for non extrapolar latitudes.

      IF (LMESSP) THEN
        ISTALAT=NDGSAL
        IENDLAT=NDGENL
      ELSE
        ISTALAT=1
        IENDLAT=NDGLG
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
          RATATH(IROF)=(RC2M1+RMU(IGL)*RC2P1)/(RSTRET*RA*RSQM2(IGL))
          RATATX(IROF) = 0.
        ENDDO
      ENDDO

!*       6.3    if SM, computation of RATATH and RATATX:
!               - for extrapolar latitudes.
!               - for extra-longitudes.

      IF ((.NOT.LMESSP).AND.(NDGSUR.GE.1)) THEN
        DO JGLSUR=1,NDGSUR
          IGLN=1-JGLSUR
          DO JLON=1,NLOENG(IGLN)
            IROF=JLON+NSTAGP(IGLN)
            RATATH(IROF)=(RC2M1+RMU(IGLN)*RC2P1)/(RSTRET*RA*RSQM2(IGLN))
            RATATX(IROF)=0.
          ENDDO
          IGLS=NDGLG+JGLSUR
          DO JLON=1,NLOENG(IGLS)
            IROF=JLON+NSTAGP(IGLS)
            RATATH(IROF)=(RC2M1+RMU(IGLS)*RC2P1)/(RSTRET*RA*RSQM2(IGLS))
            RATATX(IROF)=0.
          ENDDO
        ENDDO
      ENDIF
      IF (.NOT.LMESSP) THEN
        DO JGL=NDGSAG,NDGENG
          RATATH (0+NSTAGP(JGL))=  RATATH (NLOENG(JGL)+NSTAGP(JGL))
          RATATH (NLOENG(JGL)+1+NSTAGP(JGL))=RATATH (1+NSTAGP(JGL))
          RATATH (NLOENG(JGL)+2+NSTAGP(JGL))=RATATH (2+NSTAGP(JGL))
          RATATX (0+NSTAGP(JGL))=  RATATX (NLOENG(JGL)+NSTAGP(JGL))
          RATATX (NLOENG(JGL)+1+NSTAGP(JGL))=RATATX (1+NSTAGP(JGL))
          RATATX (NLOENG(JGL)+2+NSTAGP(JGL))=RATATX (2+NSTAGP(JGL))
        ENDDO 
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGEM1B
