      SUBROUTINE SUPOLM(PNM,DDMU,DDA,DDB,DDC,DDD,DDE
     & ,DDF,DDG,DDH,DDI)


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NSMAX    ,NTMAX
      USE YOMCT0   , ONLY : LIOLPOL  ,LMESSP
      USE YOMIOS   , ONLY : NLEI3D   ,NSPOLEGD
      USE YOMMUL   , ONLY : M
      USE YOMLEG   , ONLY : RPNM
      USE YOMMP    , ONLY : MYSETW   ,NLATLS   ,NLATLE

#ifdef DOC

!**** *SUPOLM* - Multi tasking interface to SUPOL

!     Purpose.
!     --------
!        Multi tasking interface to SUPOL, convert and fill output array

!**   Interface.
!     ----------
!        *CALL* *SUPOLM(PNM)

!        Explicit arguments :
!        --------------------
!           PNM         - Legendre polynoms.                (output)
!           DDMU        - double precision mu (=sin(lat))   (input)
!           DLA to DLI  - input intermediate arrays.        (input)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   SUPOL - Computes Legendre polynomials
!     ----------   INCINT - increment integer under lock
!                  Called by SULEG.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-17
!        D. Giard : 93-04-19 n <= NTMAX
!        K. YESSAD: 93-05-11: cleaning, doctorisation.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
!     OUTPUT:
      REAL PNM(NLEI3D,NSPOLEGD)
!     INPUT:
      DOUBLE PRECISION DDMU(NDGL)
      DOUBLE PRECISION DDC(0:NTMAX+1,0:NTMAX+1)
      DOUBLE PRECISION DDD(0:NTMAX+1,0:NTMAX+1)
      DOUBLE PRECISION DDE(0:NTMAX+1,0:NTMAX+1)
      DOUBLE PRECISION DDA(0:NTMAX+1),DDB(0:NTMAX+1),DDF(0:NTMAX+1)
      DOUBLE PRECISION DDG(0:NTMAX+1),DDH(0:NTMAX+1),DDI(0:NTMAX+1)
!     LOCAL:
      DOUBLE PRECISION DLPOL(0:NTMAX+1,0:NTMAX+1)

      INTEGER, PARAMETER :: JPKS=KIND(PNM)

!     ------------------------------------------------------------------

!*       1.    LOOP OVER rows of latitude.
!              ---------------------------

      IF (.NOT.LMESSP) THEN
 100    CONTINUE
        IGL=INCINT(M,1)
        IF(IGL.LE.NDGNH) THEN
          DO JN=0,NTMAX+1
            DO JM=0,NTMAX+1
              DLPOL(JM,JN)=0.D0
            ENDDO
          ENDDO
          CALL SUPOL(NTMAX+1,DDMU(IGL),DLPOL,DDA,DDB,DDC,DDD,DDE
     &     ,DDF,DDG,DDH,DDI)
          INM=0
          DO JM=0,NSMAX
            DO JN=NTMAX+1,JM,-1
              INM=INM+1
              IF(LIOLPOL) THEN
                PNM(IGL,INM)=REAL(DLPOL(JM,JN),JPKS)
              ELSE
                RPNM(IGL,INM)=REAL(DLPOL(JM,JN),JPKS)
              ENDIF   
            ENDDO
          ENDDO
          GO TO 100
        ENDIF

! Distributed memory version parallelised by distributing latitudes

      ELSE
        DO JGL=NLATLS(MYSETW),NLATLE(MYSETW)
          DO JN=0,NTMAX+1
            DO JM=0,NTMAX+1
              DLPOL(JM,JN)=0.D0
            ENDDO
          ENDDO
          CALL SUPOL(NTMAX+1,DDMU(JGL),DLPOL,DDA,DDB,DDC,DDD,DDE
     &     ,DDF,DDG,DDH,DDI)
          INM=0
          IGLLOC = JGL - NLATLS(MYSETW) + 1
          DO JM=0,NSMAX
            DO JN=NTMAX+1,JM,-1
              INM=INM+1
              PNM(IGLLOC,INM)=REAL(DLPOL(JM,JN),JPKS)
            ENDDO
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPOLM
