      SUBROUTINE SULEG(PNM)


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULLEG
      USE YOMCT0   , ONLY : NTASKS   ,NQUAD    ,LMLTSK   ,LIOLPOL  ,
     &            LSLAG    ,LRPOLE   ,LCUD     ,LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMDIM   , ONLY : NDGL     ,NDGSUR   ,NDGSA    ,NDGEN    ,
     &            NSMAX    ,NSPOLEGL ,NTMAX    ,NLEI3    ,NRLATX   ,
     &            NUMP     ,NSPOLEG
      USE YOMLEG   , ONLY : RPNM     ,RW       ,RMU      ,R1MU2    ,
     &            R1MUI    ,R1MUA    ,RSQM2    ,R1QM2    ,RACTHE   ,
     &            RLATIG   ,NPMT     ,NPMS     ,NPMG     ,LRELEG   ,
     &            LWRLEG
      USE YOMLAP   , ONLY : MYMS
      USE YOMIOS   , ONLY : NLEI3D   ,NSPOLEGD
      USE YOMGEM   , ONLY : NINDLAT  ,RDLLAT
      USE YOMMUL   , ONLY : NTSKCA   ,M        ,NSTKSZ   ,NSTKINC
      USE YOMMP    , ONLY : MYSETA   ,NLATLS   ,NLATLE

#ifdef DOC

!**** *SULEG * - initialize the Legendre polynomials

!     Purpose.
!     --------
!           Initialize COMMON YOMLEG

!**   Interface.
!     ----------
!        *CALL* *SULEG*

!        Explicit arguments :
!        --------------------
!               PNM : Leg. polynomials for internal IO's

!        Implicit arguments :
!        --------------------
!              COMMON YOMLEG

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        SUGAW  (Gaussian latitudes)
!        SUPOLM (polynomials)
!        LFI routines for external IO's
!        Called by SUGEM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        MODIFICATION : 91-04  J.M. Piriou:
!                       - Read gaussian latitudes and PNM on LFI
!                       - If file missing, computes
!                       91-04 M.Hamrud:
!                       - IO Scheme introduced
!        MODIFICATION : 91-07-03 P.Courtier suppress derivatives
!        MODIFICATION : 91-07-03 P.Courtier computes RATATH and RACTHE
!        MODIFICATION : 91-07-03 P.Courtier change upper limit (NSMAX+1)
!        MODIFICATION : 91-07-03 P.Courtier change ordering
!     Order of the PNM in the file, as in the model :
!         - increasing wave numbers m
!         - for a given m, from n=NSMAX+1 to m
!        MODIFICATION : 92-07-02 R. Bubnova: shift RATATH calculation
!                                            to SUGEM1
!        MODIFICATION : 92-12-17 P.Courtier multitask computations
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        MODIFICATION : 93-03-19 D.Giard : n <= NTMAX
!        K. YESSAD    : 93-05-11 : DLMU --> global array DRMU(NDGSA:NDGEN).
!                       (not stored currently on LFI files).
!        MODIFICATION : 94-02-03 R. El Khatib : subroutine SULEG2 to write out
!                       the Leg. polynomials on workfile or LFI file
!        Modification : 94-08-31 M. Tolstykh: Setup for CUD interpolation
!        Modified by K. YESSAD (MARCH 1995): Extra-latitudes computations
!                 according to value of NDGSUR and LRPOLE only.
!                 + change fancy loop numbering.
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)

#include "namleg.h"
!     ------------------------------------------------------------------
      DOUBLE PRECISION DLSTRET
      DOUBLE PRECISION DLRMU(NDGSA:NDGEN)
      DOUBLE PRECISION DLC(0:NTMAX+1,0:NTMAX+1)
      DOUBLE PRECISION DLD(0:NTMAX+1,0:NTMAX+1)
      DOUBLE PRECISION DLE(0:NTMAX+1,0:NTMAX+1)
      DOUBLE PRECISION DLA(0:NTMAX+1),DLB(0:NTMAX+1),DLF(0:NTMAX+1)
      DOUBLE PRECISION DLG(0:NTMAX+1),DLH(0:NTMAX+1),DLI(0:NTMAX+1)
!     ------------------------------------------------------------------
      CHARACTER CLLFI *10
      CHARACTER CLART *16
      REAL PNM(NLEI3D,NSPOLEGD)
      REAL ZPNMG(NLEI3,NSPOLEGD)
#include "fcdble.h"
      EXTERNAL SUPOLM
!     ------------------------------------------------------------------
      DOUBLEPRECISION DA,DC,DD,DE
      DC(KKN,KKM)=DSQRT(DBLE((2*KKN+1)*(KKN+KKM-1)*(KKN+KKM-3))
     &           /DBLE((2*KKN-3)*(KKN+KKM)*(KKN+KKM-2))  )
      DD(KKN,KKM)=DSQRT(DBLE((2*KKN+1)*(KKN+KKM-1)*(KKN-KKM+1))
     &           /DBLE((2*KKN-1)*(KKN+KKM)*(KKN+KKM-2))  )
      DE(KKN,KKM)=DSQRT(DBLE((2*KKN+1)*(KKN-KKM))
     &           /DBLE((2*KKN-1)*(KKN+KKM))              )
      DA(KKN,KKM)=DSQRT(DBLE((2*KKN+1)*(KKN-KKM)*(KKN+KKM))
     &           /DBLE(2*KKN-1)  )

!     ------------------------------------------------------------------

!*       0.    Some initializations.
!              ---------------------

      ZPNMG=0.

      IF (NQUAD.EQ.1) THEN
        WRITE(UNIT=NULOUT,FMT='('' GAUSSIAN QUADRATURE'')')
      ELSEIF (NQUAD.EQ.2) THEN
        WRITE(UNIT=NULOUT,FMT='('' LOBATTO QUADRATURE '')')
      ELSE
        CALL ABOR1(' SULEG: UNKNOWN QUADRATURE')
      ENDIF

      IF(LIOLPOL) THEN
        DO JNM=1,NSPOLEGL
          PNM(NLEI3,JNM)=0.
        ENDDO
      ELSE
        DO JNM=1,NSPOLEGL
          RPNM(NLEI3,JNM)=0.
        ENDDO
      ENDIF

      IDT=NTMAX-NSMAX
      INM=0
      DO JMLOC=1,NUMP
        IMLOC=MYMS(JMLOC)
        NPMT(IMLOC)=INM
        NPMS(IMLOC)=INM+IDT
        INM=INM+NTMAX+2-IMLOC
      ENDDO
      INM=0
      DO JM=0,NSMAX
        NPMG(JM)=INM
        INM=INM+NTMAX+2-JM
      ENDDO



!     ------------------------------------------------------------------

!*       1.    Initialize YOMLEG.
!              ------------------

!*       1.1 SET DEFAULT VALUES.

!        1.1.1 Set implicit default values

      LRELEG=.FALSE.
      LWRLEG=.FALSE.

!        1.1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF


!*       1.2 READ NAMELIST.
      CALL POSNAM(NULNAM,'NAMLEG')
      READ(NULNAM,NAMLEG)
      IF(LRELEG)THEN
        LWRLEG=.FALSE.
      ENDIF

!     ------------------------------------------------------------------

!*       2.    If yes, read.
!              -------------


      IF (LRELEG.AND.NQUAD.EQ.1) THEN
        WRITE(UNIT=CLLFI,FMT='(''PNM'',I3.3,''_'',I3.3)') NTMAX,NSMAX
        WRITE(UNIT=NULOUT,FMT=
     &   '('' LEGENDRE POLYNOMIALS READ ON FILE '')')

!*       2.1   Gaussian latitudes, weights and related quantities
        CALL LFIOUV(IREP,NULLEG,.TRUE.,CLLFI,'OLD',.TRUE.,
     &   .FALSE.,0,31,INBARI)
        ILONG=NDGL
        CLART='LATITUDES       '
        CALL LFILEC(IREP,NULLEG,CLART,RLATIG(1),ILONG)
        CLART='POIDS.QUADRATURE'
        CALL LFILEC(IREP,NULLEG,CLART,RW(1),ILONG)
        CLART='SIN.LATITUDES   '
        CALL LFILEC(IREP,NULLEG,CLART,RMU(1),ILONG)
        CLART='COS.LATITUDES   '
        CALL LFILEC(IREP,NULLEG,CLART,RSQM2(1),ILONG)
        CLART='COS2.LATITUDES  '
        CALL LFILEC(IREP,NULLEG,CLART,R1MU2(1),ILONG)
        CLART='1/COS.LATITUDES '
        CALL LFILEC(IREP,NULLEG,CLART,R1QM2(1),ILONG)
        CLART='1/COS2.LATITUDES'
        CALL LFILEC(IREP,NULLEG,CLART,R1MUI(1),ILONG)
        CLART='1/RCO2.LATITUDES'
        CALL LFILEC(IREP,NULLEG,CLART,R1MUA(1),ILONG)
        CLART='1/RSI.LATITUDES '
        CALL LFILEC(IREP,NULLEG,CLART,RACTHE(1),ILONG)

!*    2.2 Legendre Polynomials
        ILONG=NLEI3*NSPOLEG
        CLART='LEGENDRE POLY.  '
        IF(LIOLPOL) THEN
          CALL LFILEC(IREP,NULLEG,CLART,PNM,ILONG)
        ELSE
          IF (.NOT.LMESSP) THEN
            CALL LFILEC(IREP,NULLEG,CLART,RPNM,ILONG)
          ELSE
            CALL LFILEC(IREP,NULLEG,CLART,ZPNMG,ILONG)
          ENDIF
        ENDIF

!*    2.3 Close the files
        CALL LFIFER(IREP,NULLEG,'KEEP')

      IF (LMESSP) THEN
        DO JGL=NLATLS(MYSETA),NLATLE(MYSETA)
          IGLLOC = JGL-NLATLS(MYSETA)+1
          DO JN=1,NSPOLEGD
            PNM(IGLLOC,JN)=ZPNMG(JGL,JN)
          ENDDO
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

!*       3.    ELSE, compute.
!              --------------


      ELSE
        WRITE(UNIT=NULOUT,FMT=
     &   '('' LEGENDRE POLYNOMIALS COMPUTED '')')

!*       3.1   Gaussian latitudes and weights
        CALL SUGAW(NULOUT,NQUAD,NDGL,RMU(1),DLRMU(1),RW)

!*       3.2   Computes related arrays
        DO JGL=1,NDGL
          R1MU2(JGL)=SNGL(1.D0-DLRMU(JGL)*DLRMU(JGL))
          R1MUI(JGL)=SNGL(1.D0/(1.D0-DLRMU(JGL)*DLRMU(JGL)))
          R1MUA(JGL)=SNGL(1.D0/(1.D0-DLRMU(JGL)*DLRMU(JGL))/DBLE(RA))
          RSQM2(JGL)=SNGL(DSQRT(1.D0-DLRMU(JGL)*DLRMU(JGL)))
          R1QM2(JGL)=SNGL(1.D0/DSQRT(1.D0-DLRMU(JGL)*DLRMU(JGL)))
          RACTHE(JGL)=SNGL(1.D0/DSQRT(1.D0-DLRMU(JGL)*DLRMU(JGL))/
     &     DBLE(RA))
          RLATIG(JGL)=SNGL(DASIN(DLRMU(JGL)))
        ENDDO

!*       3.3   Working arrays
        DO JN=3,NTMAX+1
          DO JM=2,JN-1
            DLC(JN,JM)=DC(JN,JM)
            DLD(JN,JM)=DD(JN,JM)
            DLE(JN,JM)=DE(JN,JM)
          ENDDO
        ENDDO

        DO JN=1,NTMAX+1
          DLA(JN)=DSQRT(DBLE(2*JN+1))
          DLB(JN)=DSQRT(DBLE(2*JN+1)/DBLE(JN*(JN+1)))
          DLF(JN)=DBLE(2*JN-1)/DBLE(JN)
          DLG(JN)=DBLE(JN-1)/DBLE(JN)
          DLH(JN)=DSQRT(DBLE(2*JN+1)/DBLE(2*JN))
          DLI(JN)=DBLE(JN)
        ENDDO

        M=0
        IF(LMLTSK) THEN
          DO JROC=1,NTASKS-1
            NTSKCA(3,JROC)=JROC
            NTSKCA(5,JROC)=NSTKSZ
            NTSKCA(7,JROC)=NSTKINC
            CALL TSKSTART(NTSKCA(1,JROC),
     &              SUPOLM,PNM,DLRMU(1),DLA,DLB,DLC,DLD,DLE
     &                              ,DLF,DLG,DLH,DLI)
          ENDDO

          CALL SUPOLM(PNM,DLRMU(1),DLA,DLB,DLC,DLD,DLE
     &     ,DLF,DLG,DLH,DLI)

          DO JROC=1,NTASKS-1
            CALL TSKWAIT(NTSKCA(1,JROC))
          ENDDO
        ELSE
          CALL SUPOLM(PNM,DLRMU(1),DLA,DLB,DLC,DLD,DLE
     &     ,DLF,DLG,DLH,DLI)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       4.    Computes poles values.
!              ---------------------


      IF(NDGSA.LE.-1)THEN

        IF(LRPOLE)THEN

          RMU  (0)=1.
          DLRMU (0)=1.D0
          R1MU2(0)=0.
          R1MUI(0)=HUGE(ZZZ)
          R1MUA(0)=HUGE(ZZZ)
          RSQM2(0)=0.
          R1QM2(0)=HUGE(ZZZ)
          RACTHE(0)=HUGE(ZZZ)
          RLATIG(0)=RPI*.5

          RMU  (NDGL+1)=-1.
          DLRMU (NDGL+1)=-1.D0
          R1MU2(NDGL+1)=0.
          R1MUI(NDGL+1)=HUGE(ZZZ)
          R1MUA(NDGL+1)=HUGE(ZZZ)
          RSQM2(NDGL+1)=0.
          R1QM2(NDGL+1)=HUGE(ZZZ)
          RACTHE(NDGL+1)=HUGE(ZZZ)
          RLATIG(NDGL+1)=-RPI*.5

!DIR$ IVDEP
!OCL NOVREC
          DO JGLSUR=2,NDGSUR
            RMU(1-JGLSUR)=RMU(JGLSUR-1)
            DLRMU(1-JGLSUR)=DLRMU(JGLSUR-1)
            R1MU2(1-JGLSUR)=R1MU2(JGLSUR-1)
            R1MUI(1-JGLSUR)=R1MUI(JGLSUR-1)
            R1MUA(1-JGLSUR)=R1MUA(JGLSUR-1)
            RSQM2(1-JGLSUR)=RSQM2(JGLSUR-1)
            R1QM2(1-JGLSUR)=R1QM2(JGLSUR-1)
            RACTHE(1-JGLSUR)=RACTHE(JGLSUR-1)
            RLATIG(1-JGLSUR)=RPI-RLATIG(JGLSUR-1)
          ENDDO

!DIR$ IVDEP
!OCL NOVREC
          DO JGLSUR=2,NDGSUR
            RMU(NDGL+JGLSUR)=RMU(NDGL+2-JGLSUR)
            DLRMU(NDGL+JGLSUR)=DLRMU(NDGL+2-JGLSUR)
            R1MU2(NDGL+JGLSUR)=R1MU2(NDGL+2-JGLSUR)
            R1MUI(NDGL+JGLSUR)=R1MUI(NDGL+2-JGLSUR)
            R1MUA(NDGL+JGLSUR)=R1MUA(NDGL+2-JGLSUR)
            RSQM2(NDGL+JGLSUR)=RSQM2(NDGL+2-JGLSUR)
            R1QM2(NDGL+JGLSUR)=R1QM2(NDGL+2-JGLSUR)
            RACTHE(NDGL+JGLSUR)=RACTHE(NDGL+2-JGLSUR)
            RLATIG(NDGL+JGLSUR)=-RPI-RLATIG(NDGL+2-JGLSUR)
          ENDDO

        ELSE

!DIR$ IVDEP
!OCL NOVREC
          DO JGLSUR=1,NDGSUR
            RMU(1-JGLSUR)=RMU(JGLSUR)
            DLRMU(1-JGLSUR)=DLRMU(JGLSUR)
            R1MU2(1-JGLSUR)=R1MU2(JGLSUR)
            R1MUI(1-JGLSUR)=R1MUI(JGLSUR)
            R1MUA(1-JGLSUR)=R1MUA(JGLSUR)
            RSQM2(1-JGLSUR)=RSQM2(JGLSUR)
            R1QM2(1-JGLSUR)=R1QM2(JGLSUR)
            RACTHE(1-JGLSUR)=RACTHE(JGLSUR)
            RLATIG(1-JGLSUR)=RPI-RLATIG(JGLSUR)
          ENDDO

!DIR$ IVDEP
!OCL NOVREC
          DO JGLSUR=1,NDGSUR
            RMU(NDGL+JGLSUR)=RMU(NDGL+1-JGLSUR)
            DLRMU(NDGL+JGLSUR)=DLRMU(NDGL+1-JGLSUR)
            R1MU2(NDGL+JGLSUR)=R1MU2(NDGL+1-JGLSUR)
            R1MUI(NDGL+JGLSUR)=R1MUI(NDGL+1-JGLSUR)
            R1MUA(NDGL+JGLSUR)=R1MUA(NDGL+1-JGLSUR)
            RSQM2(NDGL+JGLSUR)=RSQM2(NDGL+1-JGLSUR)
            R1QM2(NDGL+JGLSUR)=R1QM2(NDGL+1-JGLSUR)
            RACTHE(NDGL+JGLSUR)=RACTHE(NDGL+1-JGLSUR)
            RLATIG(NDGL+JGLSUR)=-RPI-RLATIG(NDGL+1-JGLSUR)
          ENDDO

        ENDIF

      ENDIF

      IF(LSLAG)THEN

        IF (LCUD) THEN
          ZINVLAT = 1./REAL(NRLATX-1)
          DO JJ = 1, NRLATX
            ZLAT = 0.5*RPI-REAL(JJ-1)*ZINVLAT*RPI
            DO JGL = 0, NDGL
              ZSC = 1./(RLATIG(JGL+1)-RLATIG(JGL))
              IF (ZLAT.LT.RLATIG(JGL).AND.ZLAT.GE.RLATIG(JGL+1)) THEN
                ZLATD = REAL(JGL) + ZSC * (ZLAT - RLATIG(JGL))
                NINDLAT(JJ) = INT(ZLATD)
                RDLLAT(JJ) = ZLATD-REAL(NINDLAT(JJ))
              ENDIF
            ENDDO
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SULEG
