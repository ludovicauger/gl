      SUBROUTINE SULEG2(PNM)


      USE YOMLUN   , ONLY : NULOUT   ,NULLEG
      USE YOMCT0   , ONLY : NQUAD    ,LIOLPOL
      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NSMAX    ,NSPOLEG  ,
     &            NTMAX    ,NLEI3
      USE YOMLEG   , ONLY : RPNM     ,RW       ,RMU      ,R1MU2    ,
     &            R1MUI    ,R1MUA    ,RSQM2    ,R1QM2    ,RACTHE   ,
     &            RLATIG   ,NPMT     ,LWRLEG
      USE YOMIOS   , ONLY : NIOLPOL  ,NBLIOLP  ,NLEI3D   ,NSPOLEGD
      USE YOMGEM   , ONLY : NDGLU

#ifdef DOC

!**** *SULEG2 * - write out Leg. polynomials on workfile or LFI file

!     Purpose.
!     --------
!           write out Leg. polynomials on workfile or LFI file

!**   Interface.
!     ----------
!        *CALL* *SULEG2*

!        Explicit arguments :
!        --------------------
!               PNM : Leg. polynomials for internal IO's

!        Implicit arguments :
!        --------------------
!              COMMON YOMLUN
!              COMMON YOMCT0
!              COMMON YOMCT0B
!              COMMON YOMDIM
!              COMMON YOMLEG
!              COMMON YOMIOS
!              COMMON YOMGEM

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        LFI routines for external IO's
!        MIO routines for internal IO's
!        Called by SUGEM.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad el Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 94-02-03
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------
      CHARACTER CLLFI *10
      CHARACTER CLART *16
      REAL PNM(NLEI3D,NSPOLEGD)
      REAL ZLPBUF(NBLIOLP)
      INTEGER LOC
!     ------------------------------------------------------------------

!*       5.    WRITE OUT LEGENDRE POLONOMIALS ON WORK FILE.
!              --------------------------------------------

      IF(LIOLPOL) THEN
!*       5.1   Prepare for writing of Legendre polynomials.

        IRECS=NSMAX+1
        CALL MIOSREC(NIOLPOL,0,0,IRECS,0,0)
        CALL MIOBUFR(NIOLPOL,1,ZDUM,ZDUM,1)
!*       5.2   Fill Buffer

        DO JM=0,NSMAX
          ISL=NDGNH-NDGLU(JM)+1
          ISL=MAX(ISL,1)
          IREC=JM+1
          IC=0
          DO JN=1,NTMAX-JM+2
            DO JGL=ISL,NDGNH
              IC=IC+1
              ZLPBUF(IC)=PNM(JGL,NPMT(JM)+JN)
            ENDDO
          ENDDO
!*       5.3   WRITE OUT LEGENDRE  POLONOMIALS.

          ILEN=(IC-1)/512
          ILEN=(ILEN+1)*512
          IBUF=LOC(ZLPBUF)

          CALL MIOWRITE(NIOLPOL,IREC,ILEN,IBUF,'WAIT')

        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       7.    WRITE OUT LEGENDRE POLONOMIALS ON EXTERNAL LFI FILE.
!              ----------------------------------------------------

      IF (LWRLEG.AND.NQUAD.EQ.1) THEN
        WRITE(UNIT=CLLFI,FMT='(''PNM'',I3.3,''_'',I3.3)') NTMAX,NSMAX
        WRITE(UNIT=NULOUT,FMT=
     &   '('' LEGENDRE POLYNOMIALS WRITTEN ON FILE '')')

!*    7.1   Gaussian latitudes, weights and related quantities

        CALL LFIOUV(IREP,NULLEG,.TRUE.,CLLFI,'NEW',.TRUE.,
     &   .FALSE.,0,31,INBARI)
        ILONG=NDGL
        CLART='LATITUDES       '
        CALL LFIECR(IREP,NULLEG,CLART,RLATIG(1),ILONG)
        CLART='POIDS.QUADRATURE'
        CALL LFIECR(IREP,NULLEG,CLART,RW(1),ILONG)
        CLART='SIN.LATITUDES   '
        CALL LFIECR(IREP,NULLEG,CLART,RMU(1),ILONG)
        CLART='COS.LATITUDES   '
        CALL LFIECR(IREP,NULLEG,CLART,RSQM2(1),ILONG)
        CLART='COS2.LATITUDES  '
        CALL LFIECR(IREP,NULLEG,CLART,R1MU2(1),ILONG)
        CLART='1/COS.LATITUDES '
        CALL LFIECR(IREP,NULLEG,CLART,R1QM2(1),ILONG)
        CLART='1/COS2.LATITUDES'
        CALL LFIECR(IREP,NULLEG,CLART,R1MUI(1),ILONG)
        CLART='1/RCO2.LATITUDES'
        CALL LFIECR(IREP,NULLEG,CLART,R1MUA(1),ILONG)
        CLART='1/RSI.LATITUDES '
        CALL LFIECR(IREP,NULLEG,CLART,RACTHE(1),ILONG)

!*    7.2 Legendre Polynomials
        ILONG=NLEI3*NSPOLEG
        CLART='LEGENDRE POLY.  '
        IF(LIOLPOL) THEN
          CALL LFIECR(IREP,NULLEG,CLART,PNM,ILONG)
        ELSE
          CALL LFIECR(IREP,NULLEG,CLART,RPNM,ILONG)
        ENDIF

!*    7.3 Close the file
        CALL LFIFER(IREP,NULLEG,'KEEP')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SULEG2
