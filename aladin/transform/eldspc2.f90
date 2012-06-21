      SUBROUTINE ELDSPC2(CDCONF,KFLEV,KM,KMLOC,PFFT,PVODI)


      USE YOMDIM   , ONLY : NLED2    ,NLED5    ,NFLSUR
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMFPC   , ONLY : LFPUVDZ  ,LFPUVKP
      USE YOMFP4   , ONLY : NGT1FP   ,NGT0FPB  ,NLEDFP   ,NGT03FP
      USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVPSI  ,NLEVABSV ,
     &            NLEVVORT ,LFIT3
      USE YEMSP    , ONLY : SPUB     ,SPVB 

#ifdef DOC

!**** *LDSPC2* - Spectral computations in direct Legendre transform

!     Purpose.
!     --------
!        To compute vorticity divergence from u and v after the direct
!       Legendre transform.

!**   Interface.
!     ----------
!        CALL LDSPC2(KM,PEPSNM,POA1,POA2)

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  KM     - meridian wavenumber
!                              PFFT   - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              PVODI  - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.  EUVVD - u and v to vorticity divergence
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Patrick Le Moigne METEO/FRANCE: from LDSPC2 of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     R. El Khatib: 98-01-27 Tag to EUVVD which could be called more than 1 time
!     R. El Khatib: 98-03-31 Calling sequence to EUVVD
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
      REAL PFFT(NDGLSUR,NLED2)
      REAL PVODI(NDGLSUR,NLED5)

      REAL ZUB(MAX(NFLSUR,NLEVUMOM,NLEVDIVE,NLEVPSI,NLEVABSV,NLEVVORT))
      REAL ZVB(MAX(NFLSUR,NLEVUMOM,NLEVDIVE,NLEVPSI,NLEVABSV,NLEVVORT))

!     ------------------------------------------------------------------

!*       1.    COMPUTE VORTICITY AND DIVERGENCE FROM U AND V.
!              ----------------------------------------------
!     return if nothing to do on this PE (message passing)

      IF (KFLEV.EQ.0) RETURN

      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'B' .OR. CDCONF.EQ.'C'
     &    .OR. CDCONF.EQ.'T') THEN
        IV=2*KFLEV+1
        IDIV=2*KFLEV+1
        ITAG=KFLEV 
        IFLEV=KFLEV
        CALL EUVVD(ITAG,KM,KMLOC,IFLEV,PFFT(1,1),PFFT(1,IV),
     &   PVODI(1,1),PVODI(1,IDIV),ZUB,ZVB,.TRUE.)
        IF (KMLOC.EQ.1) THEN
          SPUB(1:KFLEV)=ZUB(1:KFLEV)
          SPVB(1:KFLEV)=ZVB(1:KFLEV)
        ENDIF
      ELSEIF(CDCONF.EQ.'G') THEN
        DO J2=1,NLED5
          DO J1=1,NDGLSUR
            PVODI(J1,J2)=PFFT(J1,J2)
          ENDDO
        ENDDO
      ELSEIF (CDCONF.EQ.'P'.AND.LFIT3) THEN
        I3FPLED=2*(NGT1FP-NGT0FPB+NGT03FP)
        ITAG=0
!       Post-processing of Wind :
        IF (NLEVUMOM.GT.0) THEN
          IU=1
          IV=2*NLEVUMOM+1
          IVOR=1
          IDIV=2*NLEVUMOM+1
          ITAG=ITAG+1
          CALL EUVVD(ITAG,KM,KMLOC,NLEVUMOM,PFFT(1,IU),PFFT(1,IV),
     &     PVODI(1,IVOR),PVODI(1,IDIV),ZUB,ZVB,.TRUE.)
          IF (KMLOC.EQ.1) THEN
            SPUB(1:NLEVUMOM)=ZUB(1:NLEVUMOM)
            SPVB(1:NLEVUMOM)=ZVB(1:NLEVUMOM)
          ENDIF
        ENDIF
!       Post-processing Stream function/Potential velocity
        IF (LFPUVKP.AND.NLEVPSI.GT.0) THEN
          IU=4*NLEVUMOM+1
          IV=4*NLEVUMOM+2*NLEVPSI+1
          IVOR=4*NLEVUMOM+1
          IDIV=4*NLEVUMOM+2*NLEVPSI+1
          ITAG=ITAG+1
          CALL EUVVD(ITAG,KM,KMLOC,NLEVPSI,PFFT(1,IU),PFFT(1,IV),
     &     PVODI(1,IVOR),PVODI(1,IDIV),ZUB,ZVB,.FALSE.)
        ENDIF
!        Post-processing Divergence
        IF (LFPUVDZ.AND.NLEVDIVE.GT.0) THEN
          IU=I3FPLED-4*NLEVDIVE+1
          IV=I3FPLED-2*NLEVDIVE+1
          IVOR=NLEDFP-4*NLEVDIVE+1
          IDIV=NLEDFP-2*NLEVDIVE+1
          ITAG=ITAG+1
          CALL EUVVD(ITAG,KM,KMLOC,NLEVDIVE,PFFT(1,IU),PFFT(1,IV),
     &     PVODI(1,IVOR),PVODI(1,IDIV),ZUB,ZVB,.FALSE.)
        ENDIF
!        Post-processing Relative Vorticity
        IF (LFPUVDZ.AND.NLEVVORT.GT.0) THEN
          IU=I3FPLED-4*NLEVDIVE-4*NLEVVORT+1
          IV=I3FPLED-4*NLEVDIVE-2*NLEVVORT+1
          IVOR=NLEDFP-4*NLEVDIVE-4*NLEVVORT+1
          IDIV=NLEDFP-4*NLEVDIVE-2*NLEVVORT+1
          ITAG=ITAG+1
          CALL EUVVD(ITAG,KM,KMLOC,NLEVVORT,PFFT(1,IU),PFFT(1,IV),
     &     PVODI(1,IVOR),PVODI(1,IDIV),ZUB,ZVB,.FALSE.)
        ENDIF
!        Post-processing Absolute Vorticity
        IF (LFPUVDZ.AND.NLEVABSV.GT.0) THEN
          IU=I3FPLED-4*NLEVDIVE-4*NLEVVORT-4*NLEVABSV+1
          IV=I3FPLED-4*NLEVDIVE-4*NLEVVORT-2*NLEVABSV+1
          IVOR=NLEDFP-4*NLEVDIVE-4*NLEVVORT-4*NLEVABSV+1
          IDIV=NLEDFP-4*NLEVDIVE-4*NLEVVORT-2*NLEVABSV+1
          ITAG=ITAG+1
          CALL EUVVD(ITAG,KM,KMLOC,NLEVABSV,PFFT(1,IU),PFFT(1,IV),
     &     PVODI(1,IVOR),PVODI(1,IDIV),ZUB,ZVB,.FALSE.)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELDSPC2
