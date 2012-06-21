      SUBROUTINE LDSPC2(CDCONF,KM,PEPSNM,POA1,POA2)


      USE YOMDIM   , ONLY : NFLEVL   ,NTMAX    ,NLED2    ,NLED4    ,
     &            NLED5
      USE YOMFPC   , ONLY : LFPUVDZ  ,LFPUVKP
      USE YOMFP4   , ONLY : NGT1FP   ,NGT0FPB  ,NLEDFP   ,NGT03FP
      USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVPSI  ,NLEVABSV ,
     &            NLEVVORT ,LFIT3

#ifdef DOC

!**** *LDSPC2* - Spectral computations in direct Legendre transform

!     Purpose.
!     --------
!        To compute vorticity divergence from u and v after the direct
!       Legendre transform.

!**   Interface.
!     ----------
!        CALL LDSPC2(CDCONF,KM,PEPSNM,POA1,POA2)

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  KM - zonal wave-number
!                              PEPSNM - REPSNM for wavenumber
!                              POA1 - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              POA2 - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.  UVTVD - u and v to vorticity divertgence
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 94-04-06 R. El Khatib - Full-POS configuration 'P'
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                            instead of u,v->vor,div
!        MPP Group: 95-10-01 Support for Message Passing version
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
      REAL POA1(NLED4,NLED2),       POA2(NLED4,NLED5)
      REAL PEPSNM(0:NTMAX+2)

!     ------------------------------------------------------------------

!*       1.   SKIP IF NO LEVELS ARE HANDLED BY THIS PE (MESSAGE PASSING)
!             ----------------------------------------------------------

      IF (NFLEVL.EQ.0) RETURN


!*       2.   COMPUTE VORTICITY AND DIVERGENCE FROM U AND V.
!             ----------------------------------------------

      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'B' .OR. CDCONF.EQ.'C'
     &   .OR. CDCONF.EQ.'T') THEN
        IV=2*NFLEVL+1
        IDIV=2*NFLEVL+1

        CALL UVTVD(KM,NFLEVL,PEPSNM,POA1(1,1),POA1(1,IV),POA2(1,1),
     &             POA2(1,IDIV))
      ELSEIF(CDCONF.EQ.'G') THEN
        DO J2=1,4*NFLEVL
          DO J1=1,NLED4
            POA2(J1,J2)=POA1(J1,J2)
          ENDDO
        ENDDO
      ELSEIF (CDCONF.EQ.'P'.AND.LFIT3) THEN
        I3FPLED=2*(NGT1FP-NGT0FPB+NGT03FP)
!       Post-processing of Wind :
        IF (NLEVUMOM.GT.0) THEN
          IU=1
          IV=2*NLEVUMOM+1
          IVOR=1
          IDIV=2*NLEVUMOM+1
          CALL UVTVD(KM,NLEVUMOM,PEPSNM,POA1(1,IU),POA1(1,IV),
     &               POA2(1,IVOR),POA2(1,IDIV))
        ENDIF
!       Post-processing Stream function/Potential velocity
        IF (LFPUVKP.AND.NLEVPSI.GT.0) THEN
          IU=4*NLEVUMOM+1
          IV=4*NLEVUMOM+2*NLEVPSI+1
          IVOR=4*NLEVUMOM+1
          IDIV=4*NLEVUMOM+2*NLEVPSI+1
          CALL UVTVD(KM,NLEVPSI ,PEPSNM,POA1(1,IU),POA1(1,IV),
     &     POA2(1,IVOR),POA2(1,IDIV))
        ENDIF
!       Post-processing Divergence
        IF (LFPUVDZ.AND.NLEVDIVE.GT.0) THEN
          IU=I3FPLED-4*NLEVDIVE+1
          IV=I3FPLED-2*NLEVDIVE+1
          IVOR=NLEDFP-4*NLEVDIVE+1
          IDIV=NLEDFP-2*NLEVDIVE+1
          CALL UVTVD(KM,NLEVDIVE,PEPSNM,POA1(1,IU),POA1(1,IV),
     &               POA2(1,IVOR),POA2(1,IDIV))
        ENDIF
!       Post-processing Relative Vorticity
        IF (LFPUVDZ.AND.NLEVVORT.GT.0) THEN
          IU=I3FPLED-4*NLEVDIVE-4*NLEVVORT+1
          IV=I3FPLED-4*NLEVDIVE-2*NLEVVORT+1
          IVOR=NLEDFP-4*NLEVDIVE-4*NLEVVORT+1
          IDIV=NLEDFP-4*NLEVDIVE-2*NLEVVORT+1
          CALL UVTVD(KM,NLEVVORT,PEPSNM,POA1(1,IU),POA1(1,IV),
     &               POA2(1,IVOR),POA2(1,IDIV))
        ENDIF
!       Post-processing Absolute Vorticity
        IF (LFPUVDZ.AND.NLEVABSV.GT.0) THEN
          IU=I3FPLED-4*NLEVDIVE-4*NLEVVORT-4*NLEVABSV+1
          IV=I3FPLED-4*NLEVDIVE-4*NLEVVORT-2*NLEVABSV+1
          IVOR=NLEDFP-4*NLEVDIVE-4*NLEVVORT-4*NLEVABSV+1
          IDIV=NLEDFP-4*NLEVDIVE-4*NLEVVORT-2*NLEVABSV+1
          CALL UVTVD(KM,NLEVABSV,PEPSNM,POA1(1,IU),POA1(1,IV),
     &               POA2(1,IVOR),POA2(1,IDIV))
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LDSPC2
