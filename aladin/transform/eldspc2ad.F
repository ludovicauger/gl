      SUBROUTINE ELDSPC2AD(CDCONF,KFLEV,KM,KMLOC,PFFT,PVODI)


      USE YOMDIM   , ONLY : NLED2    ,NLED5    ,NFLSUR
      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMSP    , ONLY : SPUB     ,SPVB

#ifdef DOC

!**** *ELDSPC2AD* Spectral computations in direct meridional FFT - adjoint

!     Purpose.
!     --------
!        To compute vorticity divergence from u and v after the direct
!        FFT transform.

!**   Interface.
!     ----------
!        CALL ELDSPC2AD(CDCONF,KM,KFLEV,PFFT,PVODI)

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  KM     - meridional wavenumber
!                              KFLEV  - number of levels
!                              PFFT   - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              PVODI  - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.  EUVVDAD - u and v to vorticity divergence
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT: from ELDSPC2 of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
!     R. El Khatib: 98-03-31 Calling sequence to EUVVDAD, remove CDCONF='P'
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
      REAL PFFT(NDGLSUR,NLED2),PVODI(NDGLSUR,NLED5)
      REAL ZUB(NFLSUR), ZVB(NFLSUR)
!     ------------------------------------------------------------------

!*       1.    COMPUTE VORTICITY AND DIVERGENCE FROM U AND V.
!              ----------------------------------------------

!  return if nothing to do on this PE (message passing)

      IF (KFLEV.EQ.0) RETURN

      IF (CDCONF.EQ.'A' .OR. CDCONF.EQ.'B' .OR. CDCONF.EQ.'C'
     &    .OR. CDCONF.EQ.'T') THEN
        IV=2*KFLEV+1
        IDIV=2*KFLEV+1
        IFLEV=KFLEV
        ZUB(1:KFLEV)=SPUB(1:KFLEV)
        ZVB(1:KFLEV)=SPVB(1:KFLEV)
        CALL EUVVDAD(KM,IFLEV,PFFT(1,1),PFFT(1,IV)
     &   ,PVODI(1,1),PVODI(1,IDIV),ZUB,ZVB)
      ELSEIF(CDCONF.EQ.'G') THEN
        DO J2=1,NLED5
          DO J1=1,NDGLSUR
            PFFT(J1,J2) = PVODI(J1,J2)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELDSPC2AD
