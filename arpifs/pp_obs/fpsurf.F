      SUBROUTINE FPSURF(KORR2,KAFPB,KST,KEND,PWSTD,PWLSM,KL0,
     &                  KFPROMA,KFPB,PBUF,KFPCLI,
     &                  PFISO,PLSMO,PDTSGDZ,PCSTO,PAUX)


      USE PTRFPB2  , ONLY : NFPVT0   ,MATS0    ,MAHS0    ,MATSI    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT    ,MAFIS

#ifdef DOC

!**** *FPSURF*  - Full- POS interpolator for auxillary surface fields.

!     PURPOSE.
!     --------
!        Horizontal post-processing for auxillary surface fields :
!        12 points interpolation then altitude correction if necessary.
!        Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!        For distributed memory computations are DM-local.

!**   INTERFACE.
!     ----------
!       *CALL* *FPSURF*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KORR2,KFPB,KFPCLI,PDTSGDZ are DM-global.
!        Variables KAFPB,KST,KEND,PWSTD,PWLSM,KL0,KFPROMA,PBUF,PFISO,
!          PLSMO,PCSTO,PAUX are DM-local.

!        INPUT:
!         KORR2  : second control integer for kind of
!                  correction to perform after interpolations.
!         KAFPB  : horizontal dimension of a field in the buffer.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         PWSTD  : weights for interpolations without land-sea mask.
!         PWLSM  : weights for interpolations with land-sea mask.
!         KL0    : index of the four western point (numbered 13, 7, 9, 15)
!                  of the 16 points interpolation grid.
!         KFPROMA: length of the output subrow.
!         KFPB   : number of packets in buffer.
!                  KFPB is necessary equal to 1 if distributed memory.
!         PBUF   : buffer which contain the fields to interpolate.
!         KFPCLI : level usage of external climatology.
!         PFISO  : output surface geopotential.
!         PLSMO  : output land-sea mask.
!         PDTSGDZ: (1./g)*(dT/dz).
!         PCSTO  : output climatological surface temperature.

!        OUTPUT:
!         PAUX   : output auxillary fields.


!        IMPLICIT ARGUMENTS
!        --------------------
!          PTRFPB2

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPINT12.
!      Is called by FPOSHOR.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-07-29 Cristina Madeira (ZSCAL layout)
!        Modified : 98-03-18 R. El Khatib (Interpolated orography MAFIS)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KORR2,KAFPB,KST,KEND,KFPROMA,KFPB,KFPCLI
      INTEGER,INTENT(IN) :: KL0(KFPROMA,0:3)
      REAL,INTENT(IN) :: PDTSGDZ
      REAL,INTENT(IN) :: PWSTD(KFPROMA,12)
      REAL,INTENT(IN) :: PWLSM(KFPROMA,12)
      REAL,INTENT(IN) :: PBUF(KAFPB*NFPVT0*KFPB)
      REAL,INTENT(IN) :: PFISO(KFPROMA),PLSMO(KFPROMA)
      REAL,INTENT(IN) :: PCSTO(KFPROMA)

      REAL,INTENT(OUT) :: PAUX(KFPROMA,NFPVT0)

!     LOCAL:
      REAL ZMSDO2(KFPROMA),ZPSDO2(KFPROMA),ZDT(KFPROMA),ZSCAL(KFPROMA)
      REAL ZMIN(KFPROMA), ZMAX(KFPROMA), ZDUM(KFPROMA)

!     ------------------------------------------------------------------

!*       0. INTERPOLATED SURFACE GEOPOTENTIAL
!           ---------------------------------

      IF (MAFIS.GT.0) THEN
        IADD=KAFPB*(MAFIS-1)
        CALL FPINT12(MAFIS,IADD,KAFPB,KST,KEND,PAUX,PWSTD,PBUF,KL0,
     &   NFPVT0,KFPROMA,NFPVT0,KFPB,
     &   .FALSE.,0,KORR2,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
      ENDIF

!     ------------------------------------------------------------------

!*       1. OUTPUT SURFACE TEMPERATURE
!           --------------------------

      IF (MATS0.GT.0) THEN

        IADD=KAFPB*(MATS0-1)
        IF (KFPCLI.EQ.0) THEN
!              Interpolate Ts
          CALL FPINT12(MATS0,IADD,KAFPB,KST,KEND,PAUX,PWLSM,PBUF,
     &     KL0,NFPVT0,KFPROMA,NFPVT0,KFPB,
     &     .FALSE.,0,KORR2,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     &     ZDUM,ZDUM)
        ELSEIF (KFPCLI.EQ.1) THEN
!              Interpolate Ts then correct from altitude
          IF (MAFIS.GT.0) THEN
            DO JI=KST,KEND
              ZDT(JI)=PDTSGDZ*(PFISO(JI)-PAUX(JI,MAFIS))
            ENDDO
          ELSE
            CALL ABOR1('FPSURF ERROR ON MAFIS : ABOR1 CALLED')
          ENDIF
          CALL FPINT12(MATS0,IADD,KAFPB,KST,KEND,PAUX,PWLSM,PBUF,
     &     KL0,NFPVT0,KFPROMA,NFPVT0,KFPB,
     &     .TRUE.,0,KORR2,ZDT,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,
     &     ZDUM)
        ELSEIF (KFPCLI.GE.2) THEN
!              Interpolate anomaly of Ts-T*
          CALL FPINT12(MATS0,IADD,KAFPB,KST,KEND,PAUX,PWLSM,PBUF,
     &     KL0,NFPVT0,KFPROMA,NFPVT0,KFPB,
     &     .TRUE.,0,KORR2,PCSTO,ZDUM,ZDUM,ZDUM,ZDUM,
     &     ZDUM,ZDUM)
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       2. INTERPOLATED SURFACE TEMPERATURE
!           --------------------------------

      IF (MATSI.GT.0) THEN
        IADD=KAFPB*(MATSI-1)
        CALL FPINT12(MATSI,IADD,KAFPB,KST,KEND,PAUX,PWLSM,PBUF,KL0,
     &   NFPVT0,KFPROMA,NFPVT0,KFPB,
     &   .FALSE.,0,KORR2,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM)
      ENDIF

!     ------------------------------------------------------------------

!*       3. SURFACE RELATIVE MOISTURE
!           -------------------------

      IF (MAHS0.GT.0) THEN
        IADD=KAFPB*(MAHS0-1)
        ZMIN(KST:KEND)=0.
        ZMAX(KST:KEND)=1.
        ZSCAL(KST:KEND)=1.
        CALL FPINT12(MAHS0,IADD,KAFPB,KST,KEND,PAUX,PWLSM,PBUF,KL0,
     &   NFPVT0,KFPROMA,NFPVT0,KFPB,
     &   .FALSE.,3,KORR2,ZDUM,ZDUM,PLSMO,ZMIN,ZMAX,ZSCAL,ZDUM)
      ENDIF

!     ------------------------------------------------------------------

!*       4. STANDARD DEVIATION OF OROGRAPHY (times g) **2
!           ---------------------------------------------

      IF (MASDO.GT.0) THEN
        IADD=KAFPB*(MASDO-1)
        ZMIN(KST:KEND)=0.
        CALL FPINT12(MASDO,IADD,KAFPB,KST,KEND,PAUX,PWSTD,PBUF,KL0,
     &   NFPVT0,KFPROMA,NFPVT0,KFPB,
     &   .FALSE.,4,KORR2,ZDUM,ZDUM,ZDUM,ZMIN,ZDUM,ZDUM,ZDUM)
        DO JI=KST,KEND
          ZPSDO2(JI)=PAUX(JI,MASDO)
          ZMSDO2(JI)=-ZPSDO2(JI)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       5. ZONAL MOMENTUM OF TOPOGRAPHY PRINCIPAL AXIS
!           -------------------------------------------

      IF (MADOU.GT.0) THEN
        IF (MASDO.LE.0) THEN
          CALL ABOR1(' FPSURF : MISSING STD. DEV. OF OROG.')
        ENDIF
        IADD=KAFPB*(MADOU-1)
        CALL FPINT12(MADOU,IADD,KAFPB,KST,KEND,PAUX,PWLSM,PBUF,KL0,
     &   NFPVT0,KFPROMA,NFPVT0,KFPB,
     &   .FALSE.,0,KORR2,ZDUM,ZDUM,ZDUM,ZMSDO2,ZPSDO2,
     &   ZDUM,ZDUM)
      ENDIF

!     ------------------------------------------------------------------

!*       6. MERIDIONAL MOMENTUM OF TOPOGRAPHY PRINCIPAL AXIS
!           ------------------------------------------------

      IF (MADOV.GT.0) THEN
        IF (MASDO.LE.0) THEN
          CALL ABOR1(' FPSURF : MISSING STD. DEV. OF OROG.')
        ENDIF
        IADD=KAFPB*(MADOV-1)
        CALL FPINT12(MADOV,IADD,KAFPB,KST,KEND,PAUX,PWLSM,PBUF,KL0,
     &   NFPVT0,KFPROMA,NFPVT0,KFPB,
     &   .FALSE.,0,KORR2,ZDUM,ZDUM,ZDUM,ZMSDO2,ZPSDO2,
     &   ZDUM,ZDUM)
      ENDIF

!     ------------------------------------------------------------------

!*       7. MODULE OF TOPOGRAPHY PRINCIPAL AXIS
!           -----------------------------------

      IF (MAACT.GT.0) THEN
        IF (MASDO.LE.0) THEN
          CALL ABOR1(' FPSURF : MISSING STD. DEV. OF OROG.')
        ENDIF
        IADD=KAFPB*(MAACT-1)
        ZMIN(KST:KEND)=0.
        CALL FPINT12(MAACT,IADD,KAFPB,KST,KEND,PAUX,PWLSM,PBUF,KL0,
     &   NFPVT0,KFPROMA,NFPVT0,KFPB,
     &   .FALSE.,4,KORR2,ZDUM,ZDUM,ZDUM,ZMIN,ZPSDO2,
     &   ZDUM,ZDUM)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPSURF
