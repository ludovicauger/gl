      SUBROUTINE SU3FPOS


      USE YOMCT0   , ONLY : LRPOLE   ,LELAM
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAFPH ,NDGENFPH ,NSMAX    ,
     &            NCMAX    ,NFPSPD   ,NDLUNG   ,NDLUXG   ,NDGUNG   ,
     &            NDGUXG
      USE YOMRFPDS , ONLY : NRFPOS
      USE YOMWFPDS , ONLY : NWFPOS
      USE YOMFPC   , ONLY : NFP3PV
      USE YOMFPF   , ONLY : LFPFIL
      USE YOMFPG   , ONLY : RFPLA    ,RFPLO    ,RFPGM    ,RFPNORX  ,
     &            RFPNORY  ,NFPRGPL
      USE YOMGEM   , ONLY : NLOENG   ,R4JP
      USE YOMCST   , ONLY : RPI
      USE YOMMP    , ONLY : NFRSTLOFF
      USE YOMLEG   , ONLY : RLATIG
      USE YEMGEO   , ONLY : EDELX    ,EDELY

#ifdef DOC

!**** *SU3FPOS*  - INITIALIZE FULL-POS level 3

!     PURPOSE.
!     --------
!        INITIALIZE BUFFERS RFPBUF AND WFPBUF

!**   INTERFACE.
!     ----------
!       *CALL* *SU3FPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      SUHOW1, SUEHOW1, SURFPBUF, SUWFPBUF.
!      Called by CNT3.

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
!        Modified : 97-03-04 R. El Khatib (move FPFILTER from STEPO to setup)
!        Modified by K. YESSAD:
!          - Preliminary optimisations necessary for parallelisation.
!          - Parallelisation of FULL-POS.
!        C.Fischer: 97-10-23 Plug in SUEHOW1 for Aladin

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


!     LOCAL:
      INTEGER ILA(NFPRGPL)
      INTEGER ILON(NFPRGPL)
      INTEGER ILONN(NFPRGPL)
      INTEGER ILOS(NFPRGPL)
      INTEGER ILOSS(NFPRGPL)
      REAL ZDLAT(NFPRGPL)
      REAL ZDLO (NFPRGPL)
      REAL ZDLO1(NFPRGPL)
      REAL ZDLO2(NFPRGPL)
      REAL ZDLO3(NFPRGPL)

!     ------------------------------------------------------------------

!*       1. COMPUTE COORDINATES OF THE NORTH-WESTERN MODEL POINT OF
!           INTERPOLATION POINTS.
!           -------------------------------------------------------

      IBINL=0
      LLPOLE=.FALSE.

      IF (LELAM) THEN
        CALL SUEHOW1(NDGLG,
     &              NDGSAFPH,NDGENFPH,NFRSTLOFF,RPI,
     &              NLOENG(NDGSAFPH+NFRSTLOFF),
     &              IBINL,RFPLA,RFPLO,NFPRGPL,
     &              EDELX,EDELY,
     &              NDLUNG,NDLUXG,NDGUNG,NDGUXG,
     &              ILA,ILON,ILONN,ILOS,ILOSS,
     &              ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)
      ELSE
        CALL SUHOW1(LRPOLE,LLPOLE,NDGLG,
     &              NDGSAFPH,NDGENFPH,NFRSTLOFF,R4JP,RPI,
     &              NLOENG(NDGSAFPH+NFRSTLOFF),
     &              RLATIG(NDGSAFPH+NFRSTLOFF),
     &              IBINL,RFPLA,RFPLO,NFPRGPL,
     &              ILA,ILON,ILONN,ILOS,ILOSS,
     &              ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)
      ENDIF

!     ------------------------------------------------------------------

!*       2. INITIALIZE BUFFER RFPBUF
!           ------------------------

      IF (NRFPOS.GT.0) CALL SURFPBUF(IBINL,ILA,ILON,ILONN,ILOS,ILOSS,
     &                               ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)

!     ------------------------------------------------------------------

!*       3. INITIALIZE BUFFER WFPBUF
!           ------------------------

      IF (NWFPOS.GT.0) CALL SUWFPBUF(IBINL,ILA,ILON,ILONN,ILOS,ILOSS,
     &                               ZDLAT,ZDLO,ZDLO1,ZDLO2,ZDLO3)

!     ------------------------------------------------------------------

!*       4. INITIALIZE FILTERS ARRAY
!           ------------------------

      IF (LFPFIL.AND.(NCMAX.GT.NSMAX)) THEN
        IF (NFPSPD.GT.0.OR.NFP3PV.GT.0) THEN
          CALL FPFILTER
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       5. RELEASE SORTED WORKING ARRAYS
!           -----------------------------

      IF (ALLOCATED(RFPGM)) DEALLOCATE(RFPGM)
      IF (ALLOCATED(RFPNORX)) DEALLOCATE(RFPNORX)
      IF (ALLOCATED(RFPNORY)) DEALLOCATE(RFPNORY)
      IF (ALLOCATED(RFPLA)) DEALLOCATE(RFPLA)
      IF (ALLOCATED(RFPLO)) DEALLOCATE(RFPLO)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SU3FPOS
