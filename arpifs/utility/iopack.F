      SUBROUTINE IOPACK(CDCONF)

!**** *IOPACK*  - input/output handling during integration

!     Purpose.
!     --------
!     Write or read the trajectory, write history file ,write out
!     post-processed data or create restart files.

!**   Interface.
!     ----------
!        *CALL* *IOPACK(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*
!        David Dent                         *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-08-02
!        Version 1: 92-04-06
!        Modified 94-03-09 L.Labbe : CDCONF='V' read verification file (821)
!        Modified 94-04-06 R. El Khatib Full-POS implementation
!        Modified 94-05-10 M.Hamrud ( Move writing of restart files)
!        Modified 94-07-28 J.N. Thepaut (IO on the increments : TL version of
!                                        the incremental)
!        Modified 94-10-27 J.N. Thepaut (Cleaning)
!        Modified 95-07-21 A. Horanyi for ALADIN
!        Modified 95-07-21 R. El Khatib Full-POS ALADIN
!        Modified 95-12-20 J.N. Thepaut (introduction of Full Pos in incremental)
!        Modified 96-09-25 F Ranier : CDCONF='V' read verification file (801)
!        Modified 96-11    M.Janiskova (writing data for simpl.rad.scheme)
!        Modified 97-08-04 G.Hello : read external files or traj (801)
!        Modified 97-10-30 F.Veerse  (No call to WRTTL at DMN)
!        Modified 97-05-23 L. Dragulanescu : ALADIN 3DVAR
!        Modified 98-09-24 C. Fischer+C. Soci: read traj in core if NTRAJE=0
!        Modified 98-10-14 R. El Khatib Full-POS Aladin extension zone
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NSTOP    ,LCRAYPVP ,
     &            LFDBOP   ,LGRBOP   ,LOBSC1   ,LOBSREF  ,LELAM    ,
     &            LRPLANE  ,LWRTC    ,LTRAJ    ,LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCT1   , ONLY : NTRAJE
      USE YOMCT3   , ONLY : NSTEP
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMVRTL  , ONLY : LTLINT
      USE YOMFPC   , ONLY : CFPFMT   ,LFPSPEC
      USE YOMVFP   , ONLY : LARCHFP
      USE YOMMP    , ONLY : NOUTTYPE
      USE YOMSENS  , ONLY : NJROPT
      USE YOMVAR   , ONLY : LTRREF
      USE YOMFPG   , ONLY : LFPEZO
      IMPLICIT LOGICAL(L)
      CHARACTER*1 CDCONF

!     ------------------------------------------------------------------

!*       1.    WRITE TRAJECTORY.
!              -----------------

      CALL GSTATS(11,0)
      LLA  = CDCONF.EQ.'A'.OR.CDCONF.EQ.'F'.OR.
     &       CDCONF.EQ.'D'
      LLB  = CDCONF.EQ.'B'
      LLC  = CDCONF.EQ.'C'
      LLE  = CDCONF.EQ.'E'
      LLI  = CDCONF.EQ.'I'
      LLJ  = CDCONF.EQ.'J'
      LLR  = CDCONF.EQ.'F'.OR.CDCONF.EQ.'R'
      LLT  = CDCONF.EQ.'T'
      LLL  = CDCONF.EQ.'L'
      LLV  = CDCONF.EQ.'V'
      LLHS = CDCONF.EQ.'E'.OR.CDCONF.EQ.'U'.OR.CDCONF.EQ.'Y'.OR.
     &       CDCONF.EQ.'M'.OR.CDCONF.EQ.'Z'
      LLUPTRA=NCONF.EQ.131.AND.NSIM4D.EQ.0.AND.LOBSREF
      LL801=NSTEP.EQ.NSTOP.AND.NCONF.EQ.801.AND..NOT.LTLINT

      IF(NCONF/100.EQ.1) THEN
        LLFDBOP=LFDBOP
        LFDBOP=.FALSE.
        IOUTTYPE=NOUTTYPE
        NOUTTYPE=1
      ENDIF

      IF (LLT) THEN
        IF (NTRAJE.EQ.0) THEN
          CALL COPTRA(CDCONF)
          IF (LELAM) CALL ECOPTRA(CDCONF)
        ELSE
          IF(LOBSC1) THEN
            IF (LCRAYPVP.AND.LECMWF) CALL WRTTL(CDCONF)
            IF (LELAM) CALL ECOPTRA(CDCONF)
          ELSE
            CALL WRTRA(CDCONF)
            IF (LELAM) CALL ECOPTRA(CDCONF)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       2.   READ TRAJECTORY.
!             ----------------

      IF(LLB) THEN
        IF(NTRAJE.EQ.0) THEN
          IF (LL801 .AND. NJROPT.EQ.1) THEN
            IF (.NOT.LTRREF.AND..NOT.LTRAJ) THEN
              CALL COPTRA(CDCONF)
              IF (LELAM) CALL ECOPTRA(CDCONF)
            ELSE
              CALL RD801
            ENDIF
          ELSE 
            CALL COPTRA(CDCONF)
            IF (LELAM) CALL ECOPTRA(CDCONF)
          ENDIF
        ELSE
          IF(LOBSC1.OR.LLUPTRA) THEN
            IF(LARCHFP) THEN
              CALL RDFPINC
            ELSE
              CALL RDTTL(CDCONF)
            ENDIF
            IF (LELAM) CALL ECOPTRA(CDCONF)
          ELSEIF(LL801 .AND. NJROPT.EQ.1) THEN
            IF (LELAM.AND..NOT.LTRAJ.AND..NOT.LTRREF) THEN
              CALL RDTRA(CDCONF)
              CALL ECOPTRA(CDCONF)
            ELSE
              CALL RD801
            ENDIF
          ELSE
            CALL RDTRA(CDCONF)
            IF (LELAM) CALL ECOPTRA(CDCONF)
          ENDIF
        ENDIF
      ENDIF
      IF(LLV) THEN
        IF(NCONF.EQ.821.OR.((NCONF.EQ.801).AND.(NJROPT.EQ.1)))THEN
          IF(NTRAJE.EQ.0) THEN
            CALL COPTRA(CDCONF)
            IF (LELAM) THEN
              CALL ECOPTRA(CDCONF)  
              CALL ADD3TO5
              CALL SUSPE0
              CALL SUESPE0
            ENDIF
          ELSE IF (LELAM) THEN
            CALL RDTRA(CDCONF)
            CALL ECOPTRA(CDCONF)
            CALL ADD3TO5
            CALL SUSPE0
            CALL SUESPE0
          ELSE
            CALL RD801
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3.    WRITE RESTART FILES
!              -------------------


      IF (LLR) THEN
        CALL WRRESF
      ENDIF

!     ------------------------------------------------------------------

!*       4.    WRITE PRESSURE LEVEL DATA.
!              --------------------------


      IF (LLC) THEN
        IF (LELAM) THEN
          IF (LMESSP) THEN
            CALL EWRPLPPDM(CDCONF)
          ELSE
            CALL EWRPLPPSM(CDCONF)
          ENDIF
        ELSE
          CALL WRPLPP(CDCONF)
        ENDIF
      ENDIF


!     ------------------------------------------------------------------

!*       5.    WRITE MODEL LEVEL DATA.
!              -----------------------


      IF (LLA) THEN
        IF (LELAM) THEN
          IF (LMESSP) THEN
            CALL EWRMLPPDM(CDCONF)
          ELSE
            CALL EWRMLPPSM(CDCONF)
          ENDIF
        ELSE
          CALL WRMLPP(CDCONF)
        ENDIF
      ENDIF

      IF (LLL) THEN
        IF (LELAM) THEN
          CALL ABOR1('IOPACK: ABOR1 CALLED')
        ELSE
          CALL WRMLPPL(CDCONF)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       6.    WRITE FULL POST-PROCESSING DATA
!              -------------------------------


      IF(LLHS) THEN
        IF (LGRBOP) THEN
          IF ((CFPFMT.EQ.'MODEL').AND..NOT.LFDBOP.AND.LFPART2) THEN
            CALL WRMLFP(CDCONF)
          ELSE
            IF( CDCONF.EQ.'E'.AND..NOT.LFPSPEC) THEN
              CALL WRPLFP(CDCONF)
            ELSEIF( CDCONF.EQ.'Y'.AND..NOT.LFPSPEC) THEN
              CALL WRPVLFP(CDCONF)
            ELSEIF( CDCONF.EQ.'M'.AND..NOT.LFPSPEC) THEN
              CALL WRTHLFP(CDCONF)
            ELSEIF( ((CDCONF.EQ.'Z').OR.(CDCONF.EQ.'U'))
     &       .AND..NOT.LFPSPEC ) THEN
              CALL WRMLFP(CDCONF)
            ELSE
              CALL WRMLFP(CDCONF)
            ENDIF
          ENDIF
        ELSE
          IF (CFPFMT.EQ.'MODEL') THEN
            IF (LRPLANE) THEN
              CALL ESPFP
            ENDIF
            IF(LARCHFP) THEN
              CALL WRSFPMIO(CDCONF)
            ELSE
              CALL WRSFP(CDCONF)
            ENDIF
          ELSE
            IF (LFPEZO) THEN
              CALL FPEZO2H('D')
            ENDIF
            CALL WRHFP(CDCONF)
          ENDIF
        ENDIF
      ENDIF

!     ------------------------------------------------------------------


!*       7.    WRITE INCREMENTS
!              -------------------


      IF (LLI) THEN
        CALL WRINC
      ENDIF

!     ------------------------------------------------------------------


!*       8.    READ INCREMENTS.
!              ----------------


      IF (LLJ) THEN
        CALL RDRINC
      ENDIF

!     ------------------------------------------------------------------

      IF(NCONF/100.EQ.1) THEN
        LFDBOP=LLFDBOP
        NOUTTYPE=IOUTTYPE
      ENDIF

!     ------------------------------------------------------------------

!*       9.  WRITE DATA FOR SIMPLIFIED RADIATION SCHEME


      IF (LWRTC.AND.NSTEP.EQ.1) THEN
        CALL WRMLPPTC
      ELSE
        LWRTC=.FALSE.
      ENDIF

      CALL GSTATS(11,1)
      RETURN
      END SUBROUTINE IOPACK
