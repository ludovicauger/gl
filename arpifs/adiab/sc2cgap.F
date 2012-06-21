      SUBROUTINE SC2CGAP(KVOR,KDIV,KU,KV,KUL,KVL,
     &                   KHV,KT,KQ,KO3,KW,KS,KPD,KVD,
     &                   KHVL,KTL,KQL,KO3L,KWL,KSL,KPDL,KVDL,
     &                   KHVM,KTM,KQM,KO3M,KWM,KSM,KPDM,KVDM,
     &                   KSV,KSVL,KSVM,KSP,KSPL,KSPM,KEVT,KCLD,
     &                   KOR,KORL,KORM,KFIELDS,KFIELDSFL,LDDERR,
     &                   LDOROG,KPSP,KFLEV)

!**** *SC2CGAP* - Compute the pointers for the t0 gridpoint arrays

!     Purpose.  Compute the relative pointer adressess for the Fourier and
!     --------  gridpoint t and t-dt arrays (implicit equivalencing).

!**   Interface.
!     ----------
!        *CALL* *SC2CGAP(...)

!        Explicit arguments : 
!        --------------------  KVOR   -  pointer to vorticity   (output)
!                              KDIV   -  pointer to divergence  (output)
!                              KU     -  pointer to U           (output)
!                              KV     -  pointer to V           (output)
!                              KUL    -  pointer to dU/dl       (output)
!                              KVL    -  pointer to dV/dl       (output)
!                              KHV    -  pointer to thermodyn.  (output)
!                              KT     -  pointer to temperature (output)
!                              KQ     -  pointer to humidity    (output)
!                              KO3    -  pointer to ozone       (output)
!                              KW     -  pointer to water       (output)
!                              KS     -  pointer to snow        (output)
!                              KPD    -  pointer to pressure dep(output)
!                              KVD    -  pointer to vertical div(output)
!                              KHVL   -  pointer to thermodyn.  (output)
!                              KTL    -  pointer to temperature (output)
!                              KQL    -  pointer to humidity    (output)
!                              KO3L   -  pointer to ozone       (output)
!                              KWL    -  pointer to water       (output)
!                              KSL    -  pointer to snow        (output)
!                              KPDL   -  pointer to pressure dep(output)
!                              KVDL   -  pointer to vertical div(output)
!                              KHVM   -  pointer to thermodyn.  (output)
!                              KTM    -  pointer to temperature (output)
!                              KQM    -  pointer to humidity    (output)
!                              KO3M   -  pointer to ozone       (output)
!                              KWM    -  pointer to water       (output)
!                              KSM    -  pointer to snow        (output)
!                              KPDM   -  pointer to pressure dep(output)
!                              KVDM   -  pointer to vertical div(output)
!                              KSV    -  pointer to pass. scal. (output)
!                              KSVL   -  pointer to             (output)
!                              KSVM   -  pointer to             (output)
!                              KSP    -  pointer to surf.press. (output)
!                              KSPL   -  pointer to surf.press. (output)
!                              KSPM   -  pointer to surf.press. (output)
!                              KEVT   -  pointer to eta dot_top (output)
!                              KCLD   -  pointer to cloud frac. (output)
!                              KOR    -  pointer to orography.  (output)
!                              KORL   -  pointer to orography.  (output)
!                              KORM   -  pointer to orography.  (output)
!                              KFIELDS   - total number of Fourier fields (output)
!                              KFIELDSFL - Fourier fields except EW derivatives (output)
!                              LDDERR    - .TRUE. if der. req.  (input)
!                              LDOROG    - .TRUE. if orog. req. (input)
!                              KPSP      - 1 if PS is on this PE(input)
!                              KFLEV     - number of levels     (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. None
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-02-01
!        Modified 93-04-13 L. Labbe (Pointers for orography in GT0)
!        Modified : 93-05-25 M.Hamrud (optimization)
!        Modified : 94-11-10 R. El Khatib (Pointers for NH variables)
!        Modified : 95-10-01 MPP Group *ECMWF* Adapted for distributed memory
!        Modified : 96-03 A. Untch (Pointer for grid-point prog. ozone)
!        Modified : 96-12-18 E. Holm (Changed call to include spectral ozone)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFTHER   ,NFPASS   ,LVOR     ,LGRAQ    ,
     &            LADER    ,LUVDER   ,LGPUA    ,LGPQ     ,LGPO3    ,
     &            LGPL     ,LGPI     ,LGPA     ,LSPQ     ,LSPO3    ,
     &            LSPL     ,LSPI
      USE YOMCT0   , ONLY : LNHDYN   ,LRUBC

      IMPLICIT LOGICAL(L)


!     ------------------------------------------------------------------

!*       1.    BASIC VARIABLES.
!              ----------------

      IPTR=1

!*       1.1      VORTICITY
      IF(LVOR.AND.LADER.AND.LDDERR) THEN
        KVOR=IPTR
        IPTR=IPTR+KFLEV
      ENDIF

!*       1.2      DIVERGENCE
      IF(LADER.AND.LDDERR) THEN
        KDIV=IPTR
        IPTR=IPTR+KFLEV
      ENDIF

!*       1.3      U
      KU=IPTR
      IPTR=IPTR+KFLEV

!*       1.4      V
      KV=IPTR
      IPTR=IPTR+KFLEV

!*       1.5      SURFACE PRESSURE
      IF(KPSP.EQ.1) THEN
        KSP=IPTR
        IPTR=IPTR+1
      ENDIF

!*       1.6      PASSIVE SCALARS.
      DO JV=1,NFPASS
        IF(JV.EQ.1) THEN
          KSV=IPTR
        ENDIF
        IPTR=IPTR+KFLEV
      ENDDO

!*       1.7      THERMODYNAMIC VARIABLES
      IF(NFTHER.GT.0) THEN
        KHV=IPTR
        KT=IPTR
        IPTR=IPTR+KFLEV
        IF(LSPQ) THEN
          KQ    = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
        IF(LSPO3) THEN
          KO3   = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
        IF(LSPL) THEN
          KW    = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
        IF(LSPI) THEN
          KS    = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
        IF(LNHDYN) THEN
          KPD   = IPTR
          IPTR  = IPTR + KFLEV
          KVD   = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
      ENDIF


!*       1.8   OROGRAPHY

      IF(LDOROG)THEN
        KOR =IPTR
        IPTR=IPTR+1
      ENDIF

!     ------------------------------------------------------------------

!*       2.    NORTH-SOUTH DERIVATIVES.
!              ------------------------

      IF(LADER.AND.LDDERR) THEN

!*       2.1      SURFACE PRESSURE
        IF(KPSP.EQ.1) THEN
          KSPM=IPTR
          IPTR=IPTR+1
        ENDIF

!*       2.2      PASSIV SCALARS
        DO JV=1,NFPASS
          IF(JV.EQ.1) THEN
            KSVM=IPTR
          ENDIF
          IPTR=IPTR+KFLEV
        ENDDO

!*       2.3      THERMODYNAMIC VARIABLES
        IF(LGRAQ) THEN
          IFTHER=NFTHER
        ELSE
          IFTHER=MIN(1,NFTHER)
        ENDIF
        IF(IFTHER.GT.0) THEN
          KHVM=IPTR
          KTM=IPTR
          IPTR=IPTR+KFLEV
          IF(LSPQ) THEN
            KQM   = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
          IF(LSPO3) THEN
            KO3M  = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
          IF(LSPL) THEN
            KWM   = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
          IF(LSPI) THEN
            KSM   = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
          IF(LNHDYN) THEN
            KPDM  = IPTR
            IPTR  = IPTR + KFLEV
            KVDM  = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
        ENDIF

      ENDIF

!*       2.4   OROGRAPHY

      IF(LDOROG)THEN
        KORM=IPTR
        IPTR=IPTR+1
      ENDIF

!*       2.5   ETA DOT_TOP

      IF(LRUBC)THEN
        KEVT=IPTR
        IPTR=IPTR+1
      ENDIF

      KFIELDSFL=IPTR-1

!     ------------------------------------------------------------------

!*       3.    EAST-WEST DERIVATIVES.
!              ----------------------

      IF(LUVDER.AND.LDDERR) THEN

!*       3.1      U
        KUL=IPTR
        IPTR=IPTR+KFLEV

!*       3.2      V
        KVL=IPTR
        IPTR=IPTR+KFLEV
      ENDIF

      IF(LADER.AND.LDDERR) THEN

!*       3.3      SURFACE PRESSURE
        IF(KPSP.EQ.1) THEN
          KSPL=IPTR
          IPTR=IPTR+1
        ENDIF

!*       3.4      PASSIV SCALARS
        DO JV=1,NFPASS
          IF(JV.EQ.1) THEN
            KSVL=IPTR
          ENDIF
          IPTR=IPTR+KFLEV
        ENDDO

!*       3.5      THERMODYNAMIC VARIABLES
        IF(LGRAQ) THEN
          IFTHER=NFTHER
        ELSE
          IFTHER=MIN(1,NFTHER)
        ENDIF
        IF(IFTHER.GT.0) THEN
          KHVL=IPTR
          KTL=IPTR
          IPTR=IPTR+KFLEV
          IF(LSPQ) THEN
            KQL   = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
          IF(LSPO3) THEN
            KO3L  = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
          IF(LSPL) THEN
            KWL   = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
          IF(LSPI) THEN
            KSL   = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
          IF(LNHDYN) THEN
            KPDL  = IPTR
            IPTR  = IPTR + KFLEV
            KVDL  = IPTR
            IPTR  = IPTR + KFLEV
          ENDIF
        ENDIF

      ENDIF

!*       3.6   OROGRAPHY

      IF(LDOROG)THEN
        KORL=IPTR
        IPTR=IPTR+1
      ENDIF

!     ------------------------------------------------------------------

!*       4.    TOTAL NUMBER OF FOURIER FIELDS.
!              --------------------------------

      KFIELDS=IPTR-1

!     ------------------------------------------------------------------

!*       5.    UPPER AIR GRIDPOINT POINTERS (Must be kept as one block).
!              -----------------------------

      IF (LGPUA) THEN
        IF (LGPQ) THEN
          KQ    = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
        IF (LGPO3) THEN
          KO3   = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
        IF (LGPL) THEN
          KW    = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
        IF (LGPI) THEN
          KS    = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
        IF (LGPA) THEN
          KCLD  = IPTR
          IPTR  = IPTR + KFLEV
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2CGAP
