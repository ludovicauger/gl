      SUBROUTINE FPSURF(KST,KEND,KFPROMA,PROW,KFIELDS,KFLDROW,PCLI,KCLI,
     & KFLDOFF,PWSTD,PWLSM,PBUF,KL0,KFLDBUF,KFLDSIZB,KW)


      USE PTRFPB2  , ONLY : MATS0    ,MAHS0    ,MATSI    ,MAFIS    ,
     &            MASDO    ,MADOU    ,MADOV    ,MAACT
      USE YOMAFN   , ONLY : CNFIS    ,CNST     ,CNRDST   ,CNSDOG   ,
     &           CNLSM 
      USE YOMFPC   , ONLY : NFPCLI   ,RFPMXZ
      USE YOMFPG   , ONLY : LFPOSHOR
      USE YOMRFPDS , ONLY : MFPFISO  ,MFPGMO   ,MFPGNXO  ,MFPGNYO
      USE YOMLUN   , ONLY : NULOUT

#ifdef DOC

!**** *FPSURF*  - Full- POS interpolation of fields in auxilary buffer

!     PURPOSE.
!     --------
!        To interpolate the fields that are necessary, prior to 
!        the interpolation of the user-requested fields.

!**   INTERFACE.
!     ----------
!       *CALL* *FPSURF*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KST     : first output point in row
!         KEND    : last output point in row
!         KFPROMA : length of the row
!         KFIELDS : number of fields to treat in auxilary row
!         KFLDROW : total number of fields in auxilary row
!         PCLI    : climatology fields row
!         KCLI    : number of fields in climatology row
!         KFLDOFF : offset between two consecutive fields in input buffer
!         PWSTD   : weights for interpolations : standart
!         PWLSM   : weights for interpolations : with land-sea mask
!         PBUF    : buffer which contain the fields to interpolate.
!         KL0     : indexes of the western points, from north to south :
!                  4 points (n°13,7,9,15) if KW=3 ;
!                  2 points (n°7,9) if KW=1
!                  start adress 0 in buffer if KW=0
!         KFLDBUF : number of fields in input buffer
!         KFLDSIZB: dimension of a field in the buffer.
!         KW      : Kind of computation :
!                   KW=3 : 12 points interpolations
!                   KW=1 : 4  points or nearest point interpolation
!                   KW=0 : no interpolations : just buffers transfers
!        OUTPUT:
!         PROW   : output auxilary fields.


!        IMPLICIT ARGUMENTS
!        --------------------
!          PTRFPB2

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPINT12.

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
!        Modified : 98-03-18 R. El Khatib new FPINT12 etc
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KST, KEND, KFPROMA, KFIELDS, KFLDROW, KCLI
      INTEGER, INTENT(IN) :: KFLDOFF, KFLDBUF, KFLDSIZB, KW
      INTEGER, INTENT(IN) :: KL0(KFPROMA,KW+1)
      REAL,    INTENT(IN) :: PWSTD(KFPROMA,4*KW), PWLSM(KFPROMA,4*KW) 
      REAL,    INTENT(IN) :: PCLI(KFPROMA,KCLI)
      REAL,    INTENT(IN) :: PBUF(KFLDSIZB*KFLDBUF)

      REAL, INTENT(OUT) :: PROW(KFPROMA,KFLDROW)


      CHARACTER*16 CLNAME(KFIELDS)
      CHARACTER*12 CLNAM3(KFIELDS)
      CHARACTER*1 CLCONF
      LOGICAL LLCLI(KFIELDS), LLNIL(KFIELDS), LLINT(KFIELDS)
      LOGICAL LL3D(KFIELDS)
      INTEGER IHINTS(KFIELDS)
      REAL ZNORDM(KFPROMA),ZNORDL(KFPROMA),Z1SGM2(KFPROMA)

      REAL ZDUMM(KFPROMA,1)

!     ------------------------------------------------------------------

!*       1. COMPUTE DESCRIPTORS
!           -------------------

      CLNAME(:)=' '
      IF (MAFIS.GT.0) THEN
!       Interpolated orography
        CLNAME(MAFIS)=CNFIS
      ENDIF
      IF (MATS0.GT.0) THEN
!       Surface temperature
        CLNAME(MATS0)=CNST
      ENDIF
      IF (MATSI.GT.0) THEN
!       Interpolated surface temperature
        CLNAME(MATSI)=CNRDST
      ENDIF
      IF (MAHS0.GT.0) THEN
!       Relative surface moisture
        CLNAME(MAHS0)='SURFHUMI.RELATIV'
      ENDIF
      IF (MASDO.GT.0) THEN
!       Standard deviation of orography (times g)
        CLNAME(MASDO)=CNSDOG
      ENDIF
      IF (MADOU.GT.0) THEN
!       First component of vector anisotropy
        CLNAME(MADOU)='SURF.U.ANISO.DIR'
      ENDIF
      IF (MADOV.GT.0) THEN
!       Second component of vector anisotropy
        CLNAME(MADOV)='SURF.V.ANISO.DIR'
      ENDIF
      IF (MAACT.GT.0) THEN
!       Land-sea mask
        CLNAME(MAACT)=CNLSM
      ENDIF

      LLCLI (:)=.FALSE.
      LLNIL (:)=.FALSE.
      LLINT (:)=.FALSE.
      IHINTS(:)=0


!*       2. CONSTANT FIELDS
!           ---------------

!     Overwrite constant fields with climatology :
      IF (NFPCLI.GT.0) THEN
        CALL FPCLIPHY(KFIELDS,KST,KEND,PROW,KFLDROW,KFPROMA,LLCLI,PCLI,
     &   KCLI,CLNAME)
      ENDIF


!*       3. PRONOSTIC FIELDS
!           ----------------

      IF (LFPOSHOR) THEN
!       Interpolations :
        CALL FPINTPHY(KFIELDS,KFLDOFF,KST,KEND,PROW,PWSTD,PWLSM,PBUF,
     &   KL0,KFLDROW,KFPROMA,KFLDBUF,KFLDSIZB,KW,LLCLI,LLNIL,LLINT,
     &   CLNAME)
      ELSE
!       Sampling :
        CALL FPSAMPL(KFIELDS,KFLDROW,KST,KEND,KFPROMA,KFLDSIZB,KFLDOFF,
     &   KFLDBUF,PBUF,PROW,PWSTD,KL0,KW,LLCLI,LLINT)
      ENDIF

!     Check that all fields have been computed once and only once :
      DO JFLD=1,KFIELDS
        IF (LLCLI(JFLD)) THEN
          IHINTS(JFLD)=IHINTS(JFLD)+1
        ENDIF
        IF (LLNIL(JFLD)) THEN
          IHINTS(JFLD)=IHINTS(JFLD)+1
        ENDIF
        IF (LLINT(JFLD)) THEN
          IHINTS(JFLD)=IHINTS(JFLD)+1
        ENDIF
      ENDDO
      DO JFLD=1,KFIELDS
        IF (IHINTS(JFLD).NE.1) THEN
          CALL ABOR1('FPSURF : INTERNAL ERROR ON IHINTS')
        ENDIF
      ENDDO



!*    4. CORRECTIONS
!        -----------

      IDUMM=1
      LLDUMM=.FALSE.
      IF (LFPOSHOR.OR.NFPCLI.GT.0) THEN
        CALL FPCORPHY(KST,KEND,KFPROMA,KFIELDS,KFLDROW,PROW,IDUMM,
     &   ZDUMM,KCLI,PCLI,CLNAME,LLDUMM)
      ENDIF

!*    5. GO TO OUTPUT GEOMETRY
!        ---------------------

      IF (LFPOSHOR) THEN
        CLCONF='P'
        LL3D(:)=.FALSE.
        IF (MFPGMO.GT.0) THEN
          DO JFP=KST,KEND
            Z1SGM2(JFP)=1./(PCLI(JFP,MFPGMO)**2)
          ENDDO
        ENDIF
        IF (MFPGNXO.GT.0.AND.MFPGNYO.GT.0) THEN
          DO JFP=KST,KEND
            ZNORDM(JFP)=PCLI(JFP,MFPGNYO)
            ZNORDL(JFP)=PCLI(JFP,MFPGNXO)
          ENDDO
        ENDIF
        CALL FPGEO(KST,KEND,KFPROMA,ZNORDL,ZNORDM,Z1SGM2,
     &   KFIELDS,PROW,KFLDROW,CLCONF,LL3D,CLNAME,CLNAM3)
      ENDIF

!*    6. TEST OUTPUT OROGRAPHY VS. INTERPOLATED OROGRAPHY
!        ------------------------------------------------

        IF (MAFIS.GT.0.AND.MFPFISO.GT.0) THEN
          ZDIFMAX=0.
          DO JFP=KST,KEND
            ZDIFMAX=MAX(ZDIFMAX,ABS(PCLI(JFP,MFPFISO)-PROW(JFP,MAFIS)))
          ENDDO
          IF (ZDIFMAX.GT.RFPMXZ) THEN
            WRITE (NULOUT,FMT='(
     &       '' MAX. DIFFERENCE ENCOUNTERED '',
     &       ''BETWEEN TARGET AND INTERPOLATED OROGRAPHIES :  '',
     &       F9.2, '' J/kg '')') ZDIFMAX
            WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &       F9.2,'' J/kg '')') RFPMXZ
            WRITE (NULOUT,FMT='(
     &       '' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',
     &       ''OR INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
            CALL ABOR1
     &       (' FPSURF: TARGET AND INTERPOLATED OROGRAPHIES MISMATCH ')
          ENDIF
        ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FPSURF
