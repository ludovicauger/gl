      SUBROUTINE ELSPC1AD(CDCONF,KM,PFFT)


      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NLEI2    ,
     &            LGRAQ    ,LADER
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
      USE YEMSP    , ONLY : SPUB     ,SPVB     ,SP5UB    ,SP5VB

#ifdef DOC

!**** *ELSPC1AD* - Compute U,V and N-S derivatives in spectral space - adjoint

!     Purpose.
!     --------
!        In Laplace space compute the winds
!        from vorticity and divergence.Also compute derivatives
!        of thermodynamic, passiv scalar varaibles and surface
!        pressure.

!**   Interface.
!     ----------
!        *CALL* *ELSPC1AD(CDCONF,KM,PFFT)*

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  KM     - zonal wavenumber
!                              PFFT   - spectral fields

!        Organisation within NLEI2:
!        NLEI2=2*NFLEVL+2*NFLEVL+2*NFLEVL+2*NFLEVL+2+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+
!               vor     div      u        v    ps    p.s.v      thermodynamic

!                                              2+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER
!                           derivatives/theta: ps    p.s.v      thermodynamic

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.  
!     ----------   ESPNSDAD - derivatives/theta
!                  EVDUVAD  - vorticity,divergence to u and v

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD


!     Author.
!     -------
!        Andras Horanyi, CNRM/GMAP/EXT: from ELSPC1 of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 98-03-31 R. El Khatib new calling sequence of EVDUVAD
!        Modified : 98-09-04 C. Fischer add CDCONF='G' for e601
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
      REAL PFFT(NDGLSUR,NLEI2)

      REAL ZUB(NFLEVL), ZVB(NFLEVL)

!     ------------------------------------------------------------------

!*       1.    COMPUTE U V AND N-S DERIVATIVES.
!              --------------------------------

!*       1.1   NORTH-SOUTH DERIVATIVES

      LLDERR=LLE(CDCONF,'F')
      IF(LADER.AND.LLDERR)THEN
        IF(LGRAQ) THEN
          IFTHER=NFTHER
        ELSE
          IFTHER=MIN(1,NFTHER)
        ENDIF
        IPS=8*NFLEVL+1
        IPSD=8*NFLEVL+2+2*NFLEVL*NFPASS+2*NFLEVL*NFTHER+1
        IFLDS=1+NFPASS*NFLEVL+IFTHER*NFLEVL
        CALL ESPNSDAD(KM,IFLDS,PFFT(1,IPS),PFFT(1,IPSD))
      ENDIF

!*       1.2      U AND V.

      IF (CDCONF.NE.'P') THEN
        IVOR=1
        IDIV=2*NFLEVL+1
        IU  =4*NFLEVL+1
        IV  =6*NFLEVL+1
        CALL EVDUVAD(KM,NFLEVL,PFFT(1,IVOR),PFFT(1,IDIV),PFFT(1,IU),
     &   PFFT(1,IV),ZUB,ZVB)
      ELSE
!       Post-processing of Wind :
        IF (NLEVUMOM.GT.0.AND.LFIT3) THEN
          IVOR=1
          IDIV=2*NLEVUMOM+1
          IU  =4*NLEVUMOM+1
          IV  =6*NLEVUMOM+1
          CALL EVDUVAD(KM,NLEVUMOM,PFFT(1,IVOR),PFFT(1,IDIV),
     &     PFFT(1,IU),PFFT(1,IV),ZUB,ZVB)
        ENDIF
      ENDIF

!*        2. RECOVERY OF THE MEAN U AND V
!            -----------------------------

      IF (KM.EQ.0) THEN
        LLA = CDCONF.EQ.'A' .OR. CDCONF.EQ.'M' .OR. CDCONF.EQ.'1'
     &   .OR. CDCONF.EQ.'C' .OR. CDCONF.EQ.'F' .OR. CDCONF.EQ.'P'
     &   .OR. CDCONF.EQ.'I' .OR. CDCONF.EQ.'G'
        LL5 = CDCONF.EQ.'E' .OR. CDCONF.EQ.'K'
        IF (LLA) THEN
          SPUB(1:NFLEVL) = ZUB(1:NFLEVL)
          SPVB(1:NFLEVL) = ZVB(1:NFLEVL)
        ELSEIF (LL5) THEN
          SP5UB(1:NFLEVL) = ZUB(1:NFLEVL)
          SP5VB(1:NFLEVL) = ZVB(1:NFLEVL)
        ELSE
          CALL ABOR1(' ELSPC1AD - CONFIGURATION NOT SUPPORTED ')
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELSPC1AD
