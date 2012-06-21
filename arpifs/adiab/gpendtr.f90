      SUBROUTINE GPENDTR(CDCONF,KST,KEND,LDADNMI,LDMLPP,PDT
     & ,PSLB2U1 ,PSLB2V1  ,PSLB2T1 ,PSLB2Q1  ,PSLB2O31 ,PSLB2L1,PSLB2I1
     & ,PSLB2A1 ,PSLB2PD1 ,PSLB2VD1,PSLB2SV1 ,PSLB2SP1
     & ,PSLB2U0 ,PSLB2V0  ,PSLB2T0 ,PSLB2SP0 ,PSLB2VVEL
     & ,PSLB2USI,PSLB2VSI ,PSLB2TSI,PSLB2SPSI,PSLB2PDSI,PSLB2VDSI
     & ,PUT1    ,PVT1     ,PTT1    ,PQT1     ,PO3T1   ,PLT1    ,PIT1   
     & ,PAT1    ,PSPD1    ,PSVD1   ,PSVT1    ,PSPT1   ,PVVELPP ,PTPP)


      USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LGPO3    ,
     &            LGPL     ,LGPI     ,LGPA     ,LSPO3    ,LSPL     ,
     &            LSPI     ,LSPA
      USE YOMCT0   , ONLY : LSLAG    ,LSPRT    ,LNHDYN
      USE YOMCST   , ONLY : RD
      USE YOMPPW   , ONLY : NFMP3E

#ifdef DOC
!**** *GPENDTR - Final memory transfers in CPGLAG

!     Purpose.

!**   Interface.
!     ----------
!        *CALL* *GPENDTR(...)*

!        Explicit arguments : see CPGLAG, all names the same
!        -------------------- except for DOCTOR norm modifications

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*
!     --------

!     Modifications.
!     --------------
!      Original : 95-03-02 (From CPGLAG)
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified 98-01-09 by E. Holm : changed order of ozone and 
!                                     included spectral switch
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF
      REAL PSLB2U1  (NPROMA,NFLEVG)
      REAL PSLB2V1  (NPROMA,NFLEVG)
      REAL PSLB2T1  (NPROMA,NFLEVG)
      REAL PSLB2Q1  (NPROMA,NFLEVG)
      REAL PSLB2O31 (NPROMA,NFLEVG)
      REAL PSLB2L1  (NPROMA,NFLEVG)
      REAL PSLB2I1  (NPROMA,NFLEVG)
      REAL PSLB2A1  (NPROMA,NFLEVG)
      REAL PSLB2PD1 (NPROMA,NFLEVG)
      REAL PSLB2VD1 (NPROMA,NFLEVG)
      REAL PSLB2SV1 (NPROMA,NFLEVG,NFPASS)
      REAL PSLB2SP1 (NPROMA)
      REAL PSLB2U0  (NPROMA,NFLEVG)
      REAL PSLB2V0  (NPROMA,NFLEVG)
      REAL PSLB2T0  (NPROMA,NFLEVG)
      REAL PSLB2SP0 (NPROMA)
      REAL PSLB2VVEL(NPROMA,NFLEVG)
      REAL PSLB2USI (NPROMA,NFLEVG)
      REAL PSLB2VSI (NPROMA,NFLEVG)
      REAL PSLB2TSI (NPROMA,NFLEVG)
      REAL PSLB2PDSI(NPROMA,NFLEVG)
      REAL PSLB2VDSI(NPROMA,NFLEVG)
      REAL PSLB2SPSI(NPROMA)
      REAL PUT1     (NPROMA,NFLEVG)
      REAL PVT1     (NPROMA,NFLEVG)
      REAL PTT1     (NPROMA,NFLEVG)
      REAL PQT1     (NPROMA,NFLEVG)
      REAL PO3T1    (NPROMA,NFLEVG)
      REAL PLT1     (NPROMA,NFLEVG)
      REAL PIT1     (NPROMA,NFLEVG)
      REAL PAT1     (NPROMA,NFLEVG)
      REAL PSPD1    (NPROMA,NFLEVG)
      REAL PSVD1    (NPROMA,NFLEVG)
      REAL PSVT1    (NPROMA,NFLEVG,NFPASS)
      REAL PSPT1    (NPROMA)
      REAL PVVELPP  (NPROMA,NFLEVG)
      REAL PTPP     (NPROMA,NFLEVG)

      REAL ZR1 (NPROMA,NFLEVG)
      REAL ZCP1(NPROMA,NFLEVG)
      REAL ZDUM(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

!*       1.  TRANSFER FROM BUFFER TO T+DT ARRAYS (USUAL CASE)
!            ------------------------------------------------

      IF (.NOT.(LDADNMI .OR. CDCONF.EQ.'M')) THEN

        DO JLEV=1,NFLEVG
          DO JROF=KST,KEND
            PUT1(JROF,JLEV)=PSLB2U1(JROF,JLEV)+PSLB2USI(JROF,JLEV)
            PVT1(JROF,JLEV)=PSLB2V1(JROF,JLEV)+PSLB2VSI(JROF,JLEV)
            PTT1(JROF,JLEV)=PSLB2T1(JROF,JLEV)+PSLB2TSI(JROF,JLEV)
            PQT1(JROF,JLEV)=PSLB2Q1(JROF,JLEV)
            IF(LSPO3.OR.LGPO3) THEN
              PO3T1(JROF,JLEV)=PSLB2O31(JROF,JLEV)
            ENDIF
            IF(LSPL.OR.LGPL) THEN
              PLT1(JROF,JLEV)=PSLB2L1(JROF,JLEV)
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              PIT1(JROF,JLEV)=PSLB2I1(JROF,JLEV)
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              PAT1(JROF,JLEV)=PSLB2A1(JROF,JLEV)
            ENDIF
            IF(LNHDYN) THEN
              PSPD1(JROF,JLEV)=PSLB2PD1(JROF,JLEV)+PSLB2PDSI(JROF,JLEV)
              PSVD1(JROF,JLEV)=PSLB2VD1(JROF,JLEV)+PSLB2VDSI(JROF,JLEV)
            ENDIF
          ENDDO
        ENDDO

        DO JROF=KST,KEND
          PSPT1(JROF)=PSLB2SP1(JROF)+PSLB2SPSI(JROF)
        ENDDO

        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEVG
            DO JROF=KST,KEND
              PSVT1(JROF,JLEV,JVAR)=PSLB2SV1(JROF,JLEV,JVAR)
            ENDDO
          ENDDO
        ENDDO

        IF (LSPRT) THEN
          CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PQT1,PIT1,PLT1,
     &               ZCP1,ZR1,ZDUM)
          DO JLEV=1,NFLEVG
            DO JROF=KST,KEND
              PTT1(JROF,JLEV)=ZR1(JROF,JLEV)*PTT1(JROF,JLEV)/RD
            ENDDO
          ENDDO
        ENDIF

        IF(LDMLPP.AND.NFMP3E.GT.0) THEN
          DO JLEV=1,NFLEVG
            DO JROF=KST,KEND
              PVVELPP(JROF,JLEV)=PSLB2VVEL(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF

        IF(LDMLPP.AND.LSPRT.AND.NFMP3E.GT.0) THEN
          DO JLEV=1,NFLEVG
            DO JROF=KST,KEND
              PTPP(JROF,JLEV)=PSLB2T0(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF

      ELSEIF (.NOT.LSLAG.AND..NOT.LSPRT) THEN

!*       2.0  TRANSFER FROM BUFFER TO T+DT ARRAYS AND DIVIDE BY TIME-STEP
!            (NNMI WITH EULER., NOT SPECTRAL RT, TENDENCIES REQUESTED)

        DO JLEV=1,NFLEVG
          DO JROF=KST,KEND
            PUT1(JROF,JLEV)=PSLB2U1(JROF,JLEV)/PDT
            PVT1(JROF,JLEV)=PSLB2V1(JROF,JLEV)/PDT
            PTT1(JROF,JLEV)=PSLB2T1(JROF,JLEV)/PDT
            PQT1(JROF,JLEV)=0.
            IF(LSPO3.OR.LGPO3) THEN
              PO3T1(JROF,JLEV)=0.
            ENDIF
            IF(LSPL.OR.LGPL) THEN
              PLT1(JROF,JLEV)=0.
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              PIT1(JROF,JLEV)=0.
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              PAT1(JROF,JLEV)=0.
            ENDIF
            IF(LNHDYN) THEN
              PSPD1(JROF,JLEV)=0.
              PSVD1(JROF,JLEV)=0.
            ENDIF
          ENDDO
        ENDDO

        DO JROF=KST,KEND
          PSPT1(JROF)=PSLB2SP1(JROF)/PDT
        ENDDO

        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEVG
            DO JROF=KST,KEND
              PSVT1(JROF,JLEV,JVAR)=0.
            ENDDO
          ENDDO
        ENDDO
      ELSE

!*       3.0  TRANSFER FROM BUFFERS TO T+DT ARRAYS
!            (NNMI WITH SEMI-LAG. OR SPECTRAL RT, TENDENCIES REQUESTED)

        IF (LSPRT) THEN
          CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PSLB2Q1,PSLB2I1,PSLB2L1,
     &     ZCP1,ZR1,ZDUM)
        ENDIF

        DO JLEV=1,NFLEVG
          DO JROF=KST,KEND
            PUT1(JROF,JLEV)= (PSLB2U1(JROF,JLEV)-PSLB2U0(JROF,JLEV))/PDT
            PVT1(JROF,JLEV)= (PSLB2V1(JROF,JLEV)-PSLB2V0(JROF,JLEV))/PDT
            IF (LSPRT) THEN
              PTT1(JROF,JLEV)=(ZR1(JROF,JLEV)*PSLB2T1(JROF,JLEV)/RD
     &               -PSLB2T0(JROF,JLEV))/PDT
            ELSE
              PTT1(JROF,JLEV) =
     &         (PSLB2T1(JROF,JLEV)-PSLB2T0(JROF,JLEV))/PDT
            ENDIF
            PQT1(JROF,JLEV) = 0.
            IF(LSPO3.OR.LGPO3) THEN
              PO3T1(JROF,JLEV) = 0.
            ENDIF
            IF(LSPL.OR.LGPL) THEN
              PLT1(JROF,JLEV) = 0.
            ENDIF
            IF(LSPI.OR.LGPI) THEN
              PIT1(JROF,JLEV) = 0.
            ENDIF
            IF(LSPA.OR.LGPA) THEN
              PAT1(JROF,JLEV) = 0.
            ENDIF
            IF(LNHDYN) THEN
              PSPD1(JROF,JLEV) = 0.
              PSVD1(JROF,JLEV) = 0.
            ENDIF
          ENDDO
        ENDDO

        DO JROF=KST,KEND
          PSPT1(JROF) = (PSLB2SP1(JROF)-PSLB2SP0(JROF))/PDT
        ENDDO

        DO JVAR=1,NFPASS
          DO JLEV=1,NFLEVG
            DO JROF=KST,KEND
              PSVT1(JROF,JLEV,JVAR) = 0.
            ENDDO
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPENDTR
