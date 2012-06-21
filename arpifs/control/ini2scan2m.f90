      SUBROUTINE INI2SCAN2M(CDCONF,LDHFP,
     &                      KGT1,KUT1,KVT1,KSPT1,KTT1,KQT1,KO3T1,KLT1,
     &                      KIT1,KAT1,KSPD1,KSVD1,KSVT1,KVVELPP,KTPP,
     &                      KGPUA,KFLDSGT1)


      USE YOMCT0   , ONLY : LSPRT    ,LNHDYN
      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,LGPUA    ,
     &            LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,
     &            LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA 

      IMPLICIT LOGICAL (L)


      CHARACTER*1 CDCONF

! Initialise pointers to sensible values to avoid array bounds violations

      KGT1 = 1
      KUT1 = KGT1
      KVT1 = KUT1 + NFLEVG
      KSPT1= KVT1 + NFLEVG
      KTT1 = KSPT1+ 1
      IPTX = KTT1
      IF (LSPQ) THEN
        KQT1 = IPTX + NFLEVG
        IPTX = KQT1
      ENDIF
      IF (LSPO3) THEN
        KO3T1 = IPTX + NFLEVG
        IPTX  = KO3T1
      ENDIF
      IF (LSPL) THEN
        KLT1 = IPTX + NFLEVG
        IPTX = KLT1
      ENDIF
      IF (LSPI) THEN
        KIT1 = IPTX + NFLEVG
        IPTX = KIT1
      ENDIF
      IF (LSPA) THEN
        KAT1 = IPTX + NFLEVG
        IPTX = KAT1
      ENDIF
      IF (LNHDYN) THEN
        KSPD1= IPTX + NFLEVG
        IPTX = KSPD1
        KSVD1= IPTX + NFLEVG
        IPTX = KSVD1
      ENDIF
      KSVT1= KSPT1 + 1 + NFTHER*NFLEVG
      KFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG
      IF (CDCONF.EQ.'C') THEN
        KVVELPP  = KGT1 + KFLDSGT1
        KFLDSGT1 = KFLDSGT1 + NFLEVG
      ENDIF
      IF (CDCONF.EQ.'C'.AND.LSPRT) THEN
        KTPP     = KGT1 + KFLDSGT1
        KFLDSGT1 = KFLDSGT1 + NFLEVG
      ENDIF
      IF (LGPUA.AND..NOT.LDHFP) THEN
        KGPUA = KGT1 + KFLDSGT1
        IPTR = KGPUA
        IF (LGPQ) THEN
          KQT1 = IPTR
          IPTR = KQT1+NFLEVG
        ENDIF
        IF (LGPO3) THEN
          KO3T1 = IPTR
          IPTR = KO3T1+NFLEVG
        ENDIF
        IF (LGPL) THEN
          KLT1 = IPTR
          IPTR = KLT1+NFLEVG
        ENDIF
        IF (LGPI) THEN
          KIT1 = IPTR
          IPTR = KIT1+NFLEVG
        ENDIF
        IF (LGPA) THEN
          KAT1 = IPTR
          IPTR = KAT1+NFLEVG
        ENDIF
      ENDIF

      END SUBROUTINE INI2SCAN2M
