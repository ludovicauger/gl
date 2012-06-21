      SUBROUTINE SPEIMP(PVOR,PDIV,PHGT,PVORM,PDIVM,PHGTM,KVMO,KM,KDIR)


      USE YOMCST   , ONLY : ROMEGA   ,RA
      USE YOMDYN   , ONLY : SIVP
      USE YOMDIM   , ONLY : NCMAX

#ifdef DOC

!**** *SPEIMP* - RE-ORDER SPECTRAL FIELDS FOR IMPLICIT NMI

!     PURPOSE. - TO REORDER THE FIELDS FOR IMPLICIT NMI SO THAT THEY ARE
!     --------   ORDERED BY INCREASING M. FOR EACH M, ALL REAL COMPONENTS
!                PRECEDE THE IMAGINARY COMPONENTS (FOR M=0 ZERO COMPONENTS
!                ARE NOT STORED). FOR EACH SET OF COMPONENTS (REAL OR IMA-
!                GINARY) THE SUBSET WITH SIMILAR PARITY FOR "N" AND "M"
!                PRECEDES THE SUBSET WITH OPPOSITE PARITIES.
!              -  KDIR= +1 MEANS SET UP BEFORE IMPLICIT NMI SCHEME.
!                 KDIR= -1 MEANS PUT VALUES BACK AFTER IMPLICIT NMI SCHEME.
!              - THE ROUTINE ALSO NON-DIMENSIONALIZES THE VARIABLES
!                (WITH RESPECT TO STATE VARIABLES AND TIME BECAUSE
!                PVOR, PDIV AND PHGT ARE TENDENCIES IN NMI SCHEME)

!**   INTERFACE.
!     ----------
!        *CALL* *SPEIMP(PVOR,PDIV,PHGT,PVORM,PDIVM,PHGTM,KVMO,KM,KDIR)

!        EXPLICIT ARGUMENTS :  PVOR  - VORTICITY     /
!        --------------------  PDIV  - DIVERGENCE    / SPECTRAL ORG.
!                              PHGT  - GEOPOTENTIAL  /
!                              PVORM - VORTICITY     :
!                              PDIVM - DIVERGENCE    : IMPLICIT ORG.
!                              PHGTM - GEOPOTENTIAL  :
!                              KVMO  - VERTICAL NORMAL MODE INDEX
!                              KM    - ZONAL WAVENUMBER INDEX
!                              KDIR  - SWITCH
!                                     IF KDIR=+1 THEN PVOR, PDIV, PHGT ARE
!                                     INPUT AND PVORM, PDIVM, PHGTM OUTPUT.
!                                     IF KDIR=-1 THEN PVOR, PDIV, PHGT ARE
!                                     OUTPUT AND PVORM, PDIVM, PHGTM INPUT.

!        IMPLICIT ARGUMENTS :  SIVP (YOMDYN)
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.   NONE.
!     ----------

!     REFERENCE.   NONE.
!     ----------

!     AUTHOR.
!     -------
!        PASCAL MARQUET                     *METEO FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 90-12-15
!        L. Isaksen 94-11-11 Macro tasking over wavenumbers and modes
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PVOR (2*(NCMAX+1-KM)),PDIV (2*(NCMAX+1-KM)),
     &     PHGT (2*(NCMAX+1-KM))
      REAL PVORM(2*(NCMAX+1-KM)),PDIVM(2*(NCMAX+1-KM)),
     &     PHGTM(2*(NCMAX+1-KM))

!     ------------------------------------------------------------------

!*       1.    COPY FROM SPECTRAL ARRAYS TO "IMPLICIT NMI" ARRAYS.
!              ---------------------------------------------------

      IF (KDIR.EQ.1) THEN
        ZOME4=1./(4.*ROMEGA*ROMEGA)
        ZZGEO=1./(4.*ROMEGA*ROMEGA*RA*SQRT(SIVP(KVMO)))
        IJ= 0

!*       1.1  REAL COMPONENTS : SAME PARITY (loop 112) AND
!*            THEN OPPOSITE PARITY (loop 114 if KM is not NCMAX)
        IF(KM.NE.0) THEN
          DO JN=KM,NCMAX,2
            IJ=IJ+1
            IREVAL=JN+1-KM
            IMPVAL=NCMAX+1-KM+IREVAL
            ZGEO=ZZGEO*SQRT(REAL(MAX(JN*(JN+1),1)))
            PVORM(IJ) = - PVOR(IMPVAL)*ZOME4
            PDIVM(IJ) = + PDIV(IREVAL)*ZOME4
            PHGTM(IJ) = - PHGT(IMPVAL)*ZGEO
          ENDDO
          IF(KM.NE.NCMAX) THEN
            DO JN=KM+1,NCMAX,2
              IJ=IJ+1
              IREVAL=JN+1-KM
              IMPVAL=NCMAX+1-KM+IREVAL
              ZGEO=ZZGEO*SQRT(REAL(MAX(JN*(JN+1),1)))
              PVORM(IJ) = - PVOR(IMPVAL)*ZOME4
              PDIVM(IJ) = + PDIV(IREVAL)*ZOME4
              PHGTM(IJ) = - PHGT(IMPVAL)*ZGEO
            ENDDO
          ENDIF

!*       1.2  IMAGINARY COMPONENTS : SAME PARITY (loop 122) AND
!*            THEN OPPOSITE PARITY (loop 124 if KM is not NCMAX)
          DO JN=KM,NCMAX,2
            IJ=IJ+1
            IREVAL=JN+1-KM
            IMPVAL=NCMAX+1-KM+IREVAL
            ZGEO=ZZGEO*SQRT(REAL(MAX(JN*(JN+1),1)))
            PVORM(IJ) = + PVOR(IREVAL)*ZOME4
            PDIVM(IJ) = + PDIV(IMPVAL)*ZOME4
            PHGTM(IJ) = + PHGT(IREVAL)*ZGEO
          ENDDO
          IF(KM.NE.NCMAX) THEN
            DO JN=KM+1,NCMAX,2
              IJ=IJ+1
              ZGEO=ZZGEO*SQRT(REAL(MAX(JN*(JN+1),1)))
              IREVAL=JN+1-KM
              IMPVAL=NCMAX+1-KM+IREVAL
              PVORM(IJ) = + PVOR(IREVAL)*ZOME4
              PDIVM(IJ) = + PDIV(IMPVAL)*ZOME4
              PHGTM(IJ) = + PHGT(IREVAL)*ZGEO
            ENDDO
          ENDIF
        ELSE

!*       1.3  SPECIAL CASE " KM=0 " : EVEN PARITY (loop 132)
!*               AND THEN ODD PARITY (loop 134)
!*               (PDIVM is real, PVORM and PHGTM are pure imaginaries)
          DO JN=0,NCMAX,2
            IJ=IJ+1
            ZGEO=ZZGEO*SQRT(REAL(MAX(JN*(JN+1),1)))
            IREVAL=JN+1-KM
            PVORM(IJ) = + PVOR(IREVAL)*ZOME4
            PDIVM(IJ) = + PDIV(IREVAL)*ZOME4
            PHGTM(IJ) = + PHGT(IREVAL)*ZGEO
          ENDDO
          DO JN=1,NCMAX,2
            IJ=IJ+1
            IREVAL=JN+1-KM
            ZGEO=ZZGEO*SQRT(REAL(MAX(JN*(JN+1),1)))
            PVORM(IJ) = + PVOR(IREVAL)*ZOME4
            PDIVM(IJ) = + PDIV(IREVAL)*ZOME4
            PHGTM(IJ) = + PHGT(IREVAL)*ZGEO
          ENDDO
        ENDIF

!     ------------------------------------------------------------------

!*       2.    COPY FROM "IMPLICIT NMI" ARRAYS TO SPECTRAL ARRAYS.
!              ---------------------------------------------------


      ELSEIF (KDIR.EQ.-1) THEN
        ZOME4=4.*ROMEGA*ROMEGA
        ZZGEO=4.*ROMEGA*ROMEGA*RA*SQRT(SIVP(KVMO))
        IJ= 0

!*       2.1  REAL COMPONENTS : SAME PARITY (loop 212) AND
!*            THEN OPPOSITE PARITY (loop 214, if KM is not NCMAX)
        IF(KM.NE.0) THEN
          DO JN=KM,NCMAX,2
            IJ=IJ+1
            ZGEO=ZZGEO/SQRT(REAL(MAX(JN*(JN+1),1)))
            IREVAL=JN+1-KM
            IMPVAL=NCMAX+1-KM+IREVAL
            PVOR(IMPVAL) = - PVORM(IJ)*ZOME4
            PDIV(IREVAL) = + PDIVM(IJ)*ZOME4
            PHGT(IMPVAL) = - PHGTM(IJ)*ZGEO
          ENDDO
          IF(KM.NE.NCMAX) THEN
            DO JN=KM+1,NCMAX,2
              IJ=IJ+1
              ZGEO=ZZGEO/SQRT(REAL(MAX(JN*(JN+1),1)))
              IREVAL=JN+1-KM
              IMPVAL=NCMAX+1-KM+IREVAL
              PVOR(IMPVAL) = - PVORM(IJ)*ZOME4
              PDIV(IREVAL) = + PDIVM(IJ)*ZOME4
              PHGT(IMPVAL) = - PHGTM(IJ)*ZGEO
            ENDDO
          ENDIF

!*       2.2  IMAGINARY COMPONENTS : SAME PARITY (loop 222)
!*            AND THEN OPPOSITE PARITY (loop 224 if JN is not NCMAX)
          DO JN=KM,NCMAX,2
            IJ=IJ+1
            ZGEO=ZZGEO/SQRT(REAL(MAX(JN*(JN+1),1)))
            IREVAL=JN+1-KM
            IMPVAL=NCMAX+1-KM+IREVAL
            PVOR(IREVAL) = + PVORM(IJ)*ZOME4
            PDIV(IMPVAL) = + PDIVM(IJ)*ZOME4
            PHGT(IREVAL) = + PHGTM(IJ)*ZGEO
          ENDDO
          IF(KM.NE.NCMAX) THEN
            DO JN=KM+1,NCMAX,2
              IJ=IJ+1
              ZGEO=ZZGEO/SQRT(REAL(MAX(JN*(JN+1),1)))
              IREVAL=JN+1-KM
              IMPVAL=NCMAX+1-KM+IREVAL
              PVOR(IREVAL) = + PVORM(IJ)*ZOME4
              PDIV(IMPVAL) = + PDIVM(IJ)*ZOME4
              PHGT(IREVAL) = + PHGTM(IJ)*ZGEO
            ENDDO
          ENDIF
        ELSE

!*       2.3  SPECIAL CASE " KM=0 " : EVEN PARITY (loop 232)
!*            AND THEN ODD PARITY (loop 234)
!*            (PDIVM is real, PVORM and PHGTM are pure imaginaries)
          DO JN=0,NCMAX,2
            IJ=IJ+1
            ZGEO=ZZGEO/SQRT(REAL(MAX(JN*(JN+1),1)))
            IREVAL=JN+1-KM
            PVOR(IREVAL) = + PVORM(IJ)*ZOME4
            PDIV(IREVAL) = + PDIVM(IJ)*ZOME4
            PHGT(IREVAL) = + PHGTM(IJ)*ZGEO
          ENDDO
          DO JN=1,NCMAX,2
            IJ=IJ+1
            ZGEO=ZZGEO/SQRT(REAL(MAX(JN*(JN+1),1)))
            IREVAL=JN+1-KM
            PVOR(IREVAL) = + PVORM(IJ)*ZOME4
            PDIV(IREVAL) = + PDIVM(IJ)*ZOME4
            PHGT(IREVAL) = + PHGTM(IJ)*ZGEO
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPEIMP

