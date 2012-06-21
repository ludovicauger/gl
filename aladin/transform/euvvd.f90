      SUBROUTINE EUVVD(KTAG,KM,KMLOC,KFLEV,PU,PV,PVOR,PDIV,PUB,PVB,LDB)

!**** *EUVVD* - VOR and DIV computation in spectral space from
!                U AND V. The computation is done in two steps :
!                y-derivatives and x-derivatives
!                (and saving the mean of u and v components)
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *EUVVD(KM,KFLEV,PU,PV,PVOR,PDIV)

!        Explicit arguments :  KTAG  : Tag for distribution of mean wind
!        -------------------   KM    : Global wavenumber treated
!                              KMLOC : Local wavenumber treated
!                              KFLEV : Number of levels
!                              PU    : Spectral wind - U component
!                              PV    : Spectral wind - V component
!                              PVOR  : Spectral vorticity
!                              PDIV  : Spectral divergence
!                              PUB   : Mean wind - U component
!                              PVB   : Mean wind - V component
!                              LDB   : .TRUE. to compute and distribute mean wind
                            

!     Method.
!     -------

!     Externals.
!     ----------
!                MPE_SEND, MPE_RECV - Message passing communications
!                ABOR1

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-03
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!     R. El Khatib : 98-01-27 Tag
!     R. El Khatib : 98-04-01 mean wind as argument of subroutine and
!                             mandatory computation
!     L. Gerard    : 98-12-04: NPRTRW, MYSETW
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NUMP
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,LMESSP   ,NPRINTLEV
      USE YEMGEO   , ONLY : EXWN     ,EYWN
      USE YEMLAP   , ONLY : NCPL2M
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETW   ,NPROCM
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)

      LOGICAL, INTENT(IN) :: LDB
      INTEGER, INTENT(IN) :: KTAG, KM, KMLOC, KFLEV
      REAL, INTENT(IN)  :: PU  (NDGLSUR,2*KFLEV), PV  (NDGLSUR,2*KFLEV)
      REAL, INTENT(OUT) :: PVOR(NDGLSUR,2*KFLEV), PDIV(NDGLSUR,2*KFLEV)
      REAL, INTENT(OUT) :: PUB(KFLEV), PVB(KFLEV)

      REAL ZSPU(2*KFLEV)


!     1. COMPUTE DU/DX AND DV/DX
!        -----------------------

      ZIM=REAL(KM)*EXWN
      DO JF=1,KFLEV
        IJR=2*(JF-1)+1
        IJI=IJR+1
        DO JL=1,NDGLG
          PDIV(JL,IJR)=-ZIM*PU(JL,IJI)
          PDIV(JL,IJI)= ZIM*PU(JL,IJR)
          PVOR(JL,IJR)=-ZIM*PV(JL,IJI)
          PVOR(JL,IJI)= ZIM*PV(JL,IJR)
        ENDDO
      ENDDO

!*    2. COMPUTE VOR AND DIV
!        -------------------

      DO JGL=1,NCPL2M(KM),2
        IN=(JGL-1)/2
        ZIN=REAL(IN)*EYWN
        DO JF=1,2*KFLEV
          PVOR(JGL  ,JF) = PVOR(JGL  ,JF) + ZIN*PU(JGL+1,JF)
          PVOR(JGL+1,JF) = PVOR(JGL+1,JF) - ZIN*PU(JGL  ,JF)
          PDIV(JGL  ,JF) = PDIV(JGL  ,JF) - ZIN*PV(JGL+1,JF)
          PDIV(JGL+1,JF) = PDIV(JGL+1,JF) + ZIN*PV(JGL  ,JF)
        ENDDO
      ENDDO

!*    3. PE TREATING KM=0 SEND MEAN WIND ; OTHERS RECIEVE ONCE
!        -----------------------------------------------------

      IF (LDB) THEN

        IF (KM.EQ.0) THEN
          DO JL=1,KFLEV
            IR=2*JL-1
            PUB(JL) = PU(1,IR)
            PVB(JL) = PV(1,IR)
          ENDDO
        ENDIF

        IF (LMESSP.AND.NPRTRW.GT.1.AND.KFLEV.GT.0) THEN

          IF (KM.EQ.0) THEN
            ZSPU(1:KFLEV)=PUB(1:KFLEV)
            ZSPU(KFLEV+1:2*KFLEV)=PVB(1:KFLEV)
            DO JA=1,NPRTRW
              IF (JA.NE.MYSETW) THEN
                ISND = JA
                ITAG=300000+KTAG*NPROC+JA
                CALL MPE_SEND(ZSPU,2*KFLEV,MREALT,NPRCIDS(ISND),ITAG,
     &           0,0,0,IERR)
                IF (IERR.LT.0) THEN
                  CALL ABOR1('SEND SPU : ERROR IN MPE_SEND')
                ELSEIF(NPRINTLEV.EQ.2) THEN
                  WRITE(NULOUT,*) 'SEND SPU : send spectral field',
     &            ' to ',NPRCIDS(ISND),' with tag ',ITAG
                ENDIF
              ENDIF
            ENDDO
          ELSE
            IF (KMLOC.EQ.1) THEN
              IPROCM0=NPROCM(0)
              IF (IPROCM0.NE.MYSETW) THEN
                ITAG=300000+KTAG*NPROC+MYSETW
                ISND=IPROCM0
                CALL MPE_RECV(ZSPU,2*KFLEV,MREALT,NPRCIDS(ISND),ITAG,
     &           0,0,0,ILEN,ISENDER,ITAGR,IERR)
                IF (IERR.LT.0) THEN
                  CALL ABOR1('RECV SPU : ERROR IN MPE_RECV')
                ELSEIF(NPRINTLEV.EQ.2) THEN
                  WRITE(NULOUT,*) 'RECV SPU : recv spectral field',
     &            ' from ',ISENDER,' with tag ',ITAGR
                ENDIF
                IF (ILEN.NE.2*KFLEV) THEN
                  CALL ABOR1('RECV SPU: INVALID RECEIVE MESSAGE LENGHT')
                ENDIF
                PUB(1:KFLEV)=ZSPU(1:KFLEV)
                PVB(1:KFLEV)=ZSPU(KFLEV+1:2*KFLEV)
              ENDIF
            ENDIF
          ENDIF

        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE EUVVD
