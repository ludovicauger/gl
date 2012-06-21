      SUBROUTINE EVDUV (KM,KFLEV,PVOR,PDIV,PU,PV,PMEANU,PMEANV)

!**** *EVDUV* - VOR & DIV to U & V

!     Purpose.
!     --------
!       U and V computation in spectral space from VOR AND DIV,
!       the y-derivatives of VOR (in U) and DIV (in V) and the 
!       mean U and V (PMEANU and PMEANV)

!**   Interface.
!     ----------
!        *CALL* *EVDUV(KM,KFLEV,PVOR,PDIV,PU,PV,PMEANU,PMEANV)

!        Explicit arguments :  KM   : zonal wavenumber
!        ------------------    KFLEV : number of levels
!                              PVOR  : spectral vorticity
!                              PDIV  : spectral divergence
!                              PU    : spectral u-wind
!                              PV    : spectral v-wind
!                              PMEANU: mean U
!                              PMEANV: mean V
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!     Author.
!     -------
!        ALADIN/MICECO
!     Modifications.
!     --------------
!        Original : 92-03
!        Modified : 95-07-25 A. Horanyi, for trajectory handling 
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 98-03-31 R. El Khatib Mean wind as argument of subroutine
!     ------------------------------------------------------------------

      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMGEO   , ONLY : EXWN
      USE YEMLAP   , ONLY : NCPL2M   ,RLEPINM  ,NPME

      IMPLICIT LOGICAL (L)

      INTEGER, INTENT(IN) :: KM, KFLEV
      REAL, INTENT(IN)  :: PVOR(NDGLSUR,2*KFLEV), PDIV(NDGLSUR,2*KFLEV)
      REAL, INTENT(IN)  :: PMEANU(KFLEV), PMEANV(KFLEV)
      REAL, INTENT(INOUT) :: PU(NDGLSUR,2*KFLEV), PV(NDGLSUR,2*KFLEV)


!*    1. COMPUTATION OF U AND V (except the mean)
!        ----------------------------------------

      CALL ESPNSDE(KM,KFLEV,PVOR,PU)
      CALL ESPNSDE(KM,KFLEV,PDIV,PV)

      ZJM=REAL(KM)*EXWN
      DO JF=1,KFLEV
        JR = 2*(JF-1)+1
        JI = JR+1
        DO JGL=1,NCPL2M(KM)
          IN=(JGL-1)/2
          PU (JGL,JR) = RLEPINM(NPME(KM)+IN)*
     &     (-ZJM*PDIV(JGL,JI)-PU(JGL,JR))
          PU (JGL,JI) = RLEPINM(NPME(KM)+IN)*
     &     ( ZJM*PDIV(JGL,JR)-PU(JGL,JI))
          PV (JGL,JR) = RLEPINM(NPME(KM)+IN)*
     &     (-ZJM*PVOR(JGL,JI)+PV(JGL,JR))
          PV (JGL,JI) = RLEPINM(NPME(KM)+IN)*
     &     ( ZJM*PVOR(JGL,JR)+PV(JGL,JI))
        ENDDO
      ENDDO


!*    2. RECOVERY OF THE MEAN U AND V
!        -----------------------------

      IF (KM.EQ.0) THEN
        DO JLEV = 1, KFLEV
          JL=2*(JLEV-1)+1
          PU(1,JL) = PMEANU(JLEV)
          PV(1,JL) = PMEANV(JLEV)
        ENDDO
      ENDIF

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE EVDUV
