      SUBROUTINE JGHCOR(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPSP,
     &                  KSPSTA,KSPEND,KVALUE)

!**** *JGHCOR*    - MULTIPLICATION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE, 
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Division by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *JGHCOR(...)*

!        INPUT:
!               LDTOUQ : .TRUE. The Q field may be modified
!                        .FALSE. The Q field is not touched
!               PSPVOR : Vorticity
!               PSPDIV : Divergence 
!               PSPT   : Temperature
!               PSPQ   : Humidity
!               PSPO3  : Ozone
!               PSPSP  : Surface Pressure
!               KSPSTA : First spectral coefficient treated
!               KSPEND : Last spectral coefficient treated
!               KVALUE : JN-values for each spectral coefficient

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL 93-03-04.
!        94-03-03 E Andersson  Multitasking of spectral JG comp.
!        94-10-10 F Bouttier   Multitasking on M, split JGHCORI
!        95-06-06 L Isaksen    Reordering of spectral arrays
!        95-12-15 Mats Hamrud  Remove NFGM .ne. 1, cleaning
!        96-05-05 L Isaksen    Adapted for Message Passing
!        97-08-20 E Holm       Included ozone
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LSPO3
      USE YOMJG    , ONLY : LNOQ     ,LSTABAL  ,FGSCNM
      USE YOMMP    , ONLY : MYLEVS

      IMPLICIT LOGICAL (L)

      LOGICAL,INTENT(IN) :: LDTOUQ
      INTEGER,INTENT(IN) :: KSPSTA,KSPEND,KVALUE(:)
      REAL,INTENT(INOUT) :: PSPVOR(:,:),PSPDIV(:,:)
      REAL,INTENT(INOUT) :: PSPT(:,:),PSPQ(:,:),PSPO3(:,:),PSPSP(:)
! === END OF INTERFACE BLOCK ===


!     ------------------------------------------------------------------

!*    1.    MULTIPLICATION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------------

      DO JLV=1,NFLEVL
        DO JNM=KSPSTA,KSPEND
          IN=KVALUE(JNM)
          ILV=MYLEVS(JLV)
          PSPVOR(JLV,JNM) = PSPVOR(JLV,JNM)*FGSCNM(ILV,IN)
          PSPDIV(JLV,JNM) = PSPDIV(JLV,JNM)*FGSCNM(ILV+NFLEVG,IN)
          PSPT(JLV,JNM)   = PSPT(JLV,JNM)  *FGSCNM(ILV+2*NFLEVG,IN)
          IF (LDTOUQ .AND. .NOT.LNOQ) THEN
            PSPQ(JLV,JNM) = PSPQ(JLV,JNM)*FGSCNM(ILV+3*NFLEVG,IN)
          ENDIF
          IF (LSPO3) THEN
            PSPO3(JLV,JNM) = PSPO3(JLV,JNM)*FGSCNM(ILV+5*NFLEVG+1,IN)
          ENDIF
        ENDDO
      ENDDO

      IF(LSTABAL)THEN
        DO JNM=KSPSTA,KSPEND
          IN=KVALUE(JNM)
          PSPSP(JNM) = PSPSP(JNM)*FGSCNM(1+5*NFLEVG,IN)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE JGHCOR
