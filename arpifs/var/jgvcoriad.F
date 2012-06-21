      SUBROUTINE JGVCORIAD(PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,
     &                     KSPSTA,KSPEND)

!**** *JGVCORIAD*    - TRANSFORMATION OF MODEL FIELDS - ADJOINT

!     PURPOSE.
!     --------

!        TRANSFORM FROM MODEL ETA LEVELS TO EIGENVECTOR SPACE AND MULTIPLY
!        BY SQUARE ROOT OF THE EIGENVALUES - INVERSE ADJOINT

!**   INTERFACE.
!     ----------

!        *CALL* *JGVCORIAD(...)*

!        PSPVORG Vorticity columns                      (input/output)
!        PSPDIVG Divergence columns                     (input/output)
!        PSPTG   Temperature columns                    (input/output)
!        PSPQG   Humidity columns                       (input/output)
!        PSPO3G  Ozone columns                          (input/output)
!        PSPSPG  Surface pressure                       (input/output)
!        KSPSTA  First Spectral column                  (input)
!        KSPEND  Last Spectral column                   (input)

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------
!             *MATMUL* = Fortran 90 intrinsic

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        E. ANDERSSON  *ECMWF*

!     MODIFICATIONS.
!     --------------
!     Original: 94-03-03 CVART1IAD based on CVARU1IAD by BILL HECKLEY
!     Modified  94-10-10 F. Bouttier : rename to JGVCORIAD (to do only
!                             vert correls) and multitask on M (not N)
!     Modified  95-06-06 L.Isaksen Reordering of spectral arrays
!     Modified  95-12-15 M.Hamrud  Removed ref. to LNONSEP
!     Modified  96-05-05 L.Isaksen Adapted for Message Passing
!     Modified  96-07-25 E.Andersson Fujitsu vectorisation
!     Modified  96-08-27 J. Derber  Implement Ps correlations
!     Modified  97-09-05 E. Holm    Included ozone

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,LSPO3
      USE YOMJG    , ONLY : LVTPEC   ,LNOQ     ,LSTABAL  ,FGEDVNS  ,
     &            FGEGVNS  ,FGEDVNU  ,FGEGVNU  ,FGEDVND  ,FGEGVND  ,
     &            FGEDVNQ  ,FGEGVNQ  ,FGEDVNO3 ,FGEGVNO3
      USE YOMLAP   , ONLY : NVALUE
      USE YOMMP    , ONLY : MYSETV   ,NPTRSV

      IMPLICIT LOGICAL(L)


      INTEGER,INTENT(IN) :: KSPSTA,KSPEND
      REAL,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
      REAL,INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPO3G(:,:),PSPSPG(:)
! === END OF INTERFACE BLOCK ===
      REAL ZSPG(NFLEVG,KSPSTA:KSPEND)
      REAL ZSPG2(NFLEVG+1,KSPSTA:KSPEND),ZSPG3(NFLEVG+1,KSPSTA:KSPEND)

!     ------------------------------------------------------------------

!*    1.    LOOP OVER ALL SPECTRAL COLUMNS
!           ------------------------------

      IF (LVTPEC) THEN

        IOFF=NPTRSV(MYSETV)-1

!     ------------------------------------------------------------------

!*    2.  PROJECT ONTO THE EIGENVECTORS OF THE VERTICAL PREDICTION
!         ERROR CORRELATION MATRICES
!         AND MULTIPLY BY THE SQUARE ROOT OF THE EIGENVALUES
!         --------------------------------------------------


!*    2.1 VORTICITY

        DO JNM=KSPSTA,KSPEND
          IN=NVALUE(JNM+IOFF)
          CALL MXVA(FGEDVNS(1,1,IN),NFLEVG,1,PSPVORG(1,JNM),1
     &             ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
        ENDDO
        DO JLEV=1,NFLEVG
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            PSPVORG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNS(JLEV,IN)
          ENDDO
        ENDDO

!*    2.2 DIVERGENCE

        DO JNM=KSPSTA,KSPEND
          IN=NVALUE(JNM+IOFF)
          CALL MXVA(FGEDVND(1,1,IN),NFLEVG,1,PSPDIVG(1,JNM),1
     &             ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
        ENDDO
        DO JLEV=1,NFLEVG
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            PSPDIVG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVND(JLEV,IN)
          ENDDO
        ENDDO

!*    2.3 UN-BALANCED MASS OR (TEMPERATURE,SURFACE PRESSURE)

        IF(.NOT.LSTABAL)THEN
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            CALL MXVA(FGEDVNU(1,1,IN),NFLEVG,1,PSPTG(1,JNM),1
     &               ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              PSPTG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNU(JLEV,IN)
            ENDDO
          ENDDO
        ELSE
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            ZSPG3(1:NFLEVG,JNM)=PSPTG(1:NFLEVG,JNM)
            ZSPG3(NFLEVG+1,JNM)=PSPSPG(JNM)
            CALL MXVA(FGEDVNU(1,1,IN),NFLEVG+1,1,ZSPG3(1,JNM),1
     &               ,ZSPG2(1,JNM),1,NFLEVG+1,NFLEVG+1)
            PSPSPG(JNM)=ZSPG2(NFLEVG+1,JNM)/FGEGVNU(NFLEVG+1,IN)
          ENDDO
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              PSPTG(JLEV,JNM)=ZSPG2(JLEV,JNM)/FGEGVNU(JLEV,IN)
            ENDDO
          ENDDO
        ENDIF

!*    2.4 HUMIDITY

        IF (.NOT.LNOQ) THEN
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            CALL MXVA(FGEDVNQ(1,1,IN),NFLEVG,1,PSPQG(1,JNM),1
     &               ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              PSPQG(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNQ(JLEV,IN)
            ENDDO
          ENDDO
        ENDIF
 
!*    2.5 OZONE
 
        IF (LSPO3) THEN
          DO JNM=KSPSTA,KSPEND
            IN=NVALUE(JNM+IOFF)
            CALL MXVA(FGEDVNO3(1,1,IN),NFLEVG,1,PSPO3G(1,JNM),1
     &               ,ZSPG(1,JNM),1,NFLEVG,NFLEVG)
          ENDDO
          DO JLEV=1,NFLEVG
            DO JNM=KSPSTA,KSPEND
              IN=NVALUE(JNM+IOFF)
              PSPO3G(JLEV,JNM)=ZSPG(JLEV,JNM)/FGEGVNO3(JLEV,IN)
            ENDDO
          ENDDO
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE JGVCORIAD
